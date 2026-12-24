"""Locking around model inference, "is this result still current" checks and the window budget.

Lock order: ``_infer_lock`` before ``_lock``.
"""

from __future__ import annotations

import contextlib
import re
from typing import Any, Callable

from .engine_common import StaleRequestError, _span_label
from .models import estimate_model_windows, max_span_for_windows


def _model_zoom_payload(
    alias: str, n_win: int, cap: int, out_span: int, stride: int, sshift: int, eshift: int
) -> dict[str, Any]:
    """"Zoom in" answer for a 1D model request needing more than ``cap`` windows."""
    raw_max_span = max_span_for_windows(cap, out_span, stride)
    max_span = max(1, raw_max_span - max(0, eshift) - max(0, -sshift))
    return {
        "mode": "zoom_in",
        "zoom_required": True,
        "model_alias": alias,
        "needed_windows": int(n_win),
        "max_windows": int(cap),
        "max_span": int(max_span),
        "message": (
            f"Zoom in to ≤ {_span_label(max_span)} to run live model '{alias}' "
            f"({n_win:,} > {cap:,} window limit)"
        ),
    }


class InferenceGuardMixin:
    """Lock ordering, staleness checks and window budget. Mixed into MishaEngine."""

    def _referenced_model_vtracks_locked(self, expr: str) -> list[str]:
        if not self._model_vtracks or not expr:
            return []
        found: list[str] = []
        seen: set[str] = set()
        for m in re.finditer(r"[A-Za-z_][A-Za-z0-9_.]*", expr):
            tok = m.group(0)
            while tok:
                if tok in self._model_vtracks:
                    if tok not in seen:
                        seen.add(tok)
                        found.append(tok)
                    break
                dot = tok.rfind(".")
                if dot <= 0:
                    break
                tok = tok[:dot]
        return found

    # ------------------------------------------------------------------
    # Locking around model inference
    # ------------------------------------------------------------------

    @contextlib.contextmanager
    def _query_lock(self, uses_models: Callable[[], bool]):
        """Hold self._lock for a pymisha query, plus self._infer_lock if it evaluates models.

        Model virtual tracks are computed by pymisha calling back into the runner from inside
        gextract / gscreen / gquantiles, so that inference cannot leave self._lock. Taking
        _infer_lock first means such a query waits for an in-flight direct prediction without
        holding the engine lock. ``uses_models`` is evaluated under self._lock.
        """
        with self._lock:
            if not uses_models():
                yield
                return
        with self._infer_lock, self._lock:
            yield

    @contextlib.contextmanager
    def _unlocked_inference(self):
        """Caller holds self._lock exactly once: swap it for self._infer_lock for the block.

        Inside the block, take self._lock again for any pymisha or shared-state access.
        """
        self._lock.release()
        try:
            if self._lock._is_owned():
                raise RuntimeError("Model inference entered with the engine lock held recursively.")
            with self._infer_lock:
                yield
        finally:
            self._lock.acquire()

    def _check_catalog_current_locked(self, version: int) -> None:
        if version != self._catalog_version:
            raise StaleRequestError("Model query superseded by DB/dataset reload")

    def _inference_token_locked(self, rec: dict[str, Any], edit_id: str | None) -> tuple[Any, ...]:
        """Snapshot of everything a prediction of ``rec`` depends on."""
        return (
            self._catalog_version,
            rec.get("_runner_uid"),
            self._seq_edits.get(edit_id) if edit_id else None,
        )

    def _check_inference_current_locked(
        self,
        token: tuple[Any, ...],
        rec: dict[str, Any],
        edit_id: str | None,
    ) -> None:
        """Raise if the DB, the model or the edit changed since ``token`` was taken."""
        version, runner_uid, edit_rec = token
        if version != self._catalog_version:
            raise StaleRequestError("Model query superseded by DB/dataset reload")
        alias = rec["alias"]
        if self._models.get(alias) is not rec or rec.get("_runner_uid") != runner_uid:
            raise RuntimeError(
                f"Model '{alias}' was unloaded, replaced or reconfigured during prediction; "
                "the result was discarded."
            )
        if edit_id and self._seq_edits.get(edit_id) is not edit_rec:
            raise RuntimeError(
                f"Sequence edit '{edit_id}' changed during prediction; the result was discarded."
            )

    def _signals_use_models_locked(self, tracks: list[dict[str, Any]]) -> bool:
        """Whether a query_signals request can end up evaluating a model."""
        if not self._models:
            return False
        for req in tracks:
            kind = str(req.get("kind", "track"))
            if kind == "model":
                return True
            if kind == "expr" and self._referenced_model_vtracks_locked(str(req.get("expr", ""))):
                return True
            if kind == "heatmap":
                raw = req.get("tracks")
                if isinstance(raw, (list, tuple)) and any(str(x).strip() in self._model_vtracks for x in raw):
                    return True
        return False

    def _model_stats_locked(self, *, emb_cache_hits: bool = True) -> dict[str, dict[str, int]]:
        """Per-model runner counters as reported with query results."""
        names = ["n_forward_passes", "n_windows_scored"]
        if emb_cache_hits:
            names.append("n_emb_cache_hits")
        return {
            alias: {name: int(getattr(rec["runner"], name, 0)) for name in names}
            for alias, rec in self._models.items()
        }

    def _effective_model_window_cap_locked(
        self,
        rec: dict[str, Any],
        limit_multiplier: int = 1,
    ) -> int:
        model_cap = rec.get("max_windows")
        base = min(self.max_model_windows, int(model_cap)) if model_cap is not None else self.max_model_windows
        return max(1, int(base)) * max(1, int(limit_multiplier))

    def _check_model_window_budget_locked(
        self,
        vt_names: list[str],
        span: int,
        extra_sshift: int = 0,
        extra_eshift: int = 0,
        limit_multiplier: int = 1,
    ) -> dict[str, Any] | None:
        """Return a zoom_in payload if evaluating vt_names over span exceeds the window budget."""
        worst: dict[str, Any] | None = None
        for vtn in vt_names:
            spec = self._model_vtracks.get(vtn)
            if spec is None:
                continue
            rec = self._models.get(spec["model_alias"])
            if rec is None:
                continue
            cap = self._effective_model_window_cap_locked(rec, limit_multiplier=limit_multiplier)
            eff_stride = int(spec.get("stride") or rec["stride"])
            eff_sshift = int(spec.get("sshift", 0)) + int(extra_sshift)
            eff_eshift = int(spec.get("eshift", 0)) + int(extra_eshift)
            n_win = estimate_model_windows(
                span,
                rec["out_span"],
                eff_stride,
                eff_sshift,
                eff_eshift,
            )
            if n_win > cap and (worst is None or n_win > worst["needed_windows"]):
                worst = _model_zoom_payload(
                    rec["alias"], n_win, cap, rec["out_span"], eff_stride, eff_sshift, eff_eshift
                )
        return worst
