"""Binned viewport signals: plain tracks, expressions, PWM, heatmaps and model tracks."""

from __future__ import annotations

import contextlib
import math
from typing import Any, NamedTuple

import numpy as np
import pandas as pd
import pymisha as pm

from . import worker
from .engine_common import (
    StaleRequestError,
    _clean_float_list,
    _is_resource_error,
    _normalize_strand_mode,
)
from .engine_inference import _model_zoom_payload
from .models import (
    MODEL_VTRACK_FUNCS,
    default_model_vtrack_name,
    estimate_model_windows,
)
from .pssm import calibrate_pssm


MAX_BINS_PER_TRACK = 25_000
MAX_HEATMAP_TRACKS = 200
MAX_HEATMAP_BINS = 2_000
MAX_NATIVE_SPARSE_SPAN = 500_000
MAX_NATIVE_SPARSE_POINTS = 50_000

SIGNAL_FUNCS = {"avg", "max", "min", "sum", "stdev", "lse", "area", "weighted.sum"}


def _strip_common_prefix(names: list[str]) -> list[str]:
    """Strip shared dotted namespace prefix for compact heatmap row labels."""
    if len(names) <= 1:
        return [n.split(".")[-1] for n in names]
    split = [n.split(".") for n in names]
    min_len = min(len(p) for p in split)
    shared = 0
    while shared < min_len - 1 and len({p[shared] for p in split}) == 1:
        shared += 1
    if shared == 0:
        return list(names)
    return [".".join(p[shared:]) for p in split]


def _series_payload(
    head: dict[str, Any], starts: list[int], ends: list[int], vals: np.ndarray
) -> dict[str, Any]:
    """A 1D signal result: ``head`` followed by the points and their finite-value statistics."""
    finite = vals[np.isfinite(vals)]
    return {
        **head,
        "starts": starts,
        "ends": ends,
        "values": _clean_float_list(vals),
        "min": float(np.min(finite)) if len(finite) else None,
        "max": float(np.max(finite)) if len(finite) else None,
        "count": int(len(finite)),
    }


def _binned_head(job: dict[str, Any]) -> dict[str, Any]:
    return {
        "id": job["id"],
        "mode": "binned",
        "requested_binsize": job["requested_binsize"],
        "effective_binsize": job["effective_binsize"],
        "clamped": job["clamped"],
        "func": job["func"],
        "track_type": job.get("track_type"),
        "native_bin_size": job.get("native_bin_size"),
    }


def _sparse_native_head(job: dict[str, Any]) -> dict[str, Any]:
    return {
        "id": job["id"],
        "mode": "sparse_native",
        "requested_binsize": "native",
        "effective_binsize": 1,
        "clamped": False,
        "func": "native",
        "track_type": job.get("track_type"),
        "native_bin_size": job.get("native_bin_size"),
    }


class _TrackRequest(NamedTuple):
    """One entry of query_signals' ``tracks``, with the fields all kinds share already parsed."""

    idx: int
    tid: str
    req: dict[str, Any]
    raw_binsize: Any
    func: str
    nan_as_zero: bool
    sshift: int
    eshift: int


class _SignalPlan:
    """State of one query_signals request: its viewport and what the planners have queued."""

    def __init__(
        self,
        chrom: str,
        start: int,
        end: int,
        width_px: int,
        auto_binsize: int,
        min_safe_bin: int,
        temp_model_vts: list[str],
    ) -> None:
        self.chrom = chrom
        self.start = start
        self.end = end
        self.span = end - start
        self.width_px = width_px
        self.auto_binsize = auto_binsize
        self.min_safe_bin = min_safe_bin
        # Request-private virtual tracks bound to models; the caller removes them.
        self.temp_model_vts = temp_model_vts
        self.results: dict[str, dict[str, Any]] = {}
        # Group binned queries by effective_binsize so we make ONE gextract per bin size (Rule 2 / A10)
        self.binned_groups: dict[int, list[dict[str, Any]]] = {}
        self.sparse_native_jobs: list[dict[str, Any]] = []
        self.heatmap_specs: dict[str, dict[str, Any]] = {}
        self.heatmap_bins: dict[str, dict[str, Any]] = {}
        self._vt_counter = 0

    def next_vt_name(self) -> str:
        name = f"_mb_q_{self._vt_counter}"
        self._vt_counter += 1
        return name


class SignalsMixin:
    """Binned viewport signals. Mixed into MishaEngine."""

    # ------------------------------------------------------------------
    # Signal queries (grouped gextract + per-track bin size & func)
    # ------------------------------------------------------------------

    def query_signals(
        self,
        chrom: str,
        start: int,
        end: int,
        width_px: int,
        tracks: list[dict[str, Any]],
        view_token: tuple[str, int] | None = None,
    ) -> dict[str, Any]:
        """Binned (or native sparse) values for every requested 1D track of one viewport.

        Each request is first *planned*, by kind, into expressions grouped by effective bin
        size (and native sparse jobs); the groups are then extracted together.
        """
        self.check_view(view_token)

        temp_model_vts: list[str] = []

        @contextlib.contextmanager
        def _cleanup_temp_model_vts():
            try:
                yield
            finally:
                for vtn in temp_model_vts:
                    try:
                        pm.gvtrack_rm(vtn)
                    except Exception:
                        pass

        planners = {
            "track": self._plan_track_locked,
            "heatmap": self._plan_heatmap_locked,
            "model": self._plan_model_locked,
            "expr": self._plan_expr_locked,
            "pwm": self._plan_pwm_locked,
        }

        with self._query_lock(lambda: self._signals_use_models_locked(tracks)), _cleanup_temp_model_vts():
            # Requests queue on this lock; skip ones superseded while waiting.
            self.check_view(view_token)
            chrom, start, end = self.clamp_region(chrom, start, end)
            span = end - start
            target_bins = max(200, min(2400, int(max(300, width_px) * 1.25)))
            auto_binsize = max(1, math.ceil(span / target_bins))
            min_safe_bin = max(1, math.ceil(span / MAX_BINS_PER_TRACK))
            vp = pm.gintervals(chrom, start, end)
            plan = _SignalPlan(
                chrom, start, end, width_px, auto_binsize, min_safe_bin, temp_model_vts
            )
            results = plan.results

            for idx, req in enumerate(tracks):
                self.check_view(view_token)
                tid = str(req.get("id", f"t_{idx}"))
                kind = str(req.get("kind", "track"))
                raw_binsize = req.get("binsize", "auto")
                func = str(req.get("func") or "").strip()
                nan_as_zero = bool(req.get("nan_as_zero", False))
                try:
                    sshift = int(req.get("sshift", 0) or 0)
                    eshift = int(req.get("eshift", 0) or 0)
                except (TypeError, ValueError) as exc:
                    results[tid] = {"id": tid, "error": f"Invalid shift value: {exc}"}
                    continue

                planner = planners.get(kind)
                if planner is None:
                    results[tid] = {"id": tid, "error": f"Unknown track kind: {kind}"}
                    continue
                item = _TrackRequest(idx, tid, req, raw_binsize, func, nan_as_zero, sshift, eshift)
                try:
                    planner(plan, item)
                except StaleRequestError:
                    raise
                except Exception as exc:
                    if kind == "heatmap":
                        plan.heatmap_specs.pop(tid, None)
                        plan.heatmap_bins.pop(tid, None)
                    results[tid] = {"id": tid, "error": str(exc)}

            self._run_sparse_native_locked(plan, vp, view_token)
            self._extract_binned_groups_locked(plan, vp, view_token)
            self._assemble_heatmaps(plan)
            model_stats = self._model_stats_locked()

        return {
            "chrom": chrom,
            "start": start,
            "end": end,
            "span": span,
            "auto_binsize": auto_binsize,
            "model_stats": model_stats,
            "tracks": [results.get(str(r.get("id", f"t_{i}")), {"id": str(r.get("id", f"t_{i}")), "error": "Missing"}) for i, r in enumerate(tracks)],
        }

    def _plan_track_locked(self, plan: _SignalPlan, item: _TrackRequest) -> None:
        """A single 1D track: exact stored points (native sparse) or a binned virtual track."""
        idx = item.idx
        tid = item.tid
        req = item.req
        raw_binsize = item.raw_binsize
        func = item.func
        nan_as_zero = item.nan_as_zero
        sshift = item.sshift
        eshift = item.eshift
        span = plan.span
        auto_binsize = plan.auto_binsize
        min_safe_bin = plan.min_safe_bin
        results = plan.results
        binned_groups = plan.binned_groups
        sparse_native_jobs = plan.sparse_native_jobs
        next_vt_name = plan.next_vt_name

        tname = str(req.get("track", ""))
        if not pm.gtrack_exists(tname):
            results[tid] = {"id": tid, "error": f"Track not found: {tname}"}
            return
        tinfo = self._get_track_info_locked(tname)
        if tinfo["dimensions"] != 1:
            results[tid] = {
                "id": tid,
                "error": f"2D track '{tname}' is not supported as a 1D signal track yet",
            }
            return
        ttype = tinfo["type"]
        native_bin = tinfo["bin_size"]

        if not func:
            # A18: sum for sparse count-like tracks, avg for dense continuous tracks
            func = "sum" if ttype == "sparse" else "avg"
        if func not in SIGNAL_FUNCS:
            func = "sum" if ttype == "sparse" else "avg"

        # Native sparse extraction mode: pull exact stored points without scanning empty bins
        if (
            raw_binsize == "native"
            and ttype == "sparse"
            and sshift == 0
            and eshift == 0
            and span <= MAX_NATIVE_SPARSE_SPAN
        ):
            sparse_native_jobs.append(
                {
                    "id": tid,
                    "idx": idx,
                    "track": tname,
                    "func": func,
                    "nan_as_zero": nan_as_zero,
                    "auto_binsize": auto_binsize,
                    "min_safe_bin": min_safe_bin,
                    "track_type": ttype,
                    "native_bin_size": native_bin,
                }
            )
            return

        if raw_binsize == "auto":
            if ttype == "dense" and native_bin:
                req_bin = max(native_bin, auto_binsize)
            elif ttype == "sparse" and span <= 2_000:
                req_bin = 1
            else:
                req_bin = auto_binsize
            requested_label: Any = "auto"
        elif raw_binsize == "native":
            if ttype == "dense" and native_bin:
                req_bin = native_bin
            else:
                req_bin = 1
            requested_label = "native"
        else:
            try:
                req_bin = max(1, int(raw_binsize))
            except (TypeError, ValueError):
                req_bin = auto_binsize
            requested_label = req_bin

        clamped = req_bin < min_safe_bin
        eff_bin = min_safe_bin if clamped else req_bin

        # Build an internal vtrack so aggregation happens in C++ (Rule 1)
        vt_name = next_vt_name()
        vt_kwargs: dict[str, Any] = {"func": func}
        if sshift:
            vt_kwargs["sshift"] = sshift
        if eshift:
            vt_kwargs["eshift"] = eshift
        pm.gvtrack_create(vt_name, src=tname, **vt_kwargs)

        expr = (
            worker.nan_to_zero_expr(vt_name)
            if nan_as_zero
            else vt_name
        )

        binned_groups.setdefault(eff_bin, []).append(
            {
                "id": tid,
                "col": f"c_{idx}",
                "expr": expr,
                "requested_binsize": requested_label,
                "effective_binsize": eff_bin,
                "clamped": clamped,
                "func": func,
                "track_type": ttype,
                "native_bin_size": native_bin,
            }
        )

    def _plan_heatmap_locked(self, plan: _SignalPlan, item: _TrackRequest) -> None:
        """A heatmap: one binned row per member track, sharing one bin size."""
        idx = item.idx
        tid = item.tid
        req = item.req
        raw_binsize = item.raw_binsize
        func = item.func
        sshift = item.sshift
        eshift = item.eshift
        span = plan.span
        width_px = plan.width_px
        results = plan.results
        binned_groups = plan.binned_groups
        heatmap_specs = plan.heatmap_specs
        heatmap_bins = plan.heatmap_bins

        raw_list = req.get("tracks") or []
        clean_tracks = [str(x).strip() for x in raw_list if str(x).strip()]
        if not clean_tracks:
            results[tid] = {"id": tid, "error": "Heatmap has no tracks selected"}
            return
        if len(clean_tracks) > MAX_HEATMAP_TRACKS:
            clean_tracks = clean_tracks[:MAX_HEATMAP_TRACKS]

        hm_target_bins = max(160, min(1200, int(max(300, width_px))))
        hm_auto_bin = max(1, math.ceil(span / hm_target_bins))
        hm_min_safe_bin = max(1, math.ceil(span / MAX_HEATMAP_BINS))

        if raw_binsize in ("auto", "native", None, ""):
            req_bin = hm_auto_bin
            requested_label = "auto"
        else:
            try:
                req_bin = max(1, int(raw_binsize))
            except (TypeError, ValueError):
                req_bin = hm_auto_bin
            requested_label = req_bin

        clamped = req_bin < hm_min_safe_bin
        eff_bin = hm_min_safe_bin if clamped else req_bin

        hm_func_explicit = func if func in SIGNAL_FUNCS else ""
        hm_spec: dict[str, Any] = {
            "id": tid,
            "requested_binsize": requested_label,
            "effective_binsize": eff_bin,
            "clamped": clamped,
            "func": hm_func_explicit or "auto",
            "ordered_tracks": clean_tracks,
            "row_errors": {},
        }
        heatmap_specs[tid] = hm_spec
        heatmap_bins[tid] = {"starts": [], "ends": [], "rows": {}}

        valid_count = 0
        hm_model_vts = [r for r in clean_tracks if r in self._model_vtracks]
        if hm_model_vts:
            zoom_block = self._check_model_window_budget_locked(
                hm_model_vts, span, sshift, eshift
            )
            if zoom_block is not None:
                results[tid] = {
                    "id": tid,
                    **zoom_block,
                    "requested_binsize": requested_label,
                    "effective_binsize": eff_bin,
                }
                heatmap_specs.pop(tid, None)
                heatmap_bins.pop(tid, None)
                return

        for r_idx, rname in enumerate(clean_tracks):
            try:
                row = self._heatmap_row_expr_locked(plan, item, rname, hm_spec, hm_func_explicit)
                if row is None:
                    continue
                expr, row_func = row

                if hm_spec["func"] == "auto":
                    hm_spec["func"] = row_func
                valid_count += 1
                binned_groups.setdefault(eff_bin, []).append(
                    {
                        "id": f"{tid}__r{r_idx}",
                        "heatmap_id": tid,
                        "row_track": rname,
                        "col": f"h_{idx}_{r_idx}",
                        "expr": expr,
                        "requested_binsize": requested_label,
                        "effective_binsize": eff_bin,
                        "clamped": clamped,
                        "func": row_func,
                        "track_type": "heatmap",
                        "native_bin_size": None,
                    }
                )
            except StaleRequestError:
                raise
            except Exception as exc:
                hm_spec["row_errors"][rname] = str(exc)

        if valid_count == 0:
            first_err = next(iter(hm_spec["row_errors"].values()), "No valid tracks")
            results[tid] = {"id": tid, "error": first_err, "row_errors": hm_spec["row_errors"]}
            heatmap_specs.pop(tid, None)
            heatmap_bins.pop(tid, None)

    def _heatmap_row_expr_locked(
        self,
        plan: _SignalPlan,
        item: _TrackRequest,
        rname: str,
        hm_spec: dict[str, Any],
        hm_func_explicit: str,
    ) -> tuple[str, str] | None:
        """(expression, func) of one heatmap row, or None after noting why it is left out."""
        nan_as_zero = item.nan_as_zero
        sshift = item.sshift
        eshift = item.eshift
        temp_model_vts = plan.temp_model_vts
        next_vt_name = plan.next_vt_name

        if rname in self._model_vtracks:
            mspec = self._model_vtracks[rname]
            mrec = self._models.get(mspec["model_alias"])
            if mrec is None:
                hm_spec["row_errors"][rname] = f"Model not loaded: {mspec['model_alias']}"
                return None
            if not hm_func_explicit and sshift == 0 and eshift == 0:
                expr = worker.nan_to_zero_expr(rname) if nan_as_zero else rname
                row_func = mspec.get("func", "avg")
            else:
                row_func = "stddev" if hm_func_explicit == "stdev" else (hm_func_explicit or mspec.get("func", "avg"))
                if row_func not in MODEL_VTRACK_FUNCS:
                    hm_spec["row_errors"][rname] = (
                        f"Unsupported model vtrack func '{hm_func_explicit or row_func}'; "
                        f"expected one of {', '.join(MODEL_VTRACK_FUNCS)}."
                    )
                    return None
                if mspec.get("scalar") and row_func == "sum":
                    row_func = "avg"
                vt_name = next_vt_name()
                self._bind_model_vtrack_locked(
                    vt_name=vt_name,
                    rec=mrec,
                    head=mspec["head"],
                    func=row_func,
                    stride=mspec.get("stride"),
                    edit_id=mspec.get("edit_id"),
                    anchor=mspec.get("anchor"),
                    sshift=int(mspec.get("sshift", 0)) + sshift,
                    eshift=int(mspec.get("eshift", 0)) + eshift,
                )
                temp_model_vts.append(vt_name)
                expr = worker.nan_to_zero_expr(vt_name) if nan_as_zero else vt_name
        elif rname in self._user_vtracks:
            if hm_func_explicit or sshift != 0 or eshift != 0:
                hm_spec["row_errors"][rname] = (
                    f"Virtual track '{rname}' cannot override func/sshift/eshift inside a heatmap"
                )
                return None
            expr = worker.nan_to_zero_expr(rname) if nan_as_zero else rname
            row_func = self._user_vtracks[rname].get("func", "vtrack")
        elif pm.gtrack_exists(rname):
            tinfo = self._get_track_info_locked(rname)
            if tinfo["dimensions"] != 1:
                hm_spec["row_errors"][rname] = "2D tracks are not supported in 1D heatmaps"
                return None
            ttype = tinfo["type"]
            row_func = hm_func_explicit or ("sum" if ttype == "sparse" else "avg")
            vt_name = next_vt_name()
            vt_kwargs = {"func": row_func}
            if sshift:
                vt_kwargs["sshift"] = sshift
            if eshift:
                vt_kwargs["eshift"] = eshift
            pm.gvtrack_create(vt_name, src=rname, **vt_kwargs)
            expr = worker.nan_to_zero_expr(vt_name) if nan_as_zero else vt_name
        else:
            hm_spec["row_errors"][rname] = f"Track not found: {rname}"
            return None
        return expr, row_func

    def _plan_model_locked(self, plan: _SignalPlan, item: _TrackRequest) -> None:
        """A live model track: validate, check the window budget and pick or bind its virtual track."""
        idx = item.idx
        tid = item.tid
        req = item.req
        raw_binsize = item.raw_binsize
        func = item.func
        nan_as_zero = item.nan_as_zero
        sshift = item.sshift
        eshift = item.eshift
        span = plan.span
        auto_binsize = plan.auto_binsize
        min_safe_bin = plan.min_safe_bin
        results = plan.results
        binned_groups = plan.binned_groups
        temp_model_vts = plan.temp_model_vts
        next_vt_name = plan.next_vt_name

        model_alias = str(req.get("model_alias") or "").strip()
        head = str(req.get("head") or "").strip()
        edit_id = req.get("edit_id")
        edit_id = str(edit_id).strip() if edit_id else None
        mrec = self._models.get(model_alias)
        if mrec is None:
            results[tid] = {
                "id": tid,
                "error": f"Model '{model_alias}' is not loaded in this session.",
            }
            return
        head_meta = next((h for h in mrec["heads"] if h["name"] == head), None)
        if head_meta is None:
            results[tid] = {
                "id": tid,
                "error": f"Head '{head}' not found on model '{model_alias}'.",
            }
            return
        if head_meta.get("disabled_reason"):
            results[tid] = {"id": tid, "error": head_meta["disabled_reason"]}
            return
        if edit_id is not None and edit_id not in self._seq_edits:
            results[tid] = {
                "id": tid,
                "error": f"Sequence edit '{edit_id}' is not defined in this session.",
            }
            return

        raw_stride = req.get("stride")
        eff_stride = int(mrec["stride"]) if raw_stride is None else int(raw_stride)
        if eff_stride <= 0 or eff_stride > mrec["out_span"] or eff_stride % mrec["bin_size"] != 0:
            results[tid] = {
                "id": tid,
                "error": (
                    f"stride={eff_stride} must be a positive multiple of bin_size={mrec['bin_size']} "
                    f"and <= output span ({mrec['out_span']} bp)."
                ),
            }
            return
        n_win = estimate_model_windows(span, mrec["out_span"], eff_stride, sshift, eshift)
        eff_cap = self._effective_model_window_cap_locked(mrec)
        if n_win > eff_cap:
            results[tid] = {
                "id": tid,
                **_model_zoom_payload(
                    model_alias, n_win, eff_cap, mrec["out_span"], eff_stride, sshift, eshift
                ),
            }
            return

        m_func = "avg" if (not func or func.lower() == "mean") else func.lower()
        if m_func == "stdev":
            m_func = "stddev"
        if m_func not in MODEL_VTRACK_FUNCS:
            m_func = "avg"
        if head_meta.get("scalar") and m_func == "sum":
            m_func = "avg"

        native_bin = int(mrec["bin_size"])
        if raw_binsize in ("auto", None, ""):
            req_bin = max(native_bin, auto_binsize)
            requested_label = "auto"
        elif raw_binsize == "native":
            req_bin = native_bin
            requested_label = "native"
        else:
            try:
                req_bin = max(1, int(raw_binsize))
            except (TypeError, ValueError):
                req_bin = max(native_bin, auto_binsize)
            requested_label = req_bin

        clamped = req_bin < min_safe_bin
        eff_bin = min_safe_bin if clamped else req_bin

        # Use canonical registered vtrack when no per-track overrides are set,
        # else bind an internal _mb_q_* vtrack sharing the same runner & cache.
        req_vt_name = str(req.get("vtrack_name") or "").strip() or default_model_vtrack_name(
            model_alias, head, edit_id
        )
        if (
            req_vt_name in self._model_vtracks
            and self._model_vtracks[req_vt_name]["model_alias"] == model_alias
            and self._model_vtracks[req_vt_name]["head"] == head
            and self._model_vtracks[req_vt_name]["func"] == m_func
            and self._model_vtracks[req_vt_name]["stride"] == eff_stride
            and self._model_vtracks[req_vt_name]["sshift"] == sshift
            and self._model_vtracks[req_vt_name]["eshift"] == eshift
            and self._model_vtracks[req_vt_name]["edit_id"] == edit_id
        ):
            vt_use = req_vt_name
        else:
            vt_use = next_vt_name()
            self._bind_model_vtrack_locked(
                vt_name=vt_use,
                rec=mrec,
                head=head,
                func=m_func,
                stride=eff_stride,
                edit_id=edit_id,
                anchor=self._seq_edits[edit_id]["anchor"] if edit_id else None,
                sshift=sshift,
                eshift=eshift,
            )
            temp_model_vts.append(vt_use)

        expr = worker.nan_to_zero_expr(vt_use) if nan_as_zero else vt_use
        binned_groups.setdefault(eff_bin, []).append(
            {
                "id": tid,
                "col": f"c_{idx}",
                "expr": expr,
                "requested_binsize": requested_label,
                "effective_binsize": eff_bin,
                "clamped": clamped,
                "func": m_func,
                "track_type": "model",
                "native_bin_size": native_bin,
            }
        )

    def _plan_expr_locked(self, plan: _SignalPlan, item: _TrackRequest) -> None:
        """A misha track expression, which may reference model virtual tracks."""
        idx = item.idx
        tid = item.tid
        req = item.req
        raw_binsize = item.raw_binsize
        nan_as_zero = item.nan_as_zero
        span = plan.span
        auto_binsize = plan.auto_binsize
        min_safe_bin = plan.min_safe_bin
        results = plan.results
        binned_groups = plan.binned_groups

        raw_expr = str(req.get("expr", "")).strip()
        if not raw_expr:
            results[tid] = {"id": tid, "error": "Empty expression"}
            return
        ref_models = self._referenced_model_vtracks_locked(raw_expr)
        if ref_models:
            zoom_block = self._check_model_window_budget_locked(ref_models, span)
            if zoom_block is not None:
                results[tid] = {"id": tid, **zoom_block}
                return
        if raw_binsize in ("auto", "native", None, ""):
            if ref_models:
                min_m_bin = min(
                    (
                        int(self._models[self._model_vtracks[v]["model_alias"]]["bin_size"])
                        for v in ref_models
                        if self._model_vtracks[v]["model_alias"] in self._models
                    ),
                    default=1,
                )
                req_bin = min_m_bin if raw_binsize == "native" else max(min_m_bin, auto_binsize)
            else:
                req_bin = auto_binsize
            requested_label = "auto" if raw_binsize != "native" else "native"
        else:
            try:
                req_bin = max(1, int(raw_binsize))
            except (TypeError, ValueError):
                req_bin = auto_binsize
            requested_label = req_bin

        clamped = req_bin < min_safe_bin
        eff_bin = min_safe_bin if clamped else req_bin
        expr = (
            worker.nan_to_zero_expr(raw_expr)
            if nan_as_zero
            else raw_expr
        )
        binned_groups.setdefault(eff_bin, []).append(
            {
                "id": tid,
                "col": f"c_{idx}",
                "expr": expr,
                "requested_binsize": requested_label,
                "effective_binsize": eff_bin,
                "clamped": clamped,
                "func": "expr",
                "track_type": "model_expr" if ref_models else "expr",
                "native_bin_size": None,
            }
        )

    def _plan_pwm_locked(self, plan: _SignalPlan, item: _TrackRequest) -> None:
        """A PSSM scan: exact 1 bp scores written at once, otherwise a binned PWM virtual track."""
        idx = item.idx
        tid = item.tid
        req = item.req
        raw_binsize = item.raw_binsize
        nan_as_zero = item.nan_as_zero
        sshift = item.sshift
        eshift = item.eshift
        chrom = plan.chrom
        start = plan.start
        end = plan.end
        span = plan.span
        auto_binsize = plan.auto_binsize
        min_safe_bin = plan.min_safe_bin
        results = plan.results
        binned_groups = plan.binned_groups
        next_vt_name = plan.next_vt_name

        pssm_id = str(req.get("pssm_id", "")).strip()
        rec = self._pssms.get(pssm_id)
        if rec is None:
            results[tid] = {"id": tid, "error": f"PSSM not found: {pssm_id}"}
            return
        pwm_func = str(req.get("func") or "pwm.max")
        if pwm_func not in ("pwm.max", "pwm", "pwm.count"):
            pwm_func = "pwm.max"
        strand_mode = _normalize_strand_mode(req.get("strand_mode") or "both")
        prior = float(req.get("prior") if req.get("prior") is not None else rec["prior"])
        if not (math.isfinite(prior) and 0.0 < prior < 0.5):
            raise ValueError(f"prior must be finite and in (0, 0.5), got {prior!r}.")
        raw_rt = req.get("rel_thresh")
        rel_thresh = 0.82 if raw_rt is None else float(raw_rt)
        if not math.isfinite(rel_thresh):
            raise ValueError(f"rel_thresh must be finite, got {rel_thresh!r}.")
        rel_thresh = max(0.0, min(1.0, rel_thresh))
        pssm_df = rec["_df"]
        pssm_len = rec["length"]

        if raw_binsize in ("auto", "native", None, ""):
            req_bin = 1 if span <= 1_500 else max(10, auto_binsize)
            requested_label = "auto"
        else:
            try:
                req_bin = max(1, int(raw_binsize))
            except (TypeError, ValueError):
                req_bin = max(10, auto_binsize)
            requested_label = req_bin

        clamped = req_bin < min_safe_bin
        eff_bin = min_safe_bin if clamped else req_bin

        # Fast 1bp path per pymisha-advanced §4 & A21: extend end by L-1, extend=False.
        # One path serves "pwm" and "pwm.max": a 1 bp bin holds a single window
        # (strands combined by log-sum-exp in both vtracks), so sum == max, and
        # mode="scores" matches them exactly, including at Ns and chromosome ends.
        if (
            eff_bin == 1
            and pwm_func in ("pwm", "pwm.max")
            and sshift == 0
            and eshift == 0
        ):
            chrom_len = self.chrom_sizes[chrom]
            ext_end = min(chrom_len, end + pssm_len - 1)
            seq_str = str(pm.gseq_extract(pm.gintervals(chrom, start, ext_end))[0])
            bidirect = strand_mode == "both"
            strand_val = 1 if strand_mode != "rev" else -1
            raw_scores = pm.gseq_pwm(
                [seq_str],
                pssm_df,
                mode="scores",
                prior=prior,
                bidirect=bidirect,
                strand=strand_val,
                extend=False,
            )[0][:span]
            vals = np.asarray(raw_scores, dtype=np.float64)
            if nan_as_zero:
                vals = np.where(np.isnan(vals), 0.0, vals)
            results[tid] = _series_payload(
                {
                    "id": tid,
                    "mode": "binned",
                    "requested_binsize": requested_label,
                    "effective_binsize": 1,
                    "clamped": clamped,
                    "func": pwm_func,
                },
                list(range(start, start + len(vals))),
                list(range(start + 1, start + len(vals) + 1)),
                vals,
            )
            return

        if pwm_func == "pwm.count" and strand_mode == "both":
            # Sum separate +1 and -1 single-strand counts against the single-strand
            # calibrated threshold so density counts match exact motif hits.
            min_sc, max_sc = (
                (rec["min_score"], rec["max_score"])
                if abs(prior - rec["prior"]) < 1e-9
                else calibrate_pssm(pssm_df, prior=prior)
            )
            abs_thresh = min_sc + rel_thresh * (max_sc - min_sc)
            vt_fwd = next_vt_name()
            vt_rev = next_vt_name()
            base_kw: dict[str, Any] = {
                "func": "pwm.count",
                "pssm": pssm_df,
                "prior": prior,
                "bidirect": False,
                "score_thresh": abs_thresh,
            }
            if sshift:
                base_kw["sshift"] = sshift
            if eshift:
                base_kw["eshift"] = eshift
            pm.gvtrack_create(vt_fwd, src=None, strand=1, **base_kw)
            pm.gvtrack_create(vt_rev, src=None, strand=-1, **base_kw)
            raw_cnt_expr = f"({vt_fwd}) + ({vt_rev})"
            expr = (
                worker.nan_to_zero_expr(raw_cnt_expr)
                if nan_as_zero
                else raw_cnt_expr
            )
        else:
            vt_name = next_vt_name()
            vt_kwargs = {
                "func": pwm_func,
                "pssm": pssm_df,
                "prior": prior,
                "bidirect": (strand_mode == "both"),
            }
            if strand_mode == "fwd":
                vt_kwargs["strand"] = 1
            elif strand_mode == "rev":
                vt_kwargs["strand"] = -1
            if pwm_func == "pwm.count":
                min_sc, max_sc = (
                    (rec["min_score"], rec["max_score"])
                    if abs(prior - rec["prior"]) < 1e-9
                    else calibrate_pssm(pssm_df, prior=prior)
                )
                vt_kwargs["score_thresh"] = min_sc + rel_thresh * (max_sc - min_sc)
            if sshift:
                vt_kwargs["sshift"] = sshift
            if eshift:
                vt_kwargs["eshift"] = eshift
            pm.gvtrack_create(vt_name, src=None, **vt_kwargs)
            expr = (
                worker.nan_to_zero_expr(vt_name)
                if nan_as_zero
                else vt_name
            )

        binned_groups.setdefault(eff_bin, []).append(
            {
                "id": tid,
                "col": f"c_{idx}",
                "expr": expr,
                "requested_binsize": requested_label,
                "effective_binsize": eff_bin,
                "clamped": clamped,
                "func": pwm_func,
                "track_type": "pwm",
                "native_bin_size": None,
            }
        )

    def _run_sparse_native_locked(
        self, plan: _SignalPlan, vp: pd.DataFrame, view_token: tuple[str, int] | None
    ) -> None:
        """Extract native sparse points; a set that is too dense joins the binned groups instead."""
        results = plan.results
        binned_groups = plan.binned_groups
        sparse_native_jobs = plan.sparse_native_jobs

        # Execute native sparse jobs
        for job in sparse_native_jobs:
            self.check_view(view_token)
            tid = job["id"]
            tname = job["track"]
            try:
                df = pm.gextract(
                    tname,
                    intervals=vp,
                    iterator=tname,
                    colnames=["val"],
                )
                if df is None or len(df) == 0:
                    results[tid] = _series_payload(
                        _sparse_native_head(job), [], [], np.empty(0, dtype=np.float64)
                    )
                elif len(df) > MAX_NATIVE_SPARSE_POINTS:
                    # Too dense for native points; transparently fall back to binned vtrack
                    eff_bin = max(job["auto_binsize"], job["min_safe_bin"])
                    # Index-based name: reused across requests, so nothing accumulates.
                    vt_name = f"_mb_fb_{job['idx']}"
                    pm.gvtrack_create(vt_name, src=tname, func=job["func"])
                    expr = (
                        worker.nan_to_zero_expr(vt_name)
                        if job["nan_as_zero"]
                        else vt_name
                    )
                    binned_groups.setdefault(eff_bin, []).append(
                        {
                            "id": tid,
                            "col": f"fb_{job['idx']}",
                            "expr": expr,
                            "requested_binsize": "native",
                            "effective_binsize": eff_bin,
                            "clamped": True,
                            "func": job["func"],
                            "track_type": "sparse",
                            "native_bin_size": None,
                        }
                    )
                else:
                    df = df.sort_values("start")
                    vals = df["val"].to_numpy(dtype=np.float64, copy=False)
                    if job["nan_as_zero"]:
                        vals = np.where(np.isnan(vals), 0.0, vals)
                    results[tid] = _series_payload(
                        _sparse_native_head(job),
                        df["start"].astype(np.int64).tolist(),
                        df["end"].astype(np.int64).tolist(),
                        vals,
                    )
            except StaleRequestError:
                raise
            except Exception as exc:
                results[tid] = {"id": tid, "error": str(exc)}

    def _extract_binned_groups_locked(
        self, plan: _SignalPlan, vp: pd.DataFrame, view_token: tuple[str, int] | None
    ) -> None:
        """One gextract per effective bin size; a failed batch is bisected to isolate the culprit."""
        results = plan.results
        binned_groups = plan.binned_groups
        heatmap_specs = plan.heatmap_specs
        heatmap_bins = plan.heatmap_bins

        # Execute unified gextract per effective_binsize group (Rule 2 / A10)
        def is_model_job(j: dict[str, Any]) -> bool:
            return (
                j.get("track_type") in ("model", "model_expr")
                or j.get("row_track") in self._model_vtracks
            )

        def record_failure(j: dict[str, Any], exc: Exception) -> None:
            hm_id = j.get("heatmap_id")
            if hm_id:
                heatmap_specs[hm_id]["row_errors"][j["row_track"]] = str(exc)
            else:
                results[j["id"]] = {
                    "id": j["id"],
                    "error": str(exc),
                    "requested_binsize": j["requested_binsize"],
                    "effective_binsize": j["effective_binsize"],
                }

        def try_extract(eff_bin: int, jobs: list[dict[str, Any]]) -> Exception | None:
            self.check_view(view_token)
            try:
                df = pm.gextract(
                    [j["expr"] for j in jobs],
                    intervals=vp,
                    iterator=eff_bin,
                    colnames=[j["col"] for j in jobs],
                )
                self._unpack_binned_df(df, jobs, results, heatmap_bins)
            except StaleRequestError:
                raise
            except Exception as exc:
                return exc
            return None

        def isolate_failures(eff_bin: int, jobs: list[dict[str, Any]], exc: Exception) -> None:
            # Isolate faulty expression(s) of a failed batch without breaking sibling tracks.
            # Every extract can repeat model inference, so keep the number of calls low.
            if len(jobs) == 1:
                record_failure(jobs[0], exc)
                return
            if _is_resource_error(exc) and any(is_model_job(j) for j in jobs):
                for j in jobs:
                    if is_model_job(j):
                        record_failure(j, exc)
                rest = [j for j in jobs if not is_model_job(j)]
                err = try_extract(eff_bin, rest) if rest else None
                if err is not None:
                    isolate_failures(eff_bin, rest, err)
                return
            mid = len(jobs) // 2
            failed = []
            for half in (jobs[:mid], jobs[mid:]):
                err = try_extract(eff_bin, half)
                if err is not None:
                    failed.append((half, err))
            if len(failed) == 1:
                isolate_failures(eff_bin, *failed[0])
                return
            # Both halves failed, so the cause is probably shared: bisecting further would
            # only add calls. Try their members one by one.
            for half, err in failed:
                if len(half) == 1 or (_is_resource_error(err) and any(is_model_job(j) for j in half)):
                    isolate_failures(eff_bin, half, err)
                    continue
                for j in half:
                    err_one = try_extract(eff_bin, [j])
                    if err_one is not None:
                        record_failure(j, err_one)

        for eff_bin, jobs in binned_groups.items():
            exc = try_extract(eff_bin, jobs)
            if exc is not None:
                isolate_failures(eff_bin, jobs, exc)

    @staticmethod
    def _assemble_heatmaps(plan: _SignalPlan) -> None:
        """Compact heatmap payloads: a single starts/ends array shared by all rows."""
        results = plan.results
        heatmap_specs = plan.heatmap_specs
        heatmap_bins = plan.heatmap_bins

        # Assemble compact heatmap payloads (single starts/ends array shared by all rows)
        for hm_id, spec in heatmap_specs.items():
            hdata = heatmap_bins[hm_id]
            expected_len = len(hdata["starts"])
            row_tracks: list[str] = []
            rows_clean: list[list[float | None]] = []
            finite_chunks: list[np.ndarray] = []
            for rname in spec["ordered_tracks"]:
                if rname in hdata["rows"]:
                    arr = hdata["rows"][rname]
                    if expected_len > 0 and len(arr) == 0:
                        arr = np.full(expected_len, np.nan, dtype=np.float64)
                    row_tracks.append(rname)
                    rows_clean.append(_clean_float_list(arr))
                    f = arr[np.isfinite(arr)]
                    if len(f):
                        finite_chunks.append(f)

            if not row_tracks:
                first_err = next(iter(spec["row_errors"].values()), "All heatmap tracks failed")
                results[hm_id] = {
                    "id": hm_id,
                    "error": first_err,
                    "row_errors": spec["row_errors"],
                    "requested_binsize": spec["requested_binsize"],
                    "effective_binsize": spec["effective_binsize"],
                }
                continue

            if finite_chunks:
                all_f = np.concatenate(finite_chunks)
                g_min = float(np.min(all_f))
                g_max = float(np.max(all_f))
                g_p98 = float(np.percentile(all_f, 98))
            else:
                g_min = g_max = g_p98 = None

            results[hm_id] = {
                "id": hm_id,
                "mode": "heatmap",
                "requested_binsize": spec["requested_binsize"],
                "effective_binsize": spec["effective_binsize"],
                "clamped": spec["clamped"],
                "func": spec["func"],
                "starts": hdata["starts"],
                "ends": hdata["ends"],
                "row_tracks": row_tracks,
                "row_names": _strip_common_prefix(row_tracks),
                "rows": rows_clean,
                "row_errors": spec["row_errors"],
                "min": g_min,
                "max": g_max,
                "p98": g_p98,
                "count": len(row_tracks),
            }

    def _unpack_binned_df(
        self,
        df: pd.DataFrame | None,
        jobs: list[dict[str, Any]],
        results: dict[str, dict[str, Any]],
        heatmap_bins: dict[str, dict[str, Any]] | None = None,
    ) -> None:
        if df is None or len(df) == 0:
            for j in jobs:
                hm_id = j.get("heatmap_id")
                if hm_id and heatmap_bins is not None:
                    n_bins = len(heatmap_bins[hm_id]["starts"])
                    heatmap_bins[hm_id]["rows"][j["row_track"]] = (
                        np.full(n_bins, np.nan, dtype=np.float64)
                        if n_bins > 0
                        else np.empty(0, dtype=np.float64)
                    )
                    continue
                results[j["id"]] = _series_payload(
                    _binned_head(j), [], [], np.empty(0, dtype=np.float64)
                )
            return

        df = df.sort_values("start")
        starts = df["start"].astype(np.int64).tolist()
        ends = df["end"].astype(np.int64).tolist()
        for j in jobs:
            vals = df[j["col"]].to_numpy(dtype=np.float64, copy=False)
            hm_id = j.get("heatmap_id")
            if hm_id and heatmap_bins is not None:
                hdata = heatmap_bins[hm_id]
                if not hdata["starts"]:
                    hdata["starts"] = starts
                    hdata["ends"] = ends
                hdata["rows"][j["row_track"]] = vals.copy()
                continue
            results[j["id"]] = _series_payload(_binned_head(j), starts, ends, vals)
