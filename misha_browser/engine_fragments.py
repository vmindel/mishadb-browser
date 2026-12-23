"""2D fragment stores (pyvplot ``.frags.npz``) as served by the engine."""

from __future__ import annotations

from pathlib import Path
from typing import Any

from .fragments import (
    DEFAULT_MAX_LEN as DEFAULT_FRAG_MAX_LEN,
    DEFAULT_MIN_LEN as DEFAULT_FRAG_MIN_LEN,
    discover_fragment_files,
    get_fragment_capabilities,
    load_fragment_record,
    query_fragment_window,
    serialize_fragment_record,
    validate_fragment_path,
)


class FragmentsMixin:
    """2D fragment stores. Mixed into MishaEngine."""

    # ------------------------------------------------------------------
    # 2D Fragment Stores (pyvplot .frags.npz)
    # ------------------------------------------------------------------

    def get_fragment_capabilities(self) -> dict[str, Any]:
        return get_fragment_capabilities(
            allow_runtime_load=self.allow_runtime_frag_load,
            frags_root=str(self.frags_root) if self.frags_root is not None else None,
        )

    def list_fragment_stores(self) -> list[dict[str, Any]]:
        with self._frag_lock:
            return [serialize_fragment_record(r) for r in self._frag_stores.values()]

    def discover_fragment_stores(self, directory: str) -> dict[str, Any]:
        target = validate_fragment_path(
            directory,
            allow_runtime_load=self.allow_runtime_frag_load,
            frags_root=str(self.frags_root) if self.frags_root is not None else None,
        )
        return {
            "path": str(target),
            "files": discover_fragment_files(target, frags_root=self.frags_root),
        }

    def load_fragment_store(
        self,
        path: str | Path,
        *,
        alias: str | None = None,
        names: list[str] | None = None,
        check_policy: bool = True,
    ) -> list[dict[str, Any]]:
        if check_policy:
            target = validate_fragment_path(
                str(path),
                allow_runtime_load=self.allow_runtime_frag_load,
                frags_root=str(self.frags_root) if self.frags_root is not None else None,
            )
        else:
            target = Path(path).expanduser().resolve()

        loaded: list[dict[str, Any]] = []
        if target.is_dir():
            files = discover_fragment_files(
                target,
                frags_root=self.frags_root if check_policy else None,
            )
            if names:
                want = set(names)
                files = [f for f in files if f["name"] in want or f["alias"] in want]
            if not files:
                raise ValueError(f"No .frags.npz files found in {target}")
            for item in files:
                rec = load_fragment_record(item["path"], alias=item["alias"])
                with self._frag_lock:
                    self._frag_stores[rec["alias"]] = rec
                loaded.append(serialize_fragment_record(rec))
            return loaded

        rec = load_fragment_record(target, alias=alias)
        with self._frag_lock:
            self._frag_stores[rec["alias"]] = rec
        loaded.append(serialize_fragment_record(rec))
        return loaded

    def unload_fragment_store(self, alias: str) -> bool:
        with self._frag_lock:
            return self._frag_stores.pop(alias, None) is not None

    def query_fragments(
        self,
        chrom: str,
        start: int,
        end: int,
        tracks: list[dict[str, Any]],
        width_px: int = 1000,
        view_token: tuple[str, int] | None = None,
    ) -> dict[str, Any]:
        self.check_view(view_token)
        with self._lock:
            chrom, start, end = self.clamp_region(chrom, start, end)
        self.check_view(view_token)
        out_tracks: list[dict[str, Any]] = []
        for spec in tracks:
            self.check_view(view_token)
            tid = str(spec.get("id") or "")
            alias = str(spec.get("alias") or "")
            with self._frag_lock:
                rec = self._frag_stores.get(alias)
            if rec is None:
                out_tracks.append({
                    "id": tid,
                    "alias": alias,
                    "error": f"Fragment store '{alias}' is not loaded.",
                })
                continue
            try:
                raw_min = spec.get("min_len")
                raw_max = spec.get("max_len")
                res = query_fragment_window(
                    rec,
                    chrom,
                    start,
                    end,
                    feature=str(spec.get("feature") or "cuts"),
                    min_len=int(raw_min) if raw_min is not None else DEFAULT_FRAG_MIN_LEN,
                    max_len=int(raw_max) if raw_max is not None else DEFAULT_FRAG_MAX_LEN,
                    render_mode=str(spec.get("render_mode") or "auto"),
                    width_px=int(width_px) if width_px is not None else 1000,
                )
                res["id"] = tid
                out_tracks.append(res)
            except Exception as exc:
                out_tracks.append({"id": tid, "alias": alias, "error": str(exc)})
        return {
            "chrom": chrom,
            "start": start,
            "end": end,
            "tracks": out_tracks,
        }
