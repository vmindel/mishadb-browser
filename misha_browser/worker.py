"""Heavy genome-wide pymisha jobs (gscreen, gquantiles) run in a separate process.

The web engine serializes every pymisha call behind one lock because pymisha keeps
global state. A genome-wide ``gscreen`` can take minutes; running it under that lock
would freeze every viewport request. These functions therefore run in a dedicated
worker process that has its own ``gsetroot`` and its own copy of the session's
virtual tracks, so the interactive engine stays responsive.

Every function here is a plain module-level function with picklable inputs and
outputs so it can be submitted to a ``ProcessPoolExecutor`` (spawn context), and is
equally usable in-process as a fallback.
"""

from __future__ import annotations

import math
from typing import Any

import numpy as np
import pymisha as pm


# Rank at most this many screened intervals by signal; beyond that the ranking is
# reported as partial instead of silently scoring only a genomic-order prefix.
MAX_RANKED_REGIONS = 1_000_000

# Per-process state (only meaningful inside the worker process).
_STATE: dict[str, Any] = {
    "root": None,
    "datasets": None,
    "catalog_version": None,
    "vtracks": {},
}


def vtrack_kwargs(spec: dict[str, Any]) -> dict[str, Any]:
    """Build ``pm.gvtrack_create`` keyword args from a stored user vtrack spec."""
    func = spec["func"]
    kwargs: dict[str, Any] = {"func": func}
    if func in ("kmer.frac", "kmer.count"):
        kwargs["kmer"] = spec["kmer"]
        if spec.get("strand") is not None:
            kwargs["strand"] = int(spec["strand"])
    elif spec.get("params") not in (None, ""):
        kwargs["params"] = spec["params"]
    if spec.get("sshift"):
        kwargs["sshift"] = int(spec["sshift"])
    if spec.get("eshift"):
        kwargs["eshift"] = int(spec["eshift"])
    return kwargs


def warm(db_path: str, datasets: list[str], catalog_version: int) -> bool:
    """Connect the worker to the DB ahead of the first real job."""
    _ensure_db(db_path, datasets, catalog_version)
    return True


def _ensure_db(db_path: str, datasets: list[str], catalog_version: int) -> None:
    ds_tuple = tuple(datasets)
    if _STATE["root"] != db_path or _STATE.get("datasets") != ds_tuple:
        # Invalidate state before mutating pymisha globals so any partial failure
        # forces a full clean reconnect on the next call.
        _STATE["root"] = None
        _STATE["datasets"] = None
        _STATE["catalog_version"] = None
        _STATE["vtracks"] = {}
        pm.CONFIG["multitasking"] = False
        pm.CONFIG["max_data_size"] = 50_000_000
        pm.gsetroot(db_path)
        for ds in datasets:
            pm.gdataset_load(ds)
        _STATE["root"] = db_path
        _STATE["datasets"] = ds_tuple
        _STATE["catalog_version"] = catalog_version
        _STATE["vtracks"] = {}
    elif _STATE["catalog_version"] != catalog_version:
        _STATE["catalog_version"] = None
        pm.gdb_reload()
        _STATE["catalog_version"] = catalog_version


def _sync_vtracks(vtracks: list[dict[str, Any]]) -> None:
    """Make the worker's user vtracks match the engine's current session set."""
    wanted = {v["name"]: v for v in vtracks}
    have: dict[str, dict[str, Any]] = _STATE["vtracks"]
    for name in list(have):
        if name not in wanted:
            try:
                pm.gvtrack_rm(name)
            except Exception:
                pass
            del have[name]
    for name, spec in wanted.items():
        if have.get(name) != spec:
            pm.gvtrack_create(name, src=spec.get("src"), **vtrack_kwargs(spec))
            have[name] = dict(spec)


def _scope(chrom: str | None, chrom_len: int | None):
    if chrom:
        return pm.gintervals(chrom, 0, int(chrom_len))
    return pm.gintervals_all()


def run_quantile(
    ctx: dict[str, Any] | None,
    expr: str,
    percentile: float,
    chrom: str | None,
    chrom_len: int | None,
    nan_as_zero: bool,
    iterator: int | None,
) -> float | None:
    if ctx is not None:
        _ensure_db(ctx["db_path"], ctx["datasets"], ctx["catalog_version"])
        _sync_vtracks(ctx["vtracks"])
    full_expr = nan_to_zero_expr(expr) if nan_as_zero else expr
    kwargs: dict[str, Any] = {"percentiles": percentile, "intervals": _scope(chrom, chrom_len)}
    if iterator is not None:
        kwargs["iterator"] = int(iterator)
    q = pm.gquantiles(full_expr, **kwargs)
    val = float(np.asarray(q).ravel()[0])
    return None if (math.isnan(val) or math.isinf(val)) else val


def run_screen(
    ctx: dict[str, Any] | None,
    expr: str,
    chrom: str | None,
    chrom_len: int | None,
    iterator: int,
    max_regions: int,
    rank_track: str | None,
) -> dict[str, Any]:
    if ctx is not None:
        _ensure_db(ctx["db_path"], ctx["datasets"], ctx["catalog_version"])
        _sync_vtracks(ctx["vtracks"])

    max_regions = max(1, int(max_regions))
    peaks = pm.gscreen(expr, intervals=_scope(chrom, chrom_len), iterator=iterator)
    if peaks is None or len(peaks) == 0:
        return {"total": 0, "regions": [], "ranked": False, "rank_note": None}

    peaks = pm.gintervals_canonic(peaks).reset_index(drop=True)
    total = int(len(peaks))

    scores: np.ndarray | None = None
    rank_note: str | None = None
    rt = (rank_track or "").strip()
    if rt:
        if total > MAX_RANKED_REGIONS:
            rank_note = (
                f"{total:,} regions exceed the ranking limit of {MAX_RANKED_REGIONS:,}; "
                "showing regions in genomic order. Tighten the threshold to rank them."
            )
        else:
            if pm.gtrack_exists(rt):
                pm.gvtrack_create("_mb_scr_rank", src=rt, func="max")
                score_expr = "_mb_scr_rank"
            else:
                score_expr = rt
            try:
                sc_df = pm.gextract(score_expr, intervals=peaks, iterator=peaks, colnames=["score"])
            finally:
                if score_expr == "_mb_scr_rank":
                    try:
                        pm.gvtrack_rm("_mb_scr_rank")
                    except Exception:
                        pass
            scores = np.full(total, np.nan, dtype=np.float64)
            if sc_df is not None and len(sc_df) > 0:
                # intervalID is 1-based and identifies the source row in `peaks` (A14).
                ids = sc_df["intervalID"].to_numpy(dtype=np.int64) - 1
                vals = sc_df["score"].to_numpy(dtype=np.float64)
                ok = (ids >= 0) & (ids < total)
                # Several output rows per interval are possible; keep the max.
                np.fmax.at(scores, ids[ok], vals[ok])
            n_scored = int(np.isfinite(scores).sum())
            if n_scored == 0:
                rank_note = f"Rank expression '{rt}' produced no finite scores; showing regions in genomic order."
                scores = None
            elif n_scored < total:
                rank_note = f"{total - n_scored:,} of {total:,} regions had no finite score and are listed last."

    if scores is not None:
        order = np.argsort(np.where(np.isfinite(scores), -scores, np.inf), kind="stable")[:max_regions]
        regions = []
        for idx in order.tolist():
            row = peaks.iloc[idx]
            sc = float(scores[idx]) if np.isfinite(scores[idx]) else None
            regions.append(
                {
                    "chrom": str(row["chrom"]),
                    "start": int(row["start"]),
                    "end": int(row["end"]),
                    "score": round(sc, 4) if sc is not None else None,
                }
            )
    else:
        regions = [
            {"chrom": str(r.chrom), "start": int(r.start), "end": int(r.end)}
            for r in peaks.iloc[:max_regions].itertuples(index=False)
        ]

    return {"total": total, "regions": regions, "ranked": scores is not None, "rank_note": rank_note}


def nan_to_zero_expr(expr: str) -> str:
    """Wrap an expression so NaN becomes 0 without evaluating it twice (A11)."""
    return f"np.nan_to_num(({expr}), nan=0.0, posinf=np.inf, neginf=-np.inf)"
