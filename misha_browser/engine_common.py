"""Shared pieces of the engine: logger, exceptions, cache keys and small helpers.

Every ``engine_*`` module may import from here; this module imports none of them.
The logger keeps the name ``misha_browser.engine`` for all engine modules.
"""

from __future__ import annotations

import logging
import math
from typing import Any, NamedTuple

import numpy as np
import pymisha as pm


# The one logger of every engine module (log filters refer to it by this name).
log = logging.getLogger("misha_browser.engine")


class HeavyQueryTimeout(RuntimeError):
    """A genome-wide job exceeded the time limit, or the worker stayed busy for that long."""


class _EditSig(NamedTuple):
    """Identity of a sequence edit as far as cached predictions are concerned."""

    edit_id: str
    anchor: str | None
    ops: tuple[Any, ...]


class _VPlotKey(NamedTuple):
    alias: str
    runner_uid: int | None
    runner_cache_key: Any
    cond: int
    rc_average: bool
    bias_free: bool
    scale: str
    chrom: str
    edit_sig: _EditSig | None
    tile_start: int


class _HicKey(NamedTuple):
    alias: str
    runner_uid: int
    chrom: str
    win_start: int
    window: int
    head: str
    rc_average: bool
    edit_sig: _EditSig | None


def _is_resource_error(exc: BaseException) -> bool:
    """True for memory exhaustion, which retrying the same model expressions would just repeat."""
    return isinstance(exc, MemoryError) or "out of memory" in str(exc).lower()


class StaleRequestError(Exception):
    """A viewport request was superseded by a newer one from the same client."""


def _clean_float_list(arr: np.ndarray) -> list[float | None]:
    """Convert a float numpy array into JSON-safe Python floats/None."""
    out: list[float | None] = []
    for val in arr.tolist():
        if val is None or (isinstance(val, float) and (math.isnan(val) or math.isinf(val))):
            out.append(None)
        else:
            out.append(float(val))
    return out


def _span_label(span_bp: int) -> str:
    """Genomic span as shown in "zoom in" messages."""
    return f"{span_bp / 1000:.0f} kb" if span_bp >= 1000 else f"{span_bp} bp"


def _clear_gvtrack_cache_safe() -> None:
    """Best-effort clear of pymisha's session virtual-track cache."""
    if hasattr(pm, "gvtrack_cache_clear"):
        try:
            pm.gvtrack_cache_clear()
        except Exception:
            pass


def _normalize_strand_mode(mode: Any) -> str:
    """Normalize strand_mode aliases ('both'/'bidirect', 'fwd'/'+', 'rev'/'-')."""
    s = str(mode or "both").strip().lower()
    if s in ("both", "bidirect"):
        return "both"
    if s in ("fwd", "+"):
        return "fwd"
    if s in ("rev", "-"):
        return "rev"
    raise ValueError(
        f"Invalid strand_mode '{mode}'; expected 'both'/'bidirect', 'fwd'/'+', or 'rev'/'-'."
    )


def _safe_scalar(val: Any, default: float = 0.0) -> float:
    """Convert a scalar to a finite Python float, falling back to default."""
    try:
        fv = float(val)
    except (TypeError, ValueError):
        return default
    return fv if math.isfinite(fv) else default
