"""2D fragment-end / V-plot support backed by ``pyvplot.FragmentStore`` (``.frags.npz``).

Allows plotting experimental paired-end cleavage cut-ends ``(left, frag_len)`` and
``(right, frag_len)`` or fragment midpoints directly in the genome browser without
storing 2D fragment data in a Misha database.

``pyvplot`` is imported lazily so the rest of ``misha-browser`` continues to work
when ``pyvplot`` is not installed.
"""

from __future__ import annotations

import math
import os
import sys
from pathlib import Path
from typing import Any

import numpy as np

from .models import _LAB_USER_DIR, _MODULES_DIR, sanitize_alias


DEFAULT_MIN_LEN = 20
DEFAULT_MAX_LEN = 300
DEFAULT_MAX_SCATTER_POINTS = 24_000
AUTO_DENSITY_SPAN_BP = 50_000
DEFAULT_DENSITY_LEN_BINS = 70
MAX_DENSITY_POS_BINS = 600

_FRAG_SUFFIXES = (".frags.npz", ".frags.parquet", ".npz")
_DISCOVER_SUFFIXES = (".frags.npz",)
_DEFAULT_PYVPLOT_SRC_DIRS = (
    str(_MODULES_DIR / "pyvplot" / "src"),
    str(_LAB_USER_DIR / "projects" / "pyvplot" / "src"),
)


def import_pyvplot() -> Any:
    """Import ``pyvplot``, checking ``PYVPLOT_DIR`` and common local source locations if needed."""
    try:
        import pyvplot as pv  # type: ignore[import-not-found]
        return pv
    except ImportError:
        pass
    candidates: list[Path] = []
    env_dir = os.environ.get("PYVPLOT_DIR")
    if env_dir:
        ep = Path(env_dir).expanduser()
        candidates.extend([ep / "src", ep])
    candidates.append(Path.home() / "Desktop" / "pyvplot" / "src")
    candidates.extend(Path(c) for c in _DEFAULT_PYVPLOT_SRC_DIRS)
    for p in candidates:
        if (p / "pyvplot" / "__init__.py").exists():
            s = str(p.resolve())
            if s not in sys.path:
                sys.path.insert(0, s)
            import pyvplot as pv  # type: ignore[import-not-found]
            return pv
    raise ImportError(
        "pyvplot is required to load .frags.npz 2D fragment stores. "
        "Install it with `pip install pyvplot` (or set PYVPLOT_DIR to your local pyvplot checkout)."
    )


def get_fragment_capabilities(
    *,
    allow_runtime_load: bool = True,
    frags_root: str | None = None,
) -> dict[str, Any]:
    """Report whether pyvplot is importable and whether UI loading is permitted."""
    available = False
    version = None
    try:
        pv = import_pyvplot()
        available = True
        version = getattr(pv, "__version__", None)
    except Exception:
        pass
    return {
        "pyvplot_available": available,
        "pyvplot_version": version,
        "allow_runtime_load": bool(allow_runtime_load),
        "frags_root": frags_root,
    }


def validate_fragment_path(
    raw_path: str,
    *,
    allow_runtime_load: bool,
    frags_root: str | None = None,
) -> Path:
    """Validate a fragment store file or directory path for runtime loading."""
    if not allow_runtime_load:
        raise PermissionError(
            "Runtime loading of fragment stores is disabled on non-loopback servers. "
            "Start misha-browser with --frags / --frags-dir, or pass --frags-root / --allow-model-load."
        )
    if not raw_path or not str(raw_path).strip():
        raise ValueError("Fragment store path cannot be empty.")
    p = Path(str(raw_path).strip()).expanduser().resolve()
    if frags_root:
        root = Path(frags_root).expanduser().resolve()
        try:
            p.relative_to(root)
        except ValueError as exc:
            raise PermissionError(
                f"Fragment store path {p} is outside the allowed --frags-root ({root})."
            ) from exc
    if not p.exists():
        raise FileNotFoundError(f"Fragment store path does not exist: {p}")
    return p


def infer_fragment_alias(path: Path, explicit_alias: str | None = None) -> str:
    """Derive a clean identifier from a .frags.npz path."""
    if explicit_alias and explicit_alias.strip():
        return sanitize_alias(explicit_alias.strip(), fallback="frags")
    name = path.name
    for suf in _FRAG_SUFFIXES:
        if name.endswith(suf):
            name = name[: -len(suf)]
            break
    return sanitize_alias(name, fallback="frags")


def _build_chrom_alias_map(chroms: list[str]) -> dict[str, str]:
    """Map canonical, lowercased, and chr-prefixed/stripped names to store chrom keys."""
    out: dict[str, str] = {}
    for c in chroms:
        out[c] = c
        out[c.lower()] = c
        if c.lower().startswith("chr"):
            bare = c[3:]
            out.setdefault(bare, c)
            out.setdefault(bare.lower(), c)
        else:
            pref = f"chr{c}"
            out.setdefault(pref, c)
            out.setdefault(pref.lower(), c)
    return out


def resolve_store_chrom(record: dict[str, Any], chrom: str) -> str | None:
    """Resolve a Misha DB chromosome name to the FragmentStore's chromosome key."""
    cmap: dict[str, str] = record["chrom_aliases"]
    return cmap.get(chrom) or cmap.get(chrom.lower())


def load_fragment_record(
    path: str | Path,
    *,
    alias: str | None = None,
) -> dict[str, Any]:
    """Load a ``pyvplot.FragmentStore`` and pre-index its chromosome aliases."""
    pv = import_pyvplot()
    p = Path(path).expanduser().resolve()
    if not p.is_file():
        raise FileNotFoundError(f"Fragment store file not found: {p}")

    store = pv.FragmentStore.load(str(p))

    chroms = list(store.chroms)
    # Ensure per-chrom start arrays are sorted (pyvplot guarantees this, verify fast).
    starts_map: dict[str, np.ndarray] = {}
    ends_map: dict[str, np.ndarray] = {}
    for c in chroms:
        s_raw = np.asarray(store.starts[c])
        e_raw = np.asarray(store.ends[c])
        if len(s_raw):
            min_coord = min(int(s_raw.min()), int(e_raw.min()))
            max_coord = max(int(s_raw.max()), int(e_raw.max()))
            coord_dtype = np.int32 if (min_coord >= -2_147_483_648 and max_coord <= 2_147_483_647) else np.int64
        else:
            coord_dtype = np.int32
        s = s_raw.astype(coord_dtype, copy=False)
        e = e_raw.astype(coord_dtype, copy=False)
        if len(s) > 1 and bool(np.any(s[1:] < s[:-1])):
            order = np.argsort(s, kind="mergesort")
            s = s[order]
            e = e[order]
        starts_map[c] = s
        ends_map[c] = e

    assay_obj = getattr(store, "assay", None)
    assay_name = getattr(assay_obj, "name", str(assay_obj or "generic"))
    raw_max_len = getattr(store, "max_len", None)
    if isinstance(raw_max_len, dict):
        max_len = max((int(v) for v in raw_max_len.values()), default=0)
    elif raw_max_len is not None:
        max_len = int(raw_max_len)
    else:
        max_len = 0
    if max_len <= 0:
        max_len = 1000
        for c in chroms:
            if len(starts_map[c]):
                ml = int((ends_map[c] - starts_map[c]).max())
                if ml > max_len:
                    max_len = ml

    raw_n_frags = getattr(store, "n_fragments", None)
    n_frags_total = int(raw_n_frags) if raw_n_frags is not None else int(len(store))

    return {
        "alias": infer_fragment_alias(p, alias),
        "path": str(p),
        "starts": starts_map,
        "ends": ends_map,
        "chroms": chroms,
        "chrom_aliases": _build_chrom_alias_map(chroms),
        "n_fragments": n_frags_total,
        "n_chroms": len(chroms),
        "assay": str(assay_name),
        "is_stranded": bool(getattr(store, "is_stranded", False)),
        "max_len": max_len,
    }


def serialize_fragment_record(rec: dict[str, Any]) -> dict[str, Any]:
    """Return JSON-safe summary of a loaded FragmentStore."""
    return {
        "alias": rec["alias"],
        "path": rec["path"],
        "n_fragments": rec["n_fragments"],
        "n_chroms": rec["n_chroms"],
        "assay": rec["assay"],
        "is_stranded": rec["is_stranded"],
        "max_len": rec["max_len"],
        "chroms": rec["chroms"][:32],
    }


def discover_fragment_files(
    directory: str | Path,
    *,
    frags_root: str | Path | None = None,
) -> list[dict[str, Any]]:
    """Scan a directory (and immediate `frags/` subfolder if present) for .frags.npz files."""
    d = Path(directory).expanduser().resolve()
    root_res = Path(frags_root).expanduser().resolve() if frags_root is not None else None

    def _within_root(cand_path: Path) -> bool:
        if root_res is None:
            return True
        try:
            cand_path.resolve().relative_to(root_res)
            return True
        except (OSError, ValueError):
            return False

    if d.is_file():
        if not _within_root(d):
            return []
        if d.name.startswith(".") or not any(d.name.endswith(suf) for suf in _DISCOVER_SUFFIXES):
            return []
        return [{
            "name": d.name,
            "alias": infer_fragment_alias(d),
            "path": str(d),
            "size_mb": round(d.stat().st_size / (1024 * 1024), 1),
        }]
    if not d.is_dir():
        raise FileNotFoundError(f"Directory does not exist: {d}")

    found: list[Path] = []
    search_dirs = [d]
    frags_sub = d / "frags"
    if frags_sub.is_dir() and _within_root(frags_sub):
        search_dirs.append(frags_sub)

    seen: set[str] = set()
    for sd in search_dirs:
        try:
            entries = sorted(sd.iterdir(), key=lambda x: x.name.lower())
        except OSError:
            continue
        for item in entries:
            if not item.is_file() or item.name.startswith("."):
                continue
            if any(item.name.endswith(suf) for suf in _DISCOVER_SUFFIXES):
                try:
                    resolved_item = item.resolve()
                except OSError:
                    continue
                if root_res is not None:
                    try:
                        resolved_item.relative_to(root_res)
                    except ValueError:
                        continue
                rp = str(resolved_item)
                if rp not in seen:
                    seen.add(rp)
                    found.append(item)

    results = []
    for f in found:
        try:
            sz = round(f.stat().st_size / (1024 * 1024), 1)
        except OSError:
            sz = 0.0
        results.append({
            "name": f.name,
            "alias": infer_fragment_alias(f),
            "path": str(f),
            "size_mb": sz,
        })
    return results


def _dedup_points(
    positions: np.ndarray,
    lengths: np.ndarray,
    start: int,
    end: int,
    *,
    x_step: float,
    max_points: int,
) -> tuple[dict[str, list[Any]], bool]:
    """Deduplicate (pos, frag_len) into compact {x, y, c} arrays with exact counts.

    Returns ``(series_dict, exceeded_cap)``.
    """
    n = len(positions)
    if n == 0:
        return {"x": [], "y": [], "c": []}, False

    span = max(1, end - start)
    y = np.maximum(0, lengths.astype(np.int64))
    stride_y = max(65536, int(y.max()) + 1)
    if x_step <= 1.0:
        xb = np.floor(positions - start).astype(np.int64)
        xb = np.clip(xb, 0, span)
        keys = xb * stride_y + y
        uniq, counts = np.unique(keys, return_counts=True)
        ux = (uniq // stride_y) + start
        uy = uniq % stride_y
    else:
        n_xb = max(1, int(math.ceil(span / x_step)))
        xb = np.floor((positions - start) / x_step).astype(np.int64)
        xb = np.clip(xb, 0, n_xb - 1)
        keys = xb * stride_y + y
        uniq, counts = np.unique(keys, return_counts=True)
        ux_idx = uniq // stride_y
        ux = np.round(start + (ux_idx + 0.5) * x_step, 1)
        uy = uniq % stride_y

    exceeded = len(uniq) > max_points
    if exceeded:
        # Preserve highest-count cleavage pillar points + uniform background across X.
        n_uniq = len(uniq)
        n_pillars = min(int(np.count_nonzero(counts > 1)), max_points // 2)
        if n_pillars > 0:
            pillar_idx = np.argpartition(-counts, n_pillars - 1)[:n_pillars]
            mask = np.ones(n_uniq, dtype=bool)
            mask[pillar_idx] = False
            rem_idx = np.nonzero(mask)[0]
            n_bg = max_points - n_pillars
            if len(rem_idx) > n_bg:
                bg_idx = rem_idx[np.linspace(0, len(rem_idx) - 1, n_bg, dtype=np.int64)]
            else:
                bg_idx = rem_idx
            idx = np.sort(np.concatenate([pillar_idx, bg_idx]))
        else:
            idx = np.linspace(0, n_uniq - 1, max_points, dtype=np.int64)
        ux = ux[idx]
        uy = uy[idx]
        counts = counts[idx]

    return {
        "x": ux.tolist(),
        "y": uy.astype(int).tolist(),
        "c": counts.astype(int).tolist(),
    }, exceeded


def _bin_2d_grid(
    positions: np.ndarray,
    lengths: np.ndarray,
    start: int,
    end: int,
    min_len: int,
    max_len: int,
    pos_bins: int,
    len_bins: int,
    *,
    acc: np.ndarray | None = None,
) -> np.ndarray:
    """Fast vectorized 2D histogram of shape ``(len_bins, pos_bins)`` (row 0 = min_len).

    The length axis spans ``[min_len, max_len]``, the extent the renderer draws and the one
    predicted grids use; fragments of exactly ``max_len`` fall in the top bin.
    """
    if len(positions) == 0:
        return acc if acc is not None else np.zeros((len_bins, pos_bins), dtype=np.int32)
    span = float(max(1, end - start))
    lspan = float(max(1, max_len - min_len))
    px = np.floor((positions - start) * (pos_bins / span)).astype(np.int64)
    py = np.floor((lengths - min_len) * (len_bins / lspan)).astype(np.int64)
    px = np.clip(px, 0, pos_bins - 1)
    py = np.clip(py, 0, len_bins - 1)
    flat = py * pos_bins + px
    counts = np.bincount(flat, minlength=len_bins * pos_bins).reshape(len_bins, pos_bins)
    if acc is not None:
        acc += counts
        return acc
    return counts.astype(np.int32)


def query_fragment_window(
    record: dict[str, Any],
    chrom: str,
    start: int,
    end: int,
    *,
    feature: str = "cuts",
    min_len: int = DEFAULT_MIN_LEN,
    max_len: int = DEFAULT_MAX_LEN,
    render_mode: str = "auto",
    width_px: int = 1000,
    max_scatter_points: int = DEFAULT_MAX_SCATTER_POINTS,
) -> dict[str, Any]:
    """Query a genomic window from an in-memory ``FragmentStore`` in sub-millisecond time."""
    feat = str(feature or "cuts").lower()
    if feat not in ("cuts", "cuts_left", "cuts_right", "midpoint"):
        feat = "cuts"
    rmode = str(render_mode or "auto").lower()
    if rmode not in ("auto", "scatter", "density"):
        rmode = "auto"

    lo_len = max(1, min(4999, int(min_len)))
    hi_len = max(lo_len + 1, min(5000, int(max_len)))
    span = max(1, int(end) - int(start))
    use_density = rmode == "density" or (rmode == "auto" and span > AUTO_DENSITY_SPAN_BP)

    def _empty_response(note: str | None = None) -> dict[str, Any]:
        if use_density:
            out: dict[str, Any] = {
                "alias": record["alias"],
                "mode": "density",
                "feature": feat,
                "min_len": lo_len,
                "max_len": hi_len,
                "n_fragments": 0,
                "pos_bins": 0,
                "len_bins": 0,
                "max_val": 0,
                "p98": 1.0,
            }
            if feat == "midpoint":
                out["grid"] = []
            else:
                out["left_grid"] = None
                out["right_grid"] = None
        else:
            out = {
                "alias": record["alias"],
                "mode": "scatter",
                "feature": feat,
                "min_len": lo_len,
                "max_len": hi_len,
                "n_fragments": 0,
                "n_points": 0,
                "left": {"x": [], "y": [], "c": []},
                "right": {"x": [], "y": [], "c": []},
                "mid": {"x": [], "y": [], "c": []},
            }
        if note:
            out["note"] = note
        return out

    store_chrom = resolve_store_chrom(record, chrom)
    if store_chrom is None:
        return _empty_response(f"Chromosome '{chrom}' not present in {record['alias']}")

    s_arr = record["starts"][store_chrom]
    e_arr = record["ends"][store_chrom]
    if len(s_arr) == 0:
        return _empty_response()

    # Exact range slice via binary search on sorted starts:
    # Any fragment with (end - start) <= hi_len and end >= start has start >= start - hi_len.
    lo_idx = int(np.searchsorted(s_arr, max(0, start - hi_len), side="left"))
    hi_idx = int(np.searchsorted(s_arr, end, side="right"))

    pos_bins = max(1, min(span, MAX_DENSITY_POS_BINS, max(200, int(width_px or 800) // 2)))
    len_bins = max(1, min(hi_len - lo_len + 1, DEFAULT_DENSITY_LEN_BINS))
    density_chunk = 250_000

    # Large density queries stream in fixed-size chunks to bound transient memory.
    if use_density and (hi_idx - lo_idx) > density_chunk:
        n_frags = 0
        if feat == "midpoint":
            g_acc = np.zeros((len_bins, pos_bins), dtype=np.int64)
            for c0 in range(lo_idx, hi_idx, density_chunk):
                c1 = min(hi_idx, c0 + density_chunk)
                sv = s_arr[c0:c1]
                ev = e_arr[c0:c1]
                flen = ev - sv
                valid = (flen >= lo_len) & (flen <= hi_len)
                if not np.any(valid):
                    continue
                sv = sv[valid]
                ev = ev[valid]
                flen = flen[valid]
                mids = 0.5 * (sv.astype(np.float64) + ev.astype(np.float64))
                keep_m = (mids >= start) & (mids < end)
                if not np.any(keep_m):
                    continue
                m_pos = mids[keep_m]
                m_len = flen[keep_m]
                n_frags += int(len(m_pos))
                _bin_2d_grid(m_pos, m_len, start, end, lo_len, hi_len, pos_bins, len_bins, acc=g_acc)
            g = g_acc.astype(np.int32)
            nz = g[g > 0]
            p98 = float(np.percentile(nz, 98)) if len(nz) else 1.0
            return {
                "alias": record["alias"],
                "mode": "density",
                "feature": feat,
                "min_len": lo_len,
                "max_len": hi_len,
                "n_fragments": n_frags,
                "pos_bins": pos_bins,
                "len_bins": len_bins,
                "grid": g.ravel().tolist(),
                "max_val": int(g.max()) if g.size else 0,
                "p98": max(1.0, p98),
            }

        gl_acc = np.zeros((len_bins, pos_bins), dtype=np.int64)
        gr_acc = np.zeros((len_bins, pos_bins), dtype=np.int64)
        for c0 in range(lo_idx, hi_idx, density_chunk):
            c1 = min(hi_idx, c0 + density_chunk)
            sv = s_arr[c0:c1]
            ev = e_arr[c0:c1]
            flen = ev - sv
            valid = (flen >= lo_len) & (flen <= hi_len)
            if not np.any(valid):
                continue
            sv = sv[valid]
            ev = ev[valid]
            flen = flen[valid]
            keep_l = (sv >= start) & (sv < end) if feat in ("cuts", "cuts_left") else np.zeros(len(sv), dtype=bool)
            keep_r = (ev >= start) & (ev < end) if feat in ("cuts", "cuts_right") else np.zeros(len(sv), dtype=bool)
            n_frags += int(np.count_nonzero(keep_l | keep_r))
            if np.any(keep_l):
                _bin_2d_grid(
                    sv[keep_l].astype(np.float64), flen[keep_l], start, end, lo_len, hi_len, pos_bins, len_bins, acc=gl_acc
                )
            if np.any(keep_r):
                _bin_2d_grid(
                    ev[keep_r].astype(np.float64), flen[keep_r], start, end, lo_len, hi_len, pos_bins, len_bins, acc=gr_acc
                )
        gl = gl_acc.astype(np.int32)
        gr = gr_acc.astype(np.int32)
        comb = gl + gr
        nz = comb[comb > 0]
        p98 = float(np.percentile(nz, 98)) if len(nz) else 1.0
        return {
            "alias": record["alias"],
            "mode": "density",
            "feature": feat,
            "min_len": lo_len,
            "max_len": hi_len,
            "n_fragments": n_frags,
            "pos_bins": pos_bins,
            "len_bins": len_bins,
            "left_grid": gl.ravel().tolist() if feat in ("cuts", "cuts_left") else None,
            "right_grid": gr.ravel().tolist() if feat in ("cuts", "cuts_right") else None,
            "max_val": int(comb.max()) if comb.size else 0,
            "p98": max(1.0, p98),
        }

    sv = s_arr[lo_idx:hi_idx]
    ev = e_arr[lo_idx:hi_idx]
    flen = ev - sv
    valid = (flen >= lo_len) & (flen <= hi_len)
    sv = sv[valid]
    ev = ev[valid]
    flen = flen[valid]

    if feat == "midpoint":
        mids = 0.5 * (sv.astype(np.float64) + ev.astype(np.float64))
        keep_m = (mids >= start) & (mids < end)
        m_pos = mids[keep_m]
        m_len = flen[keep_m]
        l_pos = np.empty(0, dtype=np.float64)
        l_len = np.empty(0, dtype=np.int32)
        r_pos = np.empty(0, dtype=np.float64)
        r_len = np.empty(0, dtype=np.int32)
        n_frags = int(len(m_pos))
    else:
        keep_l = (sv >= start) & (sv < end) if feat in ("cuts", "cuts_left") else np.zeros(len(sv), dtype=bool)
        keep_r = (ev >= start) & (ev < end) if feat in ("cuts", "cuts_right") else np.zeros(len(sv), dtype=bool)
        l_pos = sv[keep_l].astype(np.float64)
        l_len = flen[keep_l]
        r_pos = ev[keep_r].astype(np.float64)
        r_len = flen[keep_r]
        m_pos = np.empty(0, dtype=np.float64)
        m_len = np.empty(0, dtype=np.int32)
        n_frags = int(np.sum(keep_l | keep_r))

    if not use_density:
        # Quantize X to ~0.5 px when span exceeds canvas width so dense regions stay compact.
        eff_w = max(300, min(2400, int(width_px or 1000)))
        x_step = 1.0 if span <= eff_w * 2 else (span / float(eff_w * 1.5))
        cap_each = max_scatter_points // 2 if feat == "cuts" else max_scatter_points

        left_d, exc_l = _dedup_points(l_pos, l_len, start, end, x_step=x_step, max_points=cap_each)
        right_d, exc_r = _dedup_points(r_pos, r_len, start, end, x_step=x_step, max_points=cap_each)
        mid_d, exc_m = _dedup_points(m_pos, m_len, start, end, x_step=x_step, max_points=cap_each)

        # In auto mode, if unique dots still saturate the cap on a wide window, switch cleanly to density
        if rmode == "auto" and (exc_l or exc_r or exc_m) and span > 12_000:
            use_density = True
        else:
            n_pts = len(left_d["x"]) + len(right_d["x"]) + len(mid_d["x"])
            return {
                "alias": record["alias"],
                "mode": "scatter",
                "feature": feat,
                "min_len": lo_len,
                "max_len": hi_len,
                "n_fragments": n_frags,
                "n_points": n_pts,
                "subsampled": bool(exc_l or exc_r or exc_m),
                "left": left_d,
                "right": right_d,
                "mid": mid_d,
            }

    # 2D density grid mode

    if feat == "midpoint":
        g = _bin_2d_grid(m_pos, m_len, start, end, lo_len, hi_len, pos_bins, len_bins)
        nz = g[g > 0]
        p98 = float(np.percentile(nz, 98)) if len(nz) else 1.0
        return {
            "alias": record["alias"],
            "mode": "density",
            "feature": feat,
            "min_len": lo_len,
            "max_len": hi_len,
            "n_fragments": n_frags,
            "pos_bins": pos_bins,
            "len_bins": len_bins,
            "grid": g.ravel().tolist(),
            "max_val": int(g.max()) if g.size else 0,
            "p98": max(1.0, p98),
        }

    gl = _bin_2d_grid(l_pos, l_len, start, end, lo_len, hi_len, pos_bins, len_bins)
    gr = _bin_2d_grid(r_pos, r_len, start, end, lo_len, hi_len, pos_bins, len_bins)
    comb = gl + gr
    nz = comb[comb > 0]
    p98 = float(np.percentile(nz, 98)) if len(nz) else 1.0
    return {
        "alias": record["alias"],
        "mode": "density",
        "feature": feat,
        "min_len": lo_len,
        "max_len": hi_len,
        "n_fragments": n_frags,
        "pos_bins": pos_bins,
        "len_bins": len_bins,
        "left_grid": gl.ravel().tolist() if feat in ("cuts", "cuts_left") else None,
        "right_grid": gr.ravel().tolist() if feat in ("cuts", "cuts_right") else None,
        "max_val": int(comb.max()) if comb.size else 0,
        "p98": max(1.0, p98),
    }
