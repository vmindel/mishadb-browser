"""Optional ``moodspy`` region motif-scanning wrapper and collection loader.

Mirrors ``misha_browser/fragments.py``: ``moodspy`` is imported lazily so the rest of
``misha-browser`` continues to work when ``moodspy`` is not installed.
"""

from __future__ import annotations

import hashlib
import logging
import math
import os
import re
import sys
import tempfile
import threading
from collections import OrderedDict
from collections.abc import Sequence
from pathlib import Path
from typing import Any

import numpy as np

from .engine_common import _normalize_strand_mode
from .models import _LAB_USER_DIR, _MODULES_DIR, sanitize_alias

log = logging.getLogger(__name__)


MAX_MOODSPY_SPAN = 200_000
MAX_MOODSPY_HITS = 5_000
DEFAULT_MOODSPY_P_CUTOFF = 5e-5
MIN_MOODSPY_P_CUTOFF = 1e-10
MAX_MOODSPY_P_CUTOFF = 0.1
SCANNER_CACHE_LIMIT = 16

SUPPORTED_MOTIF_FORMATS = ("auto", "jaspar", "pfm", "meme", "homer", "hocomoco", "transfac")
MOTIF_FILE_EXTS = (".jaspar", ".pfm", ".meme", ".motif", ".pcm", ".pwm", ".transfac", ".txt")
_MOTIF_FILE_EXTS_WITH_GZ = MOTIF_FILE_EXTS + tuple(f"{ext}.gz" for ext in MOTIF_FILE_EXTS)

_COMPLEMENT = str.maketrans("ACGT", "TGCA")
_VALID_REMOVE_OVERLAPS = ("opposite", "any", "none")

_DEFAULT_MOODSPY_SRC_DIRS = (
    str(_MODULES_DIR / "moodspy" / "src"),
    str(_MODULES_DIR / "moodspy"),
    str(_LAB_USER_DIR / "projects" / "moodspy" / "src"),
    str(_LAB_USER_DIR / "projects" / "moodspy"),
)


def import_moodspy(moodspy_dir: str | None = None) -> Any:
    """Import ``moodspy``, checking ``moodspy_dir``, ``MOODSPY_DIR``, and sibling checkouts."""
    try:
        import moodspy as mp  # type: ignore[import-not-found]

        return mp
    except ImportError:
        pass

    candidates: list[Path] = []
    if moodspy_dir:
        ep = Path(moodspy_dir).expanduser()
        candidates.extend([ep / "src", ep])
    env_dir = os.environ.get("MOODSPY_DIR")
    if env_dir:
        ep = Path(env_dir).expanduser()
        candidates.extend([ep / "src", ep])
    candidates.extend(Path(c) for c in _DEFAULT_MOODSPY_SRC_DIRS)

    for p in candidates:
        if (p / "moodspy" / "__init__.py").exists():
            s = str(p.resolve())
            if s not in sys.path:
                sys.path.insert(0, s)
            import moodspy as mp  # type: ignore[import-not-found]

            return mp

    raise ImportError(
        "moodspy is required for region motif scanning. "
        "Install it with `pip install moodspy` (or set MOODSPY_DIR to your local moodspy checkout)."
    )


def moodspy_available(moodspy_dir: str | None = None) -> tuple[bool, str | None]:
    """Return ``(available, version)`` without raising when ``moodspy`` is absent."""
    try:
        mp = import_moodspy(moodspy_dir)
    except Exception:
        return False, None
    ver = getattr(mp, "__version__", None)
    return True, str(ver) if ver is not None else None


def _is_motif_filename(name: str) -> bool:
    if not name or name.startswith("."):
        return False
    low = name.lower()
    return any(low.endswith(ext) for ext in _MOTIF_FILE_EXTS_WITH_GZ)


def _strip_motif_ext(name: str) -> str:
    out = name
    low = out.lower()
    if low.endswith(".gz"):
        out = out[:-3]
        low = out.lower()
    for ext in MOTIF_FILE_EXTS:
        if low.endswith(ext):
            return out[: -len(ext)]
    return Path(out).stem


def validate_motif_path(
    raw_path: str | Path,
    *,
    allow_runtime_load: bool,
    motifs_root: str | Path | None = None,
    check_policy: bool = True,
) -> Path:
    """Validate a motif file or directory path for runtime loading."""
    if check_policy and not allow_runtime_load:
        raise PermissionError(
            "Runtime loading of motif files is disabled on non-loopback servers. "
            "Start misha-browser with --motifs-root / --allow-model-load, or upload motif text directly."
        )
    if raw_path is None or not str(raw_path).strip():
        raise ValueError("Motif path cannot be empty.")
    p = Path(str(raw_path).strip()).expanduser().resolve()
    if check_policy and motifs_root is not None:
        root = Path(motifs_root).expanduser().resolve()
        try:
            p.relative_to(root)
        except ValueError as exc:
            raise PermissionError(
                f"Motif path {p} is outside the allowed motifs root ({root})."
            ) from exc
    if not p.exists():
        raise FileNotFoundError(f"Motif path does not exist: {p}")
    return p


def discover_motif_files(
    raw_path: str | Path,
    *,
    allow_runtime_load: bool,
    motifs_root: str | Path | None = None,
    check_policy: bool = True,
) -> list[dict[str, Any]]:
    """Discover motif files in a path (directory + immediate ``motifs/`` & ``pssms/`` subdirs)."""
    target = validate_motif_path(
        raw_path,
        allow_runtime_load=allow_runtime_load,
        motifs_root=motifs_root,
        check_policy=check_policy,
    )
    root_res = (
        Path(motifs_root).expanduser().resolve()
        if (check_policy and motifs_root is not None)
        else None
    )

    def _within_root(cand_path: Path) -> bool:
        if root_res is None:
            return True
        try:
            cand_path.resolve().relative_to(root_res)
            return True
        except (OSError, ValueError):
            return False

    def _entry(path: Path, resolved: Path) -> dict[str, Any]:
        try:
            sz_bytes = int(resolved.stat().st_size)
        except OSError:
            sz_bytes = 0
        return {
            "name": path.name,
            "alias": sanitize_alias(_strip_motif_ext(path.name), fallback="motifs"),
            "path": str(resolved),
            "size_bytes": sz_bytes,
            "size_mb": round(sz_bytes / (1024 * 1024), 3),
        }

    if target.is_file():
        if not _within_root(target) or not _is_motif_filename(target.name):
            return []
        return [_entry(target, target)]

    if not target.is_dir():
        raise FileNotFoundError(f"Directory does not exist: {target}")

    search_dirs = [target]
    for sub_name in ("motifs", "pssms"):
        sub = target / sub_name
        if sub.is_dir() and _within_root(sub):
            search_dirs.append(sub)

    results: list[dict[str, Any]] = []
    seen: set[str] = set()
    for sd in search_dirs:
        try:
            entries = sorted(sd.iterdir(), key=lambda x: x.name.lower())
        except OSError:
            continue
        for item in entries:
            if not item.is_file() or not _is_motif_filename(item.name):
                continue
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
            if rp in seen:
                continue
            seen.add(rp)
            results.append(_entry(item, resolved_item))
    return results


def _compute_motif_labels(motifs: list[Any], mp: Any) -> list[str]:
    if hasattr(mp, "motif_labels"):
        return [str(lbl) for lbl in mp.motif_labels(motifs)]
    seen: dict[str, int] = {}
    labels: list[str] = []
    for i, m in enumerate(motifs):
        raw_lbl = getattr(m, "label", None)
        if not raw_lbl:
            mid = str(getattr(m, "id", "") or "").strip()
            mname = str(getattr(m, "name", "") or "").strip()
            if mid and mname and mid != mname:
                raw_lbl = f"{mid}_{mname}"
            else:
                raw_lbl = mid or mname or f"motif_{i}"
        base = str(raw_lbl)
        count = seen.get(base, 0)
        seen[base] = count + 1
        labels.append(base if count == 0 else f"{base}.{count}")
    return labels


def _motif_signature(motif: Any, label: str) -> str:
    """Compute a deterministic blake2b digest capturing motif label and scoring matrix."""
    h = hashlib.blake2b(digest_size=16)
    h.update(str(label).encode("utf-8", errors="replace"))
    h.update(b"\x00")
    kind = str(getattr(motif, "kind", "") or "")
    h.update(kind.encode("utf-8", errors="replace"))
    h.update(b"\x00")
    h.update(str(getattr(motif, "nsites", "")).encode("utf-8", errors="replace"))
    h.update(b"\x00")
    h.update(str(getattr(motif, "log_base", "")).encode("utf-8", errors="replace"))
    h.update(b"\x00")
    bg = getattr(motif, "background", None)
    if bg is not None:
        if isinstance(bg, dict):
            bg_vals = [float(bg[k]) for k in sorted(bg)]
            h.update(np.ascontiguousarray(np.asarray(bg_vals, dtype=np.float64)).tobytes())
        else:
            h.update(np.ascontiguousarray(np.asarray(bg, dtype=np.float64)).tobytes())
    h.update(b"\x00")
    raw_mat = getattr(motif, "matrix", None)
    if raw_mat is not None:
        arr = np.ascontiguousarray(np.asarray(raw_mat, dtype=np.float64))
    elif kind == "log-odds":
        arr = np.ascontiguousarray(np.asarray(motif.log_odds(), dtype=np.float64))
    else:
        try:
            arr = np.ascontiguousarray(np.asarray(motif.probabilities(), dtype=np.float64))
        except Exception:
            arr = np.ascontiguousarray(np.asarray(motif.log_odds(), dtype=np.float64))
    h.update(arr.tobytes())
    h.update(f"{arr.shape}".encode("ascii"))
    return h.hexdigest()


def _build_collection_record(
    *,
    motifs: list[Any],
    cid: str,
    display_name: str,
    source: str,
    path: str | None,
    mp: Any,
) -> dict[str, Any]:
    labels = _compute_motif_labels(motifs, mp)
    # Assign deduplicated labels onto each motif object owned by this collection.
    for m, lbl in zip(motifs, labels):
        try:
            if getattr(m, "label", None) != lbl:
                m.label = lbl
        except Exception:
            pass

    summaries: list[dict[str, Any]] = []
    motif_sigs: dict[str, str] = {}
    col_hash = hashlib.blake2b(digest_size=16)
    for m, lbl in zip(motifs, labels):
        summaries.append(
            {
                "id": str(getattr(m, "id", "") or ""),
                "name": str(getattr(m, "name", "") or ""),
                "label": lbl,
                "length": int(m.length),
                "consensus": str(m.consensus),
            }
        )
        sig = _motif_signature(m, lbl)
        motif_sigs[lbl] = sig
        col_hash.update(sig.encode("ascii"))
        col_hash.update(b"\x00")

    return {
        "id": cid,
        "name": display_name,
        "source": source,
        "path": path,
        "n_motifs": len(motifs),
        "motifs": motifs,
        "labels": labels,
        "motif_by_label": dict(zip(labels, motifs)),
        "summaries": summaries,
        "_motif_sigs": motif_sigs,
        "_sig": col_hash.hexdigest(),
    }


def load_motif_collection_from_file(
    path: str | Path,
    *,
    alias: str | None = None,
    source: str = "file",
    moodspy_dir: str | None = None,
) -> dict[str, Any]:
    """Load a motif collection file using ``moodspy.read_motifs``."""
    mp = import_moodspy(moodspy_dir)
    p = Path(path).expanduser().resolve()
    if not p.is_file():
        raise FileNotFoundError(f"Motif file not found: {p}")

    motifs = list(mp.read_motifs(p))
    if not motifs:
        raise ValueError(f"No motifs found in {p}.")

    display_name = alias.strip() if (alias and alias.strip()) else _strip_motif_ext(p.name)
    cid = sanitize_alias(display_name, fallback="motifs")
    return _build_collection_record(
        motifs=motifs,
        cid=cid,
        display_name=display_name,
        source=source,
        path=str(p),
        mp=mp,
    )


def _path_is_within_root(path: Path, root: Path) -> bool:
    try:
        path.relative_to(root)
        return True
    except ValueError:
        return False


def load_db_motif_collections(
    db_path: Path | str,
    *,
    allowed_roots: Sequence[Path | str] | None = None,
    moodspy_dir: str | None = None,
) -> list[dict[str, Any]]:
    """Auto-load motif collection files placed in ``<GROOT>/motifs/``.

    Returns an empty list when ``<GROOT>/motifs/`` does not exist or ``moodspy`` is unavailable.
    Unreadable/corrupt files and symlinks escaping ``allowed_roots`` (when specified) are
    skipped with a warning so a stray file never blocks startup, reload, or DB switching.
    """
    motifs_dir = Path(db_path) / "motifs"
    if not motifs_dir.is_dir():
        return []
    if not moodspy_available(moodspy_dir)[0]:
        return []

    roots_resolved: list[Path] | None = None
    if allowed_roots is not None:
        roots_resolved = [Path(r).expanduser().resolve() for r in allowed_roots]

    try:
        entries = sorted(motifs_dir.iterdir(), key=lambda p: p.name.lower())
    except OSError as exc:
        log.warning("Could not list DB motifs directory '%s': %s", motifs_dir, exc)
        return []

    loaded: list[dict[str, Any]] = []
    seen_paths: set[str] = set()
    for entry in entries:
        if entry.name.startswith(".") or not _is_motif_filename(entry.name):
            continue
        try:
            resolved = entry.resolve(strict=True)
        except OSError as exc:
            log.warning("Skipping unreadable DB motif entry '%s': %s", entry, exc)
            continue
        if not resolved.is_file():
            continue
        if roots_resolved is not None and not any(_path_is_within_root(resolved, root) for root in roots_resolved):
            log.warning(
                "Skipping DB motif entry '%s' -> '%s' (outside allowed roots).",
                entry,
                resolved,
            )
            continue
        res_str = str(resolved)
        if res_str in seen_paths:
            continue
        seen_paths.add(res_str)
        alias = _strip_motif_ext(entry.name)
        try:
            rec = load_motif_collection_from_file(
                resolved,
                alias=alias,
                source="db",
                moodspy_dir=moodspy_dir,
            )
        except Exception as exc:
            log.warning("Skipping DB motif file '%s': %s", entry, exc)
            continue
        loaded.append(rec)
    return loaded


def _safe_temp_filename(filename: str | None, fallback_name: str | None) -> str:
    raw_name = Path(str(filename)).name if filename else ""
    low = raw_name.lower()
    if low.endswith(".gz"):
        raw_name = raw_name[:-3]
        low = raw_name.lower()

    safe_suffix = ".txt"
    for ext in MOTIF_FILE_EXTS:
        if low.endswith(ext):
            safe_suffix = ext
            break

    base_raw = _strip_motif_ext(raw_name) if raw_name else (fallback_name or "motifs")
    safe_stem = re.sub(r"[^A-Za-z0-9_.-]+", "_", base_raw.strip()).strip("._") or "motifs"
    return f"{safe_stem}{safe_suffix}"


def parse_motif_collection_text(
    content: str,
    *,
    name: str | None = None,
    filename: str | None = None,
    fmt: str | None = None,
    moodspy_dir: str | None = None,
) -> dict[str, Any]:
    """Parse uploaded motif file text into the same collection structure as file loads."""
    if not isinstance(content, str) or not content.strip():
        raise ValueError("Motif file content cannot be empty.")

    fmt_l = str(fmt or "auto").strip().lower() or "auto"
    if fmt_l not in SUPPORTED_MOTIF_FORMATS:
        raise ValueError(
            f"Unsupported motif format '{fmt}'. Supported: {', '.join(SUPPORTED_MOTIF_FORMATS)}."
        )

    mp = import_moodspy(moodspy_dir)
    if fmt_l == "auto":
        safe_fname = _safe_temp_filename(filename, name)
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp_path = Path(tmpdir) / safe_fname
            tmp_path.write_text(content, encoding="utf-8")
            motifs = list(mp.read_motifs(tmp_path))
    else:
        parser = getattr(mp, f"parse_{fmt_l}", None)
        if parser is not None:
            motifs = list(parser(content))
        else:
            safe_fname = _safe_temp_filename(filename, name)
            with tempfile.TemporaryDirectory() as tmpdir:
                tmp_path = Path(tmpdir) / safe_fname
                tmp_path.write_text(content, encoding="utf-8")
                motifs = list(mp.read_motifs(tmp_path, format=fmt_l))

    if not motifs:
        raise ValueError("No motifs found in uploaded content.")

    fname_stem = _strip_motif_ext(Path(str(filename)).name) if filename else ""
    display_name = (name or "").strip() or fname_stem.strip() or "uploaded_motifs"
    cid = sanitize_alias(display_name, fallback="motifs")
    return _build_collection_record(
        motifs=motifs,
        cid=cid,
        display_name=display_name,
        source="upload",
        path=None,
        mp=mp,
    )


def serialize_motif_collection(rec: dict[str, Any]) -> dict[str, Any]:
    """Return lightweight JSON-safe metadata for a loaded motif collection."""
    return {
        "id": rec["id"],
        "name": rec["name"],
        "source": rec["source"],
        "path": rec["path"],
        "n_motifs": rec["n_motifs"],
    }


def pssm_record_to_moodspy_motif(pssm_rec: dict[str, Any], mp: Any) -> Any:
    """Convert a browser PSSM record (shape ``(L, 4)`` DataFrame) into a ``moodspy.Motif``."""
    mat = pssm_rec["_df"][["A", "C", "G", "T"]].to_numpy(dtype=np.float64).T
    motif = mp.Motif.from_probabilities(
        mat,
        id=str(pssm_rec["id"]),
        name=str(pssm_rec["name"]),
        nsites=100,
    )
    motif.label = str(pssm_rec["id"])
    return motif


def resolve_background(
    bg: str | Sequence[float],
    seq_upper: str,
    mp: Any,
) -> tuple[np.ndarray, str]:
    """Resolve ``bg`` to a validated float64 ``(4,)`` ACGT background and mode label."""
    if isinstance(bg, str):
        bg_l = bg.strip().lower()
        if bg_l == "even":
            return np.full(4, 0.25, dtype=np.float64), "even"
        if bg_l == "subject":
            su = str(seq_upper).upper()
            counts = np.array(
                [su.count("A"), su.count("C"), su.count("G"), su.count("T")],
                dtype=np.float64,
            )
            # Laplace smoothing prevents zero-count UserWarnings in moodspy.
            if np.any(counts <= 0.0) or float(counts.sum()) <= 0.0:
                counts = counts + 1.0
            return counts / counts.sum(), "subject"
        raise ValueError(
            f"Unsupported background '{bg}'. Expected 'even', 'subject', or 4 positive frequencies [A, C, G, T]."
        )

    if isinstance(bg, (bytes, bytearray)) or not isinstance(bg, (Sequence, np.ndarray)):
        raise ValueError(
            "Background must be 'even', 'subject', or a 4-element [A, C, G, T] frequency sequence."
        )
    if isinstance(bg, np.ndarray) and bg.ndim != 1:
        raise ValueError(
            f"Custom background array must be 1-dimensional with 4 elements, got shape {bg.shape}."
        )
    if len(bg) != 4:
        raise ValueError(
            f"Custom background must have exactly 4 elements [A, C, G, T], got {len(bg)}."
        )
    try:
        vals = [float(x) for x in bg]
    except (TypeError, ValueError) as exc:
        raise ValueError(f"Custom background entries must be numeric: {bg!r}") from exc
    if not all(math.isfinite(v) for v in vals):
        raise ValueError(f"Custom background entries must be finite: {vals!r}")

    checked = np.asarray(mp.check_background(vals), dtype=np.float64)
    if checked.shape != (4,) or not np.all(np.isfinite(checked)) or np.any(checked <= 0.0):
        raise ValueError(f"Invalid custom background: {vals!r}")
    return checked, "custom"


def scan_sequence_with_moodspy(
    *,
    seq_str: str,
    chrom: str,
    start: int,
    end: int,
    motif_items: list[dict[str, Any]],
    p_cutoff: float = DEFAULT_MOODSPY_P_CUTOFF,
    bg: str | Sequence[float] = "even",
    remove_overlaps: str = "opposite",
    strand_mode: str = "both",
    max_hits: int = 2000,
    scanner_cache: OrderedDict[Any, Any],
    scanner_cache_lock: threading.Lock,
    moodspy_dir: str | None = None,
) -> dict[str, Any]:
    """Scan a DNA region with a thread-safe LRU-cached ``moodspy.Scanner``."""
    if not motif_items:
        raise ValueError("Select at least one motif to scan.")

    try:
        if isinstance(p_cutoff, bool):
            raise ValueError("p_cutoff must be numeric.")
        p_val = float(p_cutoff)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"Invalid p_cutoff: {p_cutoff!r}") from exc
    if not (math.isfinite(p_val) and MIN_MOODSPY_P_CUTOFF <= p_val <= MAX_MOODSPY_P_CUTOFF):
        raise ValueError(
            f"p_cutoff must be finite and in [{MIN_MOODSPY_P_CUTOFF:g}, {MAX_MOODSPY_P_CUTOFF:g}], got {p_val!r}."
        )

    ro = str(remove_overlaps).strip().lower()
    if ro not in _VALID_REMOVE_OVERLAPS:
        raise ValueError(
            f"Invalid remove_overlaps '{remove_overlaps}'; expected one of {_VALID_REMOVE_OVERLAPS}."
        )

    sm = _normalize_strand_mode(strand_mode)

    try:
        if isinstance(max_hits, bool):
            raise ValueError("max_hits must be an integer.")
        max_hits_i = int(max_hits)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"Invalid max_hits: {max_hits!r}") from exc
    max_hits_i = max(1, min(MAX_MOODSPY_HITS, max_hits_i))

    start_i = int(start)
    end_i = int(end)
    span = end_i - start_i
    if span <= 0:
        raise ValueError(f"Invalid region span: {chrom}:{start_i}-{end_i}.")
    if span > MAX_MOODSPY_SPAN:
        raise ValueError(
            f"Region span ({span:,} bp) exceeds moodspy max scan span ({MAX_MOODSPY_SPAN:,} bp)."
        )

    mp = import_moodspy(moodspy_dir)
    seq_upper = str(seq_str).upper()
    bg_arr, bg_mode = resolve_background(bg, seq_upper, mp)

    # Guarantee unique scanner labels even when called directly with colliding labels.
    seen_labels: dict[str, int] = {}
    unique_labels: list[str] = []
    for it in motif_items:
        base = str(it["label"])
        cnt = seen_labels.get(base, 0)
        seen_labels[base] = cnt + 1
        unique_labels.append(base if cnt == 0 else f"{base}.{cnt}")

    cache_key = (
        tuple(it["sig"] for it in motif_items),
        tuple(unique_labels),
        tuple(np.round(bg_arr, 6).tolist()),
        p_val,
    )

    with scanner_cache_lock:
        scanner = scanner_cache.get(cache_key)
        if scanner is not None:
            scanner_cache.move_to_end(cache_key)

    if scanner is None:
        motifs_for_scanner: list[Any] = []
        for it, ulbl in zip(motif_items, unique_labels):
            raw_m = it["motif"]
            if getattr(raw_m, "label", None) != ulbl:
                m_copy = raw_m.copy()
                m_copy.label = ulbl
                motifs_for_scanner.append(m_copy)
            else:
                motifs_for_scanner.append(raw_m)
        # Build Scanner outside scanner_cache_lock so concurrent threshold DPs do not serialize.
        new_scanner = mp.Scanner(
            motifs_for_scanner,
            background=bg_arr,
            p_cutoff=p_val,
            n_jobs=1,
        )
        with scanner_cache_lock:
            existing = scanner_cache.get(cache_key)
            if existing is not None:
                scanner = existing
                scanner_cache.move_to_end(cache_key)
            else:
                scanner = new_scanner
                scanner_cache[cache_key] = scanner
                scanner_cache.move_to_end(cache_key)
                while len(scanner_cache) > SCANNER_CACHE_LIMIT:
                    scanner_cache.popitem(last=False)

    hits_df = scanner.scan([seq_upper])
    idx_by_label = {str(lbl): i for i, lbl in enumerate(scanner.labels)}
    scanner_bg = np.asarray(getattr(scanner, "background", bg_arr), dtype=np.float64)

    if hits_df is not None and len(hits_df) > 0:
        if sm == "fwd":
            strand_str_col = hits_df["strand"].astype(str)
            hits_df = hits_df.loc[strand_str_col == "+"]
        elif sm == "rev":
            strand_str_col = hits_df["strand"].astype(str)
            hits_df = hits_df.loc[strand_str_col == "-"]
        if ro != "none" and len(hits_df) > 0:
            hits_df = mp.remove_overlaps(hits_df, strands=ro)

    motifs_summary: list[dict[str, Any]] = []
    hits: list[dict[str, Any]] = []
    total_hits = 0
    truncated = False

    if hits_df is not None and len(hits_df) > 0:
        h_motifs = [str(x) for x in hits_df["motif"].astype(str).tolist()]
        h_starts = np.asarray(hits_df["start"], dtype=np.int64)
        h_ends = np.asarray(hits_df["end"], dtype=np.int64)
        h_strands = [str(x) for x in hits_df["strand"].astype(str).tolist()]
        h_scores = np.asarray(hits_df["score"], dtype=np.float64)

        valid_rows: list[int] = []
        groups: dict[str, list[int]] = {}
        for row_i, mlbl in enumerate(h_motifs):
            if mlbl not in idx_by_label:
                continue
            valid_rows.append(row_i)
            groups.setdefault(mlbl, []).append(row_i)

        pvalues = np.full(len(h_scores), np.nan, dtype=np.float64)
        for mlbl, row_indices in groups.items():
            mi = idx_by_label[mlbl]
            idx_arr = np.asarray(row_indices, dtype=np.int64)
            pwm = scanner.pwms[mi]
            sc_vals = h_scores[idx_arr]
            pv_vals = np.asarray(
                mp.pvalues_from_scores(pwm, sc_vals, background=scanner_bg),
                dtype=np.float64,
            )
            pvalues[idx_arr] = pv_vals

            it = motif_items[mi]
            m_obj = it["motif"]
            thr_val = float(scanner.thresholds[mi])
            best_pos = int(np.argmax(sc_vals))
            best_score = float(sc_vals[best_pos])
            best_pval_raw = float(pv_vals[best_pos])
            motifs_summary.append(
                {
                    "label": mlbl,
                    "name": str(it["display_name"]),
                    "pssm_id": it["pssm_id"],
                    "consensus": str(getattr(m_obj, "consensus", "")),
                    "length": int(getattr(m_obj, "length", pwm.shape[1])),
                    "threshold": round(thr_val, 3),
                    "n_hits": int(len(row_indices)),
                    "best_score": round(best_score, 3),
                    "best_pvalue": (
                        float(f"{best_pval_raw:.3e}") if math.isfinite(best_pval_raw) else None
                    ),
                }
            )

        motifs_summary.sort(key=lambda x: (-x["best_score"], -x["n_hits"], x["label"]))

        total_hits = len(valid_rows)
        truncated = total_hits > max_hits_i
        valid_rows.sort(key=lambda k: (-float(h_scores[k]), int(h_starts[k]), h_motifs[k]))
        kept_rows = valid_rows[:max_hits_i] if truncated else valid_rows

        for k in kept_rows:
            mlbl = h_motifs[k]
            mi = idx_by_label[mlbl]
            it = motif_items[mi]
            hs = int(h_starts[k])
            he = int(h_ends[k])
            strand_str = h_strands[k]
            sc_val = float(h_scores[k])
            pv_val = float(pvalues[k])
            thr_val = float(scanner.thresholds[mi])
            genomic_seq = seq_upper[hs:he]
            hits.append(
                {
                    "motif": mlbl,
                    "motif_name": str(it["display_name"]),
                    "pssm_id": it["pssm_id"],
                    "chrom": chrom,
                    "start": start_i + hs,
                    "end": start_i + he,
                    "strand": strand_str,
                    "score": round(sc_val, 3),
                    "pvalue": float(f"{pv_val:.3e}") if math.isfinite(pv_val) else None,
                    "threshold": round(thr_val, 3),
                    "seq": genomic_seq,
                    "match_seq": (
                        genomic_seq[::-1].translate(_COMPLEMENT)
                        if strand_str == "-"
                        else genomic_seq
                    ),
                }
            )

    return {
        "chrom": chrom,
        "start": start_i,
        "end": end_i,
        "span": span,
        "background": [round(float(x), 4) for x in bg_arr],
        "bg_mode": bg_mode,
        "p_cutoff": p_val,
        "remove_overlaps": ro,
        "strand_mode": sm,
        "n_motifs_scanned": len(motif_items),
        "n_motifs_hit": len(motifs_summary),
        "total_hits": total_hits,
        "truncated": truncated,
        "motifs": motifs_summary,
        "hits": hits,
    }
