"""Thread-safe pymisha query engine for the IGV-style genome browser.

Follows pymisha-core and pymisha-anti-patterns conventions strictly:
- Sets gsetroot once at init (A2).
- Disables internal multitasking for web-server thread safety (A3).
- Overwrites internal virtual tracks directly without redundant gvtrack_rm (A5).
- Unifies binned queries sharing the same effective bin size into a single gextract (A10).
- Applies NaN-to-zero replacement inside misha expressions, not post-extract (A11).
- Uses integer division for midpoints (A7) and percentiles= for gquantiles (A16).
- Runs slow genome-wide jobs (gscreen, gquantiles) in a worker process (see worker.py)
  so they never hold the interactive lock.
"""

from __future__ import annotations

import contextlib
import gc
import logging
import math
import multiprocessing as mp
import os
import re
import threading
from collections import OrderedDict
from concurrent.futures import CancelledError, ProcessPoolExecutor, ThreadPoolExecutor
from concurrent.futures import TimeoutError as FuturesTimeoutError
from concurrent.futures.process import BrokenProcessPool
from pathlib import Path
from typing import Any, Callable, NamedTuple

import numpy as np
import pandas as pd
import pymisha as pm
import yaml

from . import worker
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
from .models import (
    DEFAULT_MAX_2D_WINDOWS,
    DEFAULT_MAX_MODEL_WINDOWS,
    DEFAULT_MODEL_BATCH_SIZE,
    MAX_2D_POS_BINS,
    MODEL_VTRACK_FUNCS,
    build_model_record,
    build_sequence_edit,
    default_alphagenome_max_windows,
    default_model_vtrack_name,
    discover_cuthead_directory,
    estimate_model_windows,
    extract_window_ohe_batch,
    get_ml_capabilities,
    infer_organism_from_genome,
    inspect_alphagenome_heads,
    inspect_alphagenome_hic_heads,
    load_alphagenome_record,
    load_cherimoya_record,
    load_cuthead_record,
    max_span_for_windows,
    pymisha_supports_models,
    recommended_heads_for,
    resample_2d_vplot_grid,
    run_predict_2d_vplot,
    sanitize_alias,
    serialize_model_record,
    serialize_sequence_edit,
    validate_checkpoint_path,
)
from .pssm import (
    calibrate_pssm,
    iupac_to_pssm,
    load_builtin_pssms,
    load_db_pssms,
    make_pssm_record,
    parse_motif_file_text,
    serialize_pssm,
)


log = logging.getLogger(__name__)

# Wall-clock limit for one genome-wide job in the worker process.
DEFAULT_HEAVY_QUERY_TIMEOUT = 300.0

MAX_BINS_PER_TRACK = 25_000
MAX_HEATMAP_TRACKS = 200
MAX_HEATMAP_BINS = 2_000
MAX_HIC_BINS = 256
VALID_HIC_FUNCS = {"auto", "avg", "sum", "weighted.sum", "max", "min", "area"}
_NICE_HIC_BINS = (
    100,
    200,
    500,
    1_000,
    2_000,
    2_500,
    5_000,
    10_000,
    20_000,
    25_000,
    50_000,
    100_000,
    200_000,
    250_000,
    500_000,
    1_000_000,
    2_000_000,
    5_000_000,
)
MAX_NATIVE_SPARSE_SPAN = 500_000
MAX_NATIVE_SPARSE_POINTS = 50_000
MAX_INTERVALS_RETURNED = 3_000
MAX_SEQUENCE_SPAN = 50_000
MAX_PSSM_HITS_SPAN = 250_000
MAX_PSSM_HITS_RETURNED = 1_500
INTERVAL_CACHE_LIMIT = 24
INTERVAL_COLOR_CATEGORIES = 40  # max distinct text values for a column to be offered as a colour category
INTERVAL_COLOR_INT_CATEGORIES = 12  # integer columns with at most this many distinct values are categories
INTERVAL_DESCRIBE_MAX_ROWS = 200_000  # rows used to describe an interval set's columns
INTERVAL_DESCRIBE_MAX_SHARDS = 64  # leading chromosomes read from a big (directory) interval set
# Above this many tracks, catalog load reads track headers instead of calling gtrack_info on each.
LARGE_DB_TRACK_LIMIT = 500
TRACK_HEADER_THREADS = 16
GENE_CACHE_LIMIT = 12
VIEW_CLIENT_LIMIT = 256
# Exons of one transcript name further apart than this are treated as separate loci.
MAX_TRANSCRIPT_EXON_GAP = 5_000_000

_UNSET = object()
_COMPLEMENT = str.maketrans("ACGT", "TGCA")

_GENE_SYMBOL_COLS = ("geneName", "geneSymbol", "gene_name", "symbol", "gene", "gene_id")
_TX_ID_COLS = ("name", "kgID", "transcript", "txName", "transcript_id", "id")

VALID_FUNCS = {
    "avg",
    "max",
    "min",
    "sum",
    "stdev",
    "lse",
    "area",
    "weighted.sum",
    "quantile",
    "nearest",
    "exists",
    "size",
    "first",
    "last",
    "sample",
    "coverage",
    "global.percentile",
    "global.percentile.max",
    "global.percentile.min",
    "distance",
    "distance.center",
    "distance.edge",
    "kmer.count",
    "kmer.frac",
    "pwm",
    "pwm.max",
    "pwm.max.pos",
    "pwm.count",
}

SIGNAL_FUNCS = {"avg", "max", "min", "sum", "stdev", "lse", "area", "weighted.sum"}


_ROMAN_CHROM_RE = re.compile(r"^(?=[IVX])X{0,3}(?:IX|IV|V?I{0,3})$")
_ROMAN_DIGITS = {"I": 1, "V": 5, "X": 10}
_MITO_CHROM_NAMES = ("m", "mt", "mito", "mtdna")


def _chrom_suffix(chrom: str) -> str:
    return chrom[3:] if chrom[:3].lower() == "chr" else chrom


def _is_alt_chrom(chrom: str) -> bool:
    """Alt / random / unplaced contigs: ``chrUn...``, or a ``_random`` / ``_alt`` / ``_fix`` style name."""
    lower = chrom.lower()
    return "_" in lower or "random" in lower or re.match(r"^(?:chrun|un(?![a-z]))", lower) is not None


def _roman_value(numeral: str) -> int:
    values = [_ROMAN_DIGITS[c] for c in numeral]
    return sum(-v if v < nxt else v for v, nxt in zip(values, values[1:] + [0]))


def _make_chrom_sort_key(names: list[str]) -> Callable[[str], tuple[int, int, str, str]]:
    """Sort key for one genome's chromosome names: main (numbered, arms, X, Y, M), other, alt.

    Whether ``I``/``V``/``X`` are Roman numerals depends on the whole set: ``chrX`` is
    chromosome 10 in yeast (which has ``chrIX``/``chrXI``) but a sex chromosome in
    C. elegans (``chrI``..``chrV``) and in human / mouse.
    """
    suffixes = {_chrom_suffix(n) for n in names if not _is_alt_chrom(n)}
    roman = (
        not any(re.match(r"^\d+[LR]?$", s) for s in suffixes)
        and sum(1 for s in suffixes if "I" in s and _ROMAN_CHROM_RE.match(s)) >= 2
    )
    x_is_ten = "IX" in suffixes or "XI" in suffixes

    def key(chrom: str) -> tuple[int, int, str, str]:
        if _is_alt_chrom(chrom):
            return (3, 0, "", chrom)
        suffix = _chrom_suffix(chrom)
        m = re.match(r"^(\d+)([LR]?)$", suffix)
        if m:
            return (0, int(m.group(1)), m.group(2), chrom)
        if roman and _ROMAN_CHROM_RE.match(suffix) and (suffix != "X" or x_is_ten):
            return (0, _roman_value(suffix), "", chrom)
        lower = suffix.lower()
        if lower == "x":
            return (0, 1000, "", chrom)
        if lower == "y":
            return (0, 1001, "", chrom)
        if lower in _MITO_CHROM_NAMES:
            return (0, 1002, "", chrom)
        return (2, 0, "", chrom)

    return key


_TRACK_HEADER_SIGNATURES: dict[int, tuple[str, int]] = {
    -1: ("sparse", 1),
    -8: ("array", 1),
    -9: ("rectangles", 2),
    -10: ("points", 2),
}


def _sniff_track_dir(path: str) -> tuple[str, int, int | None] | None:
    """(type, dimensions, bin_size) from a track directory's header bytes; None if unrecognised.

    Indexed tracks keep the type in ``track.idx``; per-chromosome tracks start every data
    file with an int32 signature (positive = dense bin size).
    """

    def read(name: str, size: int) -> bytes:
        with open(os.path.join(path, name), "rb") as fh:
            return fh.read(size)

    def from_signature(data: bytes) -> tuple[str, int, int | None] | None:
        if len(data) < 4:
            return None
        sig = int.from_bytes(data[:4], "little", signed=True)
        if sig > 0:
            return ("dense", 1, sig)
        known = _TRACK_HEADER_SIGNATURES.get(sig)
        return (*known, None) if known else None

    try:
        idx = read("track.idx", 16)
    except FileNotFoundError:
        with os.scandir(path) as entries:
            for entry in entries:
                if entry.name.startswith(".") or not entry.is_file():
                    continue
                data = read(entry.name, 4)
                if len(data) == 4:
                    return from_signature(data)
        return None
    if len(idx) < 16:
        return None
    kind = int.from_bytes(idx[12:16], "little")
    if idx[:8] == b"MISHT2D\x00":
        return ("points" if kind == 1 else "rectangles", 2, None)
    if idx[:8] != b"MISHATDX":
        return None
    if kind == 1:
        return ("sparse", 1, None)
    if kind == 2:
        return ("array", 1, None)
    if kind == 0:
        found = from_signature(read("track.dat", 4))
        return found if found and found[0] == "dense" else None
    return None


def _read_track_attributes_file(path: str) -> dict[str, str]:
    """Track attributes straight from the track directory (same files pymisha reads)."""
    try:
        with open(os.path.join(path, ".attributes"), "rb") as fh:
            parts = [p.decode("utf-8", errors="replace") for p in fh.read().split(b"\x00") if p]
        return dict(zip(parts[::2], parts[1::2]))
    except FileNotFoundError:
        pass
    try:
        with open(os.path.join(path, ".attributes.yaml"), encoding="utf-8") as fh:
            raw = yaml.safe_load(fh) or {}
    except FileNotFoundError:
        return {}
    return {str(k): str(v) for k, v in raw.items() if v is not None}


def _read_track_header_info(item: tuple[str, str]) -> dict[str, Any] | None:
    """Catalog entry for (name, directory) using file I/O only, so it is safe in a thread."""
    track, path = item
    try:
        found = _sniff_track_dir(path)
        if found is None:
            return None
        attrs = _read_track_attributes_file(path)
    except Exception:
        return None
    return {
        "name": track,
        "type": found[0],
        "dimensions": found[1],
        "bin_size": found[2],
        "description": attrs.get("description", ""),
        "attributes": attrs,
    }


def _sample_interval_rows(df: pd.DataFrame) -> pd.DataFrame:
    """Deterministic row subsample used to describe the columns of big interval sets."""
    if len(df) <= INTERVAL_DESCRIBE_MAX_ROWS:
        return df
    picked = np.random.default_rng(0).choice(len(df), INTERVAL_DESCRIBE_MAX_ROWS, replace=False)
    return df.iloc[np.sort(picked)]


# Placeholder / predicted gene symbols across common genomes (mouse Gm123, human LOC123, RIKEN clones...).
_PREDICTED_GENE_RE = re.compile(r"^(Gm\d+|LOC\d+|LINC\d+|ENS[A-Z]*G\d+)$|Rik$|^\d")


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


def _pick_col(columns: Any, candidates: tuple[str, ...]) -> str | None:
    col_set = set(columns)
    for c in candidates:
        if c in col_set:
            return c
    return None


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


def _clear_gvtrack_cache_safe() -> None:
    """Best-effort clear of pymisha's session virtual-track cache."""
    if hasattr(pm, "gvtrack_cache_clear"):
        try:
            pm.gvtrack_cache_clear()
        except Exception:
            pass


def _parse_strand_value(val: Any) -> int:
    """Parse numeric or string strand ('+', '-', '1', '-1', '.') into {-1, 0, 1}."""
    if val is None or pd.isna(val):
        return 0
    if isinstance(val, str):
        s = val.strip()
        if s == "+":
            return 1
        if s == "-":
            return -1
        if not s or s == ".":
            return 0
        try:
            n = int(float(s))
            return 1 if n > 0 else (-1 if n < 0 else 0)
        except ValueError:
            return 0
    try:
        n = int(val)
        return 1 if n > 0 else (-1 if n < 0 else 0)
    except (TypeError, ValueError):
        return 0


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


class MishaEngine:
    """Wraps a connected pymisha database with fast viewport queries and caching."""

    def __init__(
        self,
        db_path: str | Path,
        datasets: list[str] | None = None,
        *,
        pymisha_nn_dir: str | None = None,
        cuthead_pkg_dir: str | None = None,
        allow_runtime_model_load: bool = True,
        allow_runtime_frag_load: bool | None = None,
        models_root: str | Path | None = None,
        max_model_windows: int = DEFAULT_MAX_MODEL_WINDOWS,
        default_model_batch_size: int = DEFAULT_MODEL_BATCH_SIZE,
        default_model_device: str = "auto",
        default_model_amp: str | None = "auto",
        allow_unsafe_pickle: bool = False,
        initial_models: dict[str, Any] | None = None,
        frags_root: str | Path | None = None,
        initial_frag_stores: list[tuple[str | None, str | Path]] | None = None,
        allow_runtime_db_switch: bool = True,
        db_root: str | Path | None = None,
        heavy_query_timeout: float | None = DEFAULT_HEAVY_QUERY_TIMEOUT,
    ):
        self.db_path = str(Path(db_path).expanduser().resolve())
        self.datasets = [str(Path(d).expanduser().resolve()) for d in (datasets or [])]
        self._lock = threading.RLock()
        # Serialises everything that runs or reconfigures a model (one lock for all models:
        # they share the GPU, and channel/condition views share one nn.Module).
        # Lock order: _infer_lock before _lock. Never wait for _infer_lock while holding _lock.
        self._infer_lock = threading.RLock()

        # Guards the OrderedDict caches, which are touched outside self._lock.
        self._cache_lock = threading.Lock()
        self._iv_cache: OrderedDict[tuple[str, str], dict[str, Any]] = OrderedDict()
        self._iv_columns_cache: dict[str, list[dict[str, Any]]] = {}  # per set, not per chrom
        self._gene_chrom_cache: OrderedDict[str, dict[str, Any]] = OrderedDict()
        self._cytoband_cache: dict[str, list[dict[str, Any]]] = {}
        self._gene_index: list[dict[str, Any]] | None = None
        self._gene_index_version: int = -1
        self._gene_index_lock = threading.Lock()
        self._user_vtracks: dict[str, dict[str, Any]] = {}

        # ML model virtual tracks & in-silico sequence edits (pymisha >= 0.31.0)
        self.pymisha_nn_dir = pymisha_nn_dir
        self.cuthead_pkg_dir = cuthead_pkg_dir
        self.allow_runtime_model_load = bool(allow_runtime_model_load)
        self.models_root: Path | None = (
            Path(models_root).expanduser().resolve() if models_root is not None else None
        )
        self.max_model_windows = max(1, int(max_model_windows))
        self.default_model_batch_size = max(1, int(default_model_batch_size))
        self.default_model_device = str(default_model_device or "auto")
        self.default_model_amp = default_model_amp
        self.allow_unsafe_pickle = bool(allow_unsafe_pickle)
        self._models: dict[str, dict[str, Any]] = {}
        self._model_vtracks: dict[str, dict[str, Any]] = {}
        self._seq_edits: dict[str, dict[str, Any]] = {}
        self._edit_seq_counter = 0
        self._runner_seq = 0
        self._vplot_2d_cache: OrderedDict[_VPlotKey, tuple[np.ndarray, np.ndarray, np.ndarray | None]] = OrderedDict()
        self._vplot_2d_cache_bytes = 0
        self._vplot_2d_cache_max_bytes = 128 * 1024 * 1024
        self._hic_cache: OrderedDict[_HicKey, np.ndarray] = OrderedDict()
        self._hic_cache_bytes = 0
        self._hic_cache_max_bytes = 128 * 1024 * 1024

        # 2D fragment stores (pyvplot.FragmentStore, .frags.npz)
        self.allow_runtime_frag_load = (
            self.allow_runtime_model_load
            if allow_runtime_frag_load is None
            else bool(allow_runtime_frag_load)
        )
        self.frags_root: Path | None = (
            Path(frags_root).expanduser().resolve()
            if frags_root is not None
            else self.models_root
        )
        self._frag_lock = threading.RLock()
        self._frag_stores: dict[str, dict[str, Any]] = {}

        # Runtime DB switching & dataset mounting policy
        self.allow_runtime_db_switch = bool(allow_runtime_db_switch)
        self.db_root: Path | None = (
            Path(db_root).expanduser().resolve()
            if db_root is not None
            else None
        )

        # Latest viewport sequence number per browser client (stale-request skipping).
        self._view_lock = threading.Lock()
        self._view_latest: OrderedDict[str, int] = OrderedDict()

        # Separate process for slow genome-wide jobs (gscreen / gquantiles).
        self._catalog_version = 0
        self._pool: ProcessPoolExecutor | None = None
        self._closing = False
        self._pool_lock = threading.Lock()
        # One job per worker at a time, so the timeout measures a job and not the queue.
        # Replaced together with the pool.
        self._heavy_gate = threading.Lock()
        self.heavy_query_timeout = (
            float(heavy_query_timeout) if heavy_query_timeout and heavy_query_timeout > 0 else None
        )

        with self._lock:
            pm.CONFIG["multitasking"] = False
            pm.CONFIG["max_data_size"] = 50_000_000
            pm.gsetroot(self.db_path)
            for ds in self.datasets:
                pm.gdataset_load(ds)
            self.genome_name = self._read_genome_name()
            self._load_catalog_locked()

        self._pssms: dict[str, dict[str, Any]] = {}
        self._pssms.update(load_builtin_pssms())
        self._pssms.update(load_db_pssms(Path(self.db_path)))

        if initial_models:
            for alias, obj in initial_models.items():
                self.register_model_object(alias, obj)

        if initial_frag_stores:
            for alias, fpath in initial_frag_stores:
                self.load_fragment_store(fpath, alias=alias, check_policy=False)

        self._start_gene_index_build()

    def _load_catalog_locked(self) -> None:
        """(Re)read chromosomes, tracks, interval sets and annotation sets. Caller holds self._lock."""
        self.gdb_info = pm.gdb_info()

        # Prefer pm.gintervals_all() over gdb_info["chromosomes"]: chrom_sizes.txt can list
        # bare names (1, 2, X) while misha interval sets and gintervals() normalize them to
        # canonical names (chr1, chr2, chrX).
        all_iv = None
        try:
            all_iv = pm.gintervals_all()
        except Exception:
            all_iv = None

        chrom_records: list[dict[str, Any]] = []
        if all_iv is not None and len(all_iv) > 0:
            chrom_records = [
                {"chrom": str(r["chrom"]), "size": int(r["end"])}
                for _, r in all_iv.iterrows()
            ]
        else:
            chrom_df = self.gdb_info.get("chromosomes")
            if chrom_df is not None and len(chrom_df) > 0:
                for _, r in chrom_df.iterrows():
                    raw_c = str(r["chrom"])
                    size = int(r["size"])
                    try:
                        norm_df = pm.gintervals(raw_c, 0, min(1, size))
                        cname = str(norm_df["chrom"].iloc[0]) if len(norm_df) else raw_c
                    except Exception:
                        cname = raw_c
                    chrom_records.append({"chrom": cname, "size": size})
        sort_key = _make_chrom_sort_key([r["chrom"] for r in chrom_records])
        chrom_records.sort(key=lambda r: sort_key(r["chrom"]))
        self.chromosomes: list[dict[str, Any]] = chrom_records
        self.chrom_sizes: dict[str, int] = {r["chrom"]: r["size"] for r in chrom_records}

        aliases: dict[str, str] = {}
        for r in chrom_records:
            c = r["chrom"]
            aliases[c] = c
            aliases[c.lower()] = c
            if c.lower().startswith("chr"):
                bare = c[3:]
                aliases.setdefault(bare, c)
                aliases.setdefault(bare.lower(), c)
            else:
                pref = f"chr{c}"
                aliases.setdefault(pref, c)
                aliases.setdefault(pref.lower(), c)
        self._chrom_aliases: dict[str, str] = aliases

        self._track_names: list[str] = sorted(pm.gtrack_ls() or [])
        self._interval_names: list[str] = sorted(pm.gintervals_ls() or [])
        self._track_info_cache: dict[str, dict[str, Any]] = {}
        # Partial records (no size/format) for large DBs, kept apart so that
        # _get_track_info_locked still returns full info.
        self._track_header_cache: dict[str, dict[str, Any]] = {}
        if len(self._track_names) <= LARGE_DB_TRACK_LIMIT:
            for t in self._track_names:
                self._get_track_info_locked(t)
        else:
            self._track_header_cache = self._read_track_headers_locked(self._track_names)

        self.cytoband_set = self._find_interval_set(["cytoband", "intervs.global.cytoband"])
        self.exons_set = self._find_interval_set(
            ["exons", "intervs.global.exon", "intervs.global.exons"]
        )
        self.tss_set = self._find_interval_set(["tss", "intervs.global.tss"])
        self.utr5_set = self._find_interval_set(["utr5", "intervs.global.utr5"])
        self.utr3_set = self._find_interval_set(["utr3", "intervs.global.utr3"])
        self.gene_label_col: str = "geneSymbol"

    def _resolve_chrom_locked(self, chrom: str) -> str | None:
        if chrom in self.chrom_sizes:
            return chrom
        return self._chrom_aliases.get(chrom) or self._chrom_aliases.get(chrom.lower())

    def resolve_chrom(self, chrom: str) -> str | None:
        """Resolve a chromosome name (e.g. '1' or 'chr1') to the DB's canonical name."""
        with self._lock:
            return self._resolve_chrom_locked(chrom)

    def get_export_context(self) -> dict[str, Any]:
        """Return a locked snapshot of DB and gene-annotation metadata for export."""
        with self._lock:
            return {
                "db_path": self.db_path,
                "genome_name": self.genome_name,
                "exons_set": self.exons_set,
                "tss_set": self.tss_set,
                "gene_label_col": self.gene_label_col,
                "cytoband_set": self.cytoband_set,
            }

    def _next_runner_uid_locked(self) -> int:
        self._runner_seq += 1
        return self._runner_seq

    def _start_gene_index_build(self) -> None:
        with self._lock:
            has_source = bool(self.exons_set or self.tss_set)
        if has_source:
            threading.Thread(target=self._ensure_gene_index, daemon=True).start()

    # ------------------------------------------------------------------
    # Stale viewport request skipping
    # ------------------------------------------------------------------

    def note_view_request(self, client: str | None, seq: int | None) -> tuple[str, int] | None:
        """Record a viewport request on arrival. Returns a token for check_view()."""
        if not client or seq is None:
            return None
        client = client[:64]
        with self._view_lock:
            if seq > self._view_latest.get(client, -1):
                self._view_latest[client] = seq
            if client in self._view_latest:
                self._view_latest.move_to_end(client)
            while len(self._view_latest) > VIEW_CLIENT_LIMIT:
                self._view_latest.popitem(last=False)
        return (client, seq)

    def check_view(self, token: tuple[str, int] | None) -> None:
        """Raise StaleRequestError if a newer viewport request from this client arrived."""
        if token is None:
            return
        client, seq = token
        with self._view_lock:
            latest = self._view_latest.get(client)
        if latest is not None and seq < latest:
            raise StaleRequestError(f"Superseded viewport request (seq {seq} < {latest})")

    # ------------------------------------------------------------------
    # Worker process for heavy jobs
    # ------------------------------------------------------------------

    def _worker_ctx_locked(self) -> dict[str, Any]:
        return {
            "db_path": self.db_path,
            "datasets": list(self.datasets),
            "catalog_version": self._catalog_version,
            "vtracks": [dict(v) for v in self._user_vtracks.values()],
        }

    def _worker_ctx(self) -> dict[str, Any]:
        with self._lock:
            return self._worker_ctx_locked()

    def _get_pool(self) -> ProcessPoolExecutor:
        with self._pool_lock:
            if self._closing:
                raise RuntimeError("Engine is shutting down")
            if self._pool is None:
                self._pool = ProcessPoolExecutor(max_workers=1, mp_context=mp.get_context("spawn"))
            return self._pool

    def warm_worker(self) -> None:
        """Start the worker process and connect it to the DB in the background."""
        try:
            with self._lock:
                db_path = self.db_path
                datasets = list(self.datasets)
                catalog_version = self._catalog_version
                with self._pool_lock:
                    if self._closing:
                        return
                    if self._pool is None:
                        self._pool = ProcessPoolExecutor(max_workers=1, mp_context=mp.get_context("spawn"))
                    self._pool.submit(worker.warm, db_path, datasets, catalog_version)
        except Exception:
            pass

    def _run_heavy(self, fn, *args: Any, ctx: dict[str, Any] | None = None) -> Any:
        """Run a worker function in the worker process; fall back in-process only on pool start/submit failure.

        A job that exceeds ``heavy_query_timeout`` raises HeavyQueryTimeout and its worker
        process is killed, so later jobs get a fresh one. A second worker is deliberately not
        used: it would hold another copy of the pymisha state and memory, and killing one
        stuck process of a shared ProcessPoolExecutor breaks the whole pool.
        """
        if ctx is None:
            ctx = self._worker_ctx()
        timeout = self.heavy_query_timeout
        broken_crashes = 0
        failures = 0  # a crashed worker gets replaced once
        unavailable: Exception | None = None
        while failures < 2:
            with self._lock:
                if ctx["catalog_version"] != self._catalog_version:
                    raise StaleRequestError("Heavy query superseded by DB/dataset reload")
            gate = self._heavy_gate
            if not gate.acquire(timeout=-1 if timeout is None else timeout):
                raise HeavyQueryTimeout(
                    f"The heavy-query worker was still busy after {timeout:g} s; try again later."
                )
            try:
                if gate is not self._heavy_gate:
                    continue  # the pool was replaced while we waited
                pool: ProcessPoolExecutor | None = None
                # Starting / submitting to the pool: any failure here means the worker is
                # unusable (e.g. PermissionError where semaphores are disabled, or
                # "cannot schedule new futures after shutdown").
                try:
                    pool = self._get_pool()
                    future = pool.submit(fn, ctx, *args)
                    # Taken now because shutdown() drops the pool's process table.
                    procs = list((getattr(pool, "_processes", None) or {}).values())
                except (OSError, RuntimeError) as exc:
                    unavailable = exc
                    failures += 1
                    if pool is not None:
                        self._discard_pool(expected=pool)
                    with self._pool_lock:
                        if self._closing:
                            raise RuntimeError("Engine is shutting down")
                    continue
                # Waiting for the result: only BrokenProcessPool means the worker died.
                # CancelledError means a DB/dataset reload replaced this pool mid-flight.
                # Anything else (OSError, RuntimeError, ValueError...) was raised by the job
                # itself and must propagate unchanged rather than being retried.
                try:
                    try:
                        res = future.result(timeout=timeout)
                    except FuturesTimeoutError as exc:
                        if not future.done():
                            self._kill_pool(pool, procs)
                            raise HeavyQueryTimeout(
                                f"Heavy query exceeded the {timeout:g} s time limit and was stopped. "
                                "Restrict it to one chromosome or use a coarser iterator."
                            ) from exc
                        res = future.result()  # finished just now, or the job raised TimeoutError
                except CancelledError as exc:
                    raise StaleRequestError("Heavy query cancelled by DB/dataset reload") from exc
                except BrokenProcessPool as exc:
                    broken_crashes += 1
                    failures += 1
                    self._discard_pool(expected=pool)
                    if broken_crashes >= 2:
                        raise RuntimeError(
                            "Worker process crashed (possibly out of memory); "
                            "try narrowing the region or using a coarser iterator."
                        ) from exc
                    continue
                with self._lock:
                    if ctx["catalog_version"] != self._catalog_version:
                        raise StaleRequestError("Heavy query superseded by DB/dataset reload")
                return res
            finally:
                gate.release()
        # Do NOT run a crashing (e.g. OOM) query in-process under self._lock.
        if broken_crashes > 0:
            raise RuntimeError(
                "Worker process crashed (possibly out of memory); "
                "try narrowing the region or using a coarser iterator."
            )
        # Fallback: run in-process under self._lock with ctx=None so we reuse the main
        # process's existing gsetroot and vtracks instead of calling gsetroot again.
        log.warning(
            "Heavy-query worker unavailable (%s: %s); running %s in-process under the engine lock. "
            "Other requests are blocked until it finishes and no time limit applies.",
            type(unavailable).__name__,
            unavailable,
            getattr(fn, "__name__", "job"),
        )
        with self._lock:
            if ctx["catalog_version"] != self._catalog_version:
                raise StaleRequestError("Heavy query superseded by DB/dataset reload")
            return fn(None, *args)

    def _kill_pool(self, pool: ProcessPoolExecutor, procs: list[Any]) -> None:
        """Kill the worker process(es) of a stuck job and drop the pool."""
        for proc in procs:
            try:
                proc.kill()
                proc.join(timeout=5)
            except Exception:
                log.warning("Could not kill stuck heavy-query worker", exc_info=True)
        self._discard_pool(expected=pool)

    def _discard_pool(self, expected: ProcessPoolExecutor | None = None) -> None:
        with self._pool_lock:
            if expected is not None and self._pool is not expected:
                return
            pool, self._pool = self._pool, None
            self._heavy_gate = threading.Lock()
        if pool is not None:
            pool.shutdown(wait=False, cancel_futures=True)

    def shutdown(self) -> None:
        with self._pool_lock:
            self._closing = True
            pool, self._pool = self._pool, None
        if pool is not None:
            pool.shutdown(wait=False, cancel_futures=True)

    def _read_genome_name(self) -> str:
        info_file = Path(self.db_path) / "genome_info.yaml"
        if info_file.exists():
            try:
                data = yaml.safe_load(info_file.read_text()) or {}
                if isinstance(data, dict) and data.get("name"):
                    return str(data["name"])
            except Exception:
                pass
        return Path(self.db_path).name

    def _find_interval_set(self, candidates: list[str]) -> str | None:
        iv_set = set(self._interval_names)
        for c in candidates:
            if c in iv_set:
                return c
        return None

    def _read_track_headers_locked(self, tracks: list[str]) -> dict[str, dict[str, Any]]:
        """Classify many tracks cheaply; unrecognised ones are left out (listed as 'unknown')."""
        dirs: list[tuple[str, str]] = []
        for t in tracks:
            try:
                dirs.append((t, str(pm.gtrack_path(t))))
            except Exception:
                continue
        # Threads only do file I/O (latency-bound on network filesystems); no pymisha calls.
        with ThreadPoolExecutor(max_workers=TRACK_HEADER_THREADS) as pool:
            return {info["name"]: info for info in pool.map(_read_track_header_info, dirs) if info}

    def _get_track_info_locked(self, track: str) -> dict[str, Any]:
        cached = self._track_info_cache.get(track)
        if cached is not None:
            return cached
        raw = pm.gtrack_info(track) or {}
        attrs = raw.get("attributes") or {}
        clean_attrs = {
            str(k): str(v) for k, v in attrs.items() if v is not None
        } if isinstance(attrs, dict) else {}
        info = {
            "name": track,
            "type": str(raw.get("type", "unknown")),
            "dimensions": int(raw.get("dimensions", 1)),
            "bin_size": int(raw["bin_size"]) if raw.get("bin_size") is not None else None,
            "size_in_bytes": int(raw.get("size_in_bytes", 0)),
            "format": str(raw.get("format", "")),
            "description": clean_attrs.get("description", ""),
            "attributes": clean_attrs,
        }
        self._track_info_cache[track] = info
        return info

    def get_track_info(self, track: str) -> dict[str, Any]:
        with self._lock:
            return self._get_track_info_locked(track)

    def _reset_worker_pool_locked(self) -> None:
        """Drop the current worker process so the next job spawns against updated DB/datasets."""
        self._discard_pool()

    def reload_db(self) -> dict[str, Any]:
        """Refresh the whole catalog after tracks / interval sets changed on disk."""
        with self._lock:
            try:
                pm.gdb_reload()
                self._load_catalog_locked()
                self._pssms = {k: v for k, v in self._pssms.items() if v["source"] != "db"}
                self._pssms.update(load_db_pssms(Path(self.db_path)))
            finally:
                _clear_gvtrack_cache_safe()
                self._prune_dangling_user_vtracks_locked()
                self._bump_catalog_version_and_clear_caches_locked()
                self._reset_worker_pool_locked()
        # Gene index is invalidated instantaneously by _catalog_version mismatch.
        self._start_gene_index_build()
        return self.get_metadata()

    # ------------------------------------------------------------------
    # Runtime DB switching & dataset mounting
    # ------------------------------------------------------------------

    def get_db_capabilities(self) -> dict[str, Any]:
        with self._lock:
            return {
                "allow_runtime_db_switch": bool(self.allow_runtime_db_switch),
                "db_root": str(self.db_root) if self.db_root is not None else None,
                "db_path": self.db_path,
                "datasets": list(self.datasets),
            }

    def _validate_runtime_db_path(self, raw_path: str | Path, *, kind: str = "dir") -> Path:
        """Validate a directory for runtime DB discovery, dataset mounting, or root DB switching."""
        if not self.allow_runtime_db_switch:
            raise PermissionError(
                "Runtime DB switching and dataset mounting are disabled on non-loopback servers. "
                "Start misha-browser with --db-root DIR or --allow-db-switch."
            )
        if not raw_path or not str(raw_path).strip():
            raise ValueError(f"{kind.capitalize()} path cannot be empty.")
        p = Path(str(raw_path).strip()).expanduser().resolve()
        if self.db_root is not None:
            root_res = self.db_root.expanduser().resolve()
            try:
                p.relative_to(root_res)
            except ValueError as exc:
                raise PermissionError(
                    f"Path '{p}' is outside the configured --db-root ('{root_res}')."
                ) from exc
        if not p.exists():
            raise FileNotFoundError(f"Path does not exist: {p}")
        if not p.is_dir():
            raise ValueError(f"Path is not a directory: {p}")
        if kind == "db":
            if not ((p / "chrom_sizes.txt").is_file() or (p / "seq").is_dir()):
                raise ValueError(
                    f"Directory does not look like a Misha root DB (missing chrom_sizes.txt or seq/): {p}"
                )
        elif kind == "dataset":
            if not (
                (p / "tracks").is_dir()
                or (p / "intervals").is_dir()
                or (p / "chrom_sizes.txt").is_file()
            ):
                raise ValueError(
                    f"Directory does not look like a Misha dataset (missing tracks/, intervals/, or chrom_sizes.txt): {p}"
                )
        return p

    def _rebind_all_vtracks_locked(self) -> None:
        """Re-create all session user and model vtracks after a gsetroot/rebuild."""
        for vt_name, spec in list(self._user_vtracks.items()):
            try:
                pm.gvtrack_create(vt_name, src=spec.get("src"), **worker.vtrack_kwargs(spec))
            except Exception:
                del self._user_vtracks[vt_name]
        for vt_name, spec in list(self._model_vtracks.items()):
            mrec = self._models.get(spec.get("model_alias"))
            if mrec is None:
                del self._model_vtracks[vt_name]
                continue
            try:
                self._bind_model_vtrack_locked(
                    vt_name=vt_name,
                    rec=mrec,
                    head=spec["head"],
                    func=spec["func"],
                    stride=spec.get("stride") or mrec["stride"],
                    edit_id=spec.get("edit_id"),
                    anchor=spec.get("anchor"),
                    sshift=int(spec.get("sshift", 0)),
                    eshift=int(spec.get("eshift", 0)),
                )
            except Exception:
                del self._model_vtracks[vt_name]

    def _prune_dangling_user_vtracks_locked(self) -> None:
        """Remove session user vtracks whose source track or interval set no longer exists."""
        for vt_name, spec in list(self._user_vtracks.items()):
            src = spec.get("src")
            if not src:
                continue
            try:
                exists = bool(pm.gtrack_exists(src) or pm.gintervals_exists(src))
            except Exception:
                exists = False
            if not exists:
                try:
                    pm.gvtrack_rm(vt_name)
                except Exception:
                    pass
                del self._user_vtracks[vt_name]

    def _snapshot_catalog_locked(self) -> dict[str, Any]:
        return {
            "gdb_info": self.gdb_info,
            "chromosomes": self.chromosomes,
            "chrom_sizes": self.chrom_sizes,
            "_chrom_aliases": self._chrom_aliases,
            "_track_names": self._track_names,
            "_track_info_cache": self._track_info_cache,
            "_track_header_cache": self._track_header_cache,
            "_interval_names": self._interval_names,
            "exons_set": self.exons_set,
            "tss_set": self.tss_set,
            "utr5_set": self.utr5_set,
            "utr3_set": self.utr3_set,
            "cytoband_set": self.cytoband_set,
            "gene_label_col": self.gene_label_col,
        }

    def _restore_catalog_snapshot_locked(self, snap: dict[str, Any]) -> None:
        self.gdb_info = snap["gdb_info"]
        self.chromosomes = snap["chromosomes"]
        self.chrom_sizes = snap["chrom_sizes"]
        self._chrom_aliases = snap["_chrom_aliases"]
        self._track_names = snap["_track_names"]
        self._track_info_cache = snap["_track_info_cache"]
        self._track_header_cache = snap["_track_header_cache"]
        self._interval_names = snap["_interval_names"]
        self.exons_set = snap["exons_set"]
        self.tss_set = snap["tss_set"]
        self.utr5_set = snap["utr5_set"]
        self.utr3_set = snap["utr3_set"]
        self.cytoband_set = snap["cytoband_set"]
        self.gene_label_col = snap["gene_label_col"]

    def _clear_catalog_caches(self) -> None:
        with self._cache_lock:
            self._iv_cache.clear()
            self._iv_columns_cache.clear()
            self._gene_chrom_cache.clear()
            self._cytoband_cache.clear()

    def _bump_catalog_version_and_clear_caches_locked(self) -> None:
        """Atomically advance _catalog_version and clear catalog caches. Caller holds self._lock."""
        with self._cache_lock:
            self._catalog_version += 1
            self._iv_cache.clear()
            self._iv_columns_cache.clear()
            self._gene_chrom_cache.clear()
            self._cytoband_cache.clear()

    def _refresh_gene_index_async(self) -> None:
        # Invalidation happens via _catalog_version != _gene_index_version under self._lock.
        self._start_gene_index_build()

    def discover_dbs_in_dir(self, raw_path: str | Path) -> dict[str, Any]:
        """Scan a directory and its immediate subdirectories for Misha root DBs and datasets."""
        target = self._validate_runtime_db_path(raw_path, kind="dir")
        root_res = self.db_root.expanduser().resolve() if self.db_root is not None else None

        candidates: list[Path] = [target]
        try:
            subdirs = sorted(target.iterdir(), key=lambda x: x.name.lower())
        except OSError:
            subdirs = []
        for entry in subdirs:
            if entry.name.startswith("."):
                continue
            try:
                if not entry.is_dir():
                    continue
                res = entry.resolve()
            except OSError:
                continue
            if root_res is not None:
                try:
                    res.relative_to(root_res)
                except ValueError:
                    continue
            candidates.append(res)

        with self._lock:
            cur_db = self.db_path
            cur_datasets = set(self.datasets)

        seen: set[str] = set()
        databases: list[dict[str, Any]] = []
        datasets: list[dict[str, Any]] = []
        for cand in candidates:
            cstr = str(cand)
            if cstr in seen:
                continue
            seen.add(cstr)
            has_chrom_sizes = (cand / "chrom_sizes.txt").is_file()
            has_seq = (cand / "seq").is_dir()
            has_tracks = (cand / "tracks").is_dir()
            has_intervals = (cand / "intervals").is_dir()
            if has_chrom_sizes or has_seq:
                databases.append(
                    {
                        "name": cand.name,
                        "path": cstr,
                        "has_tracks": has_tracks,
                        "has_intervals": has_intervals,
                        "has_seq": has_seq,
                        "is_current": cstr == cur_db,
                    }
                )
            if has_tracks or has_intervals:
                datasets.append(
                    {
                        "name": cand.name,
                        "path": cstr,
                        "has_tracks": has_tracks,
                        "has_intervals": has_intervals,
                        "is_root_db": has_chrom_sizes or has_seq,
                        "is_current_root": cstr == cur_db,
                        "is_mounted": cstr in cur_datasets,
                    }
                )

        return {
            "path": str(target),
            "databases": databases,
            "datasets": datasets,
            "db_caps": self.get_db_capabilities(),
        }

    def load_dataset(self, raw_path: str | Path) -> dict[str, Any]:
        """Mount an additional same-genome Misha dataset without disturbing session state."""
        resolved = self._validate_runtime_db_path(raw_path, kind="dataset")
        resolved_str = str(resolved)
        already_loaded = False

        with self._lock:
            if resolved_str == self.db_path:
                raise ValueError(f"Directory is already the active root DB: {resolved_str}")
            if resolved_str in self.datasets:
                already_loaded = True
            else:
                prev_datasets = list(self.datasets)
                prev_snap = self._snapshot_catalog_locked()
                try:
                    pm.gdataset_load(resolved_str)
                except Exception as exc:
                    raise ValueError(f"Failed to load dataset '{resolved_str}': {exc}") from exc
                try:
                    self._load_catalog_locked()
                except Exception as exc:
                    rollback_errors: list[str] = []
                    unloaded = False
                    if hasattr(pm, "gdataset_unload"):
                        try:
                            pm.gdataset_unload(resolved_str)
                            unloaded = True
                        except Exception as rb_exc:
                            rollback_errors.append(f"gdataset_unload failed: {rb_exc}")
                    if not unloaded:
                        root_ok = False
                        try:
                            pm.gsetroot(self.db_path)
                            root_ok = True
                        except Exception as rb_exc:
                            rollback_errors.append(f"gsetroot rollback failed: {rb_exc}")
                        if root_ok:
                            restored: list[str] = []
                            for ds in prev_datasets:
                                try:
                                    pm.gdataset_load(ds)
                                    restored.append(ds)
                                except Exception as ds_exc:
                                    rollback_errors.append(f"failed to remount '{ds}': {ds_exc}")
                            self.datasets = restored
                            try:
                                self._load_catalog_locked()
                            except Exception as cat_exc:
                                rollback_errors.append(f"catalog reload failed: {cat_exc}")
                                self._restore_catalog_snapshot_locked(prev_snap)
                            if restored != prev_datasets:
                                self._prune_dangling_user_vtracks_locked()
                            self._rebind_all_vtracks_locked()
                        else:
                            self._restore_catalog_snapshot_locked(prev_snap)
                    else:
                        try:
                            self._load_catalog_locked()
                        except Exception as cat_exc:
                            rollback_errors.append(f"catalog reload failed: {cat_exc}")
                            self._restore_catalog_snapshot_locked(prev_snap)
                    _clear_gvtrack_cache_safe()
                    self._bump_catalog_version_and_clear_caches_locked()
                    self._reset_worker_pool_locked()
                    rb_note = (
                        f" (rollback issues: {'; '.join(rollback_errors)})"
                        if rollback_errors
                        else ""
                    )
                    raise ValueError(
                        f"Failed to refresh catalog after loading dataset '{resolved_str}': {exc}{rb_note}"
                    ) from exc

                self.datasets.append(resolved_str)
                _clear_gvtrack_cache_safe()
                self._bump_catalog_version_and_clear_caches_locked()
                self._reset_worker_pool_locked()

        if not already_loaded:
            self._refresh_gene_index_async()
            self.warm_worker()

        meta = self.get_metadata()
        meta["loaded_dataset"] = resolved_str
        meta["already_loaded"] = already_loaded
        return meta

    def unload_dataset(self, raw_path: str | Path) -> dict[str, Any]:
        """Unmount a currently mounted Misha dataset and refresh catalog/worker."""
        if not self.allow_runtime_db_switch:
            raise PermissionError(
                "Runtime DB switching and dataset mounting are disabled on non-loopback servers. "
                "Start misha-browser with --db-root DIR or --allow-db-switch."
            )
        if not raw_path or not str(raw_path).strip():
            raise ValueError("Dataset path cannot be empty.")
        resolved_path = Path(str(raw_path).strip()).expanduser().resolve()
        if self.db_root is not None:
            root_res = self.db_root.expanduser().resolve()
            try:
                resolved_path.relative_to(root_res)
            except ValueError as exc:
                raise PermissionError(
                    f"Path '{resolved_path}' is outside the configured --db-root ('{root_res}')."
                ) from exc
        resolved_str = str(resolved_path)

        with self._lock:
            if resolved_str not in self.datasets:
                raise ValueError(f"Dataset is not currently mounted: {resolved_str}")
            remaining = [d for d in self.datasets if d != resolved_str]

            need_rebuild = not hasattr(pm, "gdataset_unload")
            if not need_rebuild:
                try:
                    pm.gdataset_unload(resolved_str)
                except Exception:
                    need_rebuild = True

            if need_rebuild:
                loaded_remaining: list[str] = []
                remount_errors: list[str] = []
                gsetroot_ok = False
                rebuild_err: Exception | None = None
                try:
                    pm.gsetroot(self.db_path)
                    gsetroot_ok = True
                    for ds in remaining:
                        try:
                            pm.gdataset_load(ds)
                            loaded_remaining.append(ds)
                        except Exception as ds_exc:
                            remount_errors.append(f"{ds}: {ds_exc}")
                except Exception as exc:
                    rebuild_err = exc
                finally:
                    if gsetroot_ok:
                        self.datasets = loaded_remaining
                    _clear_gvtrack_cache_safe()
                    try:
                        self._load_catalog_locked()
                    except Exception:
                        pass
                    if gsetroot_ok:
                        self._prune_dangling_user_vtracks_locked()
                        self._rebind_all_vtracks_locked()
                    self._bump_catalog_version_and_clear_caches_locked()
                    self._reset_worker_pool_locked()
                if rebuild_err is not None:
                    raise ValueError(
                        f"Failed to rebuild DB root '{self.db_path}' while unloading dataset '{resolved_str}': {rebuild_err}"
                    ) from rebuild_err
                if remount_errors:
                    raise ValueError(
                        f"Unloaded '{resolved_str}', but failed to remount dataset(s): {'; '.join(remount_errors)}"
                    )
            else:
                self.datasets = remaining
                try:
                    self._load_catalog_locked()
                finally:
                    _clear_gvtrack_cache_safe()
                    self._prune_dangling_user_vtracks_locked()
                    self._bump_catalog_version_and_clear_caches_locked()
                    self._reset_worker_pool_locked()

        self._refresh_gene_index_async()
        self.warm_worker()
        meta = self.get_metadata()
        meta["unloaded_dataset"] = resolved_str
        return meta

    def switch_db(
        self,
        raw_db_path: str | Path,
        raw_datasets: list[str] | None = None,
    ) -> dict[str, Any]:
        """Atomically switch the active Misha root DB (with rollback on failure)."""
        new_db = str(self._validate_runtime_db_path(raw_db_path, kind="db"))
        new_datasets: list[str] = []
        for ds in (raw_datasets or []):
            ds_s = str(ds).strip()
            if not ds_s:
                continue
            ds_res = str(self._validate_runtime_db_path(ds_s, kind="dataset"))
            if ds_res != new_db and ds_res not in new_datasets:
                new_datasets.append(ds_res)

        had_models = False
        with self._lock:
            prev_db = self.db_path
            prev_datasets = list(self.datasets)
            prev_genome = self.genome_name
            prev_snap = self._snapshot_catalog_locked()

            try:
                pm.gsetroot(new_db)
                for ds in new_datasets:
                    pm.gdataset_load(ds)
                _clear_gvtrack_cache_safe()
                self.db_path = new_db
                self.datasets = new_datasets
                self.genome_name = self._read_genome_name()
                self._load_catalog_locked()
            except Exception as exc:
                root_ok = False
                root_err: Exception | None = None
                try:
                    pm.gsetroot(prev_db)
                    root_ok = True
                except Exception as rb_exc:
                    root_err = rb_exc

                if root_ok:
                    self.db_path = prev_db
                    self.genome_name = prev_genome
                    _clear_gvtrack_cache_safe()
                    restored_datasets: list[str] = []
                    for pds in prev_datasets:
                        try:
                            pm.gdataset_load(pds)
                            restored_datasets.append(pds)
                        except Exception:
                            pass
                    self.datasets = restored_datasets
                    catalog_ok = False
                    try:
                        self._load_catalog_locked()
                        catalog_ok = True
                        # Same DB, caches may stay warm: keep the label already resolved for it.
                        self.gene_label_col = prev_snap["gene_label_col"]
                    except Exception:
                        self._restore_catalog_snapshot_locked(prev_snap)
                    if restored_datasets != prev_datasets:
                        self._prune_dangling_user_vtracks_locked()
                        self._bump_catalog_version_and_clear_caches_locked()
                        self._reset_worker_pool_locked()
                    elif not catalog_ok:
                        self._bump_catalog_version_and_clear_caches_locked()
                        self._reset_worker_pool_locked()
                    self._rebind_all_vtracks_locked()
                    raise ValueError(f"Failed to switch DB to '{new_db}': {exc}") from exc

                # Rollback gsetroot(prev_db) failed: do not restore prev_db's catalog
                # snapshot while pymisha's active root may still point at new_db.
                _clear_gvtrack_cache_safe()
                self._bump_catalog_version_and_clear_caches_locked()
                self._reset_worker_pool_locked()
                raise ValueError(
                    f"Failed to switch DB to '{new_db}': {exc}. "
                    f"Rollback to '{prev_db}' also failed ({root_err}); database state may be degraded."
                ) from exc

            # Remove old vtracks in pymisha (safe if gsetroot already cleared them).
            for vt_name in list(self._user_vtracks):
                try:
                    pm.gvtrack_rm(vt_name)
                except Exception:
                    pass
            for vt_name in list(self._model_vtracks):
                try:
                    pm.gvtrack_rm(vt_name)
                except Exception:
                    pass

            had_models = bool(self._models)
            self._user_vtracks.clear()
            self._models.clear()
            self._model_vtracks.clear()
            self._seq_edits.clear()
            self._clear_vplot_2d_cache_locked(None)
            self._clear_hic_cache_locked(None)
            self._bump_catalog_version_and_clear_caches_locked()

            if new_db != prev_db:
                with self._frag_lock:
                    self._frag_stores.clear()

            self._pssms = {k: v for k, v in self._pssms.items() if v["source"] != "db"}
            self._pssms.update(load_db_pssms(Path(self.db_path)))

            self._reset_worker_pool_locked()

        if had_models:
            gc.collect()
            try:
                import torch

                if torch.cuda.is_available():
                    torch.cuda.empty_cache()
                elif hasattr(torch, "mps") and hasattr(torch.backends, "mps") and torch.backends.mps.is_available():
                    torch.mps.empty_cache()
            except Exception:
                pass

        self._refresh_gene_index_async()
        self.warm_worker()
        return self.get_metadata()

    def get_metadata(self) -> dict[str, Any]:
        with self._lock:
            # First: picking the default locus loads genes, which resolves gene_label_col.
            default_locus = self._suggest_default_locus()
            tracks = []
            tracks_2d = []
            for t in self._track_names:
                info = self._track_info_cache.get(t) or self._track_header_cache.get(t)
                if info is not None:
                    if info["dimensions"] == 2:
                        tracks_2d.append(
                            {
                                "name": t,
                                "type": info["type"],
                                "dimensions": 2,
                                "description": info["description"],
                                "attributes": info["attributes"],
                            }
                        )
                        continue
                    if info["dimensions"] != 1:
                        continue
                    tracks.append(
                        {
                            "name": t,
                            "type": info["type"],
                            "bin_size": info["bin_size"],
                            "description": info["description"],
                            "attributes": info["attributes"],
                        }
                    )
                else:
                    tracks.append({"name": t, "type": "unknown"})

            return {
                "genome": self.genome_name,
                "db_path": self.db_path,
                "datasets": list(self.datasets),
                "db_caps": self.get_db_capabilities(),
                "format": self.gdb_info.get("format", ""),
                "genome_size": int(self.gdb_info.get("genome_size", 0)),
                "chromosomes": [dict(c) for c in self.chromosomes],
                "tracks": tracks,
                "tracks_2d": tracks_2d,
                "intervals": list(self._interval_names),
                "has_cytoband": self.cytoband_set is not None,
                "has_genes": self.exons_set is not None,
                "gene_sets": {
                    "exons": self.exons_set,
                    "tss": self.tss_set,
                    "utr5": self.utr5_set,
                    "utr3": self.utr3_set,
                    "label_field": self.gene_label_col,
                },
                "vtracks": [dict(v) for v in self._user_vtracks.values()],
                "model_vtracks": [dict(v) for v in self._model_vtracks.values()],
                "models": [
                    serialize_model_record(rec, self._model_vtracks, self.max_model_windows)
                    for rec in self._models.values()
                ],
                "seq_edits": [serialize_sequence_edit(e) for e in self._seq_edits.values()],
                "ml": self.get_ml_capabilities(),
                "fragments": self.list_fragment_stores(),
                "fragment_caps": self.get_fragment_capabilities(),
                "pssms": [serialize_pssm(p) for p in self._pssms.values()],
                "default_locus": default_locus,
            }

    def _suggest_default_locus(self) -> dict[str, Any]:
        default_chrom = self.chromosomes[0]["chrom"] if self.chromosomes else "chr1"
        default_size = self.chrom_sizes.get(default_chrom, 100_000)
        # If genes/tss exist, center nicely around a well-known early gene on chr1 (e.g. Xkr4 or first gene)
        if self.exons_set and default_chrom in self.chrom_sizes:
            try:
                genes = self._load_genes_for_chrom(default_chrom)
                if genes["records"]:
                    # Pick the first multi-exon gene with a real symbol if available
                    pick = next(
                        (g for g in genes["records"] if len(g["exons"]) >= 2 and not _PREDICTED_GENE_RE.search(g["geneName"])),
                        genes["records"][0],
                    )
                    pad = max(5_000, (pick["end"] - pick["start"]) // 4)
                    s = max(0, pick["start"] - pad)
                    e = min(default_size, pick["end"] + pad)
                    return {"chrom": default_chrom, "start": int(s), "end": int(e)}
            except Exception:
                pass
        start = min(3_600_000, max(0, default_size // 4))
        end = min(default_size, start + 50_000)
        return {"chrom": default_chrom, "start": int(start), "end": int(end)}

    def clamp_region(self, chrom: str, start: int, end: int) -> tuple[str, int, int]:
        with self._lock:
            resolved = self._resolve_chrom_locked(chrom)
            if resolved is None:
                raise ValueError(f"Unknown chromosome: {chrom}")
            chrom = resolved
            chrom_len = self.chrom_sizes[chrom]
        if chrom_len <= 0:
            return chrom, 0, 0
        s = max(0, min(int(start), chrom_len - 1))
        e = max(s + 1, min(int(end), chrom_len))
        if e - s < 10 and chrom_len >= 10:
            mid = (s + e) // 2
            s = max(0, mid - 5)
            e = min(chrom_len, s + 10)
            s = max(0, e - 10)
        return chrom, s, e

    # ------------------------------------------------------------------
    # Virtual tracks (user-managed)
    # ------------------------------------------------------------------

    def list_vtracks(self) -> list[dict[str, Any]]:
        with self._lock:
            return [dict(v) for v in self._user_vtracks.values()]

    def create_vtrack(
        self,
        name: str,
        src: str | None = None,
        func: str = "avg",
        sshift: int = 0,
        eshift: int = 0,
        params: Any = None,
        kmer: str | None = None,
        strand: int | None = None,
    ) -> dict[str, Any]:
        name = name.strip()
        if not re.match(r"^[A-Za-z_][A-Za-z0-9_]*(?:\.[A-Za-z0-9_]+)*$", name):
            raise ValueError(
                "Virtual track name must start with a letter or underscore and contain only letters, digits, underscores, or single dots."
            )
        if name.startswith("_mb_"):
            raise ValueError("Names starting with '_mb_' are reserved for internal browser vtracks.")
        if func not in VALID_FUNCS:
            raise ValueError(f"Unsupported vtrack func '{func}'.")

        is_kmer = func in ("kmer.frac", "kmer.count")
        clean_src: str | None = None if is_kmer else (src.strip() if isinstance(src, str) and src.strip() else None)
        clean_kmer: str | None = None

        if is_kmer:
            clean_kmer = re.sub(r"\s+", "", (kmer or "").upper())
            if not clean_kmer or not re.match(r"^[ACGT]+$", clean_kmer):
                raise ValueError("k-mer must be a non-empty DNA string containing only A, C, G, T (e.g. 'CG', 'GATC').")
        elif clean_src is None:
            raise ValueError(f"Source track or interval set is required for func='{func}'.")

        with self._lock:
            if pm.gtrack_exists(name) or pm.gintervals_exists(name):
                raise ValueError(
                    f"Name '{name}' collides with an existing track or interval set in the DB."
                )
            if name in self._model_vtracks:
                raise ValueError(
                    f"Name '{name}' is already used by an active ML model virtual track."
                )
            kwargs: dict[str, Any] = {"func": func}
            if is_kmer:
                kwargs["kmer"] = clean_kmer
                if strand is not None:
                    kwargs["strand"] = int(strand)
            elif params is not None and params != "":
                kwargs["params"] = params
            if sshift:
                kwargs["sshift"] = int(sshift)
            if eshift:
                kwargs["eshift"] = int(eshift)
            # A5: gvtrack_create overwrites cleanly; no defensive gvtrack_rm needed.
            pm.gvtrack_create(name, src=clean_src, **kwargs)
            spec = {
                "name": name,
                "src": clean_src,
                "func": func,
                "sshift": int(sshift),
                "eshift": int(eshift),
                "params": params if not is_kmer else None,
                "kmer": clean_kmer,
                "strand": int(strand) if (is_kmer and strand is not None) else None,
            }
            self._user_vtracks[name] = spec
            return dict(spec)

    def delete_vtrack(self, name: str) -> bool:
        with self._lock:
            if name in self._user_vtracks:
                try:
                    pm.gvtrack_rm(name)
                except Exception:
                    pass
                del self._user_vtracks[name]
                return True
            if name in self._model_vtracks:
                try:
                    pm.gvtrack_rm(name)
                except Exception:
                    pass
                del self._model_vtracks[name]
                return True
            return False

    # ------------------------------------------------------------------
    # ML model virtual tracks & in-silico sequence edits (pymisha >= 0.31)
    # ------------------------------------------------------------------

    def get_ml_capabilities(self) -> dict[str, Any]:
        return get_ml_capabilities(
            pymisha_nn_dir=self.pymisha_nn_dir,
            cuthead_pkg_dir=self.cuthead_pkg_dir,
            allow_runtime_load=self.allow_runtime_model_load,
            models_root=str(self.models_root) if self.models_root is not None else None,
            max_model_windows=self.max_model_windows,
            default_batch_size=self.default_model_batch_size,
            genome_name=self.genome_name,
            chrom_sizes=self.chrom_sizes,
        )

    def set_max_model_windows(self, max_windows: int) -> int:
        n = max(1, min(4096, int(max_windows)))
        with self._lock:
            self.max_model_windows = n
        return n

    def list_models(self) -> list[dict[str, Any]]:
        with self._lock:
            return [
                serialize_model_record(rec, self._model_vtracks, self.max_model_windows)
                for rec in self._models.values()
            ]

    def list_model_vtracks(self) -> list[dict[str, Any]]:
        with self._lock:
            return [dict(v) for v in self._model_vtracks.values()]

    def list_seq_edits(self) -> list[dict[str, Any]]:
        with self._lock:
            return [serialize_sequence_edit(e) for e in self._seq_edits.values()]

    def _drop_model_caches_locked(self, alias: str | None = None) -> None:
        """Forget every cached prediction of one model alias (or of all of them)."""
        self._clear_vplot_2d_cache_locked(alias)
        self._clear_hic_cache_locked(alias)

    def _clear_alias_vtracks_locked(self, alias: str) -> None:
        for vt_name in [k for k, v in self._model_vtracks.items() if v.get("model_alias") == alias]:
            try:
                pm.gvtrack_rm(vt_name)
            except Exception:
                pass
            del self._model_vtracks[vt_name]

    def register_model_object(
        self,
        alias: str,
        model_obj: Any,
        *,
        adapter: str = "custom",
        path: str | None = None,
        stride: int | None = None,
    ) -> dict[str, Any]:
        """Register an already-instantiated pymisha model object or ModelRunner."""
        if not pymisha_supports_models():
            raise RuntimeError(
                f"Model virtual tracks require pymisha >= 0.31.0 (installed: {getattr(pm, '__version__', 'unknown')})."
            )
        if adapter == "custom" and (
            type(model_obj).__name__ == "AlphaGenomeRunner"
            or (hasattr(model_obj, "catalog") and hasattr(model_obj, "organism_index"))
        ):
            adapter = "alphagenome"
        rec = build_model_record(
            alias=alias,
            adapter=adapter,
            runner=model_obj,
            path=path or getattr(model_obj, "checkpoint_path", None),
            stride=stride,
        )
        with self._lock:
            replaced = rec["alias"] in self._models
            self._clear_alias_vtracks_locked(rec["alias"])
            if replaced:
                self._drop_model_caches_locked(rec["alias"])
                _clear_gvtrack_cache_safe()
            rec["_runner_uid"] = self._next_runner_uid_locked()
            self._models[rec["alias"]] = rec
            return serialize_model_record(rec, self._model_vtracks, self.max_model_windows)

    def discover_models_in_dir(self, path: str, *, from_cli: bool = False) -> dict[str, Any]:
        """Scan a directory for CutHeadV4 run subdirectories and Cherimoya `.torch` checkpoints."""
        p = validate_checkpoint_path(
            path,
            allow_runtime_load=self.allow_runtime_model_load,
            models_root=self.models_root,
            from_cli=from_cli,
        )
        if not p.is_dir():
            raise ValueError(f"Expected a directory to scan, got file: {p}")

        root_res = self.models_root.expanduser().resolve() if (not from_cli and self.models_root is not None) else None

        def _within_root(cand_path: Path) -> bool:
            if root_res is None:
                return True
            try:
                cand_path.resolve().relative_to(root_res)
                return True
            except (OSError, ValueError):
                return False

        cuthead_runs: dict[str, str] = {}
        try:
            raw_runs = discover_cuthead_directory(p, pymisha_nn_dir=self.pymisha_nn_dir)
            for name, ckpt in raw_runs.items():
                if _within_root(Path(ckpt)):
                    cuthead_runs[name] = ckpt
        except Exception:
            # Pure filesystem fallback when pymisha_nn / torch isn't installed yet
            for entry in sorted(p.iterdir()):
                if entry.name.startswith(".") or not entry.is_dir() or not _within_root(entry):
                    continue
                for cand in (
                    entry / "model" / f"{entry.name}.best.pt",
                    entry / "model" / "best.pt",
                    entry / f"{entry.name}.best.pt",
                    entry / "best.pt",
                ):
                    if cand.is_file() and _within_root(cand):
                        cuthead_runs[entry.name] = str(cand)
                        break
                else:
                    mdir = entry / "model"
                    if mdir.is_dir() and _within_root(mdir):
                        pts = [pt for pt in sorted(mdir.glob("*.best.pt")) if _within_root(pt)]
                        if len(pts) == 1:
                            cuthead_runs[entry.name] = str(pts[0])

        cherimoya_files: dict[str, str] = {}
        for f in sorted(p.glob("*.torch")):
            if f.is_file() and _within_root(f):
                cherimoya_files[f.stem] = str(f)
        for sub in sorted(p.iterdir()):
            if sub.is_dir() and not sub.name.startswith(".") and _within_root(sub):
                for f in sorted(sub.glob("*.torch")):
                    if f.is_file() and _within_root(f) and f.stem not in cherimoya_files:
                        cherimoya_files[f.stem] = str(f)

        alphagenome_files: dict[str, str] = {}
        for f in sorted(p.glob("*.safetensors")):
            if f.is_file() and _within_root(f):
                alphagenome_files[f.stem] = str(f)
        for sub in sorted(p.iterdir()):
            if sub.is_dir() and not sub.name.startswith(".") and _within_root(sub):
                for f in sorted(sub.glob("*.safetensors")):
                    if f.is_file() and _within_root(f) and f.stem not in alphagenome_files:
                        alphagenome_files[f.stem] = str(f)

        return {
            "path": str(p),
            "cuthead_runs": [
                {"name": name, "alias": sanitize_alias(name), "path": ckpt}
                for name, ckpt in cuthead_runs.items()
            ],
            "cherimoya_checkpoints": [
                {"name": name, "alias": sanitize_alias(name), "path": ckpt}
                for name, ckpt in cherimoya_files.items()
            ],
            "alphagenome_weights": [
                {"name": name, "alias": sanitize_alias(f"ag_{name}"), "path": ckpt}
                for name, ckpt in alphagenome_files.items()
            ],
        }

    def load_model(
        self,
        *,
        adapter: str,
        path: str,
        alias: str | None = None,
        cond: int | str = 0,
        bias_center: str | float | None = None,
        track_idx: int = 0,
        group_idx: int | None = None,
        in_window: int | None = None,
        out_window: int | None = None,
        out_span: int | None = None,
        organism: str | None = None,
        resolution: int | None = None,
        metadata_path: str | None = None,
        max_windows: int | None = None,
        rc_average: bool | None = None,
        device: str | None = None,
        amp_dtype: str | None = None,
        batch_size: int | None = None,
        stride: int | None = None,
        names: list[str] | None = None,
        allow_unsafe_pickle: bool | None = None,
        from_cli: bool = False,
    ) -> list[dict[str, Any]]:
        """Load one or more ML checkpoints (CutHeadV4, Cherimoya, or AlphaGenome)."""
        if not pymisha_supports_models():
            raise RuntimeError(
                f"Model virtual tracks require pymisha >= 0.31.0 (installed: {getattr(pm, '__version__', 'unknown')})."
            )
        p = validate_checkpoint_path(
            path,
            allow_runtime_load=self.allow_runtime_model_load,
            models_root=self.models_root,
            from_cli=from_cli,
        )
        eff_dev = device or self.default_model_device
        eff_amp = self.default_model_amp if amp_dtype is None else amp_dtype
        eff_bs = int(batch_size) if batch_size is not None else self.default_model_batch_size
        if from_cli:
            eff_unsafe = bool(self.allow_unsafe_pickle if allow_unsafe_pickle is None else allow_unsafe_pickle)
        else:
            eff_unsafe = bool(self.allow_unsafe_pickle and allow_unsafe_pickle)

        adapter_l = str(adapter or "cuthead").strip().lower()
        eff_rc = (False if adapter_l == "alphagenome" else True) if rc_average is None else bool(rc_average)
        loaded_records: list[dict[str, Any]] = []

        if adapter_l == "cuthead_runs" or (
            adapter_l == "cuthead"
            and p.is_dir()
            and not (p / "best.pt").is_file()
            and not list(p.glob("*.best.pt"))
            and not (p / "model").is_dir()
        ):
            runs = discover_cuthead_directory(p, pymisha_nn_dir=self.pymisha_nn_dir)
            selected = list(runs.keys())
            if names:
                missing = [n for n in names if n not in runs]
                if missing:
                    raise ValueError(f"Requested run(s) not found in {p}: {missing}")
                selected = list(names)
            seen_aliases: dict[str, str] = {}
            for run_name in selected:
                run_alias = sanitize_alias(run_name)
                if run_alias in seen_aliases:
                    raise ValueError(
                        f"Runs '{seen_aliases[run_alias]}' and '{run_name}' sanitize to the same alias '{run_alias}'."
                    )
                seen_aliases[run_alias] = run_name
            for run_name in selected:
                run_ckpt = validate_checkpoint_path(
                    runs[run_name],
                    allow_runtime_load=self.allow_runtime_model_load,
                    models_root=self.models_root,
                    from_cli=from_cli,
                )
                rec = load_cuthead_record(
                    run_ckpt,
                    alias=sanitize_alias(run_name),
                    cond=cond,
                    bias_center=bias_center,
                    rc_average=eff_rc,
                    device=eff_dev,
                    amp_dtype=eff_amp,
                    batch_size=eff_bs,
                    stride=stride,
                    pymisha_nn_dir=self.pymisha_nn_dir,
                    cuthead_pkg_dir=self.cuthead_pkg_dir,
                    allow_runtime_load=self.allow_runtime_model_load,
                    models_root=self.models_root,
                    from_cli=from_cli,
                )
                loaded_records.append(rec)
        elif adapter_l == "cuthead":
            rec = load_cuthead_record(
                p,
                alias=alias,
                cond=cond,
                bias_center=bias_center,
                rc_average=eff_rc,
                device=eff_dev,
                amp_dtype=eff_amp,
                batch_size=eff_bs,
                stride=stride,
                pymisha_nn_dir=self.pymisha_nn_dir,
                cuthead_pkg_dir=self.cuthead_pkg_dir,
                allow_runtime_load=self.allow_runtime_model_load,
                models_root=self.models_root,
                from_cli=from_cli,
            )
            loaded_records.append(rec)
        elif adapter_l == "cherimoya":
            rec = load_cherimoya_record(
                p,
                alias=alias,
                in_window=2114 if in_window is None else int(in_window),
                out_window=1000 if out_window is None else int(out_window),
                track_idx=track_idx,
                group_idx=group_idx,
                rc_average=eff_rc,
                device=eff_dev,
                amp_dtype=eff_amp,
                batch_size=eff_bs,
                stride=stride,
                allow_unsafe_pickle=eff_unsafe,
                pymisha_nn_dir=self.pymisha_nn_dir,
            )
            loaded_records.append(rec)
        elif adapter_l == "alphagenome":
            req_org = str(organism or "auto").strip().lower()
            eff_org = (
                infer_organism_from_genome(self.genome_name, self.chrom_sizes)
                if req_org in ("", "auto")
                else req_org
            )
            rec = load_alphagenome_record(
                p,
                alias=alias,
                organism=eff_org,
                in_window=131_072 if in_window is None else int(in_window),
                out_span=out_span,
                resolution=1 if resolution is None else int(resolution),
                metadata_path=metadata_path,
                rc_average=eff_rc,
                device=eff_dev,
                amp_dtype=eff_amp,
                # Leave batch_size=None when unset so AlphaGenome picks its VRAM-safe default.
                batch_size=None if batch_size is None else int(batch_size),
                stride=stride,
                max_windows=max_windows,
                pymisha_nn_dir=self.pymisha_nn_dir,
                allow_runtime_load=self.allow_runtime_model_load,
                models_root=self.models_root,
                from_cli=from_cli,
            )
            loaded_records.append(rec)
        else:
            raise ValueError(
                f"Unsupported model adapter '{adapter}'. "
                "Supported: 'cuthead', 'cuthead_runs', 'cherimoya', 'alphagenome'."
            )

        out: list[dict[str, Any]] = []
        with self._lock:
            for rec in loaded_records:
                replaced = rec["alias"] in self._models
                self._clear_alias_vtracks_locked(rec["alias"])
                if replaced:
                    self._drop_model_caches_locked(rec["alias"])
                    _clear_gvtrack_cache_safe()
                rec["_runner_uid"] = self._next_runner_uid_locked()
                self._models[rec["alias"]] = rec
                out.append(serialize_model_record(rec, self._model_vtracks, self.max_model_windows))
        return out

    def _bind_model_vtrack_locked(
        self,
        vt_name: str,
        rec: dict[str, Any],
        head: str,
        func: str,
        stride: int | None,
        edit_id: str | None,
        anchor: Any = _UNSET,
        sshift: int = 0,
        eshift: int = 0,
    ) -> None:
        """Bind a pymisha model virtual track under self._lock."""
        runner = rec["runner"]
        # pymisha_nn ModelRunner keeps track_names minimal so probing only touches registered heads.
        if hasattr(runner, "track_names") and isinstance(runner.track_names, list):
            if head not in runner.track_names:
                runner.track_names.append(head)
        elif head not in [str(h) for h in getattr(runner, "track_names", [])]:
            raise ValueError(f"Head '{head}' is not in model '{rec['alias']}' track_names.")

        eff_stride = int(stride) if stride is not None else int(rec["stride"])
        vt_kwargs: dict[str, Any] = {
            "func": func,
            "head": head,
            "stride": eff_stride,
        }
        if sshift:
            vt_kwargs["sshift"] = int(sshift)
        if eshift:
            vt_kwargs["eshift"] = int(eshift)
        if edit_id is not None:
            edit_rec = self._seq_edits.get(edit_id)
            if edit_rec is None:
                raise ValueError(f"Unknown sequence edit '{edit_id}'.")
            vt_kwargs["edits"] = edit_rec["_df"]
            vt_kwargs["anchor"] = edit_rec["anchor"] if anchor is _UNSET else anchor

        pm.gvtrack_create(vt_name, runner, **vt_kwargs)

    def _reregister_alias_vtracks_locked(self, alias: str) -> None:
        rec = self._models[alias]
        for vt_name, spec in list(self._model_vtracks.items()):
            if spec.get("model_alias") != alias:
                continue
            self._bind_model_vtrack_locked(
                vt_name=vt_name,
                rec=rec,
                head=spec["head"],
                func=spec["func"],
                stride=spec.get("stride") or rec["stride"],
                edit_id=spec.get("edit_id"),
                anchor=spec.get("anchor"),
                sshift=int(spec.get("sshift", 0)),
                eshift=int(spec.get("eshift", 0)),
            )

    def update_model(
        self,
        alias: str,
        *,
        rc_average: bool | None = None,
        stride: int | None = None,
        batch_size: int | None = None,
        cond: int | str | None = None,
        track_idx: int | None = None,
        group_idx: int | None = None,
        organism: str | None = None,
        in_window: int | None = None,
        out_span: int | None = None,
        resolution: int | None = None,
        max_windows: int | None = None,
    ) -> dict[str, Any]:
        """Update inference settings on a loaded model without reloading weights from disk."""
        with self._infer_lock, self._lock:
            rec = self._models.get(alias)
            if rec is None:
                raise ValueError(f"Model not found: {alias}")
            runner = rec["runner"]

            # AlphaGenome config updates (organism / in_window / out_span / resolution) via weight-sharing view.
            do_ag_cfg = (
                rec["adapter"] == "alphagenome"
                and hasattr(runner, "_with_config")
                and any(v is not None for v in (organism, in_window, out_span, resolution))
            )
            ag_org_changed = False
            ag_geom_changed = False
            next_runner = runner
            if do_ag_cfg:
                req_org = organism
                if isinstance(req_org, str) and req_org.strip().lower() == "auto":
                    req_org = infer_organism_from_genome(self.genome_name, self.chrom_sizes)
                next_runner = runner._with_config(
                    organism=req_org,
                    in_window=in_window,
                    out_span=out_span,
                    resolution=resolution,
                    batch_size=batch_size,
                    stride=stride,
                    rc_average=rc_average,
                )
                ag_org_changed = int(next_runner.organism_index) != int(getattr(runner, "organism_index", -1))
                ag_geom_changed = (
                    int(next_runner.seq_len) != int(rec["seq_len"])
                    or int(next_runner.out_span) != int(rec["out_span"])
                    or int(next_runner.bin_size) != int(rec["bin_size"])
                )
                if not ag_org_changed:
                    # Validate existing vtracks remain legal at the new resolution (e.g. splice heads need 1 bp).
                    for spec in self._model_vtracks.values():
                        if spec.get("model_alias") == alias:
                            next_runner.validate_head(spec["head"])
                    next_runner.track_names = list(getattr(runner, "track_names", []))

            eff_out_span = int(next_runner.out_span) if do_ag_cfg else int(rec["out_span"])
            eff_bin_size = int(next_runner.bin_size) if do_ag_cfg else int(rec["bin_size"])

            # Validate all requested updates before mutating rec or runner.
            new_stride: int | None = None
            if stride is not None:
                st = int(stride)
                if st <= 0 or st > eff_out_span or st % eff_bin_size != 0:
                    raise ValueError(
                        f"stride={st} must be a positive multiple of bin_size={eff_bin_size} "
                        f"and <= output span ({eff_out_span} bp)."
                    )
                new_stride = st
            elif do_ag_cfg and ag_geom_changed:
                new_stride = int(getattr(next_runner, "stride", None) or eff_out_span)

            new_bs: int | None = None
            if batch_size is not None:
                new_bs = max(1, min(1024, int(batch_size)))
            elif do_ag_cfg and ag_geom_changed:
                new_bs = int(next_runner.batch_size)

            new_max_win: int | None = None
            if max_windows is not None:
                new_max_win = max(1, min(4096, int(max_windows)))
            elif do_ag_cfg and ag_geom_changed:
                new_max_win = default_alphagenome_max_windows(int(next_runner.seq_len))

            new_cond: int | None = None
            if cond is not None and rec["adapter"] == "cuthead" and hasattr(runner, "_with_cond"):
                cnames = rec.get("cond_names") or []
                if isinstance(cond, str) and cond in cnames:
                    cand_cond = cnames.index(cond)
                else:
                    cand_cond = int(cond)
                if cnames and not (0 <= cand_cond < len(cnames)):
                    raise ValueError(
                        f"cond={cond!r} is out of range for model '{alias}' (valid: 0..{len(cnames) - 1})."
                    )
                new_cond = cand_cond

            req_t: int | None = None
            req_g: int | None = None
            do_channel = (
                (track_idx is not None or group_idx is not None)
                and rec["adapter"] == "cherimoya"
                and hasattr(runner, "_with_channel")
            )
            if do_channel:
                req_t = rec["track_idx"] if track_idx is None else int(track_idx)
                req_g = rec.get("group_idx") if group_idx is None else int(group_idx)
                if req_t < 0:
                    raise ValueError(f"track_idx={req_t} must be >= 0.")
                if req_g is not None and req_g < 0:
                    raise ValueError(f"group_idx={req_g} must be >= 0.")

            # Build any replacement runner before mutating rec in place.
            if new_cond is not None and new_cond != getattr(next_runner, "cond", 0):
                next_runner = next_runner._with_cond(new_cond)
                next_runner.track_names = list(getattr(runner, "track_names", []))
            if do_channel:
                next_runner = next_runner._with_channel(req_t, req_g)
                next_runner.track_names = list(getattr(runner, "track_names", []))

            # Snapshot mutable state so failed vtrack rebinding rolls back cleanly.
            prev_rec = dict(rec)
            prev_runner_attrs = {
                k: getattr(runner, k)
                for k in ("rc_average", "batch_size", "stride")
                if hasattr(runner, k)
            }
            prev_vt_specs = {
                vt_name: dict(spec)
                for vt_name, spec in self._model_vtracks.items()
                if spec.get("model_alias") == alias
            }

            # Commit validated mutations.
            runner_changed = next_runner is not runner
            if runner_changed:
                rec["runner"] = next_runner
                rec["_runner_uid"] = self._next_runner_uid_locked()
                runner = next_runner
                if new_cond is not None:
                    rec["cond"] = int(getattr(runner, "cond", new_cond))
                if do_channel:
                    rec["track_idx"] = int(getattr(runner, "track_idx", req_t))
                    gval = getattr(runner, "group_idx", req_g)
                    rec["group_idx"] = int(gval) if gval is not None else None
                if do_ag_cfg:
                    ag_heads = inspect_alphagenome_heads(runner)
                    ag_hic_heads = inspect_alphagenome_hic_heads(runner)
                    mod_counts: dict[str, int] = {}
                    for h in ag_heads:
                        g = h["group"]
                        mod_counts[g] = mod_counts.get(g, 0) + 1
                    rec["organism"] = str(runner.organism)
                    rec["organism_index"] = int(runner.organism_index)
                    rec["resolution"] = int(runner.resolution)
                    rec["metadata_path"] = getattr(runner, "metadata_path", None)
                    rec["seq_len"] = int(runner.seq_len)
                    rec["bin_size"] = int(runner.bin_size)
                    rec["out_window"] = int(runner.out_window)
                    rec["out_span"] = int(runner.out_span)
                    rec["heads"] = ag_heads
                    rec["modality_counts"] = mod_counts
                    rec["supports_hic"] = bool(getattr(runner, "supports_contact_maps", False) and ag_hic_heads)
                    rec["hic_bin_size"] = 2048
                    rec["hic_heads"] = ag_hic_heads
                    rec["recommended_heads"] = recommended_heads_for(rec)
                    if ag_org_changed:
                        self._clear_alias_vtracks_locked(alias)

            rc_changed = False
            if rc_average is not None:
                rc_b = bool(rc_average)
                rc_changed = rc_b != bool(rec.get("rc_average", False))
                if hasattr(runner, "rc_average"):
                    runner.rc_average = rc_b
                rec["rc_average"] = rc_b

            if new_bs is not None:
                if hasattr(runner, "batch_size"):
                    runner.batch_size = new_bs
                rec["batch_size"] = new_bs

            if new_max_win is not None:
                rec["max_windows"] = new_max_win

            if new_stride is not None:
                if hasattr(runner, "stride"):
                    runner.stride = new_stride
                rec["stride"] = new_stride
                for spec in self._model_vtracks.values():
                    if spec.get("model_alias") == alias and spec.get("stride") is not None:
                        spec["stride"] = new_stride

            try:
                if not ag_org_changed:
                    self._reregister_alias_vtracks_locked(alias)
            except Exception:
                rec.clear()
                rec.update(prev_rec)
                orig_runner = prev_rec["runner"]
                for k, v in prev_runner_attrs.items():
                    try:
                        setattr(orig_runner, k, v)
                    except Exception:
                        pass
                for vt_name, prev_spec in prev_vt_specs.items():
                    self._model_vtracks[vt_name] = prev_spec
                try:
                    self._reregister_alias_vtracks_locked(alias)
                except Exception:
                    pass
                raise

            if rc_changed or runner_changed:
                _clear_gvtrack_cache_safe()
            # Settings changed: inference already planned with the old ones must be discarded.
            rec["_runner_uid"] = self._next_runner_uid_locked()
            self._drop_model_caches_locked(alias)
            return serialize_model_record(rec, self._model_vtracks, self.max_model_windows)

    def unload_model(self, alias: str) -> bool:
        with self._lock:
            rec = self._models.pop(alias, None)
            if rec is None:
                return False
            self._clear_alias_vtracks_locked(alias)
            self._drop_model_caches_locked(alias)
            _clear_gvtrack_cache_safe()
        del rec
        gc.collect()
        try:
            import torch

            if torch.cuda.is_available():
                torch.cuda.empty_cache()
            elif hasattr(torch, "mps") and hasattr(torch.backends, "mps") and torch.backends.mps.is_available():
                torch.mps.empty_cache()
        except Exception:
            pass
        return True

    def clear_model_cache(self, reset_stats: bool = False) -> dict[str, Any]:
        with self._infer_lock, self._lock:
            if hasattr(pm, "gvtrack_cache_clear"):
                pm.gvtrack_cache_clear()
            self._drop_model_caches_locked(None)
            for rec in self._models.values():
                if hasattr(rec["runner"], "clear_embedding_cache"):
                    rec["runner"].clear_embedding_cache()
                if reset_stats and hasattr(rec["runner"], "reset_stats"):
                    rec["runner"].reset_stats()
            return {"cleared": True, "models": self.list_models()}

    def _clear_vplot_2d_cache_locked(self, alias: str | None = None) -> None:
        if alias is None:
            self._vplot_2d_cache.clear()
            self._vplot_2d_cache_bytes = 0
            return
        for k in [key for key in self._vplot_2d_cache if key.alias == alias]:
            L, R, M = self._vplot_2d_cache.pop(k)
            self._vplot_2d_cache_bytes -= L.nbytes + R.nbytes + (M.nbytes if M is not None else 0)
        self._vplot_2d_cache_bytes = max(0, self._vplot_2d_cache_bytes)

    def _evict_vplot_2d_cache_edit_locked(self, edit_id: str) -> None:
        for k in [
            key
            for key in self._vplot_2d_cache
            if key.edit_sig is not None and key.edit_sig.edit_id == edit_id
        ]:
            L, R, M = self._vplot_2d_cache.pop(k)
            self._vplot_2d_cache_bytes -= L.nbytes + R.nbytes + (M.nbytes if M is not None else 0)
        self._vplot_2d_cache_bytes = max(0, self._vplot_2d_cache_bytes)

    def _clear_hic_cache_locked(self, alias: str | None = None) -> None:
        if alias is None:
            self._hic_cache.clear()
            self._hic_cache_bytes = 0
            return
        for k in [key for key in self._hic_cache if key.alias == alias]:
            arr = self._hic_cache.pop(k)
            self._hic_cache_bytes -= arr.nbytes
        self._hic_cache_bytes = max(0, self._hic_cache_bytes)

    def _evict_hic_cache_edit_locked(self, edit_id: str) -> None:
        for k in [
            key
            for key in self._hic_cache
            if key.edit_sig is not None and key.edit_sig.edit_id == edit_id
        ]:
            arr = self._hic_cache.pop(k)
            self._hic_cache_bytes -= arr.nbytes
        self._hic_cache_bytes = max(0, self._hic_cache_bytes)

    def register_model_vtrack(
        self,
        *,
        model_alias: str,
        head: str,
        name: str | None = None,
        func: str = "avg",
        stride: int | None = None,
        edit_id: str | None = None,
        anchor: str | None = None,
        sshift: int = 0,
        eshift: int = 0,
    ) -> dict[str, Any]:
        """Register a loaded model's head (optionally with an in-silico edit) as a pymisha vtrack."""
        if not pymisha_supports_models():
            raise RuntimeError(
                f"Model virtual tracks require pymisha >= 0.31.0 (installed: {getattr(pm, '__version__', 'unknown')})."
            )
        func_l = "avg" if str(func or "avg").strip().lower() == "mean" else str(func or "avg").strip().lower()
        if func_l == "stdev":
            func_l = "stddev"
        if func_l not in MODEL_VTRACK_FUNCS:
            raise ValueError(
                f"Unsupported model vtrack func '{func}'; expected one of {', '.join(MODEL_VTRACK_FUNCS)}."
            )

        with self._lock:
            rec = self._models.get(model_alias)
            if rec is None:
                raise ValueError(f"Model not found: {model_alias}")
            head_meta = next((h for h in rec["heads"] if h["name"] == head), None)
            if head_meta is None:
                avail = [h["name"] for h in rec["heads"][:15]]
                raise ValueError(f"Unknown head '{head}' for model '{model_alias}' (e.g. {', '.join(avail)}).")
            if head_meta.get("disabled_reason"):
                raise ValueError(f"Head '{head}' is disabled: {head_meta['disabled_reason']}")
            if head_meta.get("scalar") and func_l == "sum":
                raise ValueError(f"Scalar head '{head}' cannot use func='sum'; use 'avg'.")

            vt_name = (name or default_model_vtrack_name(model_alias, head, edit_id)).strip()
            if not re.match(r"^[A-Za-z_][A-Za-z0-9_]*(?:\.[A-Za-z0-9_]+)*$", vt_name):
                raise ValueError(f"Invalid virtual track name '{vt_name}'.")
            if vt_name.startswith("_mb_"):
                raise ValueError("Names starting with '_mb_' are reserved for internal browser vtracks.")
            if pm.gtrack_exists(vt_name) or pm.gintervals_exists(vt_name):
                raise ValueError(f"Name '{vt_name}' collides with an existing DB track or interval set.")
            if vt_name in self._user_vtracks:
                raise ValueError(f"Name '{vt_name}' collides with an existing regular virtual track.")

            eff_stride = int(stride) if stride is not None else int(rec["stride"])
            if eff_stride <= 0 or eff_stride > rec["out_span"] or eff_stride % rec["bin_size"] != 0:
                raise ValueError(
                    f"stride={eff_stride} must be a positive multiple of bin_size={rec['bin_size']} "
                    f"and <= output span ({rec['out_span']} bp)."
                )

            eff_anchor = anchor
            if edit_id is not None:
                ed = self._seq_edits.get(edit_id)
                if ed is None:
                    raise ValueError(f"Unknown sequence edit '{edit_id}'.")
                if eff_anchor is None:
                    eff_anchor = ed["anchor"]

            self._bind_model_vtrack_locked(
                vt_name=vt_name,
                rec=rec,
                head=head,
                func=func_l,
                stride=eff_stride,
                edit_id=edit_id,
                anchor=eff_anchor,
                sshift=int(sshift or 0),
                eshift=int(eshift or 0),
            )
            spec = {
                "name": vt_name,
                "kind": "model",
                "model_alias": model_alias,
                "head": head,
                "func": func_l,
                "stride": eff_stride,
                "edit_id": edit_id,
                "anchor": eff_anchor if edit_id is not None else None,
                "sshift": int(sshift or 0),
                "eshift": int(eshift or 0),
                "dna_only": bool(head_meta.get("dna_only", False)),
                "scalar": bool(head_meta.get("scalar", False)),
            }
            self._model_vtracks[vt_name] = spec
            return dict(spec)

    def create_seq_edit(
        self,
        *,
        ops: list[dict[str, Any]],
        name: str | None = None,
        anchor: str | None = "center",
        edit_id: str | None = None,
    ) -> dict[str, Any]:
        """Create (or update) a named in-silico genomic edit set for model/sequence vtracks."""
        with self._lock:
            if edit_id:
                eid = sanitize_alias(edit_id, fallback="ed")
            else:
                self._edit_seq_counter += 1
                eid = f"ed{self._edit_seq_counter}"
                while eid in self._seq_edits:
                    self._edit_seq_counter += 1
                    eid = f"ed{self._edit_seq_counter}"

            rec = build_sequence_edit(
                edit_id=eid,
                name=name or eid,
                ops=ops,
                anchor=anchor,
                resolve_chrom_fn=self.resolve_chrom,
                chrom_sizes=self.chrom_sizes,
            )
            prev_rec = self._seq_edits.get(eid)
            self._seq_edits[eid] = rec

            if prev_rec is not None:
                # Re-bind any model vtracks that reference this edit; roll back on failure.
                ref_vts = [
                    (vt_name, spec, dict(spec))
                    for vt_name, spec in list(self._model_vtracks.items())
                    if spec.get("edit_id") == eid and spec["model_alias"] in self._models
                ]
                rebound: list[tuple[str, dict[str, Any], dict[str, Any]]] = []
                try:
                    for vt_name, spec, prev_spec in ref_vts:
                        self._bind_model_vtrack_locked(
                            vt_name=vt_name,
                            rec=self._models[spec["model_alias"]],
                            head=spec["head"],
                            func=spec["func"],
                            stride=spec.get("stride"),
                            edit_id=eid,
                            anchor=rec["anchor"],
                            sshift=int(spec.get("sshift", 0)),
                            eshift=int(spec.get("eshift", 0)),
                        )
                        spec["anchor"] = rec["anchor"]
                        rebound.append((vt_name, spec, prev_spec))
                except Exception:
                    self._seq_edits[eid] = prev_rec
                    for vt_name, spec, prev_spec in rebound:
                        spec["anchor"] = prev_spec["anchor"]
                        try:
                            self._bind_model_vtrack_locked(
                                vt_name=vt_name,
                                rec=self._models[prev_spec["model_alias"]],
                                head=prev_spec["head"],
                                func=prev_spec["func"],
                                stride=prev_spec.get("stride"),
                                edit_id=eid,
                                anchor=prev_spec["anchor"],
                                sshift=int(prev_spec.get("sshift", 0)),
                                eshift=int(prev_spec.get("eshift", 0)),
                            )
                        except Exception:
                            pass
                    raise
                self._evict_vplot_2d_cache_edit_locked(eid)
                self._evict_hic_cache_edit_locked(eid)
            return serialize_sequence_edit(rec)

    def delete_seq_edit(self, edit_id: str) -> bool:
        with self._lock:
            if edit_id not in self._seq_edits:
                return False
            for vt_name in [k for k, v in self._model_vtracks.items() if v.get("edit_id") == edit_id]:
                try:
                    pm.gvtrack_rm(vt_name)
                except Exception:
                    pass
                del self._model_vtracks[vt_name]
            del self._seq_edits[edit_id]
            self._clear_vplot_2d_cache_locked(None)
            self._clear_hic_cache_locked(None)
            return True

    def _referenced_model_vtracks_locked(self, expr: str) -> list[str]:
        if not self._model_vtracks or not expr:
            return []
        found: list[str] = []
        seen: set[str] = set()
        for m in re.finditer(r"[A-Za-z_][A-Za-z0-9_.]*", expr):
            tok = m.group(0)
            if tok in self._model_vtracks and tok not in seen:
                seen.add(tok)
                found.append(tok)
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
                raw_max_span = max_span_for_windows(cap, rec["out_span"], eff_stride)
                max_span = max(1, raw_max_span - max(0, eff_eshift) - max(0, -eff_sshift))
                max_span_lbl = f"{max_span / 1000:.0f} kb" if max_span >= 1000 else f"{max_span} bp"
                worst = {
                    "mode": "zoom_in",
                    "zoom_required": True,
                    "model_alias": rec["alias"],
                    "needed_windows": int(n_win),
                    "max_windows": int(cap),
                    "max_span": int(max_span),
                    "message": (
                        f"Zoom in to ≤ {max_span_lbl} to run live model '{rec['alias']}' "
                        f"({n_win:,} > {cap:,} window limit)"
                    ),
                }
        return worst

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
        self.check_view(view_token)

        results: dict[str, dict[str, Any]] = {}
        # Group binned queries by effective_binsize so we make ONE gextract per bin size (Rule 2 / A10)
        binned_groups: dict[int, list[dict[str, Any]]] = {}
        sparse_native_jobs: list[dict[str, Any]] = []
        heatmap_specs: dict[str, dict[str, Any]] = {}
        heatmap_bins: dict[str, dict[str, Any]] = {}
        vt_counter = 0
        temp_model_vts: list[str] = []

        def next_vt_name() -> str:
            nonlocal vt_counter
            name = f"_mb_q_{vt_counter}"
            vt_counter += 1
            return name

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

        with self._query_lock(lambda: self._signals_use_models_locked(tracks)), _cleanup_temp_model_vts():
            # Requests queue on this lock; skip ones superseded while waiting.
            self.check_view(view_token)
            chrom, start, end = self.clamp_region(chrom, start, end)
            span = end - start
            target_bins = max(200, min(2400, int(max(300, width_px) * 1.25)))
            auto_binsize = max(1, math.ceil(span / target_bins))
            min_safe_bin = max(1, math.ceil(span / MAX_BINS_PER_TRACK))
            vp = pm.gintervals(chrom, start, end)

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

                if kind == "track":
                    try:
                        tname = str(req.get("track", ""))
                        if not pm.gtrack_exists(tname):
                            results[tid] = {"id": tid, "error": f"Track not found: {tname}"}
                            continue
                        tinfo = self._get_track_info_locked(tname)
                        if tinfo["dimensions"] != 1:
                            results[tid] = {
                                "id": tid,
                                "error": f"2D track '{tname}' is not supported as a 1D signal track yet",
                            }
                            continue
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
                            continue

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
                    except StaleRequestError:
                        raise
                    except Exception as exc:
                        results[tid] = {"id": tid, "error": str(exc)}

                elif kind == "heatmap":
                    try:
                        raw_list = req.get("tracks") or []
                        clean_tracks = [str(x).strip() for x in raw_list if str(x).strip()]
                        if not clean_tracks:
                            results[tid] = {"id": tid, "error": "Heatmap has no tracks selected"}
                            continue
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
                                continue

                        for r_idx, rname in enumerate(clean_tracks):
                            try:
                                if rname in self._model_vtracks:
                                    mspec = self._model_vtracks[rname]
                                    mrec = self._models.get(mspec["model_alias"])
                                    if mrec is None:
                                        hm_spec["row_errors"][rname] = f"Model not loaded: {mspec['model_alias']}"
                                        continue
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
                                            continue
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
                                        continue
                                    expr = worker.nan_to_zero_expr(rname) if nan_as_zero else rname
                                    row_func = self._user_vtracks[rname].get("func", "vtrack")
                                elif pm.gtrack_exists(rname):
                                    tinfo = self._get_track_info_locked(rname)
                                    if tinfo["dimensions"] != 1:
                                        hm_spec["row_errors"][rname] = "2D tracks are not supported in 1D heatmaps"
                                        continue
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
                                    continue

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
                    except StaleRequestError:
                        raise
                    except Exception as exc:
                        heatmap_specs.pop(tid, None)
                        heatmap_bins.pop(tid, None)
                        results[tid] = {"id": tid, "error": str(exc)}

                elif kind == "model":
                    try:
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
                            continue
                        head_meta = next((h for h in mrec["heads"] if h["name"] == head), None)
                        if head_meta is None:
                            results[tid] = {
                                "id": tid,
                                "error": f"Head '{head}' not found on model '{model_alias}'.",
                            }
                            continue
                        if head_meta.get("disabled_reason"):
                            results[tid] = {"id": tid, "error": head_meta["disabled_reason"]}
                            continue
                        if edit_id is not None and edit_id not in self._seq_edits:
                            results[tid] = {
                                "id": tid,
                                "error": f"Sequence edit '{edit_id}' is not defined in this session.",
                            }
                            continue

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
                            continue
                        n_win = estimate_model_windows(span, mrec["out_span"], eff_stride, sshift, eshift)
                        eff_cap = self._effective_model_window_cap_locked(mrec)
                        if n_win > eff_cap:
                            raw_max_span = max_span_for_windows(eff_cap, mrec["out_span"], eff_stride)
                            max_span = max(1, raw_max_span - max(0, eshift) - max(0, -sshift))
                            max_span_lbl = f"{max_span / 1000:.0f} kb" if max_span >= 1000 else f"{max_span} bp"
                            results[tid] = {
                                "id": tid,
                                "mode": "zoom_in",
                                "zoom_required": True,
                                "model_alias": model_alias,
                                "needed_windows": int(n_win),
                                "max_windows": int(eff_cap),
                                "max_span": int(max_span),
                                "message": (
                                    f"Zoom in to ≤ {max_span_lbl} to run live model '{model_alias}' "
                                    f"({n_win:,} > {eff_cap:,} window limit)"
                                ),
                            }
                            continue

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
                    except StaleRequestError:
                        raise
                    except Exception as exc:
                        results[tid] = {"id": tid, "error": str(exc)}

                elif kind == "expr":
                    try:
                        raw_expr = str(req.get("expr", "")).strip()
                        if not raw_expr:
                            results[tid] = {"id": tid, "error": "Empty expression"}
                            continue
                        ref_models = self._referenced_model_vtracks_locked(raw_expr)
                        if ref_models:
                            zoom_block = self._check_model_window_budget_locked(ref_models, span)
                            if zoom_block is not None:
                                results[tid] = {"id": tid, **zoom_block}
                                continue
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
                    except StaleRequestError:
                        raise
                    except Exception as exc:
                        results[tid] = {"id": tid, "error": str(exc)}

                elif kind == "pwm":
                    try:
                        pssm_id = str(req.get("pssm_id", "")).strip()
                        rec = self._pssms.get(pssm_id)
                        if rec is None:
                            results[tid] = {"id": tid, "error": f"PSSM not found: {pssm_id}"}
                            continue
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
                            finite = vals[np.isfinite(vals)]
                            starts_1bp = list(range(start, start + len(vals)))
                            ends_1bp = list(range(start + 1, start + len(vals) + 1))
                            results[tid] = {
                                "id": tid,
                                "mode": "binned",
                                "requested_binsize": requested_label,
                                "effective_binsize": 1,
                                "clamped": clamped,
                                "func": pwm_func,
                                "starts": starts_1bp,
                                "ends": ends_1bp,
                                "values": _clean_float_list(vals),
                                "min": float(np.min(finite)) if len(finite) else None,
                                "max": float(np.max(finite)) if len(finite) else None,
                                "count": int(len(finite)),
                            }
                            continue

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
                    except StaleRequestError:
                        raise
                    except Exception as exc:
                        results[tid] = {"id": tid, "error": str(exc)}
                else:
                    results[tid] = {"id": tid, "error": f"Unknown track kind: {kind}"}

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
                        results[tid] = {
                            "id": tid,
                            "mode": "sparse_native",
                            "requested_binsize": "native",
                            "effective_binsize": 1,
                            "clamped": False,
                            "func": "native",
                            "track_type": job.get("track_type"),
                            "native_bin_size": job.get("native_bin_size"),
                            "starts": [],
                            "ends": [],
                            "values": [],
                            "min": None,
                            "max": None,
                            "count": 0,
                        }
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
                        finite = vals[np.isfinite(vals)]
                        results[tid] = {
                            "id": tid,
                            "mode": "sparse_native",
                            "requested_binsize": "native",
                            "effective_binsize": 1,
                            "clamped": False,
                            "func": "native",
                            "track_type": job.get("track_type"),
                            "native_bin_size": job.get("native_bin_size"),
                            "starts": df["start"].astype(np.int64).tolist(),
                            "ends": df["end"].astype(np.int64).tolist(),
                            "values": _clean_float_list(vals),
                            "min": float(np.min(finite)) if len(finite) else None,
                            "max": float(np.max(finite)) if len(finite) else None,
                            "count": int(len(finite)),
                        }
                except StaleRequestError:
                    raise
                except Exception as exc:
                    results[tid] = {"id": tid, "error": str(exc)}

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

            model_stats = {
                alias: {
                    "n_forward_passes": int(getattr(rec["runner"], "n_forward_passes", 0)),
                    "n_windows_scored": int(getattr(rec["runner"], "n_windows_scored", 0)),
                    "n_emb_cache_hits": int(getattr(rec["runner"], "n_emb_cache_hits", 0)),
                }
                for alias, rec in self._models.items()
            }

        return {
            "chrom": chrom,
            "start": start,
            "end": end,
            "span": span,
            "auto_binsize": auto_binsize,
            "model_stats": model_stats,
            "tracks": [results.get(str(r.get("id", f"t_{i}")), {"id": str(r.get("id", f"t_{i}")), "error": "Missing"}) for i, r in enumerate(tracks)],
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
                results[j["id"]] = {
                    "id": j["id"],
                    "mode": "binned",
                    "requested_binsize": j["requested_binsize"],
                    "effective_binsize": j["effective_binsize"],
                    "clamped": j["clamped"],
                    "func": j["func"],
                    "track_type": j.get("track_type"),
                    "native_bin_size": j.get("native_bin_size"),
                    "starts": [],
                    "ends": [],
                    "values": [],
                    "min": None,
                    "max": None,
                    "count": 0,
                }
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
            finite = vals[np.isfinite(vals)]
            results[j["id"]] = {
                "id": j["id"],
                "mode": "binned",
                "requested_binsize": j["requested_binsize"],
                "effective_binsize": j["effective_binsize"],
                "clamped": j["clamped"],
                "func": j["func"],
                "track_type": j.get("track_type"),
                "native_bin_size": j.get("native_bin_size"),
                "starts": starts,
                "ends": ends,
                "values": _clean_float_list(vals),
                "min": float(np.min(finite)) if len(finite) else None,
                "max": float(np.max(finite)) if len(finite) else None,
                "count": int(len(finite)),
            }

    # ------------------------------------------------------------------
    # Global / chromosome quantile helper (A16: percentiles=)
    # ------------------------------------------------------------------

    def query_quantile(
        self,
        expr: str,
        percentile: float = 0.99,
        chrom: str | None = None,
        nan_as_zero: bool = False,
        iterator: int | None = None,
    ) -> dict[str, Any]:
        p = float(percentile)
        if not (0.0 <= p <= 1.0):
            raise ValueError("percentile must be between 0 and 1.")
        chrom = (chrom.strip() if isinstance(chrom, str) else chrom) or None
        # Model expressions run in-process (chromosome scope only), so they also need _infer_lock.
        with self._query_lock(lambda: bool(chrom and self._referenced_model_vtracks_locked(expr))):
            if chrom:
                resolved = self.resolve_chrom(chrom)
                if resolved is None:
                    raise ValueError(f"Unknown chromosome: {chrom}")
                chrom = resolved
            chrom_len = self.chrom_sizes.get(chrom) if chrom else None
            ref_models = self._referenced_model_vtracks_locked(expr)
            if ref_models:
                if not chrom:
                    raise ValueError(
                        "Whole-genome gquantiles is disabled for live ML model virtual tracks. "
                        "Select a single chromosome or materialize the track via pymisha_nn.gtrack_create_from_model()."
                    )
                block = self._check_model_window_budget_locked(ref_models, chrom_len, limit_multiplier=4)
                if block is not None:
                    raise ValueError(
                        f"Chromosome {chrom} exceeds the live model window cap for gquantiles "
                        f"({block['needed_windows']:,} > {block['max_windows']:,} windows). "
                        "Increase --model-max-windows or materialize the track to disk."
                    )
                val = worker.run_quantile(None, expr, p, chrom, chrom_len, bool(nan_as_zero), iterator)
                return {"expr": expr, "percentile": p, "chrom": chrom, "value": val}
            ctx = self._worker_ctx_locked()
        # Genome-wide quantiles can be slow: run in the worker process, not under self._lock.
        val = self._run_heavy(
            worker.run_quantile,
            expr,
            p,
            chrom or None,
            chrom_len,
            bool(nan_as_zero),
            iterator,
            ctx=ctx,
        )
        return {"expr": expr, "percentile": p, "chrom": chrom, "value": val}

    # ------------------------------------------------------------------
    # Live gscreen peak / region finder
    # ------------------------------------------------------------------

    def query_screen(
        self,
        expr: str,
        chrom: str | None = None,
        iterator: int = 20,
        max_regions: int = 500,
        rank_track: str | None = None,
    ) -> dict[str, Any]:
        expr = expr.strip()
        if not expr:
            raise ValueError("Screen expression cannot be empty.")
        it = max(1, int(iterator))
        max_regions = max(1, min(2_000, int(max_regions)))
        chrom = (chrom.strip() if isinstance(chrom, str) else chrom) or None

        with self._query_lock(
            lambda: bool(
                chrom
                and (
                    self._referenced_model_vtracks_locked(expr)
                    or self._referenced_model_vtracks_locked(rank_track or "")
                )
            )
        ):
            if chrom:
                resolved = self.resolve_chrom(chrom)
                if resolved is None:
                    raise ValueError(f"Unknown chromosome: {chrom}")
                chrom = resolved
            chrom_len = self.chrom_sizes.get(chrom) if chrom else None
            ref_models = list(
                dict.fromkeys(
                    self._referenced_model_vtracks_locked(expr)
                    + self._referenced_model_vtracks_locked(rank_track or "")
                )
            )
            if ref_models:
                if not chrom:
                    raise ValueError(
                        "Whole-genome gscreen is disabled for live ML model virtual tracks. "
                        "Select a single chromosome or materialize the track via pymisha_nn.gtrack_create_from_model()."
                    )
                block = self._check_model_window_budget_locked(ref_models, chrom_len, limit_multiplier=4)
                if block is not None:
                    raise ValueError(
                        f"Chromosome {chrom} exceeds the live model window cap for gscreen "
                        f"({block['needed_windows']:,} > {block['max_windows']:,} windows). "
                        "Increase --model-max-windows or materialize the track to disk."
                    )
                res = worker.run_screen(None, expr, chrom, chrom_len, it, max_regions, rank_track)
                regions = res["regions"]
                return {
                    "expr": expr,
                    "chrom": chrom,
                    "iterator": it,
                    "total": res["total"],
                    "truncated": res["total"] > len(regions),
                    "ranked": res["ranked"],
                    "rank_note": res["rank_note"],
                    "regions": regions,
                }
            ctx = self._worker_ctx_locked()

        # gscreen over a whole genome can take minutes: run it in the worker process so
        # viewport requests are not blocked behind self._lock meanwhile.
        res = self._run_heavy(
            worker.run_screen,
            expr,
            chrom or None,
            chrom_len,
            it,
            max_regions,
            rank_track,
            ctx=ctx,
        )
        regions = res["regions"]
        return {
            "expr": expr,
            "chrom": chrom,
            "iterator": it,
            "total": res["total"],
            "truncated": res["total"] > len(regions),
            "ranked": res["ranked"],
            "rank_note": res["rank_note"],
            "regions": regions,
        }

    # ------------------------------------------------------------------
    # Reference DNA sequence
    # ------------------------------------------------------------------

    def query_sequence(
        self, chrom: str, start: int, end: int, view_token: tuple[str, int] | None = None
    ) -> dict[str, Any]:
        self.check_view(view_token)
        with self._lock:
            self.check_view(view_token)
            chrom, start, end = self.clamp_region(chrom, start, end)
            span = end - start
            if span > MAX_SEQUENCE_SPAN:
                return {
                    "chrom": chrom,
                    "start": start,
                    "end": end,
                    "sequence": None,
                    "too_wide": True,
                    "max_span": MAX_SEQUENCE_SPAN,
                }
            iv = pm.gintervals(chrom, start, end)
            seq_list = pm.gseq_extract(iv)
            seq = str(seq_list[0]) if seq_list else ""
        return {
            "chrom": chrom,
            "start": start,
            "end": end,
            "sequence": seq,
            "too_wide": False,
        }

    # ------------------------------------------------------------------
    # Cytobands (Ideogram)
    # ------------------------------------------------------------------

    def query_cytobands(self, chrom: str) -> dict[str, Any]:
        with self._lock:
            resolved = self.resolve_chrom(chrom)
            if resolved is None:
                raise ValueError(f"Unknown chromosome: {chrom}")
            chrom = resolved
            chrom_size = self.chrom_sizes[chrom]
            ver = self._catalog_version
            with self._cache_lock:
                cached = self._cytoband_cache.get(chrom)
            if cached is not None:
                return {"chrom": chrom, "size": chrom_size, "bands": cached}
            df = pm.gintervals_load(self.cytoband_set, chrom=chrom) if self.cytoband_set else None
        bands: list[dict[str, Any]] = []
        if df is not None and len(df) > 0:
            df = df.sort_values("start")
            has_name = "name" in df.columns
            has_stain = "stain" in df.columns
            for _, r in df.iterrows():
                bands.append(
                    {
                        "start": int(r["start"]),
                        "end": int(r["end"]),
                        "name": str(r["name"]) if has_name and pd.notna(r["name"]) else "",
                        "stain": str(r["stain"]) if has_stain and pd.notna(r["stain"]) else "gneg",
                    }
                )
        with self._cache_lock:
            if self._catalog_version == ver:
                self._cytoband_cache[chrom] = bands
        return {"chrom": chrom, "size": chrom_size, "bands": bands}

    # ------------------------------------------------------------------
    # Interval sets (cached per chrom with O(log N) prefix_max_end slicing)
    # ------------------------------------------------------------------

    @staticmethod
    def _describe_interval_columns(df: pd.DataFrame) -> list[dict[str, Any]]:
        """Describe the non-coordinate columns an interval track can be coloured by.

        ``cat`` columns carry their sorted distinct values (so colours stay stable while
        panning); ``num`` columns carry a robust 2nd-98th percentile range for a gradient.
        Free-text columns with too many distinct values (names, ids) are not offered.
        """
        out: list[dict[str, Any]] = []
        for col in df.columns:
            if col in ("chrom", "start", "end"):
                continue
            try:
                ser = df[col].dropna()
                if len(ser) == 0:
                    continue
                is_bool = pd.api.types.is_bool_dtype(ser)
                if not is_bool and pd.api.types.is_numeric_dtype(ser):
                    vals = ser.to_numpy(dtype=np.float64)
                    vals = vals[np.isfinite(vals)]
                    if len(vals) == 0:
                        continue
                    if pd.api.types.is_integer_dtype(ser):
                        uniq = np.unique(vals)
                        if len(uniq) <= INTERVAL_COLOR_INT_CATEGORIES:
                            out.append({"name": str(col), "kind": "cat", "values": [str(int(v)) for v in uniq]})
                            continue
                    lo, hi = (float(v) for v in np.percentile(vals, [2, 98]))
                    if not hi > lo:
                        lo, hi = float(vals.min()), float(vals.max())
                    out.append({"name": str(col), "kind": "num", "lo": lo, "hi": hi})
                else:
                    uniq = pd.unique(ser.astype(str))
                    if len(uniq) <= INTERVAL_COLOR_CATEGORIES:
                        out.append({"name": str(col), "kind": "cat", "values": sorted(str(v) for v in uniq)})
            except Exception:
                continue
        return out

    def _load_bigset_rows_locked(self, name: str) -> pd.DataFrame | None:
        """Rows of a big (directory) interval set from its first chromosomes, in catalog order."""
        frames: list[pd.DataFrame] = []
        rows = 0
        for rec in self.chromosomes[:INTERVAL_DESCRIBE_MAX_SHARDS]:
            try:
                part = pm.gintervals_load(name, chrom=rec["chrom"])
            except Exception:
                continue
            if part is None or len(part) == 0:
                continue
            frames.append(part)
            rows += len(part)
            if rows >= INTERVAL_DESCRIBE_MAX_ROWS:
                break
        return pd.concat(frames, ignore_index=True) if frames else None

    def _load_interval_chrom(self, name: str, chrom: str) -> dict[str, Any]:
        key = (name, chrom)
        with self._cache_lock:
            cached = self._iv_cache.get(key)
            if cached is not None:
                self._iv_cache.move_to_end(key)
                return cached

        with self._lock:
            ver = self._catalog_version
            if not pm.gintervals_exists(name):
                raise ValueError(f"Interval set not found: {name}")
            # Columns are described once per set, so colours don't change between chromosomes.
            with self._cache_lock:
                columns = self._iv_columns_cache.get(name)
            described = None  # rows to describe the set by, on a columns-cache miss
            if columns is None and not pm.gintervals_is_bigset(name):
                # A single-file set is read whole even for one chromosome, so load it once.
                df = described = pm.gintervals_load(name)
                if df is not None and "chrom" in df.columns:
                    df = df[df["chrom"] == chrom]
            else:
                df = pm.gintervals_load(name, chrom=chrom)
                if columns is None:
                    described = self._load_bigset_rows_locked(name)
                    if described is None:  # nothing on the main chromosomes: use this one
                        described = df

        if columns is None:
            if described is None or len(described) == 0:
                columns = []  # not cached: a chromosome with rows may still describe the set
            else:
                columns = self._describe_interval_columns(_sample_interval_rows(described))
                with self._cache_lock:
                    if self._catalog_version == ver:
                        self._iv_columns_cache[name] = columns

        if df is None or len(df) == 0:
            entry = {
                "df": pd.DataFrame(),
                "starts": np.empty(0, dtype=np.int64),
                "ends": np.empty(0, dtype=np.int64),
                "prefix_max_end": np.empty(0, dtype=np.int64),
                "columns": columns,
            }
        else:
            if not {"start", "end"}.issubset(df.columns):
                raise ValueError(f"Interval set '{name}' is not a 1D interval set.")
            df = df.sort_values("start").reset_index(drop=True)
            starts = df["start"].to_numpy(dtype=np.int64, copy=True)
            ends = df["end"].to_numpy(dtype=np.int64, copy=True)
            prefix_max_end = np.maximum.accumulate(ends)
            entry = {
                "df": df,
                "starts": starts,
                "ends": ends,
                "prefix_max_end": prefix_max_end,
                "columns": columns,
            }

        with self._cache_lock:
            if self._catalog_version == ver:
                self._iv_cache[key] = entry
                while len(self._iv_cache) > INTERVAL_CACHE_LIMIT:
                    self._iv_cache.popitem(last=False)
        return entry

    def query_intervals(
        self, name: str, chrom: str, start: int, end: int
    ) -> dict[str, Any]:
        chrom, start, end = self.clamp_region(chrom, start, end)
        entry = self._load_interval_chrom(name, chrom)
        starts = entry["starts"]
        ends = entry["ends"]
        columns = entry.get("columns", [])
        if len(starts) == 0:
            return {
                "name": name,
                "chrom": chrom,
                "start": start,
                "end": end,
                "mode": "items",
                "total": 0,
                "items": [],
                "columns": columns,
            }

        hi = int(np.searchsorted(starts, end, side="left"))
        lo = int(np.searchsorted(entry["prefix_max_end"][:hi], start, side="right"))
        if lo >= hi:
            return {
                "name": name,
                "chrom": chrom,
                "start": start,
                "end": end,
                "mode": "items",
                "total": 0,
                "items": [],
                "columns": columns,
            }

        mask = ends[lo:hi] > start
        indices = np.nonzero(mask)[0] + lo
        total = int(len(indices))

        # When zoomed way out on huge sets (like rmsk / cres), return binned coverage density
        if total > MAX_INTERVALS_RETURNED:
            nbins = 400
            mids = np.clip((starts[indices] + ends[indices]) // 2, start, end - 1)
            counts, edges = np.histogram(mids, bins=nbins, range=(start, end))
            return {
                "name": name,
                "chrom": chrom,
                "start": start,
                "end": end,
                "mode": "density",
                "total": total,
                "bin_starts": edges[:-1].astype(np.int64).tolist(),
                "bin_ends": edges[1:].astype(np.int64).tolist(),
                "counts": counts.astype(int).tolist(),
                "max_count": int(counts.max()) if len(counts) else 0,
                "columns": columns,
            }

        sub = entry["df"].iloc[indices]
        cols = list(sub.columns)
        col_idx = {c: i for i, c in enumerate(cols)}
        start_i = col_idx["start"]
        end_i = col_idx["end"]
        extra_pairs = [(c, col_idx[c]) for c in cols if c not in ("chrom", "start", "end")]
        items: list[dict[str, Any]] = []
        for row in sub.itertuples(index=False, name=None):
            rec: dict[str, Any] = {
                "start": int(row[start_i]),
                "end": int(row[end_i]),
            }
            for col, idx in extra_pairs:
                val = row[idx]
                if pd.isna(val):
                    continue
                if isinstance(val, (np.integer, int)):
                    rec[col] = int(val)
                elif isinstance(val, (np.floating, float)):
                    fv = float(val)
                    if not math.isfinite(fv):
                        continue
                    rec[col] = fv
                else:
                    rec[col] = str(val)
            items.append(rec)

        return {
            "name": name,
            "chrom": chrom,
            "start": start,
            "end": end,
            "mode": "items",
            "total": total,
            "items": items,
            "columns": columns,
        }

    # ------------------------------------------------------------------
    # Composite IGV Gene Models (from exons / tss)
    # ------------------------------------------------------------------

    def _cache_genes(self, chrom: str, entry: dict[str, Any], ver: int) -> dict[str, Any]:
        with self._cache_lock:
            if self._catalog_version == ver:
                self._gene_chrom_cache[chrom] = entry
                while len(self._gene_chrom_cache) > GENE_CACHE_LIMIT:
                    self._gene_chrom_cache.popitem(last=False)
        return entry

    def _resolve_gene_label_col(self, columns: Any, ver: int) -> str | None:
        """Pick the gene label column (symbol, else transcript id); the only writer of gene_label_col."""
        label_col = _pick_col(columns, _GENE_SYMBOL_COLS + _TX_ID_COLS)
        if label_col:
            with self._lock:
                if self._catalog_version == ver:
                    self.gene_label_col = label_col
        return label_col

    def _load_genes_for_chrom(self, chrom: str) -> dict[str, Any]:
        with self._cache_lock:
            cached = self._gene_chrom_cache.get(chrom)
            if cached is not None:
                self._gene_chrom_cache.move_to_end(chrom)
                return cached

        empty = {
            "records": [],
            "starts": np.empty(0, dtype=np.int64),
            "ends": np.empty(0, dtype=np.int64),
            "prefix_max_end": np.empty(0, dtype=np.int64),
        }
        with self._lock:
            ver = self._catalog_version
            exons_set = self.exons_set
            df = pm.gintervals_load(exons_set, chrom=chrom) if exons_set else None
        if not exons_set or df is None or len(df) == 0:
            return self._cache_genes(chrom, empty, ver)

        cols = list(df.columns)
        col_idx = {c: i for i, c in enumerate(cols)}
        start_i = col_idx["start"]
        end_i = col_idx["end"]
        gene_col = _pick_col(cols, _GENE_SYMBOL_COLS)
        tx_col = _pick_col(cols, _TX_ID_COLS)
        gene_i = col_idx[gene_col] if gene_col else None
        tx_i = col_idx[tx_col] if tx_col else None
        strand_i = col_idx["strand"] if "strand" in col_idx else None

        self._resolve_gene_label_col(cols, ver)

        # An exon row's transcript column may list every transcript sharing it ("NM_1;XM_2"),
        # so assign the exon to each listed transcript rather than to the joined string.
        grouped: dict[tuple[str, str, int], set[tuple[int, int]]] = {}
        for row_idx, row in enumerate(df.itertuples(index=False, name=None)):
            raw_tx = str(row[tx_i]).strip() if tx_i is not None and pd.notna(row[tx_i]) else ""
            gene = str(row[gene_i]).strip() if gene_i is not None and pd.notna(row[gene_i]) else ""
            strand = _parse_strand_value(row[strand_i]) if strand_i is not None else 0
            txs = [t.strip() for t in raw_tx.split(";") if t.strip()]
            if not txs:
                # Never collapse nameless exons across a chromosome into one giant gene.
                txs = [gene] if gene else [f"exon_{row_idx}"]
            for tx in txs:
                key = (tx or gene, gene or tx, strand)
                grouped.setdefault(key, set()).add((int(row[start_i]), int(row[end_i])))

        records: list[dict[str, Any]] = []
        for (tx, gene, strand), exon_set in grouped.items():
            exons = sorted(exon_set)
            # The same transcript name at distant loci (e.g. duplicated genes) must not
            # become one giant model; split where consecutive exons are far apart.
            clusters: list[list[tuple[int, int]]] = [[exons[0]]]
            cluster_end = exons[0][1]
            for ex in exons[1:]:
                if ex[0] - cluster_end > MAX_TRANSCRIPT_EXON_GAP:
                    clusters.append([ex])
                else:
                    clusters[-1].append(ex)
                cluster_end = max(cluster_end, ex[1])
            for cl in clusters:
                records.append(
                    {
                        "name": tx,
                        "geneName": gene,
                        "strand": strand,
                        "start": cl[0][0],
                        "end": max(e[1] for e in cl),
                        "exons": [[a, b] for a, b in cl],
                    }
                )

        records.sort(key=lambda r: (r["start"], r["end"]))
        starts = np.array([r["start"] for r in records], dtype=np.int64)
        ends = np.array([r["end"] for r in records], dtype=np.int64)
        prefix_max_end = np.maximum.accumulate(ends) if len(ends) else np.empty(0, dtype=np.int64)
        return self._cache_genes(
            chrom,
            {"records": records, "starts": starts, "ends": ends, "prefix_max_end": prefix_max_end},
            ver,
        )

    def query_genes(
        self,
        chrom: str,
        start: int,
        end: int,
        collapse_isoforms: bool = True,
    ) -> dict[str, Any]:
        chrom, start, end = self.clamp_region(chrom, start, end)
        entry = self._load_genes_for_chrom(chrom)
        starts = entry["starts"]
        ends = entry["ends"]
        if len(starts) == 0:
            return {"chrom": chrom, "start": start, "end": end, "genes": [], "total": 0}

        hi = int(np.searchsorted(starts, end, side="left"))
        lo = int(np.searchsorted(entry["prefix_max_end"][:hi], start, side="right"))
        if lo >= hi:
            return {"chrom": chrom, "start": start, "end": end, "genes": [], "total": 0}

        mask = ends[lo:hi] > start
        indices = np.nonzero(mask)[0] + lo
        matched = [entry["records"][int(i)] for i in indices]

        if collapse_isoforms:
            # Keep the longest / richest-exon transcript per (geneName, locus), preserving
            # distant copies of duplicated genes split by MAX_TRANSCRIPT_EXON_GAP.
            loci_by_gene: dict[str, list[dict[str, Any]]] = {}
            for g in matched:
                gn = g["geneName"]
                g_score = (len(g["exons"]), g["end"] - g["start"])
                loci = loci_by_gene.setdefault(gn, [])
                placed = False
                for i, cur in enumerate(loci):
                    if g["start"] <= cur["end"] + MAX_TRANSCRIPT_EXON_GAP and cur["start"] <= g["end"] + MAX_TRANSCRIPT_EXON_GAP:
                        if g_score > (len(cur["exons"]), cur["end"] - cur["start"]):
                            loci[i] = g
                        placed = True
                        break
                if not placed:
                    loci.append(g)
            matched = sorted(
                (g for loci in loci_by_gene.values() for g in loci),
                key=lambda r: (r["start"], r["end"]),
            )

        total = len(matched)
        truncated = False
        if total > 1_200:
            # Prefer longest genes when showing a huge region
            matched = sorted(matched, key=lambda r: -(r["end"] - r["start"]))[:1_200]
            matched.sort(key=lambda r: (r["start"], r["end"]))
            truncated = True

        return {
            "chrom": chrom,
            "start": start,
            "end": end,
            "total": total,
            "truncated": truncated,
            "genes": matched,
        }

    # ------------------------------------------------------------------
    # Gene & Locus Search
    # ------------------------------------------------------------------

    def _ensure_gene_index(self) -> list[dict[str, Any]]:
        with self._lock:
            cur_ver = self._catalog_version
            cur_idx = self._gene_index
            cur_idx_ver = self._gene_index_version
        if cur_idx is not None and cur_idx_ver == cur_ver:
            return cur_idx
        with self._gene_index_lock:
            with self._lock:
                ver = self._catalog_version
                if self._gene_index is not None and self._gene_index_version == ver:
                    return self._gene_index
                source_set = self.exons_set or self.tss_set
                if not source_set:
                    self._gene_index = []
                    self._gene_index_version = ver
                    return self._gene_index
                chrom_sizes_snap = dict(self.chrom_sizes)
                chrom_aliases_snap = dict(self._chrom_aliases)
                df = pm.gintervals_load(source_set)

            if df is None or len(df) == 0:
                with self._lock:
                    if self._catalog_version == ver:
                        self._gene_index = []
                        self._gene_index_version = ver
                return []

            label_col = self._resolve_gene_label_col(df.columns, ver)
            if not label_col:
                with self._lock:
                    if self._catalog_version == ver:
                        self._gene_index = []
                        self._gene_index_version = ver
                return []

            def _resolve_snap(chrom: str) -> str | None:
                if chrom in chrom_sizes_snap:
                    return chrom
                return chrom_aliases_snap.get(chrom) or chrom_aliases_snap.get(chrom.lower())

            has_strand = "strand" in df.columns
            sub_cols = [label_col, "chrom", "start", "end"] + (["strand"] if has_strand else [])
            work = df.dropna(subset=[label_col])[sub_cols]

            # Split distant same-name loci separated by > MAX_TRANSCRIPT_EXON_GAP
            # (matching _load_genes_for_chrom) and prefer canonical chromosomes.
            # chrom_sizes is built in catalog sort order.
            chrom_rank = {c: i for i, c in enumerate(chrom_sizes_snap)}
            by_sym_chrom: dict[tuple[str, str], list[tuple[int, int, int]]] = {}
            for row in work.itertuples(index=False, name=None):
                sym = str(row[0]).strip()
                if not sym:
                    continue
                chrom = _resolve_snap(str(row[1]))
                if chrom is None:
                    continue
                str_i = _parse_strand_value(row[4]) if has_strand else 0
                by_sym_chrom.setdefault((sym, chrom), []).append((int(row[2]), int(row[3]), str_i))

            best_by_gene: dict[str, dict[str, Any]] = {}
            for (sym, chrom), intervals in by_sym_chrom.items():
                intervals.sort()
                clusters: list[tuple[int, int, int]] = []
                c_start, c_end, c_strand = intervals[0]
                for st_i, en_i, str_i in intervals[1:]:
                    if st_i - c_end > MAX_TRANSCRIPT_EXON_GAP:
                        clusters.append((c_start, c_end, c_strand))
                        c_start, c_end, c_strand = st_i, en_i, str_i
                    else:
                        c_end = max(c_end, en_i)
                clusters.append((c_start, c_end, c_strand))
                cl_start, cl_end, cl_strand = max(clusters, key=lambda c: (c[1] - c[0], -c[0]))
                rank = chrom_rank[chrom]
                cur = best_by_gene.get(sym)
                if cur is None or rank < cur["_rank"]:
                    best_by_gene[sym] = {
                        "geneName": sym,
                        "geneLower": sym.lower(),
                        "chrom": chrom,
                        "start": cl_start,
                        "end": cl_end,
                        "strand": cl_strand,
                        "_rank": rank,
                    }

            index = sorted(best_by_gene.values(), key=lambda r: r["geneLower"])
            for r in index:
                r.pop("_rank", None)
            with self._lock:
                if self._catalog_version == ver:
                    self._gene_index = index
                    self._gene_index_version = ver
                    return index
                if self._gene_index is not None and self._gene_index_version == self._catalog_version:
                    return self._gene_index
            return []

    def parse_locus(self, query: str) -> dict[str, Any] | None:
        """Parse 'chr1:1,000-2,000', 'chr1:1000', or 'chr1 1000 2000'."""
        q = query.strip()
        m = re.match(
            r"^([A-Za-z0-9_.-]+)\s*[:\s]\s*(\d[\d,]*)(?:\s*[-–:\s]\s*(\d[\d,]*))?$",
            q,
        )
        with self._lock:
            if not m:
                # Bare chromosome name
                resolved = self._resolve_chrom_locked(q)
                if resolved is not None:
                    return {"chrom": resolved, "start": 0, "end": self.chrom_sizes[resolved]}
                return None
            chrom = self._resolve_chrom_locked(m.group(1))
            if chrom is None:
                return None
            s = int(m.group(2).replace(",", ""))
            if m.group(3):
                e = int(m.group(3).replace(",", ""))
            else:
                # Single point coordinate → 2kb window centered on it
                s = max(0, s - 1_000)
                e = s + 2_000
            if e < s:
                s, e = e, s
            chrom, s, e = self.clamp_region(chrom, s, e)
            return {"chrom": chrom, "start": s, "end": e}

    def search_genes(self, query: str, limit: int = 20) -> list[dict[str, Any]]:
        q = query.strip()
        if not q:
            return []
        results: list[dict[str, Any]] = []

        # First check if it's a direct genomic coordinate
        with self._lock:
            ver = self._catalog_version
            parsed = self.parse_locus(q)
        if parsed is not None:
            results.append(
                {
                    "type": "locus",
                    "label": f"{parsed['chrom']}:{parsed['start']:,}-{parsed['end']:,}",
                    **parsed,
                }
            )

        ql = q.lower()
        index = self._ensure_gene_index()
        exact: list[dict[str, Any]] = []
        prefix: list[dict[str, Any]] = []
        contains: list[dict[str, Any]] = []

        for g in index:
            gl = g["geneLower"]
            if gl == ql:
                exact.append(g)
            elif gl.startswith(ql):
                if len(prefix) < limit:
                    prefix.append(g)
            elif len(ql) >= 2 and ql in gl:
                if len(contains) < limit:
                    contains.append(g)

        with self._lock:
            if self._catalog_version != ver:
                raise StaleRequestError("Search superseded by DB/dataset reload")
            for g in (exact + prefix + contains)[:limit]:
                if self.resolve_chrom(g["chrom"]) is None:
                    continue
                span = max(1, g["end"] - g["start"])
                pad = max(2_000, span // 5)
                chrom, s, e = self.clamp_region(g["chrom"], g["start"] - pad, g["end"] + pad)
                results.append(
                    {
                        "type": "gene",
                        "label": g["geneName"],
                        "chrom": chrom,
                        "start": s,
                        "end": e,
                        "gene_start": g["start"],
                        "gene_end": g["end"],
                        "strand": g["strand"],
                    }
                )
        return results[: limit + 1]

    # ------------------------------------------------------------------
    # PSSM / PWM motif library & strand-resolved scanning
    # ------------------------------------------------------------------

    def list_pssms(self) -> list[dict[str, Any]]:
        with self._lock:
            return [serialize_pssm(p) for p in self._pssms.values()]

    def add_pssm(
        self,
        *,
        fmt: str,
        content: str,
        name: str | None = None,
        prior: float = 0.01,
    ) -> list[dict[str, Any]]:
        fmt_l = fmt.lower().strip()
        created: list[dict[str, Any]] = []
        with self._lock:
            if fmt_l == "iupac":
                df = iupac_to_pssm(content)
                motif_label = (name or content.strip().upper()).strip()
                parsed = {motif_label: df}
            else:
                parsed = parse_motif_file_text(content, fmt=fmt_l)

            for mid, df in parsed.items():
                label = name.strip() if (name and len(parsed) == 1) else mid
                base_id = re.sub(r"[^A-Za-z0-9_]+", "_", label).strip("_") or "motif"
                if base_id[0].isdigit():
                    base_id = f"m_{base_id}"
                pssm_id = base_id
                suffix = 2
                # Re-importing a custom motif replaces it; builtin / DB motifs are never overwritten.
                while pssm_id in self._pssms and self._pssms[pssm_id]["source"] != "custom":
                    pssm_id = f"{base_id}_{suffix}"
                    suffix += 1
                rec = make_pssm_record(
                    pssm_id=pssm_id,
                    name=label,
                    df=df,
                    source="custom",
                    prior=prior,
                )
                self._pssms[pssm_id] = rec
                created.append(serialize_pssm(rec))
        return created

    def delete_pssm(self, pssm_id: str) -> bool:
        with self._lock:
            rec = self._pssms.get(pssm_id)
            if rec is None:
                return False
            del self._pssms[pssm_id]
            return True

    def query_pssm_hits(
        self,
        pssm_id: str,
        chrom: str,
        start: int,
        end: int,
        rel_thresh: float = 0.82,
        prior: float | None = None,
        strand_mode: str = "both",
        view_token: tuple[str, int] | None = None,
    ) -> dict[str, Any]:
        self.check_view(view_token)
        strand_mode = _normalize_strand_mode(strand_mode)
        rel_thresh = float(rel_thresh)
        if not math.isfinite(rel_thresh):
            raise ValueError(f"rel_thresh must be finite, got {rel_thresh!r}.")
        rel_thresh = max(0.0, min(1.0, rel_thresh))

        with self._lock:
            self.check_view(view_token)
            chrom, start, end = self.clamp_region(chrom, start, end)
            span = end - start
            rec = self._pssms.get(pssm_id)
            if rec is None:
                raise ValueError(f"PSSM not found: {pssm_id}")
            pssm_df = rec["_df"]
            pssm_len = rec["length"]
            eff_prior = float(prior) if prior is not None else float(rec["prior"])
            if not (math.isfinite(eff_prior) and 0.0 < eff_prior < 0.5):
                raise ValueError(f"prior must be finite and in (0, 0.5), got {eff_prior!r}.")
            if abs(eff_prior - rec["prior"]) < 1e-9:
                min_sc, max_sc = rec["min_score"], rec["max_score"]
            else:
                min_sc, max_sc = calibrate_pssm(pssm_df, prior=eff_prior)

            score_range = max(1e-9, max_sc - min_sc)
            abs_thresh = min_sc + rel_thresh * score_range

            # When zoomed way out, switch to binned C++ pwm.count density (fast even across whole chrom)
            if span > MAX_PSSM_HITS_SPAN:
                nbins = 400
                binsize = max(20, math.ceil(span / nbins))
                vp = pm.gintervals(chrom, start, end)
                if strand_mode == "both":
                    # Sum separate +1 and -1 single-strand counts against the single-strand
                    # calibrated threshold so density counts match exact motif hits.
                    vt_fwd = "_mb_pssm_cnt_fwd"
                    vt_rev = "_mb_pssm_cnt_rev"
                    base_kw: dict[str, Any] = {
                        "func": "pwm.count",
                        "pssm": pssm_df,
                        "prior": eff_prior,
                        "score_thresh": abs_thresh,
                        "bidirect": False,
                    }
                    pm.gvtrack_create(vt_fwd, src=None, strand=1, **base_kw)
                    pm.gvtrack_create(vt_rev, src=None, strand=-1, **base_kw)
                    df = pm.gextract(
                        f"({vt_fwd}) + ({vt_rev})",
                        intervals=vp,
                        iterator=binsize,
                        colnames=["cnt"],
                    )
                else:
                    vt_name = "_mb_pssm_cnt"
                    vt_kwargs: dict[str, Any] = {
                        "func": "pwm.count",
                        "pssm": pssm_df,
                        "prior": eff_prior,
                        "score_thresh": abs_thresh,
                        "bidirect": False,
                        "strand": 1 if strand_mode == "fwd" else -1,
                    }
                    pm.gvtrack_create(vt_name, src=None, **vt_kwargs)
                    df = pm.gextract(vt_name, intervals=vp, iterator=binsize, colnames=["cnt"])
                if df is None or len(df) == 0:
                    return {
                        "pssm_id": pssm_id,
                        "chrom": chrom,
                        "start": start,
                        "end": end,
                        "mode": "density",
                        "abs_thresh": round(abs_thresh, 3),
                        "rel_thresh": rel_thresh,
                        "min_score": round(min_sc, 3),
                        "max_score": round(max_sc, 3),
                        "total": 0,
                        "bin_starts": [],
                        "bin_ends": [],
                        "counts": [],
                        "max_count": 0,
                    }
                df = df.sort_values("start")
                counts = np.nan_to_num(df["cnt"].to_numpy(dtype=np.float64), nan=0.0).astype(int)
                return {
                    "pssm_id": pssm_id,
                    "chrom": chrom,
                    "start": start,
                    "end": end,
                    "mode": "density",
                    "abs_thresh": round(abs_thresh, 3),
                    "rel_thresh": rel_thresh,
                    "min_score": round(min_sc, 3),
                    "max_score": round(max_sc, 3),
                    "total": int(counts.sum()),
                    "bin_starts": df["start"].astype(np.int64).tolist(),
                    "bin_ends": df["end"].astype(np.int64).tolist(),
                    "counts": counts.tolist(),
                    "max_count": int(counts.max()) if len(counts) else 0,
                }

            # Strand-resolved exact motif hits using gseq_pwm (obeying A20 & A21)
            chrom_len = self.chrom_sizes[chrom]
            ext_end = min(chrom_len, end + pssm_len - 1)
            seq_str = str(pm.gseq_extract(pm.gintervals(chrom, start, ext_end))[0])
            seq_upper = seq_str.upper()

            strands_to_scan = [1, -1] if strand_mode == "both" else ([1] if strand_mode == "fwd" else [-1])
            offset_chunks: list[np.ndarray] = []
            strand_chunks: list[np.ndarray] = []
            score_chunks: list[np.ndarray] = []

            for st in strands_to_scan:
                scores = np.asarray(
                    pm.gseq_pwm(
                        [seq_str],
                        pssm_df,
                        mode="scores",
                        prior=eff_prior,
                        bidirect=False,
                        strand=st,
                        extend=False,
                    )[0][:span],
                    dtype=np.float64,
                )
                valid_idx = np.nonzero(np.isfinite(scores) & (scores >= abs_thresh))[0]
                if len(valid_idx):
                    offset_chunks.append(valid_idx.astype(np.int64, copy=False))
                    strand_chunks.append(np.full(len(valid_idx), st, dtype=np.int8))
                    score_chunks.append(scores[valid_idx])

        if offset_chunks:
            all_offsets = np.concatenate(offset_chunks)
            all_strands = np.concatenate(strand_chunks)
            all_scores = np.concatenate(score_chunks)
        else:
            all_offsets = np.empty(0, dtype=np.int64)
            all_strands = np.empty(0, dtype=np.int8)
            all_scores = np.empty(0, dtype=np.float64)

        total = int(len(all_scores))
        truncated = False
        if total > MAX_PSSM_HITS_RETURNED:
            top_idx = np.argpartition(-all_scores, MAX_PSSM_HITS_RETURNED - 1)[:MAX_PSSM_HITS_RETURNED]
            all_offsets = all_offsets[top_idx]
            all_strands = all_strands[top_idx]
            all_scores = all_scores[top_idx]
            truncated = True

        if len(all_scores):
            order = np.lexsort((-all_scores, all_offsets))
            all_offsets = all_offsets[order]
            all_strands = all_strands[order]
            all_scores = all_scores[order]

        hits: list[dict[str, Any]] = []
        for offset, st, sc in zip(all_offsets.tolist(), all_strands.tolist(), all_scores.tolist()):
            rel = max(0.0, min(1.0, (sc - min_sc) / score_range))
            pos = start + offset
            seq = seq_upper[offset : offset + pssm_len]  # genomic (plus strand)
            hits.append(
                {
                    "start": pos,
                    "end": pos + pssm_len,
                    "strand": int(st),
                    "score": round(sc, 3),
                    "rel_score": round(rel, 3),
                    "seq": seq,
                    # As the motif reads it: reverse complement for minus-strand hits.
                    "match_seq": seq[::-1].translate(_COMPLEMENT) if st < 0 else seq,
                }
            )

        return {
            "pssm_id": pssm_id,
            "chrom": chrom,
            "start": start,
            "end": end,
            "mode": "hits",
            "abs_thresh": round(abs_thresh, 3),
            "rel_thresh": rel_thresh,
            "min_score": round(min_sc, 3),
            "max_score": round(max_sc, 3),
            "total": total,
            "truncated": truncated,
            "hits": hits,
        }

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

    # ------------------------------------------------------------------
    # Predicted 2D Fragment / V-Plot Queries (CutHeadV4.predict_2d_vplot)
    # ------------------------------------------------------------------

    def _tile_predict_2d_locked(
        self,
        rec: dict[str, Any],
        chrom: str,
        start: int,
        end: int,
        *,
        bias_free: bool,
        scale: str,
        want_midpoints: bool,
        edit_id: str | None,
        view_token: tuple[str, int] | None = None,
    ) -> tuple[np.ndarray, np.ndarray, np.ndarray | None]:
        """Tile, cache, and stitch 2D fragment predictions across [start, end) at 1 bp X resolution.

        Caller holds self._lock exactly once; it is released while the model runs.
        """
        alias = rec["alias"]
        seq_len = int(rec["seq_len"])
        out_w = int(rec["out_window"])
        bin_size = int(rec["bin_size"])
        out_span = int(rec["out_span"])
        stride = int(rec["stride"])
        flank = max(0, (seq_len - out_span) // 2)
        chrom_len = self.chrom_sizes[chrom]
        cond = int(rec.get("cond", 0))
        rc_avg = bool(rec.get("rc_average", True))

        edit_rec = self._seq_edits.get(edit_id) if edit_id else None
        literal_ops = edit_rec["_literal_ops"] if edit_rec is not None else None
        anchor = edit_rec["anchor"] if edit_rec is not None else "center"
        chrom_ops = (
            [op for op in literal_ops if op[0] == chrom]
            if literal_ops is not None
            else None
        )
        edit_sig = (
            (edit_id, anchor, tuple(chrom_ops))
            if (edit_rec is not None and chrom_ops)
            else None
        )

        t0 = max(0, ((start - out_span + stride) // stride) * stride)
        tile_out_starts: list[int] = []
        pos = t0
        while pos < end:
            tile_out_starts.append(pos)
            pos += stride
        if not tile_out_starts:
            tile_out_starts = [t0]

        runner_cache_key = getattr(rec["runner"], "cache_key", None)
        use_cache = runner_cache_key is not None
        runner_uid = rec.get("_runner_uid")

        def tile_key(os_bp: int) -> _VPlotKey:
            return _VPlotKey(
                alias=alias,
                runner_uid=runner_uid,
                runner_cache_key=runner_cache_key,
                cond=cond,
                rc_average=rc_avg,
                bias_free=bool(bias_free),
                scale=str(scale),
                chrom=chrom,
                edit_sig=_EditSig(*edit_sig) if edit_sig is not None else None,
                tile_start=os_bp,
            )

        tile_map: dict[int, tuple[np.ndarray, np.ndarray, np.ndarray | None]] = {}

        def missing_tiles() -> list[int]:
            missing: list[int] = []
            for os_bp in tile_out_starts:
                if os_bp in tile_map:
                    continue
                cached = self._vplot_2d_cache.get(tile_key(os_bp)) if use_cache else None
                if cached is None or (want_midpoints and cached[2] is None):
                    missing.append(os_bp)
                else:
                    tile_map[os_bp] = cached
            return missing

        if missing_tiles():
            token = self._inference_token_locked(rec, edit_id)
            with self._unlocked_inference():
                with self._lock:
                    self.check_view(view_token)
                    self._check_inference_current_locked(token, rec, edit_id)
                    missing_starts = missing_tiles()  # another request may have filled some
                    if missing_starts:
                        x_ohe = extract_window_ohe_batch(
                            chrom,
                            [os_bp - flank for os_bp in missing_starts],
                            seq_len,
                            chrom_len,
                            literal_ops=literal_ops,
                            anchor=anchor,
                            chrom_names=list(self.chrom_sizes),
                        )
                if missing_starts:
                    pred_L, pred_R, pred_M = run_predict_2d_vplot(
                        rec,
                        x_ohe,
                        bias_free=bias_free,
                        scale=scale,
                        include_midpoints=want_midpoints,
                    )
                    for idx, os_bp in enumerate(missing_starts):
                        l_tile = np.array(pred_L[idx], dtype=np.float32, copy=True, order="C")
                        r_tile = np.array(pred_R[idx], dtype=np.float32, copy=True, order="C")
                        m_tile = (
                            np.array(pred_M[idx], dtype=np.float32, copy=True, order="C")
                            if pred_M is not None
                            else None
                        )
                        tile_map[os_bp] = (l_tile, r_tile, m_tile)
                    with self._lock:
                        self._check_inference_current_locked(token, rec, edit_id)
                        for os_bp in missing_starts if use_cache else ():
                            l_tile, r_tile, m_tile = tile_map[os_bp]
                            ck = tile_key(os_bp)
                            old = self._vplot_2d_cache.pop(ck, None)
                            if old is not None:
                                self._vplot_2d_cache_bytes -= old[0].nbytes + old[1].nbytes + (old[2].nbytes if old[2] is not None else 0)
                            self._vplot_2d_cache[ck] = (l_tile, r_tile, m_tile)
                            self._vplot_2d_cache_bytes += l_tile.nbytes + r_tile.nbytes + (m_tile.nbytes if m_tile is not None else 0)
                            while self._vplot_2d_cache_bytes > self._vplot_2d_cache_max_bytes and len(self._vplot_2d_cache) > 1:
                                _, ev = self._vplot_2d_cache.popitem(last=False)
                                self._vplot_2d_cache_bytes -= ev[0].nbytes + ev[1].nbytes + (ev[2].nbytes if ev[2] is not None else 0)

        first_tile = tile_map[tile_out_starts[0]]
        n_mlen = int(first_tile[0].shape[0])
        span = max(1, end - start)
        acc_L = np.zeros((n_mlen, span), dtype=np.float32)
        acc_R = np.zeros((n_mlen, span), dtype=np.float32)
        acc_M = np.zeros((n_mlen, span), dtype=np.float32) if want_midpoints else None
        has_mid = False
        weight = np.zeros((1, span), dtype=np.float32)

        for os_bp in tile_out_starts:
            l_tile, r_tile, m_tile = tile_map[os_bp]
            if use_cache:
                ck = tile_key(os_bp)
                if ck in self._vplot_2d_cache:
                    self._vplot_2d_cache.move_to_end(ck)
            # Tile covers [os_bp, os_bp + out_span); expand bin_size > 1 per-bp density
            if bin_size > 1 and l_tile.shape[1] == out_w:
                inv_bs = np.float32(1.0 / float(bin_size))
                l_bp = np.repeat(l_tile * inv_bs, bin_size, axis=1)
                r_bp = np.repeat(r_tile * inv_bs, bin_size, axis=1)
                m_bp = (
                    np.repeat(m_tile * inv_bs, bin_size, axis=1)
                    if (m_tile is not None and acc_M is not None)
                    else None
                )
            else:
                l_bp, r_bp, m_bp = l_tile, r_tile, m_tile
            tile_end = os_bp + l_bp.shape[1]
            ov_s = max(start, os_bp)
            ov_e = min(end, tile_end)
            if ov_e <= ov_s:
                continue
            dst_sl = slice(ov_s - start, ov_e - start)
            src_sl = slice(ov_s - os_bp, ov_e - os_bp)
            acc_L[:, dst_sl] += l_bp[:, src_sl]
            acc_R[:, dst_sl] += r_bp[:, src_sl]
            if acc_M is not None and m_bp is not None:
                acc_M[:, dst_sl] += m_bp[:, src_sl]
                has_mid = True
            weight[:, dst_sl] += 1.0

        inv_w = np.where(weight > 0, 1.0 / np.maximum(weight, 1.0), 0.0).astype(np.float32)
        acc_L *= inv_w
        acc_R *= inv_w
        if acc_M is not None and has_mid:
            acc_M *= inv_w
            return acc_L, acc_R, acc_M
        return acc_L, acc_R, None

    def query_model_2d(
        self,
        chrom: str,
        start: int,
        end: int,
        tracks: list[dict[str, Any]],
        width_px: int = 1000,
        view_token: tuple[str, int] | None = None,
    ) -> dict[str, Any]:
        """Run live predicted 2D fragment / V-plot queries for CutHeadV4 & 2D-capable models."""
        self.check_view(view_token)
        out_tracks: list[dict[str, Any]] = []
        with self._lock:
            self.check_view(view_token)
            chrom, start, end = self.clamp_region(chrom, start, end)
            catalog_version = self._catalog_version  # self._lock is released during inference
            span = max(1, end - start)
            cap_2d = max(1, min(self.max_model_windows, max(DEFAULT_MAX_2D_WINDOWS, self.max_model_windows // 4)))
            eff_pos_bins = max(80, min(MAX_2D_POS_BINS, min(span, max(240, int(width_px or 1000)))))
            if span <= MAX_2D_POS_BINS:
                eff_pos_bins = span
            for spec in tracks:
                self.check_view(view_token)
                self._check_catalog_current_locked(catalog_version)
                tid = str(spec.get("id") or "")
                alias = str(spec.get("model_alias") or "").strip()
                rec = self._models.get(alias)
                if rec is None:
                    out_tracks.append({"id": tid, "model_alias": alias, "error": f"Model '{alias}' is not loaded."})
                    continue
                if not rec.get("supports_2d"):
                    out_tracks.append({"id": tid, "model_alias": alias, "error": f"Model '{alias}' does not support 2D fragment predictions."})
                    continue

                edit_id = spec.get("edit_id")
                edit_id = str(edit_id).strip() if edit_id else None
                if edit_id is not None and edit_id not in self._seq_edits:
                    out_tracks.append({"id": tid, "model_alias": alias, "error": f"Sequence edit '{edit_id}' is not defined."})
                    continue

                diff_mode = bool(spec.get("diff_mode", False)) and (edit_id is not None)
                feat = str(spec.get("feature") or "cuts").lower()
                if feat not in ("cuts", "cuts_left", "cuts_right", "midpoint"):
                    feat = "cuts"
                bias_free = bool(spec.get("bias_free", False))
                scale = "prob" if str(spec.get("scale") or "expected").lower() == "prob" else "expected"

                model_lmin = int(rec.get("vplot_len_min", 40))
                model_lstep = int(rec.get("vplot_len_step", 4))
                model_lmax = int(rec.get("vplot_len_max", 296))
                lo_len = max(1, int(spec.get("min_len") if spec.get("min_len") is not None else 20))
                hi_len = max(lo_len + model_lstep, min(5000, int(spec.get("max_len") if spec.get("max_len") is not None else 300)))
                len_bins = max(16, min(120, int(round((hi_len - lo_len) / float(max(1, model_lstep))))))

                n_win = estimate_model_windows(span, int(rec["out_span"]), int(rec["stride"]))
                needed = n_win * (2 if diff_mode else 1)
                if needed > cap_2d:
                    eff_cap = max(1, cap_2d // (2 if diff_mode else 1))
                    max_span = max_span_for_windows(eff_cap, int(rec["out_span"]), int(rec["stride"]))
                    max_span_lbl = f"{max_span / 1000:.0f} kb" if max_span >= 1000 else f"{max_span} bp"
                    out_tracks.append(
                        {
                            "id": tid,
                            "model_alias": alias,
                            "mode": "zoom_in",
                            "zoom_required": True,
                            "needed_windows": int(needed),
                            "max_windows": int(cap_2d),
                            "max_span": int(max_span),
                            "message": (
                                f"Zoom in to ≤ {max_span_lbl} for predicted 2D V-plot '{alias}' "
                                f"({needed:,} > {cap_2d:,} 2D window limit)"
                            ),
                        }
                    )
                    continue

                try:
                    edit_warning: str | None = None
                    if edit_id is not None:
                        edit_rec = self._seq_edits.get(edit_id)
                        if (
                            edit_rec is not None
                            and edit_rec.get("anchor") is not None
                            and any(
                                op.get("chrom") == chrom and int(op.get("length_delta", 0)) != 0
                                for op in edit_rec.get("ops", ())
                            )
                        ):
                            edit_warning = (
                                "Length-changing edit shifts coordinates relative to anchor; "
                                "overlapping tiles / Δ2D pixels may be offset."
                            )

                    want_mid = feat == "midpoint"
                    spec_token = self._inference_token_locked(rec, edit_id)
                    L_main, R_main, M_main = self._tile_predict_2d_locked(
                        rec,
                        chrom,
                        start,
                        end,
                        bias_free=bias_free,
                        scale=scale,
                        want_midpoints=want_mid,
                        edit_id=edit_id,
                        view_token=view_token,
                    )

                    def _rs(arr: np.ndarray) -> np.ndarray:
                        return resample_2d_vplot_grid(
                            arr,
                            model_len_min=model_lmin,
                            model_len_step=model_lstep,
                            min_len=lo_len,
                            max_len=hi_len,
                            pos_bins=eff_pos_bins,
                            len_bins=len_bins,
                        )

                    ndigits = 8 if scale == "prob" else 6
                    if diff_mode:
                        self.check_view(view_token)
                        L_wt, R_wt, M_wt = self._tile_predict_2d_locked(
                            rec,
                            chrom,
                            start,
                            end,
                            bias_free=bias_free,
                            scale=scale,
                            want_midpoints=want_mid,
                            edit_id=None,
                            view_token=view_token,
                        )
                        # The edited half was predicted before the reference half: still valid?
                        self._check_inference_current_locked(spec_token, rec, edit_id)
                        if feat == "midpoint":
                            if M_main is None or M_wt is None:
                                out_tracks.append(
                                    {
                                        "id": tid,
                                        "model_alias": alias,
                                        "error": "Model does not provide midpoint 2D predictions.",
                                    }
                                )
                                continue
                            m1 = np.nan_to_num(M_main, nan=0.0, posinf=0.0, neginf=0.0)
                            m0 = np.nan_to_num(M_wt, nan=0.0, posinf=0.0, neginf=0.0)
                            dgrid = _rs(m1 - m0)
                        elif feat == "cuts_left":
                            l1 = np.nan_to_num(L_main, nan=0.0, posinf=0.0, neginf=0.0)
                            l0 = np.nan_to_num(L_wt, nan=0.0, posinf=0.0, neginf=0.0)
                            dgrid = _rs(l1 - l0)
                        elif feat == "cuts_right":
                            r1 = np.nan_to_num(R_main, nan=0.0, posinf=0.0, neginf=0.0)
                            r0 = np.nan_to_num(R_wt, nan=0.0, posinf=0.0, neginf=0.0)
                            dgrid = _rs(r1 - r0)
                        else:
                            l1 = np.nan_to_num(L_main, nan=0.0, posinf=0.0, neginf=0.0)
                            r1 = np.nan_to_num(R_main, nan=0.0, posinf=0.0, neginf=0.0)
                            l0 = np.nan_to_num(L_wt, nan=0.0, posinf=0.0, neginf=0.0)
                            r0 = np.nan_to_num(R_wt, nan=0.0, posinf=0.0, neginf=0.0)
                            dgrid = _rs((l1 + r1) - (l0 + r0))
                        dgrid = np.nan_to_num(dgrid, nan=0.0, posinf=0.0, neginf=0.0)
                        abs_vals = np.abs(dgrid)
                        nz = abs_vals[abs_vals > 1e-12]
                        abs_p99 = _safe_scalar(np.percentile(nz, 99), 1e-6) if len(nz) else 1e-6
                        max_abs = _safe_scalar(abs_vals.max(), 0.0) if abs_vals.size else 0.0
                        total_sig = _safe_scalar(dgrid.sum(), 0.0)
                        entry: dict[str, Any] = {
                            "id": tid,
                            "model_alias": alias,
                            "mode": "density_diff",
                            "is_continuous": True,
                            "predicted": True,
                            "feature": feat,
                            "bias_free": bias_free,
                            "scale": scale,
                            "edit_id": edit_id,
                            "min_len": lo_len,
                            "max_len": hi_len,
                            "model_len_min": model_lmin,
                            "model_len_max": model_lmax,
                            "pos_bins": int(dgrid.shape[1]),
                            "len_bins": int(dgrid.shape[0]),
                            "diff_grid": np.round(dgrid, ndigits).ravel().tolist(),
                            "abs_p99": max(1e-9, abs_p99),
                            "max_abs": max_abs,
                            "total_signal": total_sig,
                        }
                        if edit_warning is not None:
                            entry["warning"] = edit_warning
                        out_tracks.append(entry)
                    elif feat == "midpoint":
                        if M_main is None:
                            out_tracks.append(
                                {
                                    "id": tid,
                                    "model_alias": alias,
                                    "error": "Model does not provide midpoint 2D predictions.",
                                }
                            )
                            continue
                        gm = np.nan_to_num(_rs(M_main), nan=0.0, posinf=0.0, neginf=0.0)
                        nz = gm[gm > 1e-12]
                        p98 = _safe_scalar(np.percentile(nz, 98), 1e-6) if len(nz) else 1e-6
                        p99 = _safe_scalar(np.percentile(nz, 99), 1e-6) if len(nz) else 1e-6
                        max_val = _safe_scalar(gm.max(), 0.0) if gm.size else 0.0
                        total_sig = _safe_scalar(gm.sum(), 0.0)
                        entry = {
                            "id": tid,
                            "model_alias": alias,
                            "mode": "density",
                            "is_continuous": True,
                            "predicted": True,
                            "feature": feat,
                            "bias_free": bias_free,
                            "scale": scale,
                            "edit_id": edit_id,
                            "min_len": lo_len,
                            "max_len": hi_len,
                            "model_len_min": model_lmin,
                            "model_len_max": model_lmax,
                            "pos_bins": int(gm.shape[1]),
                            "len_bins": int(gm.shape[0]),
                            "grid": np.round(gm, ndigits).ravel().tolist(),
                            "max_val": max_val,
                            "p98": max(1e-9, p98),
                            "p99": max(1e-9, p99),
                            "total_signal": total_sig,
                        }
                        if edit_warning is not None:
                            entry["warning"] = edit_warning
                        out_tracks.append(entry)
                    else:
                        gl = (
                            np.nan_to_num(_rs(L_main), nan=0.0, posinf=0.0, neginf=0.0)
                            if feat in ("cuts", "cuts_left")
                            else None
                        )
                        gr = (
                            np.nan_to_num(_rs(R_main), nan=0.0, posinf=0.0, neginf=0.0)
                            if feat in ("cuts", "cuts_right")
                            else None
                        )
                        if gl is not None and gr is not None:
                            comb = gl + gr
                        elif gl is not None:
                            comb = gl
                        else:
                            comb = gr
                        ref_grid = gl if gl is not None else gr
                        nz = comb[comb > 1e-12]
                        p98 = _safe_scalar(np.percentile(nz, 98), 1e-6) if len(nz) else 1e-6
                        p99 = _safe_scalar(np.percentile(nz, 99), 1e-6) if len(nz) else 1e-6
                        max_val = _safe_scalar(comb.max(), 0.0) if comb.size else 0.0
                        total_sig = _safe_scalar(comb.sum(), 0.0)
                        entry = {
                            "id": tid,
                            "model_alias": alias,
                            "mode": "density",
                            "is_continuous": True,
                            "predicted": True,
                            "feature": feat,
                            "bias_free": bias_free,
                            "scale": scale,
                            "edit_id": edit_id,
                            "min_len": lo_len,
                            "max_len": hi_len,
                            "model_len_min": model_lmin,
                            "model_len_max": model_lmax,
                            "pos_bins": int(ref_grid.shape[1]),
                            "len_bins": int(ref_grid.shape[0]),
                            "left_grid": np.round(gl, ndigits).ravel().tolist() if gl is not None else None,
                            "right_grid": np.round(gr, ndigits).ravel().tolist() if gr is not None else None,
                            "max_val": max_val,
                            "p98": max(1e-9, p98),
                            "p99": max(1e-9, p99),
                            "total_signal": total_sig,
                        }
                        if edit_warning is not None:
                            entry["warning"] = edit_warning
                        out_tracks.append(entry)
                except StaleRequestError:
                    raise
                except Exception as exc:
                    out_tracks.append({"id": tid, "model_alias": alias, "error": str(exc)})

            self._check_catalog_current_locked(catalog_version)
            model_stats = {
                al: {
                    "n_forward_passes": int(getattr(r["runner"], "n_forward_passes", 0)),
                    "n_windows_scored": int(getattr(r["runner"], "n_windows_scored", 0)),
                }
                for al, r in self._models.items()
            }

        return {
            "chrom": chrom,
            "start": start,
            "end": end,
            "model_stats": model_stats,
            "tracks": out_tracks,
        }

    # ------------------------------------------------------------------
    # 2D Contact Maps (Native Misha 2D tracks + AlphaGenome contact_maps)
    # ------------------------------------------------------------------

    @staticmethod
    def _pick_auto_hic_bin(span: int, width_px: int) -> int:
        target_bins = max(60, min(180, int(max(300, width_px) // 6)))
        raw = max(1, math.ceil(span / float(target_bins)))
        for cand in _NICE_HIC_BINS:
            if cand >= raw:
                return cand
        return int(math.ceil(raw / 1_000_000.0) * 1_000_000)

    @staticmethod
    def _compute_hic_oe(mat: np.ndarray) -> np.ndarray:
        """Distance-normalize an upper-triangular (N, N) contact matrix (log2 O/E or centered)."""
        n = int(mat.shape[0])
        out = np.full((n, n), np.nan, dtype=np.float64)
        finite_all = mat[np.isfinite(mat)]
        if finite_all.size == 0:
            return out
        has_neg = bool(np.min(finite_all) < 0.0)
        for d in range(n):
            diag = np.diagonal(mat, offset=d)
            fin = np.isfinite(diag)
            if not np.any(fin):
                continue
            vals = diag[fin]
            mean_d = float(np.mean(vals))
            idx_i = np.arange(n - d)
            idx_j = idx_i + d
            if has_neg:
                out[idx_i[fin], idx_j[fin]] = vals - mean_d
            elif mean_d > 1e-12:
                eps = max(1e-6, 0.05 * mean_d)
                out[idx_i[fin], idx_j[fin]] = np.log2((np.maximum(0.0, vals) + eps) / (mean_d + eps))
            else:
                out[idx_i[fin], idx_j[fin]] = 0.0
        return out

    @staticmethod
    def _pool2x_hic_matrix(mat: np.ndarray) -> np.ndarray:
        """2x2 NaN-aware average pooling of an (N, N) contact matrix."""
        n = int(mat.shape[0])
        pad = n % 2
        if pad:
            m2 = np.full((n + 1, n + 1), np.nan, dtype=np.float64)
            m2[:n, :n] = mat
        else:
            m2 = mat.astype(np.float64, copy=False)
        n2 = m2.shape[0] // 2
        blocks = m2.reshape(n2, 2, n2, 2)
        valid = np.isfinite(blocks)
        cnt = valid.sum(axis=(1, 3))
        acc = np.where(valid, blocks, 0.0).sum(axis=(1, 3))
        return np.where(cnt > 0, acc / np.maximum(cnt, 1), np.nan)

    @staticmethod
    def _pack_hic_upper_triangle(
        mat: np.ndarray,
        *,
        ndigits: int = 5,
    ) -> tuple[list[float | None], dict[str, Any]]:
        """Pack upper triangle (i <= j) into flat JSON-safe list + summary quantiles."""
        n = int(mat.shape[0])
        iu = np.triu_indices(n)
        tri = mat[iu].astype(np.float64, copy=False)
        finite_mask = np.isfinite(tri)
        finite = tri[finite_mask]
        rounded = np.where(finite_mask, np.round(tri, ndigits), np.nan)
        tri_list: list[float | None] = [
            None if not math.isfinite(v) else float(v) for v in rounded.tolist()
        ]
        if finite.size > 0:
            abs_f = np.abs(finite)
            nz_abs = abs_f[abs_f > 1e-12]
            stats = {
                "min": _safe_scalar(np.min(finite), 0.0),
                "max": _safe_scalar(np.max(finite), 0.0),
                "p95": _safe_scalar(np.percentile(finite, 95), 0.0),
                "p98": _safe_scalar(np.percentile(finite, 98), 0.0),
                "abs_p98": _safe_scalar(np.percentile(nz_abs, 98), 1e-6) if nz_abs.size else 1e-6,
                "max_abs": _safe_scalar(np.max(abs_f), 0.0),
                "count": int(finite.size),
            }
        else:
            stats = {
                "min": None,
                "max": None,
                "p95": None,
                "p98": None,
                "abs_p98": 1e-6,
                "max_abs": 0.0,
                "count": 0,
            }
        return tri_list, stats

    def _predict_hic_window_locked(
        self,
        rec: dict[str, Any],
        chrom: str,
        win_start: int,
        head: str,
        edit_id: str | None,
        view_token: tuple[str, int] | None = None,
    ) -> np.ndarray:
        """Compute or retrieve a cached (S_pair, S_pair) float32 predicted contact matrix.

        Caller holds self._lock exactly once; it is released while the model runs.
        """
        W = int(rec["seq_len"])
        rc_avg = bool(rec.get("rc_average", False))
        edit_rec = self._seq_edits.get(edit_id) if edit_id is not None else None
        edit_sig = (
            _EditSig(edit_id, edit_rec["anchor"], tuple(edit_rec["_literal_ops"]))
            if edit_rec is not None
            else None
        )
        key = _HicKey(
            alias=rec["alias"],
            runner_uid=int(rec.get("_runner_uid", 0)),
            chrom=chrom,
            win_start=int(win_start),
            window=W,
            head=head,
            rc_average=rc_avg,
            edit_sig=edit_sig,
        )
        cached = self._hic_cache.get(key)
        if cached is not None:
            self._hic_cache.move_to_end(key)
            return cached

        token = self._inference_token_locked(rec, edit_id)
        with self._unlocked_inference():
            with self._lock:
                self.check_view(view_token)
                self._check_inference_current_locked(token, rec, edit_id)
                cached = self._hic_cache.get(key)  # another request may have computed it
                if cached is not None:
                    return cached
                runner = rec["runner"]
                x_ohe = extract_window_ohe_batch(
                    chrom,
                    [int(win_start)],
                    W,
                    int(self.chrom_sizes[chrom]),
                    literal_ops=edit_rec["_literal_ops"] if edit_rec is not None else None,
                    anchor=edit_rec["anchor"] if edit_rec is not None else "center",
                    chrom_names=list(self.chrom_sizes),
                )
            preds = runner.predict_contact_maps(x_ohe, [head], rc_average=rc_avg)
            mat = np.asarray(preds[head][0], dtype=np.float32)
            mat = np.ascontiguousarray(0.5 * (mat + mat.T))

            with self._lock:
                self._check_inference_current_locked(token, rec, edit_id)
                nbytes = int(mat.nbytes)
                if nbytes <= self._hic_cache_max_bytes:
                    prev = self._hic_cache.pop(key, None)
                    if prev is not None:
                        self._hic_cache_bytes -= prev.nbytes
                    self._hic_cache[key] = mat
                    self._hic_cache.move_to_end(key)
                    self._hic_cache_bytes += nbytes
                    while self._hic_cache_bytes > self._hic_cache_max_bytes and len(self._hic_cache) > 1:
                        _, old = self._hic_cache.popitem(last=False)
                        self._hic_cache_bytes -= old.nbytes
                    self._hic_cache_bytes = max(0, self._hic_cache_bytes)
        return mat

    def _find_covering_hic_win_start_locked(
        self,
        rec: dict[str, Any],
        chrom: str,
        start: int,
        end: int,
        head: str,
        edit_id: str | None,
    ) -> int | None:
        """Return an already-cached window start covering [start, end) to avoid re-running the trunk."""
        alias = rec["alias"]
        uid = int(rec.get("_runner_uid", 0))
        W = int(rec["seq_len"])
        rc_avg = bool(rec.get("rc_average", False))
        edit_rec = self._seq_edits.get(edit_id) if edit_id is not None else None
        edit_sig = (
            _EditSig(edit_id, edit_rec["anchor"], tuple(edit_rec["_literal_ops"]))
            if edit_rec is not None
            else None
        )
        span = max(1, end - start)
        if span > W:
            return None
        margin = min(int(rec.get("hic_bin_size") or 2048) * 2, max(0, (W - span) // 4))
        for k in reversed(list(self._hic_cache.keys())):
            if (
                k.alias == alias
                and k.runner_uid == uid
                and k.chrom == chrom
                and k.window == W
                and k.head == head
                and k.rc_average == rc_avg
                and k.edit_sig == edit_sig
            ):
                ws = int(k.win_start)
                we = ws + W
                if ws <= start - margin and we >= end + margin:
                    return ws
        return None

    def query_hic(
        self,
        chrom: str,
        start: int,
        end: int,
        tracks: list[dict[str, Any]],
        width_px: int = 1000,
        view_token: tuple[str, int] | None = None,
    ) -> dict[str, Any]:
        """Query 2D Hi-C / Micro-C contact maps (native Misha 2D tracks & AlphaGenome contact_maps)."""
        self.check_view(view_token)
        out_tracks: list[dict[str, Any]] = []
        with self._lock:
            self.check_view(view_token)
            chrom, start, end = self.clamp_region(chrom, start, end)
            catalog_version = self._catalog_version  # self._lock is released during inference
            chrom_len = int(self.chrom_sizes[chrom])
            span = max(1, end - start)
            auto_bin = self._pick_auto_hic_bin(span, width_px)

            for spec in tracks:
                self.check_view(view_token)
                self._check_catalog_current_locked(catalog_version)
                tid = str(spec.get("id") or "")
                kind = str(spec.get("kind") or "misha_2d").strip().lower()

                if kind in ("misha_2d", "hic"):
                    track_name = str(spec.get("track") or "").strip()
                    if not track_name or not pm.gtrack_exists(track_name):
                        out_tracks.append({"id": tid, "error": f"2D track not found: {track_name}"})
                        continue
                    try:
                        tinfo = self._get_track_info_locked(track_name)
                        if int(tinfo.get("dimensions", 1)) != 2:
                            out_tracks.append({"id": tid, "error": f"Track '{track_name}' is not a 2D track."})
                            continue

                        raw_bs = spec.get("binsize", "auto")
                        min_safe_bin = max(1, math.ceil(span / float(MAX_HIC_BINS)))
                        if raw_bs in ("auto", None, ""):
                            req_bin = auto_bin
                            req_label: Any = "auto"
                        else:
                            req_bin = max(1, int(raw_bs))
                            req_label = req_bin
                        clamped = req_bin < min_safe_bin
                        eff_bin = min_safe_bin if clamped else req_bin

                        grid_start = (start // eff_bin) * eff_bin
                        grid_end = max(grid_start + 1, min(chrom_len, math.ceil(end / float(eff_bin)) * eff_bin))
                        n_bins = max(1, math.ceil((grid_end - grid_start) / float(eff_bin)))
                        while n_bins > MAX_HIC_BINS + 2:
                            eff_bin = max(eff_bin + 1, math.ceil((grid_end - grid_start) / float(MAX_HIC_BINS)))
                            clamped = True
                            grid_start = (start // eff_bin) * eff_bin
                            grid_end = max(grid_start + 1, min(chrom_len, math.ceil(end / float(eff_bin)) * eff_bin))
                            n_bins = max(1, math.ceil((grid_end - grid_start) / float(eff_bin)))

                        raw_func = str(spec.get("func") or "auto").strip().lower()
                        if raw_func not in VALID_HIC_FUNCS:
                            raw_func = "auto"
                        track_type_2d = str(tinfo.get("type") or "rectangles").lower()
                        if raw_func == "auto":
                            eff_func = "sum" if track_type_2d == "points" else "avg"
                        elif raw_func == "sum" and track_type_2d == "rectangles":
                            # Misha 2D rectangles tracks do not support bare 'sum'; weighted.sum is the exact 2D sum.
                            eff_func = "weighted.sum"
                        else:
                            eff_func = raw_func
                        norm_mode = str(spec.get("norm") or "none").strip().lower()
                        if norm_mode not in ("none", "oe"):
                            norm_mode = "none"

                        raw_max_dist = spec.get("max_dist")
                        band = None
                        if raw_max_dist is not None and raw_max_dist not in ("", "auto", "full"):
                            try:
                                md = int(raw_max_dist)
                                if md > 0 and md + 2 * eff_bin < (grid_end - grid_start):
                                    d_lim = md + 2 * eff_bin
                                    band = (-d_lim, d_lim)
                            except (TypeError, ValueError):
                                band = None

                        scope_2d = pm.gintervals_2d(chrom, grid_start, grid_end, chrom, grid_start, grid_end)
                        if eff_func == "avg":
                            expr = track_name
                        else:
                            vt_nm = "__mb_hic_tmp__"
                            pm.gvtrack_create(vt_nm, src=track_name, func=eff_func)
                            expr = vt_nm

                        df = pm.gextract(
                            expr,
                            intervals=scope_2d,
                            iterator=[eff_bin, eff_bin],
                            band=band,
                            colnames=["val"],
                        )

                        acc = np.zeros((n_bins, n_bins), dtype=np.float64)
                        cnt = np.zeros((n_bins, n_bins), dtype=np.int32)
                        if df is not None and len(df) > 0:
                            s1 = df["start1"].to_numpy(dtype=np.int64, copy=False)
                            s2 = df["start2"].to_numpy(dtype=np.int64, copy=False)
                            vals = df["val"].to_numpy(dtype=np.float64, copy=False)
                            fin = np.isfinite(vals)
                            if np.any(fin):
                                bi = (s1[fin] - grid_start) // eff_bin
                                bj = (s2[fin] - grid_start) // eff_bin
                                inb = (bi >= 0) & (bi < n_bins) & (bj >= 0) & (bj < n_bins)
                                if np.any(inb):
                                    u = np.minimum(bi[inb], bj[inb])
                                    w_idx = np.maximum(bi[inb], bj[inb])
                                    np.add.at(acc, (u, w_idx), vals[fin][inb])
                                    np.add.at(cnt, (u, w_idx), 1)

                        mat = np.where(cnt > 0, acc / np.maximum(cnt, 1), np.nan)
                        if norm_mode == "oe":
                            mat = self._compute_hic_oe(mat)

                        tri_list, stats = self._pack_hic_upper_triangle(mat)
                        out_tracks.append(
                            {
                                "id": tid,
                                "kind": "hic",
                                "track": track_name,
                                "track_type": tinfo.get("type"),
                                "predicted": False,
                                "is_diff": False,
                                "is_symmetric_norm": norm_mode == "oe",
                                "norm": norm_mode,
                                "func": eff_func,
                                "requested_binsize": req_label,
                                "effective_binsize": int(eff_bin),
                                "clamped": bool(clamped),
                                "n_bins": int(n_bins),
                                "bin_size": int(eff_bin),
                                "grid_start": int(grid_start),
                                "grid_end": int(grid_start + n_bins * eff_bin),
                                "tri_values": tri_list,
                                **stats,
                            }
                        )
                    except StaleRequestError:
                        raise
                    except Exception as exc:
                        out_tracks.append({"id": tid, "error": str(exc)})

                elif kind == "model_hic":
                    alias = str(spec.get("model_alias") or "").strip()
                    head = str(spec.get("head") or "contact_maps:0").strip()
                    rec = self._models.get(alias)
                    if rec is None:
                        out_tracks.append({"id": tid, "model_alias": alias, "error": f"Model '{alias}' is not loaded."})
                        continue
                    runner = rec["runner"]
                    if not rec.get("supports_hic") or not callable(getattr(runner, "predict_contact_maps", None)):
                        out_tracks.append(
                            {"id": tid, "model_alias": alias, "error": f"Model '{alias}' does not support 2D Hi-C contact maps."}
                        )
                        continue
                    edit_id = spec.get("edit_id")
                    edit_id = str(edit_id).strip() if edit_id else None
                    if edit_id is not None and edit_id not in self._seq_edits:
                        out_tracks.append({"id": tid, "model_alias": alias, "error": f"Sequence edit '{edit_id}' is not defined."})
                        continue
                    diff_mode = bool(spec.get("diff_mode", False)) and (edit_id is not None)
                    try:
                        runner.validate_contact_map(head)
                        W = int(rec["seq_len"])
                        pair_bin = int(rec.get("hic_bin_size") or 2048)

                        # Reuse an already-cached covering window if available to keep pan/zoom 0 ms.
                        win_start = self._find_covering_hic_win_start_locked(
                            rec, chrom, start, end, head, edit_id
                        )
                        if win_start is None:
                            mid = (start + end) // 2
                            if chrom_len >= W:
                                raw_ws = max(0, min(chrom_len - W, mid - (W // 2)))
                                win_start = (raw_ws // pair_bin) * pair_bin
                            else:
                                win_start = ((chrom_len - W) // 2 // pair_bin) * pair_bin

                        edit_warning: str | None = None
                        if edit_id is not None:
                            edit_rec = self._seq_edits.get(edit_id)
                            if (
                                edit_rec is not None
                                and edit_rec.get("anchor") is not None
                                and any(
                                    op.get("chrom") == chrom and int(op.get("length_delta", 0)) != 0
                                    for op in edit_rec.get("ops", ())
                                )
                            ):
                                edit_warning = (
                                    "Length-changing edit shifts coordinates relative to anchor; "
                                    "Δ Hi-C bins near the edit may be offset."
                                )

                        spec_token = self._inference_token_locked(rec, edit_id)
                        mat_main = self._predict_hic_window_locked(
                            rec, chrom, win_start, head, edit_id, view_token
                        )
                        if diff_mode:
                            self.check_view(view_token)
                            mat_wt = self._predict_hic_window_locked(
                                rec, chrom, win_start, head, None, view_token
                            )
                            # The edited map was predicted before the reference one: still valid?
                            self._check_inference_current_locked(spec_token, rec, edit_id)
                            mat_full = mat_main.astype(np.float64) - mat_wt.astype(np.float64)
                        else:
                            mat_full = mat_main.astype(np.float64)

                        s_pair = int(mat_full.shape[0])
                        win_end = win_start + s_pair * pair_bin
                        vis_s = max(win_start, start - 2 * pair_bin)
                        vis_e = min(win_end, end + 2 * pair_bin)
                        b0 = max(0, min(s_pair - 1, (vis_s - win_start) // pair_bin))
                        b1 = min(s_pair, max(b0 + 1, math.ceil((vis_e - win_start) / float(pair_bin))))
                        sub = mat_full[b0:b1, b0:b1]
                        grid_start = win_start + b0 * pair_bin
                        eff_bin = pair_bin
                        while sub.shape[0] > MAX_HIC_BINS:
                            sub = self._pool2x_hic_matrix(sub)
                            eff_bin *= 2

                        tri_list, stats = self._pack_hic_upper_triangle(sub)
                        entry: dict[str, Any] = {
                            "id": tid,
                            "kind": "model_hic",
                            "model_alias": alias,
                            "head": head,
                            "edit_id": edit_id,
                            "predicted": True,
                            "is_diff": bool(diff_mode),
                            "is_symmetric_norm": bool(diff_mode),
                            "native_bin_size": int(pair_bin),
                            "effective_binsize": int(eff_bin),
                            "n_bins": int(sub.shape[0]),
                            "bin_size": int(eff_bin),
                            "grid_start": int(grid_start),
                            "grid_end": int(grid_start + sub.shape[0] * eff_bin),
                            "window_start": int(win_start),
                            "window_end": int(win_end),
                            "window_span": int(W),
                            "tri_values": tri_list,
                            **stats,
                        }
                        if edit_warning is not None:
                            entry["warning"] = edit_warning
                        out_tracks.append(entry)
                    except StaleRequestError:
                        raise
                    except Exception as exc:
                        out_tracks.append({"id": tid, "model_alias": alias, "error": str(exc)})
                else:
                    out_tracks.append({"id": tid, "error": f"Unsupported Hi-C track kind: {kind}"})

            self._check_catalog_current_locked(catalog_version)
            model_stats = {
                al: {
                    "n_forward_passes": int(getattr(r["runner"], "n_forward_passes", 0)),
                    "n_windows_scored": int(getattr(r["runner"], "n_windows_scored", 0)),
                    "n_emb_cache_hits": int(getattr(r["runner"], "n_emb_cache_hits", 0)),
                }
                for al, r in self._models.items()
            }

        return {
            "chrom": chrom,
            "start": start,
            "end": end,
            "auto_binsize": auto_bin,
            "model_stats": model_stats,
            "tracks": out_tracks,
        }
