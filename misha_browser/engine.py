"""Thread-safe pymisha query engine for the IGV-style genome browser.

``MishaEngine`` is assembled here from one mixin per concern; this module keeps its
constructor, the catalog (chromosomes, tracks, metadata), user virtual tracks and the
stale-viewport bookkeeping.  It also re-exports the names callers import from
``misha_browser.engine``.

    engine_common      logger, exceptions, cache keys, small shared helpers
    engine_trackfiles  chromosome-name ordering, track headers read from disk
    engine_db          reload, datasets, DB switching, rollback
    engine_heavy       worker process, quantile and screen queries
    engine_inference   inference locking, staleness checks, window budget
    engine_models      model registry, model virtual tracks, sequence edits
    engine_signals     binned viewport signals
    engine_intervals   cytobands, interval sets, genes, locus search
    engine_intervalsets  memory-bounded store of parsed single-file interval sets
    engine_motifs      reference sequence, PSSMs, motif hits
    engine_moodspy     external motif collections, moodspy region scanning
    engine_fragments   2D fragment stores
    engine_vplot       model-predicted 2D V-plots
    engine_hic         Hi-C contact maps

All of them share one object's state: ``self._lock`` serialises every pymisha call and
``self._infer_lock`` model inference (lock order: ``_infer_lock`` before ``_lock``).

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

import re
import threading
from collections import OrderedDict
from concurrent.futures import Future, ProcessPoolExecutor, ThreadPoolExecutor
from pathlib import Path
from typing import Any

import numpy as np
import pymisha as pm
import yaml

# Several names below are unused here: they are re-exported for callers of this module.
# A test that needs to patch a value must patch the module that reads it, not this one.
from . import worker
from .engine_common import (
    HeavyQueryTimeout,
    StaleRequestError,
    _EditSig,
    _HicKey,
    _VPlotKey,
    _clean_float_list,
    _clear_gvtrack_cache_safe,
    _is_resource_error,
    _normalize_strand_mode,
    _safe_scalar,
    log,
)
from .engine_db import DBRuntimeMixin
from .engine_fragments import FragmentsMixin
from .engine_heavy import HeavyQueryMixin
from .engine_hic import HicMixin, MAX_HIC_BINS, VALID_HIC_FUNCS, _NICE_HIC_BINS
from .engine_inference import InferenceGuardMixin
from .engine_intervalsets import DEFAULT_INTERVAL_SET_CACHE_BYTES, IntervalSetStoreMixin
from .engine_intervals import (
    GENE_CACHE_LIMIT,
    INTERVAL_CACHE_LIMIT,
    INTERVAL_COLOR_CATEGORIES,
    INTERVAL_COLOR_INT_CATEGORIES,
    IntervalsMixin,
    MAX_INTERVALS_RETURNED,
    MAX_TRANSCRIPT_EXON_GAP,
    _GENE_SYMBOL_COLS,
    _TX_ID_COLS,
    _parse_strand_value,
    _pick_col,
    _sample_interval_rows,
)
from .engine_models import ModelsMixin, _UNSET
from .engine_moodspy import MoodspyMixin
from .engine_motifs import MAX_PSSM_HITS_RETURNED, MAX_SEQUENCE_SPAN, MotifsMixin, _COMPLEMENT
from .engine_signals import (
    MAX_BINS_PER_TRACK,
    MAX_HEATMAP_BINS,
    MAX_HEATMAP_TRACKS,
    MAX_NATIVE_SPARSE_POINTS,
    MAX_NATIVE_SPARSE_SPAN,
    SIGNAL_FUNCS,
    SignalsMixin,
    _strip_common_prefix,
)
from .engine_trackfiles import (
    _MITO_CHROM_NAMES,
    _ROMAN_CHROM_RE,
    _ROMAN_DIGITS,
    _TRACK_HEADER_SIGNATURES,
    _chrom_suffix,
    _is_alt_chrom,
    _make_chrom_sort_key,
    _read_track_attributes_file,
    _read_track_header_info,
    _roman_value,
    _sniff_track_dir,
)
from .engine_vplot import VPlotMixin
from .models import (
    DEFAULT_MAX_MODEL_WINDOWS,
    DEFAULT_MODEL_BATCH_SIZE,
    serialize_model_record,
    serialize_sequence_edit,
)
from .pssm import load_builtin_pssms, load_db_pssms, serialize_pssm


# Wall-clock limit for one genome-wide job in the worker process.
DEFAULT_HEAVY_QUERY_TIMEOUT = 300.0
# Above this many tracks, catalog load reads track headers instead of calling gtrack_info on each.
LARGE_DB_TRACK_LIMIT = 500
TRACK_HEADER_THREADS = 16
VIEW_CLIENT_LIMIT = 256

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


# Placeholder / predicted gene symbols across common genomes (mouse Gm123, human LOC123, RIKEN clones...).
_PREDICTED_GENE_RE = re.compile(r"^(Gm\d+|LOC\d+|LINC\d+|ENS[A-Z]*G\d+)$|Rik$|^\d")


class MishaEngine(
    DBRuntimeMixin,
    HeavyQueryMixin,
    InferenceGuardMixin,
    ModelsMixin,
    SignalsMixin,
    IntervalsMixin,
    IntervalSetStoreMixin,
    MotifsMixin,
    MoodspyMixin,
    FragmentsMixin,
    VPlotMixin,
    HicMixin,
):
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
        moodspy_dir: str | None = None,
        allow_runtime_motifs_load: bool | None = None,
        motifs_root: str | Path | None = None,
        initial_motif_collections: list[tuple[str | None, str | Path]] | None = None,
        allow_runtime_db_switch: bool = True,
        db_root: str | Path | None = None,
        heavy_query_timeout: float | None = DEFAULT_HEAVY_QUERY_TIMEOUT,
        interval_set_cache_bytes: int = DEFAULT_INTERVAL_SET_CACHE_BYTES,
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
        # Parsed single-file interval sets, evicted by set to stay within a byte budget
        # (0 keeps none), and the reads in progress by (name, catalog version).
        self._iv_sets: OrderedDict[str, Any] = OrderedDict()
        self._iv_sets_bytes = 0
        self._iv_sets_max_bytes = max(0, int(interval_set_cache_bytes))
        self._iv_flights: dict[tuple[str, int], Future] = {}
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

        # Optional moodspy external motif collections & region scanning
        self.moodspy_dir = moodspy_dir
        self.allow_runtime_motifs_load = (
            self.allow_runtime_model_load
            if allow_runtime_motifs_load is None
            else bool(allow_runtime_motifs_load)
        )
        self.motifs_root: Path | None = (
            Path(motifs_root).expanduser().resolve()
            if motifs_root is not None
            else self.models_root
        )
        self._moodspy_lock = threading.RLock()
        self._motif_collections: dict[str, dict[str, Any]] = {}
        self._moodspy_scanner_cache: OrderedDict[Any, Any] = OrderedDict()
        self._moodspy_scanner_lock = threading.Lock()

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
        if heavy_query_timeout is None:
            self.heavy_query_timeout: float | None = None
        else:
            try:
                hqt = float(heavy_query_timeout)
            except (TypeError, ValueError, OverflowError) as exc:
                raise ValueError(
                    f"Invalid heavy_query_timeout {heavy_query_timeout!r}: "
                    f"must be a finite number in [0, {threading.TIMEOUT_MAX}]."
                ) from exc
            if not (0.0 <= hqt <= threading.TIMEOUT_MAX):
                raise ValueError(
                    f"Invalid heavy_query_timeout {heavy_query_timeout!r}: "
                    f"must be a finite number in [0, {threading.TIMEOUT_MAX}] (0 removes the limit)."
                )
            self.heavy_query_timeout = None if hqt == 0.0 else hqt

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

        if initial_motif_collections:
            for alias, mpath in initial_motif_collections:
                self.load_motif_collection_file(mpath, alias=alias, check_policy=False)

        self._refresh_db_motif_collections(self.db_path, enforce_roots=False)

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

    def get_metadata(self) -> dict[str, Any]:
        # Picking the default locus loads genes: do that first without the lock, so that
        # reading the exon set does not stall other requests. The answer itself is computed
        # under the lock, from the cached genes.
        with self._lock:
            chrom = self.chromosomes[0]["chrom"] if self.chromosomes and self.exons_set else None
        if chrom is not None:
            try:
                self._load_genes_for_chrom(chrom)
            except Exception:
                pass  # _suggest_default_locus falls back to a fixed window
        moodspy_caps = self.get_moodspy_capabilities()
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
                "moodspy": moodspy_caps,
                "motif_collections": self.list_motif_collections(),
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
            overwriting = name in self._user_vtracks
            # A5: gvtrack_create overwrites cleanly; no defensive gvtrack_rm needed.
            pm.gvtrack_create(name, src=clean_src, **kwargs)
            if overwriting:
                _clear_gvtrack_cache_safe()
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
