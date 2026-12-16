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

import math
import multiprocessing as mp
import re
import threading
from collections import OrderedDict
from concurrent.futures import ProcessPoolExecutor
from concurrent.futures.process import BrokenProcessPool
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import pymisha as pm
import yaml

from . import worker
from .pssm import (
    calibrate_pssm,
    iupac_to_pssm,
    load_builtin_pssms,
    load_db_pssms,
    make_pssm_record,
    parse_motif_file_text,
    serialize_pssm,
)


MAX_BINS_PER_TRACK = 25_000
MAX_HEATMAP_TRACKS = 200
MAX_HEATMAP_BINS = 2_000
MAX_NATIVE_SPARSE_SPAN = 500_000
MAX_NATIVE_SPARSE_POINTS = 50_000
MAX_INTERVALS_RETURNED = 3_000
MAX_SEQUENCE_SPAN = 50_000
MAX_PSSM_HITS_SPAN = 250_000
MAX_PSSM_HITS_RETURNED = 1_500
INTERVAL_CACHE_LIMIT = 24
GENE_CACHE_LIMIT = 12
VIEW_CLIENT_LIMIT = 256
# Exons of one transcript name further apart than this are treated as separate loci.
MAX_TRANSCRIPT_EXON_GAP = 5_000_000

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


def _natural_chrom_key(chrom: str) -> tuple[int, int, str]:
    """Sort main chromosomes first (chr1..chr22, chrX, chrY, chrM), then alt/random."""
    is_alt = any(tok in chrom.lower() for tok in ("_", "random", "un", "alt", "fix"))
    group = 1 if is_alt else 0
    m = re.match(r"^(?:chr)?(\d+)$", chrom, re.IGNORECASE)
    if m:
        return (group, int(m.group(1)), chrom)
    lower = chrom.lower()
    if lower in ("chrx", "x"):
        return (group, 1000, chrom)
    if lower in ("chry", "y"):
        return (group, 1001, chrom)
    if lower in ("chrm", "chrmt", "m", "mt"):
        return (group, 1002, chrom)
    return (group + 2, 0, chrom)


# Placeholder / predicted gene symbols across common genomes (mouse Gm123, human LOC123, RIKEN clones...).
_PREDICTED_GENE_RE = re.compile(r"^(Gm\d+|LOC\d+|LINC\d+|ENS[A-Z]*G\d+)$|Rik$|^\d")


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


class MishaEngine:
    """Wraps a connected pymisha database with fast viewport queries and caching."""

    def __init__(self, db_path: str | Path, datasets: list[str] | None = None):
        self.db_path = str(Path(db_path).expanduser().resolve())
        self.datasets = [str(Path(d).expanduser().resolve()) for d in (datasets or [])]
        self._lock = threading.RLock()

        # Guards the OrderedDict caches, which are touched outside self._lock.
        self._cache_lock = threading.Lock()
        self._iv_cache: OrderedDict[tuple[str, str], dict[str, Any]] = OrderedDict()
        self._gene_chrom_cache: OrderedDict[str, dict[str, Any]] = OrderedDict()
        self._cytoband_cache: dict[str, list[dict[str, Any]]] = {}
        self._gene_index: list[dict[str, Any]] | None = None
        self._gene_index_lock = threading.Lock()
        self._user_vtracks: dict[str, dict[str, Any]] = {}

        # Latest viewport sequence number per browser client (stale-request skipping).
        self._view_lock = threading.Lock()
        self._view_latest: OrderedDict[str, int] = OrderedDict()

        # Separate process for slow genome-wide jobs (gscreen / gquantiles).
        self._catalog_version = 0
        self._pool: ProcessPoolExecutor | None = None
        self._pool_lock = threading.Lock()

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
        chrom_records.sort(key=lambda r: _natural_chrom_key(r["chrom"]))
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
        if len(self._track_names) <= 500:
            for t in self._track_names:
                self._get_track_info_locked(t)

        self.cytoband_set = self._find_interval_set(["cytoband", "intervs.global.cytoband"])
        self.exons_set = self._find_interval_set(
            ["exons", "intervs.global.exon", "intervs.global.exons"]
        )
        self.tss_set = self._find_interval_set(["tss", "intervs.global.tss"])
        self.utr5_set = self._find_interval_set(["utr5", "intervs.global.utr5"])
        self.utr3_set = self._find_interval_set(["utr3", "intervs.global.utr3"])
        self.gene_label_col: str = "geneSymbol"

    def resolve_chrom(self, chrom: str) -> str | None:
        """Resolve a chromosome name (e.g. '1' or 'chr1') to the DB's canonical name."""
        if chrom in self.chrom_sizes:
            return chrom
        return self._chrom_aliases.get(chrom) or self._chrom_aliases.get(chrom.lower())

    def _start_gene_index_build(self) -> None:
        if self.exons_set or self.tss_set:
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

    def _worker_ctx(self) -> dict[str, Any]:
        with self._lock:
            return {
                "db_path": self.db_path,
                "datasets": list(self.datasets),
                "catalog_version": self._catalog_version,
                "vtracks": [dict(v) for v in self._user_vtracks.values()],
            }

    def _get_pool(self) -> ProcessPoolExecutor:
        with self._pool_lock:
            if self._pool is None:
                self._pool = ProcessPoolExecutor(max_workers=1, mp_context=mp.get_context("spawn"))
            return self._pool

    def warm_worker(self) -> None:
        """Start the worker process and connect it to the DB in the background."""
        try:
            self._get_pool().submit(worker.warm, self.db_path, list(self.datasets), self._catalog_version)
        except Exception:
            pass

    def _run_heavy(self, fn, *args: Any) -> Any:
        """Run a worker function in the worker process; fall back to in-process on failure."""
        ctx = self._worker_ctx()
        for _attempt in range(2):  # a crashed worker gets replaced once
            # Starting / submitting to the pool: any failure here means the worker is
            # unusable (e.g. PermissionError where semaphores are disabled, or
            # "cannot schedule new futures after shutdown").
            try:
                future = self._get_pool().submit(fn, ctx, *args)
            except (OSError, RuntimeError):
                self._discard_pool()
                continue
            # Waiting for the result: only BrokenProcessPool means the worker died.
            # Anything else (OSError, RuntimeError, ValueError...) was raised by the job
            # itself and must propagate unchanged rather than being retried.
            try:
                return future.result()
            except BrokenProcessPool:
                self._discard_pool()
        # Fallback: run in-process under self._lock with ctx=None so we reuse the main
        # process's existing gsetroot and vtracks instead of calling gsetroot again.
        with self._lock:
            return fn(None, *args)

    def _discard_pool(self) -> None:
        with self._pool_lock:
            pool, self._pool = self._pool, None
        if pool is not None:
            pool.shutdown(wait=False, cancel_futures=True)

    def shutdown(self) -> None:
        with self._pool_lock:
            if self._pool is not None:
                self._pool.shutdown(wait=False, cancel_futures=True)
                self._pool = None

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

    def reload_db(self) -> dict[str, Any]:
        """Refresh the whole catalog after tracks / interval sets changed on disk."""
        with self._lock:
            pm.gdb_reload()
            self._load_catalog_locked()
            self._catalog_version += 1
            with self._cache_lock:
                self._iv_cache.clear()
                self._gene_chrom_cache.clear()
                self._cytoband_cache.clear()
            self._pssms = {k: v for k, v in self._pssms.items() if v["source"] != "db"}
            self._pssms.update(load_db_pssms(Path(self.db_path)))
        # Reset the gene search index outside self._lock: an in-flight build holds
        # _gene_index_lock while waiting for self._lock, so taking both here would deadlock.
        with self._gene_index_lock:
            self._gene_index = None
        self._start_gene_index_build()
        return self.get_metadata()

    def get_metadata(self) -> dict[str, Any]:
        with self._lock:
            tracks = []
            for t in self._track_names:
                info = self._track_info_cache.get(t)
                if info is not None:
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
                "datasets": self.datasets,
                "format": self.gdb_info.get("format", ""),
                "genome_size": int(self.gdb_info.get("genome_size", 0)),
                "chromosomes": self.chromosomes,
                "tracks": tracks,
                "intervals": self._interval_names,
                "has_cytoband": self.cytoband_set is not None,
                "has_genes": self.exons_set is not None,
                "gene_sets": {
                    "exons": self.exons_set,
                    "tss": self.tss_set,
                    "utr5": self.utr5_set,
                    "utr3": self.utr3_set,
                    "label_field": self.gene_label_col,
                },
                "vtracks": list(self._user_vtracks.values()),
                "pssms": [serialize_pssm(p) for p in self._pssms.values()],
                "default_locus": self._suggest_default_locus(),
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
        resolved = self.resolve_chrom(chrom)
        if resolved is None:
            raise ValueError(f"Unknown chromosome: {chrom}")
        chrom = resolved
        chrom_len = self.chrom_sizes[chrom]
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
            return list(self._user_vtracks.values())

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
            return spec

    def delete_vtrack(self, name: str) -> bool:
        with self._lock:
            if name in self._user_vtracks:
                try:
                    pm.gvtrack_rm(name)
                except Exception:
                    pass
                del self._user_vtracks[name]
                return True
            return False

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
        chrom, start, end = self.clamp_region(chrom, start, end)
        span = end - start
        target_bins = max(200, min(2400, int(max(300, width_px) * 1.25)))
        auto_binsize = max(1, math.ceil(span / target_bins))
        min_safe_bin = max(1, math.ceil(span / MAX_BINS_PER_TRACK))

        results: dict[str, dict[str, Any]] = {}
        # Group binned queries by effective_binsize so we make ONE gextract per bin size (Rule 2 / A10)
        binned_groups: dict[int, list[dict[str, Any]]] = {}
        sparse_native_jobs: list[dict[str, Any]] = []
        heatmap_specs: dict[str, dict[str, Any]] = {}
        heatmap_bins: dict[str, dict[str, Any]] = {}
        vt_counter = 0

        def next_vt_name() -> str:
            nonlocal vt_counter
            name = f"_mb_q_{vt_counter}"
            vt_counter += 1
            return name

        with self._lock:
            # Requests queue on this lock; skip ones superseded while waiting.
            self.check_view(view_token)
            vp = pm.gintervals(chrom, start, end)

            for idx, req in enumerate(tracks):
                tid = str(req.get("id", f"t_{idx}"))
                kind = str(req.get("kind", "track"))
                raw_binsize = req.get("binsize", "auto")
                func = str(req.get("func") or "").strip()
                nan_as_zero = bool(req.get("nan_as_zero", False))
                sshift = int(req.get("sshift", 0) or 0)
                eshift = int(req.get("eshift", 0) or 0)

                if kind == "track":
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

                elif kind == "heatmap":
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
                    for r_idx, rname in enumerate(clean_tracks):
                        if rname in self._user_vtracks and not hm_func_explicit and sshift == 0 and eshift == 0:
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

                    if valid_count == 0:
                        first_err = next(iter(hm_spec["row_errors"].values()), "No valid tracks")
                        results[tid] = {"id": tid, "error": first_err, "row_errors": hm_spec["row_errors"]}
                        heatmap_specs.pop(tid, None)
                        heatmap_bins.pop(tid, None)

                elif kind == "expr":
                    raw_expr = str(req.get("expr", "")).strip()
                    if not raw_expr:
                        results[tid] = {"id": tid, "error": "Empty expression"}
                        continue
                    if raw_binsize in ("auto", "native", None, ""):
                        req_bin = auto_binsize
                        requested_label = "auto"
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
                            "track_type": "expr",
                            "native_bin_size": None,
                        }
                    )

                elif kind == "pwm":
                    pssm_id = str(req.get("pssm_id", "")).strip()
                    rec = self._pssms.get(pssm_id)
                    if rec is None:
                        results[tid] = {"id": tid, "error": f"PSSM not found: {pssm_id}"}
                        continue
                    pwm_func = str(req.get("func") or "pwm.max")
                    if pwm_func not in ("pwm.max", "pwm", "pwm.count"):
                        pwm_func = "pwm.max"
                    strand_mode = str(req.get("strand_mode") or "bidirect")
                    prior = float(req.get("prior") if req.get("prior") is not None else rec["prior"])
                    rel_thresh = float(req.get("rel_thresh") if req.get("rel_thresh") is not None else 0.82)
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

                    # Fast 1bp path per pymisha-advanced §4 & A21: extend end by L-1, extend=False
                    if (
                        eff_bin == 1
                        and pwm_func in ("pwm", "pwm.max")
                        and sshift == 0
                        and eshift == 0
                    ):
                        try:
                            chrom_len = self.chrom_sizes[chrom]
                            ext_end = min(chrom_len, end + pssm_len - 1)
                            seq_str = str(pm.gseq_extract(pm.gintervals(chrom, start, ext_end))[0])
                            bidirect = strand_mode == "bidirect"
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
                        except Exception as exc:
                            results[tid] = {"id": tid, "error": str(exc)}
                        continue

                    vt_name = next_vt_name()
                    vt_kwargs = {
                        "func": pwm_func,
                        "pssm": pssm_df,
                        "prior": prior,
                        "bidirect": (strand_mode == "bidirect"),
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
                else:
                    results[tid] = {"id": tid, "error": f"Unknown track kind: {kind}"}

            # Execute native sparse jobs
            for job in sparse_native_jobs:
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
                except Exception as exc:
                    results[tid] = {"id": tid, "error": str(exc)}

            # Execute unified gextract per effective_binsize group (Rule 2 / A10)
            for eff_bin, jobs in binned_groups.items():
                exprs = [j["expr"] for j in jobs]
                cols = [j["col"] for j in jobs]
                try:
                    df = pm.gextract(
                        exprs,
                        intervals=vp,
                        iterator=eff_bin,
                        colnames=cols,
                    )
                    self._unpack_binned_df(df, jobs, results, heatmap_bins)
                except Exception:
                    # Isolate faulty expression(s) without breaking sibling tracks
                    for j in jobs:
                        try:
                            df_one = pm.gextract(
                                j["expr"],
                                intervals=vp,
                                iterator=eff_bin,
                                colnames=[j["col"]],
                            )
                            self._unpack_binned_df(df_one, [j], results, heatmap_bins)
                        except Exception as exc:
                            hm_id = j.get("heatmap_id")
                            if hm_id:
                                heatmap_specs[hm_id]["row_errors"][j["row_track"]] = str(exc)
                            else:
                                results[j["id"]] = {
                                    "id": j["id"],
                                    "error": str(exc),
                                    "requested_binsize": j["requested_binsize"],
                                    "effective_binsize": eff_bin,
                                }

            # Assemble compact heatmap payloads (single starts/ends array shared by all rows)
            for hm_id, spec in heatmap_specs.items():
                hdata = heatmap_bins[hm_id]
                row_tracks: list[str] = []
                rows_clean: list[list[float | None]] = []
                finite_chunks: list[np.ndarray] = []
                for rname in spec["ordered_tracks"]:
                    if rname in hdata["rows"]:
                        arr = hdata["rows"][rname]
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

        return {
            "chrom": chrom,
            "start": start,
            "end": end,
            "span": span,
            "auto_binsize": auto_binsize,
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
                    heatmap_bins[hm_id]["rows"][j["row_track"]] = np.empty(0, dtype=np.float64)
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
        if chrom:
            resolved = self.resolve_chrom(chrom)
            if resolved is None:
                raise ValueError(f"Unknown chromosome: {chrom}")
            chrom = resolved
        # Genome-wide quantiles can be slow: run in the worker process, not under self._lock.
        val = self._run_heavy(
            worker.run_quantile,
            expr,
            p,
            chrom or None,
            self.chrom_sizes.get(chrom) if chrom else None,
            bool(nan_as_zero),
            iterator,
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
        if chrom:
            resolved = self.resolve_chrom(chrom)
            if resolved is None:
                raise ValueError(f"Unknown chromosome: {chrom}")
            chrom = resolved

        # gscreen over a whole genome can take minutes: run it in the worker process so
        # viewport requests are not blocked behind self._lock meanwhile.
        res = self._run_heavy(
            worker.run_screen,
            expr,
            chrom or None,
            self.chrom_sizes.get(chrom) if chrom else None,
            it,
            max_regions,
            rank_track,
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
        with self._lock:
            self.check_view(view_token)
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
        resolved = self.resolve_chrom(chrom)
        if resolved is None:
            raise ValueError(f"Unknown chromosome: {chrom}")
        chrom = resolved
        with self._cache_lock:
            cached = self._cytoband_cache.get(chrom)
        if cached is not None:
            return {"chrom": chrom, "size": self.chrom_sizes[chrom], "bands": cached}
        bands: list[dict[str, Any]] = []
        with self._lock:
            ver = self._catalog_version
            df = pm.gintervals_load(self.cytoband_set, chrom=chrom) if self.cytoband_set else None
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
        return {"chrom": chrom, "size": self.chrom_sizes[chrom], "bands": bands}

    # ------------------------------------------------------------------
    # Interval sets (cached per chrom with O(log N) prefix_max_end slicing)
    # ------------------------------------------------------------------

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
            df = pm.gintervals_load(name, chrom=chrom)

        if df is None or len(df) == 0:
            entry = {
                "df": pd.DataFrame(),
                "starts": np.empty(0, dtype=np.int64),
                "ends": np.empty(0, dtype=np.int64),
                "prefix_max_end": np.empty(0, dtype=np.int64),
            }
        else:
            df = df.sort_values("start").reset_index(drop=True)
            starts = df["start"].to_numpy(dtype=np.int64, copy=True)
            ends = df["end"].to_numpy(dtype=np.int64, copy=True)
            prefix_max_end = np.maximum.accumulate(ends)
            entry = {
                "df": df,
                "starts": starts,
                "ends": ends,
                "prefix_max_end": prefix_max_end,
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
        if len(starts) == 0:
            return {
                "name": name,
                "chrom": chrom,
                "start": start,
                "end": end,
                "mode": "items",
                "total": 0,
                "items": [],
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
            }

        mask = ends[lo:hi] > start
        indices = np.nonzero(mask)[0] + lo
        total = int(len(indices))

        # When zoomed way out on huge sets (like rmsk / cres), return binned coverage density
        if total > MAX_INTERVALS_RETURNED:
            nbins = 400
            mids = (starts[indices] + ends[indices]) // 2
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
                    rec[col] = float(val)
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

        if gene_col:
            self.gene_label_col = gene_col

        # An exon row's transcript column may list every transcript sharing it ("NM_1;XM_2"),
        # so assign the exon to each listed transcript rather than to the joined string.
        grouped: dict[tuple[str, str, int], set[tuple[int, int]]] = {}
        for row_idx, row in enumerate(df.itertuples(index=False, name=None)):
            raw_tx = str(row[tx_i]).strip() if tx_i is not None and pd.notna(row[tx_i]) else ""
            gene = str(row[gene_i]).strip() if gene_i is not None and pd.notna(row[gene_i]) else ""
            strand = int(row[strand_i]) if strand_i is not None and pd.notna(row[strand_i]) else 0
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
        if self._gene_index is not None:
            return self._gene_index
        with self._gene_index_lock:
            if self._gene_index is not None:
                return self._gene_index

            source_set = self.exons_set or self.tss_set
            if not source_set:
                self._gene_index = []
                return self._gene_index

            with self._lock:
                df = pm.gintervals_load(source_set)

            if df is None or len(df) == 0:
                self._gene_index = []
                return self._gene_index

            label_col = _pick_col(df.columns, _GENE_SYMBOL_COLS + _TX_ID_COLS)
            if not label_col:
                self._gene_index = []
                return self._gene_index
            self.gene_label_col = label_col

            has_strand = "strand" in df.columns
            # Group by (label_col, chrom) to get full gene span per chromosome
            agg_dict: dict[str, Any] = {"start": "min", "end": "max"}
            if has_strand:
                agg_dict["strand"] = "first"
            grouped = df.dropna(subset=[label_col]).groupby([label_col, "chrom"], as_index=False).agg(agg_dict)

            # Prefer canonical (non-alt) chromosomes when deduplicating by gene symbol
            best_by_gene: dict[str, dict[str, Any]] = {}
            for row in grouped.itertuples(index=False):
                sym = str(getattr(row, label_col)).strip()
                if not sym:
                    continue
                chrom = self.resolve_chrom(str(row.chrom))
                if chrom is None:
                    continue
                start = int(row.start)
                end = int(row.end)
                strand = int(row.strand) if has_strand and pd.notna(row.strand) else 0
                rank = _natural_chrom_key(chrom)
                cur = best_by_gene.get(sym)
                if cur is None or rank < cur["_rank"]:
                    best_by_gene[sym] = {
                        "geneName": sym,
                        "geneLower": sym.lower(),
                        "chrom": chrom,
                        "start": start,
                        "end": end,
                        "strand": strand,
                        "_rank": rank,
                    }

            index = sorted(best_by_gene.values(), key=lambda r: r["geneLower"])
            for r in index:
                r.pop("_rank", None)
            self._gene_index = index
            return self._gene_index

    def parse_locus(self, query: str) -> dict[str, Any] | None:
        """Parse 'chr1:1,000-2,000', 'chr1:1000', or 'chr1 1000 2000'."""
        q = query.strip()
        m = re.match(
            r"^([A-Za-z0-9_.-]+)\s*[:\s]\s*([\d,]+)(?:\s*[-–:\s]\s*([\d,]+))?$",
            q,
        )
        if not m:
            # Bare chromosome name
            resolved = self.resolve_chrom(q)
            if resolved is not None:
                return {"chrom": resolved, "start": 0, "end": self.chrom_sizes[resolved]}
            return None
        chrom = self.resolve_chrom(m.group(1))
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
        if fmt_l == "iupac":
            df = iupac_to_pssm(content)
            motif_label = (name or content.strip().upper()).strip()
            parsed = {motif_label: df}
        else:
            parsed = parse_motif_file_text(content, fmt=fmt_l)

        created: list[dict[str, Any]] = []
        with self._lock:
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
        chrom, start, end = self.clamp_region(chrom, start, end)
        span = end - start
        rel_thresh = max(0.0, min(1.0, float(rel_thresh)))

        with self._lock:
            self.check_view(view_token)
            rec = self._pssms.get(pssm_id)
            if rec is None:
                raise ValueError(f"PSSM not found: {pssm_id}")
            pssm_df = rec["_df"]
            pssm_len = rec["length"]
            eff_prior = float(prior) if prior is not None else float(rec["prior"])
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
                vt_name = "_mb_pssm_cnt"
                vt_kwargs: dict[str, Any] = {
                    "func": "pwm.count",
                    "pssm": pssm_df,
                    "prior": eff_prior,
                    "score_thresh": abs_thresh,
                    "bidirect": (strand_mode == "both"),
                }
                if strand_mode == "fwd":
                    vt_kwargs["strand"] = 1
                elif strand_mode == "rev":
                    vt_kwargs["strand"] = -1
                pm.gvtrack_create(vt_name, src=None, **vt_kwargs)
                df = pm.gextract(vt_name, intervals=vp, iterator=binsize, colnames=["cnt"])
                if df is None or len(df) == 0:
                    return {
                        "pssm_id": pssm_id,
                        "chrom": chrom,
                        "start": start,
                        "end": end,
                        "mode": "density",
                        "abs_thresh": abs_thresh,
                        "rel_thresh": rel_thresh,
                        "min_score": min_sc,
                        "max_score": max_sc,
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
                    "abs_thresh": abs_thresh,
                    "rel_thresh": rel_thresh,
                    "min_score": min_sc,
                    "max_score": max_sc,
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

            hits: list[dict[str, Any]] = []
            strands_to_scan = [1, -1] if strand_mode == "both" else ([1] if strand_mode == "fwd" else [-1])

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
                for offset in valid_idx.tolist():
                    sc = float(scores[offset])
                    rel = max(0.0, min(1.0, (sc - min_sc) / score_range))
                    pos = start + offset
                    hits.append(
                        {
                            "start": pos,
                            "end": pos + pssm_len,
                            "strand": st,
                            "score": round(sc, 3),
                            "rel_score": round(rel, 3),
                            "seq": seq_upper[offset : offset + pssm_len],
                        }
                    )

        total = len(hits)
        truncated = False
        if total > MAX_PSSM_HITS_RETURNED:
            hits.sort(key=lambda h: -h["score"])
            hits = hits[:MAX_PSSM_HITS_RETURNED]
            truncated = True
        hits.sort(key=lambda h: (h["start"], -h["score"]))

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
