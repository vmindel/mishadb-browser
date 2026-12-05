"""Thread-safe pymisha query engine for the IGV-style genome browser.

Follows pymisha-core and pymisha-anti-patterns conventions strictly:
- Sets gsetroot once at init (A2).
- Disables internal multitasking for web-server thread safety (A3).
- Overwrites internal virtual tracks directly without redundant gvtrack_rm (A5).
- Unifies binned queries sharing the same effective bin size into a single gextract (A10).
- Applies NaN-to-zero replacement inside misha expressions, not post-extract (A11).
- Uses integer division for midpoints (A7) and percentiles= for gquantiles (A16).
"""

from __future__ import annotations

import math
import os
import re
import threading
from collections import OrderedDict
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import pymisha as pm
import yaml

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
MAX_NATIVE_SPARSE_SPAN = 500_000
MAX_NATIVE_SPARSE_POINTS = 50_000
MAX_INTERVALS_RETURNED = 3_000
MAX_SEQUENCE_SPAN = 50_000
MAX_PSSM_HITS_SPAN = 250_000
MAX_PSSM_HITS_RETURNED = 1_500
INTERVAL_CACHE_LIMIT = 24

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


def _clean_float_list(arr: np.ndarray) -> list[float | None]:
    """Convert a float numpy array into JSON-safe Python floats/None."""
    out: list[float | None] = []
    for val in arr.tolist():
        if val is None or (isinstance(val, float) and (math.isnan(val) or math.isinf(val))):
            out.append(None)
        else:
            out.append(float(val))
    return out


class MishaEngine:
    """Wraps a connected pymisha database with fast viewport queries and caching."""

    def __init__(self, db_path: str | Path, datasets: list[str] | None = None):
        self.db_path = str(Path(db_path).expanduser().resolve())
        self.datasets = [str(Path(d).expanduser().resolve()) for d in (datasets or [])]
        self._lock = threading.RLock()

        with self._lock:
            pm.CONFIG["multitasking"] = False
            pm.CONFIG["max_data_size"] = 50_000_000
            pm.gsetroot(self.db_path)
            for ds in self.datasets:
                pm.gdataset_load(ds)

            self.gdb_info = pm.gdb_info()
            self.genome_name = self._read_genome_name()

            # Build chromosome table
            chrom_df = self.gdb_info.get("chromosomes")
            if chrom_df is None or len(chrom_df) == 0:
                all_iv = pm.gintervals_all()
                chrom_records = [
                    {"chrom": str(r["chrom"]), "size": int(r["end"])}
                    for _, r in all_iv.iterrows()
                ]
            else:
                chrom_records = [
                    {"chrom": str(r["chrom"]), "size": int(r["size"])}
                    for _, r in chrom_df.iterrows()
                ]
            chrom_records.sort(key=lambda r: _natural_chrom_key(r["chrom"]))
            self.chromosomes: list[dict[str, Any]] = chrom_records
            self.chrom_sizes: dict[str, int] = {r["chrom"]: r["size"] for r in chrom_records}

            # Catalog tracks & interval sets
            self._track_names: list[str] = sorted(pm.gtrack_ls() or [])
            self._interval_names: list[str] = sorted(pm.gintervals_ls() or [])
            self._track_info_cache: dict[str, dict[str, Any]] = {}
            if len(self._track_names) <= 500:
                for t in self._track_names:
                    self._get_track_info_locked(t)

            # Detect special annotation sets
            self.cytoband_set = self._find_interval_set(
                ["cytoband", "intervs.global.cytoband"]
            )
            self.exons_set = self._find_interval_set(
                ["exons", "intervs.global.exon", "intervs.global.exons"]
            )
            self.tss_set = self._find_interval_set(["tss", "intervs.global.tss"])
            self.utr5_set = self._find_interval_set(["utr5", "intervs.global.utr5"])
            self.utr3_set = self._find_interval_set(["utr3", "intervs.global.utr3"])

        # Caches
        self._iv_cache: OrderedDict[tuple[str, str], dict[str, Any]] = OrderedDict()
        self._gene_chrom_cache: OrderedDict[str, dict[str, Any]] = OrderedDict()
        self._cytoband_cache: dict[str, list[dict[str, Any]]] = {}
        self._gene_index: list[dict[str, Any]] | None = None
        self._gene_index_lock = threading.Lock()
        self._user_vtracks: dict[str, dict[str, Any]] = {}
        self._pssms: dict[str, dict[str, Any]] = {}
        self._pssms.update(load_builtin_pssms())
        self._pssms.update(load_db_pssms(Path(self.db_path)))

        # Kick off lightweight background build of the gene search index
        if self.exons_set or self.tss_set:
            t = threading.Thread(target=self._ensure_gene_index, daemon=True)
            t.start()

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
        """Refresh catalog if tracks/intervals were added on disk."""
        with self._lock:
            pm.gdb_reload()
            self._track_names = sorted(pm.gtrack_ls() or [])
            self._interval_names = sorted(pm.gintervals_ls() or [])
            self._track_info_cache.clear()
            if len(self._track_names) <= 500:
                for t in self._track_names:
                    self._get_track_info_locked(t)
            self._iv_cache.clear()
            self._gene_chrom_cache.clear()
            self._cytoband_cache.clear()
            self._pssms.update(load_db_pssms(Path(self.db_path)))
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
                    tracks.append({"name": t, "type": "unknown", "bin_size": None, "description": ""})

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
                        (g for g in genes["records"] if len(g["exons"]) >= 2 and not g["geneName"].startswith("Gm")),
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
        if chrom not in self.chrom_sizes:
            raise ValueError(f"Unknown chromosome: {chrom}")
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
        if not re.match(r"^[A-Za-z_][A-Za-z0-9_]*$", name):
            raise ValueError(
                "Virtual track name must be a valid Python identifier (letters, digits, underscores; cannot start with a digit)."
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
    ) -> dict[str, Any]:
        chrom, start, end = self.clamp_region(chrom, start, end)
        span = end - start
        target_bins = max(200, min(2400, int(max(300, width_px) * 1.25)))
        auto_binsize = max(1, math.ceil(span / target_bins))
        min_safe_bin = max(1, math.ceil(span / MAX_BINS_PER_TRACK))

        results: dict[str, dict[str, Any]] = {}
        # Group binned queries by effective_binsize so we make ONE gextract per bin size (Rule 2 / A10)
        binned_groups: dict[int, list[dict[str, Any]]] = {}
        sparse_native_jobs: list[dict[str, Any]] = []

        with self._lock:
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
                                "track": tname,
                                "func": func,
                                "nan_as_zero": nan_as_zero,
                                "auto_binsize": auto_binsize,
                                "min_safe_bin": min_safe_bin,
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
                    vt_name = f"_mb_q_{idx}"
                    vt_kwargs: dict[str, Any] = {"func": func}
                    if sshift:
                        vt_kwargs["sshift"] = sshift
                    if eshift:
                        vt_kwargs["eshift"] = eshift
                    pm.gvtrack_create(vt_name, src=tname, **vt_kwargs)

                    expr = (
                        f"np.where(np.isnan({vt_name}), 0, {vt_name})"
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
                        f"np.where(np.isnan(({raw_expr})), 0, ({raw_expr}))"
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

                    vt_name = f"_mb_q_{idx}"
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
                        f"np.where(np.isnan({vt_name}), 0, {vt_name})"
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
                        vt_name = f"_mb_fb_{tid}"
                        pm.gvtrack_create(vt_name, src=tname, func=job["func"])
                        expr = (
                            f"np.where(np.isnan({vt_name}), 0, {vt_name})"
                            if job["nan_as_zero"]
                            else vt_name
                        )
                        binned_groups.setdefault(eff_bin, []).append(
                            {
                                "id": tid,
                                "col": f"fb_{tid}",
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
                    self._unpack_binned_df(df, jobs, results)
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
                            self._unpack_binned_df(df_one, [j], results)
                        except Exception as exc:
                            results[j["id"]] = {
                                "id": j["id"],
                                "error": str(exc),
                                "requested_binsize": j["requested_binsize"],
                                "effective_binsize": eff_bin,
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
    ) -> None:
        if df is None or len(df) == 0:
            for j in jobs:
                results[j["id"]] = {
                    "id": j["id"],
                    "mode": "binned",
                    "requested_binsize": j["requested_binsize"],
                    "effective_binsize": j["effective_binsize"],
                    "clamped": j["clamped"],
                    "func": j["func"],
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
            finite = vals[np.isfinite(vals)]
            results[j["id"]] = {
                "id": j["id"],
                "mode": "binned",
                "requested_binsize": j["requested_binsize"],
                "effective_binsize": j["effective_binsize"],
                "clamped": j["clamped"],
                "func": j["func"],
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
        with self._lock:
            if chrom:
                if chrom not in self.chrom_sizes:
                    raise ValueError(f"Unknown chromosome: {chrom}")
                scope = pm.gintervals(chrom, 0, self.chrom_sizes[chrom])
            else:
                scope = pm.gintervals_all()
            full_expr = (
                f"np.where(np.isnan(({expr})), 0, ({expr}))" if nan_as_zero else expr
            )
            kwargs: dict[str, Any] = {"percentiles": p, "intervals": scope}
            if iterator is not None:
                kwargs["iterator"] = int(iterator)
            q = pm.gquantiles(full_expr, **kwargs)
            val = float(np.asarray(q).ravel()[0])
            if math.isnan(val) or math.isinf(val):
                val_out: float | None = None
            else:
                val_out = val
            return {"expr": expr, "percentile": p, "chrom": chrom, "value": val_out}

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

        with self._lock:
            if chrom:
                if chrom not in self.chrom_sizes:
                    raise ValueError(f"Unknown chromosome: {chrom}")
                scope = pm.gintervals(chrom, 0, self.chrom_sizes[chrom])
            else:
                scope = pm.gintervals_all()

            peaks = pm.gscreen(expr, intervals=scope, iterator=it)
            if peaks is None or len(peaks) == 0:
                return {"expr": expr, "chrom": chrom, "iterator": it, "total": 0, "regions": []}

            peaks = pm.gintervals_canonic(peaks)
            total = int(len(peaks))

            scores: np.ndarray | None = None
            if rank_track and rank_track.strip():
                rt = rank_track.strip()
                # Score each screened interval by max signal (Rule 1: vtrack in C++)
                if pm.gtrack_exists(rt):
                    pm.gvtrack_create("_mb_scr_rank", src=rt, func="max")
                    score_expr = "_mb_scr_rank"
                else:
                    score_expr = rt
                sub_peaks = peaks if total <= 25_000 else peaks.iloc[:25_000].reset_index(drop=True)
                sc_df = pm.gextract(score_expr, intervals=sub_peaks, iterator=sub_peaks, colnames=["score"])
                if sc_df is not None and len(sc_df) == len(sub_peaks):
                    # A14: restore input order by intervalID before pairing
                    sc_df = sc_df.sort_values("intervalID")
                    scores = sc_df["score"].to_numpy(dtype=np.float64, copy=False)
                    peaks = sub_peaks

            if scores is not None:
                order = np.argsort(np.where(np.isfinite(scores), -scores, np.inf))[:max_regions]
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
                sub = peaks.iloc[:max_regions]
                regions = [
                    {
                        "chrom": str(row.chrom),
                        "start": int(row.start),
                        "end": int(row.end),
                    }
                    for row in sub.itertuples(index=False)
                ]

        return {
            "expr": expr,
            "chrom": chrom,
            "iterator": it,
            "total": total,
            "truncated": total > len(regions),
            "regions": regions,
        }

    # ------------------------------------------------------------------
    # Reference DNA sequence
    # ------------------------------------------------------------------

    def query_sequence(self, chrom: str, start: int, end: int) -> dict[str, Any]:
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
        if chrom not in self.chrom_sizes:
            raise ValueError(f"Unknown chromosome: {chrom}")
        if chrom in self._cytoband_cache:
            return {
                "chrom": chrom,
                "size": self.chrom_sizes[chrom],
                "bands": self._cytoband_cache[chrom],
            }
        bands: list[dict[str, Any]] = []
        if self.cytoband_set:
            with self._lock:
                df = pm.gintervals_load(self.cytoband_set, chrom=chrom)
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
        self._cytoband_cache[chrom] = bands
        return {"chrom": chrom, "size": self.chrom_sizes[chrom], "bands": bands}

    # ------------------------------------------------------------------
    # Interval sets (cached per chrom with O(log N) prefix_max_end slicing)
    # ------------------------------------------------------------------

    def _load_interval_chrom(self, name: str, chrom: str) -> dict[str, Any]:
        key = (name, chrom)
        cached = self._iv_cache.get(key)
        if cached is not None:
            self._iv_cache.move_to_end(key)
            return cached

        with self._lock:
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

    def _load_genes_for_chrom(self, chrom: str) -> dict[str, Any]:
        cached = self._gene_chrom_cache.get(chrom)
        if cached is not None:
            self._gene_chrom_cache.move_to_end(chrom)
            return cached

        if not self.exons_set:
            empty = {
                "records": [],
                "starts": np.empty(0, dtype=np.int64),
                "ends": np.empty(0, dtype=np.int64),
                "prefix_max_end": np.empty(0, dtype=np.int64),
            }
            self._gene_chrom_cache[chrom] = empty
            return empty

        with self._lock:
            df = pm.gintervals_load(self.exons_set, chrom=chrom)

        if df is None or len(df) == 0:
            empty = {
                "records": [],
                "starts": np.empty(0, dtype=np.int64),
                "ends": np.empty(0, dtype=np.int64),
                "prefix_max_end": np.empty(0, dtype=np.int64),
            }
            self._gene_chrom_cache[chrom] = empty
            return empty

        has_gene = "geneName" in df.columns
        has_name = "name" in df.columns
        has_strand = "strand" in df.columns

        grouped: dict[tuple[str, str, int], list[tuple[int, int]]] = {}
        for row in df.itertuples(index=False):
            tx = str(getattr(row, "name")) if has_name and pd.notna(getattr(row, "name")) else ""
            gene = str(getattr(row, "geneName")) if has_gene and pd.notna(getattr(row, "geneName")) else tx
            strand = int(getattr(row, "strand")) if has_strand and pd.notna(getattr(row, "strand")) else 0
            key = (tx or gene, gene or tx, strand)
            grouped.setdefault(key, []).append((int(row.start), int(row.end)))

        records: list[dict[str, Any]] = []
        for (tx, gene, strand), exons in grouped.items():
            exons.sort()
            records.append(
                {
                    "name": tx,
                    "geneName": gene,
                    "strand": strand,
                    "start": exons[0][0],
                    "end": max(e[1] for e in exons),
                    "exons": [[s, e] for s, e in exons],
                }
            )

        records.sort(key=lambda r: (r["start"], r["end"]))
        starts = np.array([r["start"] for r in records], dtype=np.int64)
        ends = np.array([r["end"] for r in records], dtype=np.int64)
        prefix_max_end = np.maximum.accumulate(ends) if len(ends) else np.empty(0, dtype=np.int64)
        entry = {
            "records": records,
            "starts": starts,
            "ends": ends,
            "prefix_max_end": prefix_max_end,
        }
        self._gene_chrom_cache[chrom] = entry
        while len(self._gene_chrom_cache) > 12:
            self._gene_chrom_cache.popitem(last=False)
        return entry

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
            # Keep the longest / richest-exon transcript per geneName
            best: dict[str, dict[str, Any]] = {}
            for g in matched:
                gn = g["geneName"]
                cur = best.get(gn)
                if cur is None or (len(g["exons"]), g["end"] - g["start"]) > (
                    len(cur["exons"]),
                    cur["end"] - cur["start"],
                ):
                    best[gn] = g
            matched = sorted(best.values(), key=lambda r: (r["start"], r["end"]))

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

            label_col = "geneName" if "geneName" in df.columns else ("geneSymbol" if "geneSymbol" in df.columns else ("name" if "name" in df.columns else None))
            if not label_col:
                self._gene_index = []
                return self._gene_index

            has_strand = "strand" in df.columns
            # Group by (label_col, chrom) to get full gene span per chromosome
            agg_dict: dict[str, Any] = {"start": "min", "end": "max"}
            if has_strand:
                agg_dict["strand"] = "first"
            grouped = df.dropna(subset=[label_col]).groupby([label_col, "chrom"], as_index=False).agg(agg_dict)

            # Prefer canonical (non-alt) chromosomes when deduplicating by gene symbol
            best_by_gene: dict[str, dict[str, Any]] = {}
            for row in grouped.itertuples(index=False):
                sym = str(getattr(row, label_col))
                chrom = str(row.chrom)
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
            if q in self.chrom_sizes:
                return {"chrom": q, "start": 0, "end": self.chrom_sizes[q]}
            return None
        chrom = m.group(1)
        if chrom not in self.chrom_sizes:
            # Try prepending chr if omitted
            alt = f"chr{chrom}"
            if alt in self.chrom_sizes:
                chrom = alt
            else:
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
                while pssm_id in self._pssms and self._pssms[pssm_id]["source"] == "builtin":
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
    ) -> dict[str, Any]:
        chrom, start, end = self.clamp_region(chrom, start, end)
        span = end - start
        rel_thresh = max(0.0, min(1.0, float(rel_thresh)))

        with self._lock:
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
