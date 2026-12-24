"""Cytobands, interval sets, genes, the gene index and locus search."""

from __future__ import annotations

import math
import re
import threading
from typing import Any

import numpy as np
import pandas as pd
import pymisha as pm

from .engine_common import StaleRequestError
from .engine_intervalsets import _interval_entry


MAX_INTERVALS_RETURNED = 3_000
INTERVAL_CACHE_LIMIT = 24
INTERVAL_COLOR_CATEGORIES = 40  # max distinct text values for a column to be offered as a colour category
INTERVAL_COLOR_INT_CATEGORIES = 12  # integer columns with at most this many distinct values are categories
INTERVAL_DESCRIBE_MAX_ROWS = 200_000  # rows used to describe an interval set's columns
INTERVAL_DESCRIBE_MAX_SHARDS = 64  # leading chromosomes read from a big (directory) interval set
GENE_CACHE_LIMIT = 12
# Exons of one transcript name further apart than this are treated as separate loci.
MAX_TRANSCRIPT_EXON_GAP = 5_000_000

_GENE_SYMBOL_COLS = ("geneName", "geneSymbol", "gene_name", "symbol", "gene", "gene_id")
_TX_ID_COLS = ("name", "kgID", "transcript", "txName", "transcript_id", "id")


def _sample_interval_rows(df: pd.DataFrame) -> pd.DataFrame:
    """Deterministic row subsample used to describe the columns of big interval sets."""
    if len(df) <= INTERVAL_DESCRIBE_MAX_ROWS:
        return df
    picked = np.random.default_rng(0).choice(len(df), INTERVAL_DESCRIBE_MAX_ROWS, replace=False)
    return df.iloc[np.sort(picked)]


def _pick_col(columns: Any, candidates: tuple[str, ...]) -> str | None:
    col_set = set(columns)
    for c in candidates:
        if c in col_set:
            return c
    return None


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


class IntervalsMixin:
    """Cytobands, interval sets, genes and locus search. Mixed into MishaEngine."""

    def _start_gene_index_build(self) -> None:
        with self._lock:
            has_source = bool(self.exons_set or self.tss_set)
        if has_source:
            threading.Thread(target=self._ensure_gene_index, daemon=True).start()

    def _refresh_gene_index_async(self) -> None:
        # Invalidation happens via _catalog_version != _gene_index_version under self._lock.
        self._start_gene_index_build()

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

    def _load_interval_chrom(
        self,
        name: str,
        chrom: str,
        view_token: tuple[str, int] | None = None,
    ) -> dict[str, Any]:
        key = (name, chrom)
        with self._cache_lock:
            cached = self._iv_cache.get(key)
            if cached is not None:
                self._iv_cache.move_to_end(key)
                return cached
            whole = self._lookup_interval_set(name)
        if whole is not None:
            return whole.entry(chrom)

        with self._lock:
            self.check_view(view_token)
            ver = self._catalog_version
            if not pm.gintervals_exists(name):
                raise ValueError(f"Interval set not found: {name}")

        # A single-file set is parsed once, whole, and off the engine lock.
        try:
            whole = self._get_interval_set(name)
        except Exception as exc:
            with self._lock:
                if self._catalog_version != ver:
                    raise StaleRequestError("Interval query superseded by DB/dataset reload") from exc
            raise
        self.check_view(view_token)
        if whole is not None:
            entry = whole.entry(chrom)
            if not whole.retained:  # over the memory budget: keep this chromosome only
                self._cache_interval_entry(key, entry, whole.version)
            return entry

        with self._lock:
            self.check_view(view_token)
            if self._catalog_version != ver:
                raise StaleRequestError("Interval query superseded by DB/dataset reload")
            # Columns are described once per set, so colours don't change between chromosomes.
            with self._cache_lock:
                columns = self._iv_columns_cache.get(name)
            described = None  # rows to describe the set by, on a columns-cache miss
            if columns is None and not pm.gintervals_is_bigset(name):
                # A single-file 2D set, rejected below.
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

        if df is not None and len(df) > 0:
            if not {"start", "end"}.issubset(df.columns):
                raise ValueError(f"Interval set '{name}' is not a 1D interval set.")
            df = df.sort_values("start").reset_index(drop=True)
        entry = _interval_entry(df, columns)
        self._cache_interval_entry(key, entry, ver)
        return entry

    def _describe_set_rows(self, df: pd.DataFrame) -> list[dict[str, Any]]:
        return self._describe_interval_columns(_sample_interval_rows(df))

    def _cache_interval_entry(self, key: tuple[str, str], entry: dict[str, Any], ver: int) -> None:
        with self._cache_lock:
            if self._catalog_version == ver:
                self._iv_cache[key] = entry
                while len(self._iv_cache) > INTERVAL_CACHE_LIMIT:
                    self._iv_cache.popitem(last=False)

    def query_intervals(
        self,
        name: str,
        chrom: str,
        start: int,
        end: int,
        view_token: tuple[str, int] | None = None,
    ) -> dict[str, Any]:
        self.check_view(view_token)
        chrom, start, end = self.clamp_region(chrom, start, end)
        entry = self._load_interval_chrom(name, chrom, view_token=view_token)
        self.check_view(view_token)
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
                if isinstance(val, (bool, np.bool_)):
                    rec[col] = str(bool(val))
                elif isinstance(val, (np.integer, int)):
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

    def _load_genes_for_chrom(
        self,
        chrom: str,
        view_token: tuple[str, int] | None = None,
    ) -> dict[str, Any]:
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
        attempts = 0
        while True:
            with self._lock:
                self.check_view(view_token)
                ver = self._catalog_version
                exons_set = self.exons_set
                if attempts > 0 and self.resolve_chrom(chrom) is None:
                    raise StaleRequestError("Gene query superseded by DB/dataset reload")
            if not exons_set:
                return self._cache_genes(chrom, empty, ver)
            try:
                df = self._load_set_rows(exons_set, chrom)
            except Exception as exc:
                with self._lock:
                    if self._catalog_version == ver:
                        raise
                attempts += 1
                if attempts >= 3:
                    raise StaleRequestError("Gene query superseded by DB/dataset reload") from exc
                continue
            with self._lock:
                self.check_view(view_token)
                if self._catalog_version != ver:
                    attempts += 1
                    if attempts >= 3:
                        raise StaleRequestError("Gene query superseded by DB/dataset reload")
                    continue
                break
        if df is None or len(df) == 0:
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
        view_token: tuple[str, int] | None = None,
    ) -> dict[str, Any]:
        self.check_view(view_token)
        chrom, start, end = self.clamp_region(chrom, start, end)
        entry = self._load_genes_for_chrom(chrom, view_token=view_token)
        self.check_view(view_token)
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

            try:
                df = self._load_set_rows(source_set)
            except Exception:
                with self._lock:
                    if self._catalog_version == ver:
                        raise
                return []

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
