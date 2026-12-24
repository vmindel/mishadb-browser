"""Single-file interval sets: parsed once, off the engine lock, and kept per chromosome.

pymisha reads the whole file of a single-file (not "big") interval set even when asked for
one chromosome, so such a set is read once here and every chromosome is served from memory.
The read is pure file parsing; only the path lookup and the chromosome-name normalisation
depend on the open database, and only those hold ``self._lock``.

Lock rules: never wait for another thread's read while holding ``self._lock`` (that read
needs the lock to finish); ``self._cache_lock`` guards the store and the in-flight reads.
"""

from __future__ import annotations

import os
from concurrent.futures import Future
from typing import Any

import numpy as np
import pandas as pd
import pymisha as pm
from pymisha import intervals as pm_intervals

from .engine_common import log


# Memory budget for the parsed single-file sets, over all sets together.
DEFAULT_INTERVAL_SET_CACHE_BYTES = 1024**3
# Rough cost of one DataFrame object beyond its columns (matters for genomes of many scaffolds).
_PIECE_OVERHEAD_BYTES = 4096
# Times a read is redone because the catalog changed, before doing it under the engine lock.
_MAX_STALE_READS = 2

_STALE = object()  # the catalog changed while a set was being read


class _Not1DIntervalSetError(ValueError):
    """Raised when a parsed interval-set file is clearly 2D rather than 1D."""


def _read_set_file(path: str) -> Any:
    """pymisha's (private) reader for one interval-set file. Pure parsing: no database state."""
    return pm_intervals._load_serialized_dataframe(path)


def _interval_entry(df: pd.DataFrame | None, columns: list[dict[str, Any]]) -> dict[str, Any]:
    """What query_intervals slices: rows sorted by start, with their coordinate arrays."""
    if df is None or len(df) == 0:
        return {
            "df": pd.DataFrame(),
            "starts": np.empty(0, dtype=np.int64),
            "ends": np.empty(0, dtype=np.int64),
            "prefix_max_end": np.empty(0, dtype=np.int64),
            "columns": columns,
        }
    starts = np.ascontiguousarray(df["start"].to_numpy(dtype=np.int64))
    ends = np.ascontiguousarray(df["end"].to_numpy(dtype=np.int64))
    return {
        "df": df,
        "starts": starts,
        "ends": ends,
        "prefix_max_end": np.maximum.accumulate(ends),
        "columns": columns,
    }


def _compact_columns(df: pd.DataFrame) -> pd.DataFrame:
    """Shrink columns without changing any value read back from them."""
    out: dict[str, Any] = {}
    for col in df.columns:
        ser = df[col]
        if col in ("start", "end"):
            pass
        elif isinstance(ser.dtype, pd.StringDtype) or (
            ser.dtype == object and pd.api.types.infer_dtype(ser, skipna=True) == "string"
        ):
            if ser.nunique() <= len(ser) // 2:
                ser = ser.astype("category")
        elif isinstance(ser.dtype, np.dtype) and ser.dtype.kind == "i":
            ser = pd.to_numeric(ser, downcast="integer")
        out[col] = ser
    return pd.DataFrame(out, index=df.index)


class _IntervalSet:
    """One parsed set, split by chromosome.

    Each chromosome holds its rows sorted by start (as query_intervals needs them) and each
    row's position in the file, from which the file order is rebuilt for the gene code.
    """

    def __init__(self, df: pd.DataFrame | None, columns: list[dict[str, Any]], version: int):
        self.columns = columns
        self.version = version
        self.retained = False  # kept in the engine's store (False when over the budget)
        self.nbytes = 0
        self._chroms: dict[str, tuple[dict[str, Any], np.ndarray]] = {}
        self._schema: pd.DataFrame | None = None
        if df is None:
            return
        # A deep copy: a slice would keep every column of the whole file alive.
        self._schema = df.iloc[0:0].copy()
        if len(df) == 0:
            return

        df = _compact_columns(df)
        categoricals = [c for c in df.columns if isinstance(df[c].dtype, pd.CategoricalDtype)]
        # Every chromosome shares these, so they are counted once.
        self.nbytes = sum(int(df[c].cat.categories.memory_usage(deep=True)) for c in categoricals)

        codes, names = pd.factorize(df["chrom"])
        order = np.argsort(codes, kind="stable")  # file order within each chromosome
        bounds = np.searchsorted(codes[order], np.arange(len(names) + 1))
        for i, name in enumerate(names):
            positions = order[bounds[i]:bounds[i + 1]]
            # The same sort, on the same values, as the per-chromosome path: ties match it.
            part = df.take(positions).reset_index(drop=True).sort_values("start")
            pos = positions[part.index.to_numpy()].astype(np.int32)
            part = part.reset_index(drop=True)
            entry = _interval_entry(part, columns)
            self._chroms[str(name)] = (entry, pos)

            usage = part.memory_usage(deep=True).drop(labels=categoricals)
            self.nbytes += int(usage.sum()) + pos.nbytes + _PIECE_OVERHEAD_BYTES
            self.nbytes += sum(part[c].cat.codes.to_numpy().nbytes for c in categoricals)
            self.nbytes += entry["prefix_max_end"].nbytes
            # starts / ends are normally views into the frame; count them when they are copies.
            self.nbytes += sum(a.nbytes for a in (entry["starts"], entry["ends"]) if a.base is None)

    def entry(self, chrom: str) -> dict[str, Any]:
        piece = self._chroms.get(chrom)
        return piece[0] if piece is not None else _interval_entry(None, self.columns)

    def rows(self, chrom: str | None = None) -> pd.DataFrame | None:
        """Rows of one chromosome (or all of them) in file order, like pm.gintervals_load."""
        if chrom is None:
            pieces = list(self._chroms.values())
        else:
            pieces = [self._chroms[chrom]] if chrom in self._chroms else []
        if not pieces:
            return self._schema.copy() if self._schema is not None else None
        if len(pieces) == 1:
            df, pos = pieces[0][0]["df"], pieces[0][1]
        else:
            df = pd.concat([entry["df"] for entry, _ in pieces], ignore_index=True)
            pos = np.concatenate([p for _, p in pieces])
        return df.take(np.argsort(pos)).reset_index(drop=True)


class IntervalSetStoreMixin:
    """Memory-bounded store of parsed single-file interval sets. Mixed into MishaEngine."""

    def _clear_interval_sets(self) -> None:
        """Forget every parsed set. Caller holds self._cache_lock."""
        self._iv_sets.clear()
        self._iv_sets_bytes = 0

    def _lookup_interval_set(self, name: str) -> _IntervalSet | None:
        """The stored set, marked as recently used. Caller holds self._cache_lock."""
        hit = self._iv_sets.get(name)
        if hit is not None:
            self._iv_sets.move_to_end(name)
        return hit

    def _single_file_path_locked(self, name: str) -> str | None:
        """The file of a single-file 1D set; None for big (directory) and 2D sets."""
        if pm.gintervals_is_bigset(name):
            return None
        path = str(pm.gintervals_path(name))
        return path if path.endswith(".interv") and os.path.isfile(path) else None

    def _get_interval_set(self, name: str) -> _IntervalSet | None:
        """The parsed set, reading it if needed; None if ``name`` is not a single-file 1D set."""
        stale_reads = 0
        while True:
            with self._cache_lock:
                hit = self._lookup_interval_set(name)
            if hit is not None:
                return hit
            with self._lock:
                version = self._catalog_version
                path = self._single_file_path_locked(name)
                if path is None:
                    return None
                if stale_reads >= _MAX_STALE_READS:  # the catalog keeps changing
                    return self._load_interval_set(name, path, version)
            if self._lock._is_owned():
                # Our caller holds the engine lock: waiting for another thread's read,
                # which needs that lock to finish, would deadlock.
                built = self._load_interval_set(name, path, version)
            else:
                built = self._join_interval_set_load(name, path, version)
            if built is not None:
                return built
            stale_reads += 1

    def _join_interval_set_load(self, name: str, path: str, version: int) -> _IntervalSet | None:
        """Read a set, or wait for the thread already reading it. None: the catalog changed."""
        key = (name, version)
        with self._cache_lock:
            hit = self._lookup_interval_set(name)
            if hit is not None:
                return hit
            flight = self._iv_flights.get(key)
            owner = flight is None
            if owner:
                flight = self._iv_flights[key] = Future()
        if not owner:
            return flight.result()
        try:
            built = self._load_interval_set(name, path, version)
        except BaseException as exc:
            flight.set_exception(exc)
            raise
        else:
            flight.set_result(built)
            return built
        finally:
            with self._cache_lock:
                self._iv_flights.pop(key, None)

    def _load_interval_set(self, name: str, path: str, version: int) -> _IntervalSet | None:
        """Read, split and (within the budget) store a set. None: the catalog changed."""
        df = self._load_set_frame(name, path, version)
        if df is _STALE:
            return None
        if df is not None and len(df) > 0 and not {"chrom", "start", "end"}.issubset(df.columns):
            raise ValueError(f"Interval set '{name}' is not a 1D interval set.")
        with self._cache_lock:
            columns = self._iv_columns_cache.get(name)
        describe = columns is None and df is not None and len(df) > 0
        if describe:
            columns = self._describe_set_rows(df)  # from the whole set, in file order
        built = _IntervalSet(df, columns or [], version)

        with self._cache_lock:
            if self._catalog_version != version:
                return None
            if describe:
                self._iv_columns_cache[name] = columns
            if self._iv_sets_max_bytes > 0 and built.nbytes <= self._iv_sets_max_bytes:
                previous = self._iv_sets.pop(name, None)
                if previous is not None:
                    self._iv_sets_bytes -= previous.nbytes
                built.retained = True
                self._iv_sets[name] = built
                self._iv_sets_bytes += built.nbytes
                while self._iv_sets_bytes > self._iv_sets_max_bytes:
                    _, evicted = self._iv_sets.popitem(last=False)
                    self._iv_sets_bytes -= evicted.nbytes
            elif self._iv_sets_max_bytes > 0:
                log.info(
                    "Interval set %s takes %d bytes, over the %d byte budget: not kept",
                    name, built.nbytes, self._iv_sets_max_bytes,
                )
        return built

    def _load_set_frame(self, name: str, path: str, version: int) -> Any:
        """What pm.gintervals_load(name) returns, or _STALE if the catalog changed."""
        try:
            return self._read_set_off_lock(path, version)
        except _Not1DIntervalSetError as exc:
            with self._lock:
                if self._catalog_version != version:
                    return _STALE
            raise ValueError(f"Interval set '{name}' is not a 1D interval set.") from exc
        except Exception as exc:
            log.warning(
                "Reading interval set %s outside the engine lock failed (%s: %s); "
                "using pm.gintervals_load under the lock",
                name, type(exc).__name__, exc,
            )
        with self._lock:
            if self._catalog_version != version:
                return _STALE
            return pm.gintervals_load(name)

    def _read_set_off_lock(self, path: str, version: int) -> Any:
        """Parse the file without the engine lock, then normalise it as pymisha would.

        pymisha's normalisation needs the open genome, so it is run (under the lock) on one
        row per chromosome name and then repeated on all rows. Raises whenever the file or
        that result is not what this expects; the caller then uses the public call.
        """
        raw = _read_set_file(path)
        if not isinstance(raw, pd.DataFrame):
            raise TypeError(f"unexpected reader result: {type(raw).__name__}")
        cols = set(raw.columns)
        if {"chrom1", "start1", "end1"}.issubset(cols) and not {"chrom", "start", "end"}.issubset(cols):
            raise _Not1DIntervalSetError("interval set is not a 1D interval set")
        if not {"chrom", "start", "end"}.issubset(cols):
            raise TypeError(f"unexpected reader result: {type(raw).__name__}")
        if len(raw) == 0:
            return raw.copy(deep=False)
        if pd.api.types.is_numeric_dtype(raw["chrom"]):
            raise TypeError("chromosomes stored as numbers")
        codes, _ = pd.factorize(raw["chrom"])
        if (codes < 0).any():
            raise ValueError("missing chromosome names")
        probe = raw.iloc[np.unique(codes, return_index=True)[1]].reset_index(drop=True)

        with self._lock:
            if self._catalog_version != version:
                return _STALE
            normal = pm.gintervals_load(probe)

        if normal is None or len(normal) != len(probe) or list(normal.columns) != list(probe.columns):
            raise ValueError("pymisha's normalisation changed the rows or columns")
        dtypes = {
            c: normal[c].dtype for c in probe.columns if c != "chrom" and normal[c].dtype != probe[c].dtype
        }
        # pymisha must have done nothing to these rows beyond names and column types.
        expected = probe.astype(dtypes)
        expected["chrom"] = normal["chrom"]
        if not expected.equals(normal):
            raise ValueError("pymisha's normalisation changed values")

        df = raw.astype(dtypes) if dtypes else raw.copy(deep=False)
        # Two stored names may be aliases of one chromosome.
        canon_codes, canon_names = pd.factorize(normal["chrom"])
        df["chrom"] = pd.Categorical.from_codes(canon_codes[codes], categories=canon_names)
        return df

    def _load_set_rows(self, name: str, chrom: str | None = None) -> pd.DataFrame | None:
        """pm.gintervals_load(name, chrom=chrom), through the store for single-file sets."""
        whole = self._get_interval_set(name)
        if whole is not None:
            return whole.rows(chrom)
        with self._lock:
            return pm.gintervals_load(name, chrom=chrom)
