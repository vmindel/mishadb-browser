"""Genome-wide jobs (quantiles, screens) and the worker process that runs them."""

from __future__ import annotations

import multiprocessing as mp
import threading
from concurrent.futures import (
    CancelledError,
    TimeoutError as FuturesTimeoutError,
    ProcessPoolExecutor,
)
from concurrent.futures.process import BrokenProcessPool
from typing import Any

from . import worker
from .engine_common import HeavyQueryTimeout, StaleRequestError, log


def _screen_payload(expr: str, chrom: str | None, iterator: int, res: dict[str, Any]) -> dict[str, Any]:
    """query_screen() answer built from a worker.run_screen() result."""
    regions = res["regions"]
    return {
        "expr": expr,
        "chrom": chrom,
        "iterator": iterator,
        "total": res["total"],
        "truncated": res["total"] > len(regions),
        "ranked": res["ranked"],
        "rank_note": res["rank_note"],
        "regions": regions,
    }


def _terminate_pool_procs(procs: list[Any]) -> None:
    """Terminate live worker processes quickly, escalating to SIGKILL if needed."""
    alive: list[Any] = []
    for proc in procs:
        if proc is None:
            continue
        try:
            if proc.is_alive():
                proc.terminate()
                alive.append(proc)
        except Exception:
            log.warning("Could not terminate heavy-query worker", exc_info=True)
    for proc in alive:
        try:
            proc.join(timeout=0.2)
            if proc.is_alive():
                proc.kill()
                proc.join(timeout=2)
        except Exception:
            log.warning("Could not kill heavy-query worker", exc_info=True)


class HeavyQueryMixin:
    """Worker process management and genome-wide queries. Mixed into MishaEngine."""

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

    def _get_pool_locked(self) -> ProcessPoolExecutor:
        """Caller holds self._pool_lock."""
        if self._closing:
            raise RuntimeError("Engine is shutting down")
        if self._pool is None:
            self._pool = ProcessPoolExecutor(max_workers=1, mp_context=mp.get_context("spawn"))
        return self._pool

    def _get_pool(self) -> ProcessPoolExecutor:
        with self._pool_lock:
            return self._get_pool_locked()

    def _get_pool_for_gate(self, gate: threading.Lock, catalog_version: int) -> ProcessPoolExecutor | None:
        """Atomically verify gate and catalog_version while fetching/creating the pool."""
        with self._lock, self._pool_lock:
            if self._closing:
                raise RuntimeError("Engine is shutting down")
            if catalog_version != self._catalog_version:
                raise StaleRequestError("Heavy query superseded by DB/dataset reload")
            if gate is not self._heavy_gate:
                return None
            return self._get_pool_locked()

    def warm_worker(self) -> None:
        """Start the worker process and connect it to the DB in the background."""
        try:
            with self._lock:
                db_path = self.db_path
                datasets = list(self.datasets)
                catalog_version = self._catalog_version
                with self._pool_lock:
                    if self._closing or self._heavy_gate.locked():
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
            with self._lock, self._pool_lock:
                if self._closing:
                    raise RuntimeError("Engine is shutting down")
                if ctx["catalog_version"] != self._catalog_version:
                    raise StaleRequestError("Heavy query superseded by DB/dataset reload")
                gate = self._heavy_gate
            if not gate.acquire(timeout=-1 if timeout is None else timeout):
                raise HeavyQueryTimeout(
                    f"The heavy-query worker was still busy after {timeout:g} s; try again later."
                )
            try:
                pool: ProcessPoolExecutor | None = None
                # Starting / submitting to the pool: any failure here means the worker is
                # unusable (e.g. PermissionError where semaphores are disabled, or
                # "cannot schedule new futures after shutdown").
                try:
                    get_pool_overridden = (
                        "_get_pool" in self.__dict__
                        or type(self)._get_pool is not HeavyQueryMixin._get_pool
                    )
                    if get_pool_overridden:
                        with self._lock, self._pool_lock:
                            if self._closing:
                                raise RuntimeError("Engine is shutting down")
                            if ctx["catalog_version"] != self._catalog_version:
                                raise StaleRequestError("Heavy query superseded by DB/dataset reload")
                            if gate is not self._heavy_gate:
                                continue
                        pool = self._get_pool()
                    else:
                        pool = self._get_pool_for_gate(gate, ctx["catalog_version"])
                        if pool is None:
                            continue  # the pool was replaced while we waited
                    future = pool.submit(fn, ctx, *args)
                    # Taken now because shutdown() drops the pool's process table.
                    procs = list((getattr(pool, "_processes", None) or {}).values())
                except (OSError, RuntimeError) as exc:
                    with self._lock:
                        stale = ctx["catalog_version"] != self._catalog_version
                    if stale:
                        raise StaleRequestError("Heavy query superseded by DB/dataset reload") from exc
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
                    with self._pool_lock:
                        closing = self._closing
                    if closing:
                        raise RuntimeError("Engine is shutting down") from exc
                    raise StaleRequestError("Heavy query cancelled by DB/dataset reload") from exc
                except BrokenProcessPool as exc:
                    with self._lock:
                        stale = ctx["catalog_version"] != self._catalog_version
                    if stale:
                        raise StaleRequestError("Heavy query superseded by DB/dataset reload") from exc
                    with self._pool_lock:
                        closing = self._closing
                    if closing:
                        raise RuntimeError("Engine is shutting down") from exc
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
            procs = list((getattr(pool, "_processes", None) or {}).values()) if pool is not None else []
        if pool is not None:
            pool.shutdown(wait=False, cancel_futures=True)
            _terminate_pool_procs(procs)

    def shutdown(self) -> None:
        with self._pool_lock:
            self._closing = True
            pool, self._pool = self._pool, None
            procs = list((getattr(pool, "_processes", None) or {}).values()) if pool is not None else []
        if pool is not None:
            pool.shutdown(wait=False, cancel_futures=True)
            _terminate_pool_procs(procs)

    def _reset_worker_pool_locked(self) -> None:
        """Drop the current worker process so the next job spawns against updated DB/datasets."""
        self._discard_pool()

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
                return _screen_payload(expr, chrom, it, res)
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
        return _screen_payload(expr, chrom, it, res)
