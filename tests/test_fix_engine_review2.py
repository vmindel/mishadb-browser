"""Regression tests for review-2 engine, track-header, concurrency, interval, and DB-runtime fixes.

All tests run on synthetic temporary Misha DBs or pure-Python unit doubles.
"""

from __future__ import annotations

import logging
import os
import threading
from concurrent.futures import Future
from concurrent.futures.process import BrokenProcessPool
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import pymisha as pm
import pytest
from pymisha import _r_serialize

from misha_browser import engine_heavy as heavy_mod
from misha_browser import engine_intervalsets as store_mod
from misha_browser import engine_trackfiles as trackfiles_mod
from misha_browser.engine import MishaEngine, StaleRequestError


CHROM_LEN = 4096
WAIT = 20.0


def _make_db(db_dir: Path, chroms: tuple[str, ...] = ("chr1", "chr2")) -> Path:
    (db_dir / "tracks").mkdir(parents=True, exist_ok=True)
    (db_dir / "seq").mkdir(parents=True, exist_ok=True)
    (db_dir / "chrom_sizes.txt").write_text(
        "".join(f"{c}\t{CHROM_LEN}\n" for c in chroms),
        encoding="utf-8",
    )
    for chrom in chroms:
        (db_dir / "seq" / f"{chrom}.seq").write_bytes(b"ACGT" * (CHROM_LEN // 4))
    pm.CONFIG["multitasking"] = False
    pm.gsetroot(str(db_dir))
    starts = np.arange(0, CHROM_LEN, 64, dtype=np.int64)
    ivs = pd.DataFrame({"chrom": [chroms[0]] * len(starts), "start": starts, "end": starts + 64})
    pm.gtrack_create_dense("sig.dense", "Synthetic dense track", ivs, np.ones(len(starts)), 64, 0.0)
    return db_dir


class _Toy1DModel:
    def __init__(self, cache_key: str = "toy1d_rev2") -> None:
        self.seq_len = 128
        self.bin_size = 1
        self.out_window = 64
        self.stride = 64
        self.batch_size = 16
        self.track_names = ["sig"]
        self.cache_key = cache_key
        self.rc_average = False
        self.device = "cpu"
        self.vplot_len_min = 40
        self.vplot_len_step = 4
        self.vplot_n_len_bins = 16

    def score(self, codes: np.ndarray, heads: list[str] | None = None) -> dict[str, np.ndarray]:
        n = np.asarray(codes).shape[0]
        return {"sig": np.ones((n, 64), dtype=np.float32)}

    def predict_2d_vplot(self, x_ohe: np.ndarray) -> dict[str, np.ndarray]:
        shape = (np.asarray(x_ohe).shape[0], 16, 64)
        return {"left": np.ones(shape, np.float32), "right": np.ones(shape, np.float32)}

    def validate_contact_map(self, head: str) -> None:
        return None

    def predict_contact_maps(self, x_ohe: np.ndarray, heads: list[str], *, rc_average: bool = False) -> dict[str, Any]:
        return {h: np.ones((np.asarray(x_ohe).shape[0], 8, 8), np.float32) for h in heads}


def _count_name_loads(monkeypatch: pytest.MonkeyPatch) -> list[tuple[str, str | None]]:
    calls: list[tuple[str, str | None]] = []
    real = pm.gintervals_load

    def load(intervals_set, chrom=None, *args, **kwargs):
        if isinstance(intervals_set, str):
            calls.append((intervals_set, chrom))
        return real(intervals_set, chrom, *args, **kwargs)

    monkeypatch.setattr(pm, "gintervals_load", load)
    return calls


# ---------------------------------------------------------------------------
# 1. engine_trackfiles.py
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    "payload, expected",
    [
        (b"", {}),
        (b"\x00", {}),
        (b"\x00\x00", {}),
        (b"description\x00hello\x00", {"description": "hello"}),
        (b"description\x00\x00created.by\x00alice\x00", {"description": "", "created.by": "alice"}),
        (b"a\x00\x00b\x00\x00", {"a": "", "b": ""}),
        (b"a\x001\x00orphan\x00", {"a": "1"}),
        (b"a\x001\x00\x00", {"a": "1"}),
        (b"\x00val\x00k\x00v\x00", {"k": "v"}),
        (b"k\x00", {}),
    ],
)
def test_read_track_attributes_preserves_empty_values(tmp_path: Path, payload: bytes, expected: dict[str, str]):
    tdir = tmp_path / "trk.track"
    tdir.mkdir()
    (tdir / ".attributes").write_bytes(payload)
    assert trackfiles_mod._read_track_attributes_file(str(tdir)) == expected


class _FakeDirEntry:
    def __init__(self, name: str) -> None:
        self.name = name

    def is_file(self) -> bool:
        return True


class _FakeScanDir:
    def __init__(self, entries: list[_FakeDirEntry]) -> None:
        self._entries = entries

    def __enter__(self) -> list[_FakeDirEntry]:
        return self._entries

    def __exit__(self, *_exc: object) -> bool:
        return False


def test_sniff_track_dir_skips_non_track_and_text_files(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    tdir = tmp_path / "plain.track"
    tdir.mkdir()
    (tdir / "README").write_bytes(b"This is a track\n")
    (tdir / "ABOUT").write_bytes(b"Track documentation\n")
    (tdir / "notes.txt").write_bytes((64).to_bytes(4, "little", signed=True))
    (tdir / "bad_hdr").write_bytes((-16).to_bytes(4, "little", signed=True))
    (tdir / "short").write_bytes(b"ab")
    (tdir / "chr1").write_bytes((-1).to_bytes(4, "little", signed=True))

    ordered = [_FakeDirEntry(n) for n in ("README", "ABOUT", "notes.txt", "bad_hdr", "short", "chr1")]
    real_scandir = os.scandir
    monkeypatch.setattr(
        os,
        "scandir",
        lambda p: _FakeScanDir(ordered) if str(p) == str(tdir) else real_scandir(p),
    )
    assert trackfiles_mod._sniff_track_dir(str(tdir)) == ("sparse", 1, None)

    (tdir / "chr1").write_bytes((64).to_bytes(4, "little", signed=True))
    assert trackfiles_mod._sniff_track_dir(str(tdir)) == ("dense", 1, 64)

    # Only text/invalid files -> None rather than misclassifying ASCII as a huge bin_size.
    only_text = tmp_path / "text_only.track"
    only_text.mkdir()
    (only_text / "ABOUT").write_bytes(b"Track documentation\n")
    (only_text / "bad_hdr").write_bytes((-16).to_bytes(4, "little", signed=True))
    monkeypatch.setattr(
        os,
        "scandir",
        lambda p: _FakeScanDir([_FakeDirEntry("ABOUT"), _FakeDirEntry("bad_hdr")])
        if str(p) == str(only_text)
        else real_scandir(p),
    )
    assert trackfiles_mod._sniff_track_dir(str(only_text)) is None

    # Indexed dense track.dat is not capped by the non-indexed ASCII heuristic.
    idx_dir = tmp_path / "idx_dense.track"
    idx_dir.mkdir()
    (idx_dir / "track.idx").write_bytes(b"MISHATDX" + (0).to_bytes(4, "little") + (0).to_bytes(4, "little"))
    (idx_dir / "track.dat").write_bytes((200_000_000).to_bytes(4, "little", signed=True))
    assert trackfiles_mod._sniff_track_dir(str(idx_dir)) == ("dense", 1, 200_000_000)


# ---------------------------------------------------------------------------
# 2. engine_inference.py
# ---------------------------------------------------------------------------


def test_referenced_model_vtracks_matches_dot_prefixes(tmp_path: Path):
    eng = MishaEngine(_make_db(tmp_path / "db"), initial_models={"toy": _Toy1DModel()})
    try:
        eng.register_model_vtrack(model_alias="toy", head="sig", name="toy_sig")
        eng._model_vtracks["mod"] = {"model_alias": "toy", "head": "sig"}
        eng._model_vtracks["mod.head"] = {"model_alias": "toy", "head": "sig"}

        assert eng._referenced_model_vtracks_locked("toy_sig.clip(0)") == ["toy_sig"]
        assert eng._referenced_model_vtracks_locked("toy_sig.astype(float)") == ["toy_sig"]
        assert eng._referenced_model_vtracks_locked("np.maximum(toy_sig.clip(0), toy_sig.astype(float))") == ["toy_sig"]
        assert eng._referenced_model_vtracks_locked("mod.head.clip(0)") == ["mod.head"]
        assert eng._referenced_model_vtracks_locked("mod.head + mod.clip(0)") == ["mod.head", "mod"]
        assert eng._referenced_model_vtracks_locked("np.log1p(sig.dense)") == []

        assert eng._signals_use_models_locked([{"kind": "expr", "expr": "toy_sig.clip(0)"}]) is True
        with pytest.raises(ValueError, match="Whole-genome gquantiles is disabled"):
            eng.query_quantile("toy_sig.clip(0)", chrom=None)
        with pytest.raises(ValueError, match="Whole-genome gscreen is disabled"):
            eng.query_screen("toy_sig.clip(0) > 0", chrom=None)
    finally:
        eng.shutdown()


# ---------------------------------------------------------------------------
# 3. engine_heavy.py
# ---------------------------------------------------------------------------


def test_get_pool_for_gate_prevents_stale_gate_submit(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    eng = MishaEngine(_make_db(tmp_path / "db"))
    try:
        created: list[Any] = []
        active_submits: list[int] = []
        pool_lock = threading.Lock()

        class _FakePool:
            def __init__(self, **_kw: Any) -> None:
                self.id = len(created)
                self._processes: dict[int, Any] = {}
                self.shutdown_called = False
                self.submit_count = 0
                created.append(self)

            def submit(self, fn: Any, *args: Any) -> Future:
                with pool_lock:
                    self.submit_count += 1
                    active_submits.append(self.id)
                fut: Future = Future()
                fut.set_result(self.id)
                return fut

            def shutdown(self, **_kw: Any) -> None:
                self.shutdown_called = True
                self._processes.clear()

        monkeypatch.setattr(heavy_mod, "ProcessPoolExecutor", _FakePool)

        old_gate = eng._heavy_gate
        ver = eng._catalog_version
        pool0 = eng._get_pool_for_gate(old_gate, ver)
        assert pool0 is created[0]

        eng._discard_pool(expected=pool0)
        assert eng._heavy_gate is not old_gate
        # Stale gate must return None rather than returning the replacement pool.
        assert eng._get_pool_for_gate(old_gate, ver) is None

        # New gate gets a brand-new pool, never pool0.
        new_gate = eng._heavy_gate
        pool1 = eng._get_pool_for_gate(new_gate, ver)
        assert pool1 is created[1] and pool1 is not pool0

        # Mismatched catalog_version raises StaleRequestError even with current gate.
        with pytest.raises(StaleRequestError):
            eng._get_pool_for_gate(new_gate, ver - 1)

        # Simulated TOCTOU: thread A acquires old_gate, then _discard_pool swaps the gate
        # while thread B acquires new_gate and runs; thread A must NOT submit to thread B's pool.
        eng._discard_pool(expected=pool1)
        entered_a = threading.Event()
        release_a = threading.Event()
        real_get_pool_for_gate = eng._get_pool_for_gate
        first_call = {"flag": True}

        def _delayed_get_pool(gate: threading.Lock, catalog_version: int):
            if first_call["flag"]:
                first_call["flag"] = False
                entered_a.set()
                assert release_a.wait(WAIT)
            return real_get_pool_for_gate(gate, catalog_version)

        monkeypatch.setattr(eng, "_get_pool_for_gate", _delayed_get_pool)
        out_a: dict[str, Any] = {}

        def _run_a() -> None:
            out_a["res"] = eng._run_heavy(lambda _ctx: "a")

        t_a = threading.Thread(target=_run_a, daemon=True)
        t_a.start()
        assert entered_a.wait(WAIT)
        # Swap gate while thread A already holds the old gate.
        eng._discard_pool()
        res_b = eng._run_heavy(lambda _ctx: "b")
        release_a.set()
        t_a.join(WAIT)
        assert not t_a.is_alive()
        # Both jobs completed cleanly on valid gates (A retried with the new gate).
        assert res_b == out_a["res"]
        assert active_submits.count(res_b) == 2
    finally:
        eng.shutdown()
    with pytest.raises(RuntimeError, match="shutting down"):
        eng._get_pool_for_gate(eng._heavy_gate, eng._catalog_version)


def test_discard_pool_and_shutdown_terminate_live_worker_procs(tmp_path: Path):
    eng = MishaEngine(_make_db(tmp_path / "db"))

    class _FakeProc:
        def __init__(self, *, resist_term: bool) -> None:
            self.resist_term = resist_term
            self.alive = True
            self.events: list[str] = []

        def is_alive(self) -> bool:
            return self.alive

        def terminate(self) -> None:
            self.events.append("terminate")
            if not self.resist_term:
                self.alive = False

        def join(self, timeout: float | None = None) -> None:
            self.events.append(f"join:{timeout}")

        def kill(self) -> None:
            self.events.append("kill")
            self.alive = False

    class _FakePool:
        def __init__(self, proc: _FakeProc) -> None:
            self._processes = {1: proc}
            self.events: list[str] = []

        def shutdown(self, wait: bool = True, cancel_futures: bool = False) -> None:
            self.events.append(f"shutdown:{wait}:{cancel_futures}")
            # Mirror ProcessPoolExecutor dropping _processes on shutdown.
            self._processes.clear()

    # _discard_pool terminates and escalates to kill when SIGTERM is ignored.
    proc1 = _FakeProc(resist_term=True)
    pool1 = _FakePool(proc1)
    eng._pool = pool1
    eng._discard_pool(expected=pool1)
    assert pool1.events == ["shutdown:False:True"]
    assert proc1.events == ["terminate", "join:0.2", "kill", "join:2"]

    # shutdown captures procs before clearing and terminates live worker.
    proc2 = _FakeProc(resist_term=False)
    pool2 = _FakePool(proc2)
    eng._pool = pool2
    eng.shutdown()
    assert pool2.events == ["shutdown:False:True"]
    assert proc2.events == ["terminate", "join:0.2"]


def test_run_heavy_broken_pool_checks_stale_and_closing(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    eng = MishaEngine(_make_db(tmp_path / "db"))
    try:
        submits = 0

        class _StaleBrokenPool:
            def submit(self, fn: Any, *args: Any) -> Future:
                nonlocal submits
                submits += 1
                eng._catalog_version += 1
                fut: Future = Future()
                fut.set_exception(BrokenProcessPool("killed on reload"))
                return fut

            def shutdown(self, **_kw: Any) -> None:
                pass

        with monkeypatch.context() as mp:
            ctx = eng._worker_ctx()
            mp.setattr(eng, "_get_pool", lambda: _StaleBrokenPool())
            with pytest.raises(StaleRequestError):
                eng._run_heavy(lambda _ctx: 1, ctx=ctx)
        assert submits == 1

        submits = 0

        class _ClosingBrokenPool:
            def submit(self, fn: Any, *args: Any) -> Future:
                nonlocal submits
                submits += 1
                eng._closing = True
                fut: Future = Future()
                fut.set_exception(BrokenProcessPool("killed on shutdown"))
                return fut

            def shutdown(self, **_kw: Any) -> None:
                pass

        with monkeypatch.context() as mp:
            ctx = eng._worker_ctx()
            mp.setattr(eng, "_get_pool", lambda: _ClosingBrokenPool())
            with pytest.raises(RuntimeError, match="shutting down"):
                eng._run_heavy(lambda _ctx: 1, ctx=ctx)
        assert submits == 1
    finally:
        eng._closing = False
        eng.shutdown()


def test_warm_worker_skips_when_heavy_gate_locked(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    eng = MishaEngine(_make_db(tmp_path / "db"))
    try:
        called = []

        class _BoomPool:
            def __init__(self, **_kw: Any) -> None:
                called.append("created")

        monkeypatch.setattr(heavy_mod, "ProcessPoolExecutor", _BoomPool)
        with eng._heavy_gate:
            eng.warm_worker()
        assert called == []
        assert eng._pool is None
    finally:
        eng.shutdown()


# ---------------------------------------------------------------------------
# 4. engine_intervals.py
# ---------------------------------------------------------------------------


def test_query_intervals_serializes_bool_columns_as_strings(tmp_path: Path):
    db = _make_db(tmp_path / "db")
    df = pd.DataFrame(
        {
            "chrom": ["chr1", "chr1"],
            "start": [10, 50],
            "end": [20, 60],
            "flag_bool": pd.Series([True, False], dtype=bool),
        }
    )
    pm.gintervals_save(df, "bool_ivs")
    eng = MishaEngine(db)
    try:
        res = eng.query_intervals("bool_ivs", "chr1", 0, 200)
        by_col = {c["name"]: c for c in res["columns"]}
        assert by_col["flag_bool"] == {"name": "flag_bool", "kind": "cat", "values": ["False", "True"]}
        assert [it["flag_bool"] for it in res["items"]] == ["True", "False"]

        # Verify both Python bool and np.bool_ values serialize as "True"/"False" even in object columns.
        mixed = pd.DataFrame(
            {
                "chrom": ["chr1", "chr1"],
                "start": [10, 50],
                "end": [20, 60],
                "py_flag": pd.Series([False, True], dtype=object),
                "np_flag": pd.Series([np.bool_(True), np.bool_(False)], dtype=object),
            }
        )
        cols = eng._describe_interval_columns(mixed)
        with eng._cache_lock:
            eng._iv_cache[("obj_bool_ivs", "chr1")] = store_mod._interval_entry(mixed, cols)
        res_obj = eng.query_intervals("obj_bool_ivs", "chr1", 0, 200)
        by_obj = {c["name"]: c for c in res_obj["columns"]}
        assert by_obj["py_flag"]["values"] == ["False", "True"]
        assert by_obj["np_flag"]["values"] == ["False", "True"]
        assert [it["py_flag"] for it in res_obj["items"]] == ["False", "True"]
        assert [it["np_flag"] for it in res_obj["items"]] == ["True", "False"]
    finally:
        eng.shutdown()


def test_query_intervals_and_query_genes_check_view_token(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    db = _make_db(tmp_path / "db")
    pm.gintervals_save(
        pd.DataFrame({"chrom": ["chr1"], "start": [10], "end": [20], "name": ["tx1"]}),
        "ivs",
    )
    pm.gintervals_save(
        pd.DataFrame({"chrom": ["chr1"], "start": [10], "end": [50], "name": ["tx1"], "geneSymbol": ["G1"]}),
        "exons",
    )
    eng = MishaEngine(db)
    try:
        # Stale token rejected up front.
        eng.note_view_request("c1", 5)
        stale_tok = ("c1", 4)
        with pytest.raises(StaleRequestError):
            eng.query_intervals("ivs", "chr1", 0, 200, view_token=stale_tok)
        with pytest.raises(StaleRequestError):
            eng.query_genes("chr1", 0, 200, view_token=stale_tok)

        # Token becomes stale while waiting on _get_interval_set (query_intervals).
        tok_iv = eng.note_view_request("c1", 6)
        real_get = eng._get_interval_set

        def _supersede_iv(name: str):
            res = real_get(name)
            eng.note_view_request("c1", 7)
            return res

        monkeypatch.setattr(eng, "_get_interval_set", _supersede_iv)
        with pytest.raises(StaleRequestError):
            eng.query_intervals("ivs", "chr1", 0, 200, view_token=tok_iv)
        monkeypatch.setattr(eng, "_get_interval_set", real_get)

        # Token becomes stale while waiting on _load_set_rows (query_genes).
        eng._gene_chrom_cache.clear()
        tok_g = eng.note_view_request("c1", 8)
        real_rows = eng._load_set_rows

        def _supersede_g(name: str, chrom: str | None = None):
            res = real_rows(name, chrom)
            eng.note_view_request("c1", 9)
            return res

        monkeypatch.setattr(eng, "_load_set_rows", _supersede_g)
        with pytest.raises(StaleRequestError):
            eng.query_genes("chr1", 0, 200, view_token=tok_g)
    finally:
        eng.shutdown()


def test_load_interval_chrom_db_switch_toctou_raises_stale(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    db = _make_db(tmp_path / "db")
    pm.gintervals_save(
        pd.DataFrame({"chrom": ["chr1"], "start": [10], "end": [20], "name": ["a"]}),
        "ivs",
    )
    eng = MishaEngine(db)
    try:
        # Case 1: _get_interval_set returns None after catalog version changed.
        def _switch_and_none(_name: str):
            eng._catalog_version += 1
            return None

        monkeypatch.setattr(eng, "_get_interval_set", _switch_and_none)
        with pytest.raises(StaleRequestError):
            eng._load_interval_chrom("ivs", "chr1")

        # Case 2: _get_interval_set raises after catalog version changed.
        def _switch_and_boom(_name: str):
            eng._catalog_version += 1
            raise RuntimeError("interval set vanished in new db")

        monkeypatch.setattr(eng, "_get_interval_set", _switch_and_boom)
        with pytest.raises(StaleRequestError):
            eng._load_interval_chrom("ivs", "chr1")
    finally:
        eng.shutdown()


def test_load_genes_for_chrom_retries_on_db_switch_with_fresh_version(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
):
    db1 = _make_db(tmp_path / "db1", chroms=("chr1", "chr2"))
    pm.gintervals_save(
        pd.DataFrame({"chrom": ["chr1"], "start": [10], "end": [50], "name": ["tx1"], "geneSymbol": ["OLD_G"]}),
        "exons",
    )
    db2 = _make_db(tmp_path / "db2", chroms=("chr1", "chr2"))
    pm.gintervals_save(
        pd.DataFrame({"chrom": ["chr1"], "start": [100], "end": [200], "name": ["tx2"], "gene_name": ["NEW_G"]}),
        "exons",
    )
    db3 = _make_db(tmp_path / "db3", chroms=("chrZ",))
    pm.gintervals_save(
        pd.DataFrame({"chrom": ["chrZ"], "start": [10], "end": [50], "name": ["tx3"], "gene_name": ["Z_G"]}),
        "exons",
    )

    pm.gsetroot(str(db1))
    monkeypatch.setattr(MishaEngine, "_start_gene_index_build", lambda self: None)
    eng = MishaEngine(db1, allow_runtime_db_switch=True)
    try:
        real_load_rows = eng._load_set_rows
        switched = {"done": False}

        def _switch_once(name: str, chrom: str | None = None):
            if not switched["done"]:
                switched["done"] = True
                eng.switch_db(db2)
            return real_load_rows(name, chrom)

        monkeypatch.setattr(eng, "_load_set_rows", _switch_once)
        entry = eng._load_genes_for_chrom("chr1")
        assert [r["geneName"] for r in entry["records"]] == ["NEW_G"]
        # Must be cached under db2's catalog version and resolve db2's label col.
        assert "chr1" in eng._gene_chrom_cache
        assert eng.gene_label_col == "gene_name"

        # Cross-genome switch during _load_genes_for_chrom raises StaleRequestError.
        eng._gene_chrom_cache.clear()
        switched["done"] = False

        def _switch_cross_genome(name: str, chrom: str | None = None):
            if not switched["done"]:
                switched["done"] = True
                eng.switch_db(db3)
            return real_load_rows(name, chrom)

        monkeypatch.setattr(eng, "_load_set_rows", _switch_cross_genome)
        with pytest.raises(StaleRequestError):
            eng._load_genes_for_chrom("chr1")
    finally:
        eng.shutdown()


# ---------------------------------------------------------------------------
# 5. engine_intervalsets.py
# ---------------------------------------------------------------------------


def test_empty_1d_interval_set_read_off_lock_without_warning(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, caplog: pytest.LogCaptureFixture
):
    db = _make_db(tmp_path / "db")
    empty_df = pd.DataFrame(
        {
            "chrom": pd.Series([], dtype=object),
            "start": pd.Series([], dtype=np.int64),
            "end": pd.Series([], dtype=np.int64),
            "name": pd.Series([], dtype=object),
        }
    )
    pm.gintervals_save(
        pd.DataFrame({"chrom": ["chr1"], "start": [0], "end": [10], "name": ["tmp"]}),
        "empty1d",
    )
    _r_serialize.write_dataframe(db / "tracks" / "empty1d.interv", empty_df)

    eng = MishaEngine(db)
    try:
        loads = _count_name_loads(monkeypatch)
        with caplog.at_level(logging.WARNING, logger="misha_browser.engine"):
            res = eng.query_intervals("empty1d", "chr1", 0, 100)
            rows = eng._load_set_rows("empty1d", "chr1")
        assert res["total"] == 0 and res["items"] == []
        assert rows is not None and len(rows) == 0 and list(rows.columns) == ["chrom", "start", "end", "name"]
        assert loads == []
        assert not any("outside the engine lock failed" in rec.message for rec in caplog.records)
    finally:
        eng.shutdown()


def test_2d_interval_set_rejected_off_lock_without_warning(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, caplog: pytest.LogCaptureFixture
):
    db = _make_db(tmp_path / "db")
    pairs = pd.DataFrame(
        {
            "chrom1": ["chr1"],
            "start1": [0],
            "end1": [10],
            "chrom2": ["chr2"],
            "start2": [20],
            "end2": [30],
        }
    )
    pm.gintervals_save(pairs, "pairs2d")
    pm.gintervals_save(pairs.copy(), "empty2d")
    _r_serialize.write_dataframe(db / "tracks" / "empty2d.interv", pairs.iloc[0:0].copy())

    eng = MishaEngine(db)
    try:
        loads = _count_name_loads(monkeypatch)
        with caplog.at_level(logging.WARNING, logger="misha_browser.engine"):
            for name in ("pairs2d", "empty2d"):
                with pytest.raises(ValueError, match="not a 1D interval set"):
                    eng.query_intervals(name, "chr1", 0, 100)
        assert loads == []
        assert not any("outside the engine lock failed" in rec.message for rec in caplog.records)
    finally:
        eng.shutdown()


def test_interval_set_rows_returns_schema_copy():
    schema_df = pd.DataFrame(
        {
            "chrom": pd.Series([], dtype=object),
            "start": pd.Series([], dtype=np.int64),
            "end": pd.Series([], dtype=np.int64),
            "name": pd.Series([], dtype=object),
        }
    )
    iv_set = store_mod._IntervalSet(schema_df, [], version=1)
    first = iv_set.rows("chr1")
    assert first is not None
    first["mutated"] = 123
    second = iv_set.rows("chr1")
    assert second is not None
    assert list(second.columns) == ["chrom", "start", "end", "name"]


def test_zero_budget_does_not_retain_empty_interval_set(tmp_path: Path):
    db = _make_db(tmp_path / "db")
    empty_df = pd.DataFrame(
        {
            "chrom": pd.Series([], dtype=object),
            "start": pd.Series([], dtype=np.int64),
            "end": pd.Series([], dtype=np.int64),
        }
    )
    pm.gintervals_save(
        pd.DataFrame({"chrom": ["chr1"], "start": [0], "end": [10]}),
        "empty1d_zero",
    )
    _r_serialize.write_dataframe(db / "tracks" / "empty1d_zero.interv", empty_df)

    eng = MishaEngine(db, interval_set_cache_bytes=0)
    try:
        res = eng.query_intervals("empty1d_zero", "chr1", 0, 100)
        assert res["total"] == 0
        assert not eng._iv_sets
        assert eng._iv_sets_bytes == 0
    finally:
        eng.shutdown()


# ---------------------------------------------------------------------------
# 6. engine_db.py
# ---------------------------------------------------------------------------


def test_reload_db_restores_catalog_on_failure_and_clears_2d_hic_caches(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
):
    db = _make_db(tmp_path / "db")
    ds = tmp_path / "ds"
    (ds / "tracks").mkdir(parents=True, exist_ok=True)
    (ds / "chrom_sizes.txt").write_text((db / "chrom_sizes.txt").read_text(encoding="utf-8"), encoding="utf-8")
    pm.gsetroot(str(db))
    model = _Toy1DModel()
    eng = MishaEngine(db, initial_models={"toy": model}, allow_runtime_db_switch=True)
    try:
        eng._models["toy"].update(supports_hic=True, hic_bin_size=16)

        def _populate_caches() -> None:
            eng.query_model_2d("chr1", 0, 128, [{"id": "v", "model_alias": "toy", "feature": "cuts"}])
            eng.query_hic("chr1", 0, 64, [{"id": "h", "kind": "model_hic", "model_alias": "toy", "head": "c:0"}])
            assert eng._vplot_2d_cache and eng._hic_cache

        # Same-genome load/unload keep 2D and Hi-C caches warm.
        _populate_caches()
        eng.load_dataset(ds)
        assert eng._vplot_2d_cache and eng._hic_cache
        eng.unload_dataset(ds)
        assert eng._vplot_2d_cache and eng._hic_cache

        # reload_db clears 2D and Hi-C caches on success.
        eng.reload_db()
        assert not eng._vplot_2d_cache and eng._vplot_2d_cache_bytes == 0
        assert not eng._hic_cache and eng._hic_cache_bytes == 0

        # reload_db restores catalog snapshot on failure while still clearing caches.
        _populate_caches()
        orig_tracks = list(eng._track_names)
        orig_pssms = dict(eng._pssms)
        ver_before = eng._catalog_version

        def _half_fail() -> None:
            eng._track_names = ["half.loaded"]
            raise RuntimeError("reload catalog boom")

        monkeypatch.setattr(eng, "_load_catalog_locked", _half_fail)
        with pytest.raises(RuntimeError, match="reload catalog boom"):
            eng.reload_db()
        assert eng._track_names == orig_tracks
        assert eng._pssms == orig_pssms
        assert eng._catalog_version > ver_before
        assert not eng._vplot_2d_cache and eng._vplot_2d_cache_bytes == 0
        assert not eng._hic_cache and eng._hic_cache_bytes == 0
    finally:
        eng.shutdown()


def test_switch_db_failed_rollback_clears_session_state(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    db1 = _make_db(tmp_path / "db1", chroms=("chr1",))
    db2 = _make_db(tmp_path / "db2", chroms=("chrA",))
    pm.gsetroot(str(db1))
    eng = MishaEngine(db1, initial_models={"toy": _Toy1DModel()}, allow_runtime_db_switch=True)
    try:
        eng._models["toy"].update(supports_hic=True, hic_bin_size=16)
        eng.create_vtrack(name="vt_u", src="sig.dense", func="avg")
        eng.register_model_vtrack(model_alias="toy", head="sig", name="vt_m")
        eng.create_seq_edit(
            ops=[{"op": "implant", "chrom": "chr1", "start": 10, "end": 14, "seq": "AAAA"}],
            edit_id="e1",
        )
        eng.query_model_2d("chr1", 0, 128, [{"id": "v", "model_alias": "toy", "feature": "cuts"}])
        eng.query_hic("chr1", 0, 64, [{"id": "h", "kind": "model_hic", "model_alias": "toy", "head": "c:0"}])
        with eng._frag_lock:
            eng._frag_stores["old_frag"] = {"alias": "old_frag"}

        orig_gsetroot = pm.gsetroot
        prev_db = eng.db_path
        restore_called: list[Any] = []
        orig_restore = eng._restore_catalog_snapshot_locked

        def _fail_rollback(path: str) -> None:
            if str(path) == prev_db:
                raise RuntimeError("rollback failed")
            orig_gsetroot(path)

        monkeypatch.setattr(pm, "gsetroot", _fail_rollback)
        monkeypatch.setattr(
            eng,
            "_load_catalog_locked",
            lambda: (_ for _ in ()).throw(RuntimeError("new db boom")),
        )
        monkeypatch.setattr(
            eng,
            "_restore_catalog_snapshot_locked",
            lambda snap: (restore_called.append(snap), orig_restore(snap)),
        )
        with pytest.raises(ValueError, match="Rollback to .* also failed"):
            eng.switch_db(db2)

        assert restore_called == []
        assert eng._user_vtracks == {}
        assert eng._models == {}
        assert eng._model_vtracks == {}
        assert eng._seq_edits == {}
        assert not eng._vplot_2d_cache and eng._vplot_2d_cache_bytes == 0
        assert not eng._hic_cache and eng._hic_cache_bytes == 0
        with eng._frag_lock:
            assert eng._frag_stores == {}
    finally:
        orig_gsetroot(str(db1))
        eng.shutdown()


def test_dead_clear_catalog_caches_removed(tmp_path: Path):
    eng = MishaEngine(_make_db(tmp_path / "db"))
    try:
        assert not hasattr(eng, "_clear_catalog_caches")
    finally:
        eng.shutdown()
