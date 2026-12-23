"""Regression tests for model-inference locking, the heavy-query worker and related fixes.

All tests use synthetic temporary Misha DBs and fake model runners.
"""

from __future__ import annotations

import logging
import os
import threading
import time
import warnings
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import pymisha as pm
import pytest

from misha_browser import fragments as frags_mod
from misha_browser import models as models_mod
from misha_browser import worker as worker_mod
from misha_browser.engine import HeavyQueryTimeout, MishaEngine, StaleRequestError


CHROM_LEN = 8192
WAIT = 30.0


def _build_db(db_dir: Path) -> Path:
    (db_dir / "tracks").mkdir(parents=True, exist_ok=True)
    (db_dir / "seq").mkdir(parents=True, exist_ok=True)
    (db_dir / "chrom_sizes.txt").write_text(f"chr1\t{CHROM_LEN}\n", encoding="utf-8")
    (db_dir / "seq" / "chr1.seq").write_bytes(b"ACGT" * (CHROM_LEN // 4))
    pm.CONFIG["multitasking"] = False
    pm.gsetroot(str(db_dir))
    starts = np.arange(0, CHROM_LEN, 64, dtype=np.int64)
    ivs = pd.DataFrame({"chrom": ["chr1"] * len(starts), "start": starts, "end": starts + 64})
    pm.gtrack_create_dense("sig.dense", "Synthetic dense track", ivs, np.linspace(0.0, 10.0, len(starts)), 64, 0.0)
    return db_dir


class _Blocker:
    """Lets a test park a fake forward pass and release it later."""

    def __init__(self) -> None:
        self.entered = threading.Event()
        self.release = threading.Event()

    def wait(self) -> None:
        self.entered.set()
        assert self.release.wait(WAIT), "fake inference was never released"


class _FakeModel:
    """1D pymisha model source that also offers predicted V-plots and contact maps."""

    def __init__(self, cache_key: str = "fake", fill: float = 1.0) -> None:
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
        self.fill = fill
        self.blocker: _Blocker | None = None
        self.n_calls = 0

    def score(self, codes: np.ndarray, heads: list[str] | None = None) -> dict[str, np.ndarray]:
        return {"sig": np.full((np.asarray(codes).shape[0], 64), self.fill, dtype=np.float32)}

    def _forward(self) -> None:
        self.n_calls += 1
        if self.blocker is not None:
            self.blocker.wait()

    def predict_2d_vplot(self, x_ohe: np.ndarray) -> dict[str, np.ndarray]:
        self._forward()
        shape = (np.asarray(x_ohe).shape[0], 16, 64)
        return {"left": np.full(shape, self.fill, np.float32), "right": np.full(shape, self.fill, np.float32)}

    def validate_contact_map(self, head: str) -> None:
        return None

    def predict_contact_maps(self, x_ohe: np.ndarray, heads: list[str], *, rc_average: bool = False) -> dict[str, Any]:
        self._forward()
        return {h: np.full((np.asarray(x_ohe).shape[0], 8, 8), self.fill, np.float32) for h in heads}


@pytest.fixture
def engine(tmp_path: Path):
    eng = MishaEngine(_build_db(tmp_path / "db"), initial_models={"toy": _FakeModel()})
    _enable_hic(eng, "toy")
    yield eng
    eng.shutdown()


def _enable_hic(eng: MishaEngine, alias: str) -> None:
    eng._models[alias].update(supports_hic=True, hic_bin_size=16)


def _model(eng: MishaEngine, alias: str = "toy") -> _FakeModel:
    return eng._models[alias]["runner"]


def _vplot(eng: MishaEngine, edit_id: str | None = None, alias: str = "toy") -> dict[str, Any]:
    spec = {"id": "v", "model_alias": alias, "feature": "cuts", "edit_id": edit_id}
    return eng.query_model_2d("chr1", 1024, 1152, [spec])["tracks"][0]


def _hic(eng: MishaEngine, edit_id: str | None = None, start: int = 1024) -> dict[str, Any]:
    spec = {"id": "h", "kind": "model_hic", "model_alias": "toy", "head": "c:0", "edit_id": edit_id}
    return eng.query_hic("chr1", start, start + 64, [spec])["tracks"][0]


def _start(fn):
    box: dict[str, Any] = {}

    def run() -> None:
        try:
            box["res"] = fn()
        except BaseException as exc:  # noqa: BLE001 - re-raised in the test thread
            box["exc"] = exc

    thread = threading.Thread(target=run, daemon=True)
    thread.start()
    return thread, box


def _finish(job) -> Any:
    thread, box = job
    thread.join(WAIT)
    assert not thread.is_alive(), "request is blocked"
    if "exc" in box:
        raise box["exc"]
    return box["res"]


def _plain_signal(eng: MishaEngine) -> dict[str, Any]:
    return eng.query_signals("chr1", 0, 1024, 400, [{"id": "s", "kind": "track", "track": "sig.dense"}])["tracks"][0]


def _edit(eng: MishaEngine, seq: str, edit_id: str = "e1", start: int = 1040) -> None:
    op = {"op": "implant", "chrom": "chr1", "start": start, "end": start + len(seq), "seq": seq}
    eng.create_seq_edit(ops=[op], edit_id=edit_id)


# ---------------------------------------------------------------------------
# Inference runs outside the engine lock
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("query", [_vplot, _hic], ids=["vplot", "hic"])
def test_direct_inference_does_not_hold_engine_lock(engine, query):
    blocker = _model(engine).blocker = _Blocker()
    slow = _start(lambda: query(engine))
    try:
        assert blocker.entered.wait(WAIT)
        assert "values" in _finish(_start(lambda: _plain_signal(engine)))
        seq = _finish(_start(lambda: engine.query_sequence("chr1", 0, 16)))
        assert seq["sequence"].upper() == "ACGT" * 4
        assert slow[0].is_alive()
    finally:
        blocker.release.set()
    res = _finish(slow)
    assert "error" not in res, res


def test_model_vtrack_query_waits_without_holding_engine_lock(engine):
    engine.register_model_vtrack(model_alias="toy", head="sig", name="toy_sig")
    blocker = _model(engine).blocker = _Blocker()
    slow = _start(lambda: _vplot(engine))
    try:
        assert blocker.entered.wait(WAIT)
        req = [{"id": "m", "kind": "expr", "expr": "toy_sig", "binsize": 1}]
        queued = _start(lambda: engine.query_signals("chr1", 1024, 1152, 400, req))
        time.sleep(0.5)
        assert queued[0].is_alive(), "model vtrack evaluation must be serialised with direct inference"
        assert "values" in _finish(_start(lambda: _plain_signal(engine)))
    finally:
        blocker.release.set()
    _finish(slow)
    assert _finish(queued)["tracks"][0]["values"][0] == pytest.approx(1.0)


def test_cache_hit_does_not_wait_for_inference(engine):
    first = _vplot(engine)
    other = _FakeModel(cache_key="other")
    engine.register_model_object("other", other)
    other.blocker = _Blocker()
    slow = _start(lambda: _vplot(engine, alias="other"))
    try:
        assert other.blocker.entered.wait(WAIT)
        assert _finish(_start(lambda: _vplot(engine))) == first
    finally:
        other.blocker.release.set()
    _finish(slow)


def test_update_model_waits_for_inference_outside_engine_lock(engine):
    blocker = _model(engine).blocker = _Blocker()
    slow = _start(lambda: _vplot(engine))
    try:
        assert blocker.entered.wait(WAIT)
        update = _start(lambda: engine.update_model("toy", rc_average=True))
        time.sleep(0.5)
        assert update[0].is_alive()
        assert "values" in _finish(_start(lambda: _plain_signal(engine)))
    finally:
        blocker.release.set()
    assert "error" not in _finish(slow)
    assert _finish(update)["rc_average"] is True
    assert len(engine._vplot_2d_cache) == 0


# ---------------------------------------------------------------------------
# Results made stale mid-inference are discarded
# ---------------------------------------------------------------------------


def _while_inferring(eng: MishaEngine, query, change) -> Any:
    blocker = _model(eng).blocker = _Blocker()
    slow = _start(query)
    try:
        assert blocker.entered.wait(WAIT)
        _finish(_start(change))
    finally:
        blocker.release.set()
    return slow


@pytest.mark.parametrize("query", [_vplot, _hic], ids=["vplot", "hic"])
def test_unload_during_inference_discards_result(engine, query):
    slow = _while_inferring(engine, lambda: query(engine), lambda: engine.unload_model("toy"))
    assert "discarded" in _finish(slow)["error"]
    assert not engine._vplot_2d_cache and not engine._hic_cache


@pytest.mark.parametrize("query", [_vplot, _hic], ids=["vplot", "hic"])
def test_edit_change_during_inference_discards_result(engine, query):
    _edit(engine, "AAAA")
    slow = _while_inferring(engine, lambda: query(engine, edit_id="e1"), lambda: _edit(engine, "CCCC"))
    assert "e1" in _finish(slow)["error"]
    assert not engine._vplot_2d_cache and not engine._hic_cache


@pytest.mark.parametrize("query", [_vplot, _hic], ids=["vplot", "hic"])
def test_db_reload_during_inference_is_stale(engine, query):
    slow = _while_inferring(engine, lambda: query(engine), engine.reload_db)
    with pytest.raises(StaleRequestError):
        _finish(slow)
    assert not engine._vplot_2d_cache and not engine._hic_cache


# ---------------------------------------------------------------------------
# Cache keys and clearing
# ---------------------------------------------------------------------------


def test_alias_replacement_clears_both_caches(engine):
    _vplot(engine)
    _hic(engine)
    assert engine._vplot_2d_cache and engine._hic_cache
    engine.register_model_object("toy", _FakeModel(fill=3.0))
    assert not engine._vplot_2d_cache and not engine._hic_cache
    assert engine._vplot_2d_cache_bytes == 0 and engine._hic_cache_bytes == 0


def test_edit_update_evicts_only_that_edit(engine):
    _edit(engine, "AAAA", "e1")
    _edit(engine, "TTTT", "e2")
    for edit_id in (None, "e1", "e2"):
        _vplot(engine, edit_id=edit_id)
        _hic(engine, edit_id=edit_id)

    def edits_in(cache) -> set[str | None]:
        return {k.edit_sig.edit_id if k.edit_sig else None for k in cache}

    assert edits_in(engine._vplot_2d_cache) == edits_in(engine._hic_cache) == {None, "e1", "e2"}
    _edit(engine, "GGGG", "e1")
    assert edits_in(engine._vplot_2d_cache) == edits_in(engine._hic_cache) == {None, "e2"}
    assert engine._hic_cache_bytes == sum(a.nbytes for a in engine._hic_cache.values())


# ---------------------------------------------------------------------------
# Grouped gextract fallback
# ---------------------------------------------------------------------------


def _count_gextract(monkeypatch, fail_on: str, message: str) -> list[list[str]]:
    calls: list[list[str]] = []
    real = pm.gextract

    def fake(exprs, *args, **kwargs):
        exprs = [exprs] if isinstance(exprs, str) else list(exprs)
        calls.append(exprs)
        if any(fail_on in e for e in exprs):
            raise RuntimeError(message)
        return real(exprs, *args, **kwargs)

    monkeypatch.setattr(pm, "gextract", fake)
    return calls


def test_failed_group_is_bisected(engine, monkeypatch):
    reqs = [{"id": f"t{i}", "kind": "expr", "expr": f"sig.dense + {i}", "binsize": 64} for i in range(8)]
    calls = _count_gextract(monkeypatch, "sig.dense + 5", "bad expression")
    out = engine.query_signals("chr1", 0, 1024, 400, reqs)["tracks"]
    assert [("error" in t) for t in out] == [i == 5 for i in range(8)]
    assert len(calls) == 7  # 1 group + 2 per bisection level, not 1 + 8


def test_all_failing_group_costs_at_most_n_plus_three_extracts(engine, monkeypatch):
    reqs = [{"id": f"t{i}", "kind": "expr", "expr": f"sig.dense + {i}", "binsize": 64} for i in range(8)]
    calls = _count_gextract(monkeypatch, "sig.dense", "broken for everyone")
    out = engine.query_signals("chr1", 0, 1024, 400, reqs)["tracks"]
    assert all("broken for everyone" in t["error"] for t in out)
    assert len(calls) == 8 + 3


def test_out_of_memory_does_not_retry_model_expressions(engine, monkeypatch):
    engine.register_model_vtrack(model_alias="toy", head="sig", name="toy_sig")
    reqs = [{"id": f"m{i}", "kind": "expr", "expr": f"toy_sig + {i}", "binsize": 16} for i in range(4)]
    reqs.append({"id": "plain", "kind": "expr", "expr": "sig.dense", "binsize": 16})
    calls = _count_gextract(monkeypatch, "toy_sig", "CUDA out of memory")
    out = engine.query_signals("chr1", 0, 1024, 400, reqs)["tracks"]
    assert all("out of memory" in t["error"] for t in out[:4])
    assert "values" in out[4]
    assert len(calls) == 2


# ---------------------------------------------------------------------------
# Heavy-query worker
# ---------------------------------------------------------------------------


def _pid_after(_ctx: Any, seconds: float) -> int:
    time.sleep(seconds)
    return os.getpid()


def test_heavy_timeout_replaces_stuck_worker(engine):
    engine.heavy_query_timeout = 120.0  # first job pays for spawning the worker
    first_pid = engine._run_heavy(_pid_after, 0.0)
    engine.heavy_query_timeout = 2.0
    with pytest.raises(HeavyQueryTimeout, match="time limit"):
        engine._run_heavy(_pid_after, 600.0)
    with pytest.raises(ProcessLookupError):
        for _ in range(100):
            os.kill(first_pid, 0)
            time.sleep(0.1)
    engine.heavy_query_timeout = 120.0
    assert engine._run_heavy(_pid_after, 0.0) != first_pid


def test_heavy_busy_worker_reports_error(engine):
    engine.heavy_query_timeout = 0.2
    with engine._heavy_gate:
        with pytest.raises(HeavyQueryTimeout, match="busy"):
            engine._run_heavy(_pid_after, 0.0)


def test_heavy_in_process_fallback_is_logged(engine, monkeypatch, caplog):
    def _no_pool():
        raise PermissionError("semaphores disabled")

    monkeypatch.setattr(engine, "_get_pool", _no_pool)
    with caplog.at_level(logging.WARNING, logger="misha_browser.engine"):
        assert engine._run_heavy(_pid_after, 0.0) == os.getpid()
    assert "in-process" in caplog.text and "semaphores disabled" in caplog.text


def test_screen_rank_vtrack_is_removed(engine):
    res = worker_mod.run_screen(None, "sig.dense > 5", "chr1", CHROM_LEN, 64, 10, "sig.dense")
    assert res["ranked"]
    assert "_mb_scr_rank" not in (pm.gvtrack_ls() or [])


# ---------------------------------------------------------------------------
# models.py / fragments.py
# ---------------------------------------------------------------------------


def test_explicit_device_fallback_warns(monkeypatch):
    monkeypatch.setattr(models_mod, "_probe_torch", lambda: (True, "x", ["cpu"]))
    with pytest.warns(RuntimeWarning, match="cuda"):
        assert models_mod.resolve_device("cuda") == "cpu"
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        assert models_mod.resolve_device("auto") == "cpu"
        assert models_mod.resolve_device("cpu") == "cpu"


def test_ml_capabilities_probe_is_cached(monkeypatch):
    probes: list[int] = []

    def _probe():
        probes.append(1)
        return False, None, []

    monkeypatch.setattr(models_mod, "_probe_torch", _probe)
    monkeypatch.setattr(models_mod, "_ML_STATIC_CACHE", {})
    a = models_mod.get_ml_capabilities(genome_name="mm10", max_model_windows=8)
    n_first = len(probes)
    b = models_mod.get_ml_capabilities(genome_name="hg38", max_model_windows=9)
    assert len(probes) == n_first
    assert (a["default_alphagenome_organism"], b["default_alphagenome_organism"]) == ("mouse", "human")
    assert b["max_model_windows"] == 9
    models_mod.get_ml_capabilities(pymisha_nn_dir="/elsewhere")
    assert len(probes) > n_first


def test_linked_worktree_resolves_to_main_checkout(tmp_path: Path, monkeypatch):
    main = tmp_path / "mods" / "mishadb-browser"
    tree = main / ".claude" / "worktrees" / "wt"
    (tree / "misha_browser").mkdir(parents=True)
    (tree / ".git").write_text(f"gitdir: {main}/.git/worktrees/wt\n", encoding="utf-8")
    monkeypatch.setattr(models_mod, "__file__", str(tree / "misha_browser" / "models.py"))
    assert models_mod._checkout_root() == main


def test_incompatible_private_edit_helpers_fall_back(engine, monkeypatch, caplog):
    ops = [("chr1", 1040, 1044, "AAAA")]
    expected = models_mod.extract_window_ohe_batch("chr1", [1024], 64, CHROM_LEN, literal_ops=ops)
    monkeypatch.setattr(pm._model_vt, "edited_codes", lambda only_one_arg: None)
    with caplog.at_level(logging.WARNING, logger="misha_browser.models"):
        got = models_mod.extract_window_ohe_batch(
            "chr1", [1024], 64, CHROM_LEN, literal_ops=ops, chrom_names=["chr1"]
        )
    np.testing.assert_array_equal(got, expected)
    assert "incompatible" in caplog.text


@pytest.mark.parametrize("span,pos_bins", [(17, 5), (1000, 999), (4096, 240), (50, 50), (64, 200)])
def test_resample_position_binning_matches_add_at(span, pos_bins):
    rng = np.random.default_rng(span)
    grid = rng.random((6, span)).astype(np.float32)
    # Unit-width length bins make the length projection the identity.
    got = models_mod.resample_2d_vplot_grid(
        grid, model_len_min=0, model_len_step=1, min_len=0, max_len=6, pos_bins=pos_bins, len_bins=6
    )
    if pos_bins >= span:
        expected = grid
    else:
        px = np.clip(np.floor(np.arange(span) * (pos_bins / span)).astype(np.int64), 0, pos_bins - 1)
        expected = np.zeros((6, pos_bins), dtype=np.float32)
        np.add.at(expected, (slice(None), px), grid)
    assert got.shape == expected.shape
    np.testing.assert_allclose(got, expected, rtol=1e-6)


@pytest.mark.parametrize("lo,hi,len_bins", [(20, 40, 5), (20, 300, 70), (50, 61, 11)])
def test_observed_and_predicted_length_bins_align(lo, hi, len_bins):
    n = hi - lo
    for length in range(lo, hi):
        one_hot = np.zeros((n, 1), dtype=np.float32)
        one_hot[length - lo, 0] = 1.0
        predicted = models_mod.resample_2d_vplot_grid(
            one_hot, model_len_min=lo, model_len_step=1, min_len=lo, max_len=hi, pos_bins=1, len_bins=len_bins
        )
        observed = frags_mod._bin_2d_grid(np.array([0.0]), np.array([length]), 0, 1, lo, hi, 1, len_bins)
        row = int(np.argmax(observed[:, 0]))
        assert predicted[row, 0] > 0, f"length {length}: observed row {row} has no predicted signal"
    top = frags_mod._bin_2d_grid(np.array([0.0]), np.array([hi]), 0, 1, lo, hi, 1, len_bins)
    assert top[len_bins - 1, 0] == 1


def test_edited_windows_read_the_right_chromosome_in_any_name_order(tmp_path: Path):
    """The DB lists chr1, chr10, chr2 while the engine sorts naturally (chr1, chr2, chr10)."""
    db_dir = tmp_path / "multi"
    (db_dir / "tracks").mkdir(parents=True)
    (db_dir / "seq").mkdir()
    seqs = {"chr1": "A" * 512, "chr10": "C" * 512, "chr2": "G" * 512}
    (db_dir / "chrom_sizes.txt").write_text("".join(f"{c}\t512\n" for c in seqs), encoding="utf-8")
    for chrom, seq in seqs.items():
        (db_dir / "seq" / f"{chrom}.seq").write_bytes(seq.encode())
    pm.CONFIG["multitasking"] = False
    pm.gsetroot(str(db_dir))

    model = _FakeModel()
    seen: list[np.ndarray] = []

    def _record(x_ohe, heads, *, rc_average=False):
        seen.append(np.asarray(x_ohe).copy())
        return {h: np.zeros((1, 8, 8), np.float32) for h in heads}

    model.predict_contact_maps = _record
    eng = MishaEngine(db_dir, initial_models={"toy": model})
    try:
        _enable_hic(eng, "toy")
        for chrom, base in (("chr2", 2), ("chr10", 1)):
            eng.create_seq_edit(
                ops=[{"op": "implant", "chrom": chrom, "start": 200, "end": 204, "seq": "TTTT"}], edit_id=chrom
            )
            spec = {"id": "h", "kind": "model_hic", "model_alias": "toy", "head": "c:0", "edit_id": chrom}
            seen.clear()
            res = eng.query_hic(chrom, 192, 256, [spec])["tracks"][0]
            assert "error" not in res, res
            ws = res["window_start"]
            codes = seen[0][0].argmax(axis=0)
            expected = np.full(128, base)
            expected[200 - ws : 204 - ws] = 3
            np.testing.assert_array_equal(codes, expected)
    finally:
        eng.shutdown()
