"""Comprehensive self-contained regression tests for code-review audit fixes.

All tests run on synthetic temporary Misha DBs, pure-NumPy/Python unit doubles,
or Node.js (when available) — requiring neither external ``./db`` nor ``pyvplot``.
"""

from __future__ import annotations

import json
import math
import shutil
import subprocess
import sys
import types
from collections import namedtuple
from concurrent.futures import Future
from concurrent.futures.process import BrokenProcessPool
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import pymisha as pm
import pytest
import yaml
from fastapi.testclient import TestClient

from misha_browser import engine_models as engine_models_mod
from misha_browser import fragments as frags_mod
from misha_browser import models as models_mod
from misha_browser import pssm as pssm_mod
from misha_browser import worker as worker_mod
from misha_browser import yaml_interop as yaml_mod
from misha_browser.engine import MishaEngine, StaleRequestError
from misha_browser.server import ModelLoadRequest, create_app


# ---------------------------------------------------------------------------
# Helpers & synthetic DB builders
# ---------------------------------------------------------------------------


def _build_synthetic_db(
    db_dir: Path,
    *,
    chrom_len: int = 8192,
    seq_bytes: bytes | None = None,
    genome_name: str = "audit_syn",
    with_tracks: bool = True,
    with_sparse_dense_50k: bool = False,
    with_2d_ivs: bool = False,
) -> Path:
    (db_dir / "tracks").mkdir(parents=True, exist_ok=True)
    (db_dir / "seq").mkdir(parents=True, exist_ok=True)
    if seq_bytes is None:
        seq_bytes = b"ACGT" * (chrom_len // 4) + b"A" * (chrom_len % 4)
    else:
        chrom_len = len(seq_bytes)
    (db_dir / "chrom_sizes.txt").write_text(f"chr1\t{chrom_len}\n", encoding="utf-8")
    (db_dir / "seq" / "chr1.seq").write_bytes(seq_bytes)
    (db_dir / "genome_info.yaml").write_text(f"name: {genome_name}\n", encoding="utf-8")

    pm.CONFIG["multitasking"] = False
    pm.gsetroot(str(db_dir))

    if with_tracks:
        step = 64
        starts = np.arange(0, (chrom_len // step) * step, step, dtype=np.int64)
        ivs = pd.DataFrame({"chrom": ["chr1"] * len(starts), "start": starts, "end": starts + step})
        vals = np.linspace(0.0, 10.0, len(starts), dtype=np.float64)
        pm.gtrack_create_dense("sig.dense", "Synthetic dense track", ivs, vals, step, 0.0)

        sp_starts = np.arange(0, min(chrom_len, 4096), 128, dtype=np.int64)
        sp_ivs = pd.DataFrame({"chrom": ["chr1"] * len(sp_starts), "start": sp_starts, "end": sp_starts + 16})
        pm.gtrack_create_sparse("sig.sparse", "Synthetic sparse track", sp_ivs, np.arange(1, len(sp_starts) + 1, dtype=np.float64))

    if with_sparse_dense_50k:
        n_pts = 50_050
        p_starts = np.arange(0, n_pts * 2, 2, dtype=np.int64)
        p_ivs = pd.DataFrame({"chrom": ["chr1"] * n_pts, "start": p_starts, "end": p_starts + 1})
        pm.gtrack_create_sparse("sig.huge_sparse", "Over-50k sparse track", p_ivs, np.ones(n_pts, dtype=np.float64))

    if with_2d_ivs:
        ivs_1d = pd.DataFrame(
            {
                "chrom": ["chr1", "chr1", "chr1"],
                "start": [100, 300, 500],
                "end": [150, 350, 550],
                "score": [1.5, np.inf, -np.inf],
            }
        )
        pm.gintervals_save(ivs_1d, "iv_1d_inf")
        ivs_2d = pd.DataFrame(
            {
                "chrom1": ["chr1"],
                "start1": [100],
                "end1": [200],
                "chrom2": ["chr1"],
                "start2": [300],
                "end2": [400],
            }
        )
        pm.gintervals_save(ivs_2d, "iv_2d_bad")

    return db_dir


class _Toy1DModel:
    def __init__(self, cache_key: str = "toy1d_audit"):
        self.seq_len = 128
        self.bin_size = 16
        self.out_window = 4
        self.stride = 64
        self.batch_size = 16
        self.track_names = ["gc", "at"]
        self.cache_key = cache_key
        self.rc_average = False
        self.device = "cpu"

    def score(self, codes: np.ndarray, heads: list[str] | None = None) -> dict[str, np.ndarray]:
        arr = np.asarray(codes)
        n = arr.shape[0]
        want = list(self.track_names) if heads is None else list(heads)
        mid = arr[:, 32:96].reshape(n, 4, 16)
        out: dict[str, np.ndarray] = {}
        if "gc" in want:
            out["gc"] = ((mid == 1) | (mid == 2)).mean(axis=2).astype(np.float32)
        if "at" in want:
            out["at"] = ((mid == 0) | (mid == 3)).mean(axis=2).astype(np.float32)
        return out


class _Toy2DModel:
    def __init__(
        self,
        *,
        cache_key: str | None = "toy2d_audit",
        fill_val: float = 1.0,
        emit_nan: bool = False,
        provide_midpoints: bool = False,
    ):
        self.seq_len = 128
        self.bin_size = 1
        self.out_window = 64
        self.stride = 64
        self.batch_size = 16
        self.track_names = ["cuts_1d"]
        self.cache_key = cache_key
        self.rc_average = False
        self.device = "cpu"
        self.vplot_len_min = 40
        self.vplot_len_step = 4
        self.vplot_n_len_bins = 64
        self.fill_val = fill_val
        self.emit_nan = emit_nan
        self.provide_midpoints = provide_midpoints
        self.n_2d_calls = 0

    def score(self, codes: np.ndarray, heads: list[str] | None = None) -> dict[str, np.ndarray]:
        arr = np.asarray(codes)
        return {"cuts_1d": np.zeros((arr.shape[0], 64), dtype=np.float32)}

    def predict_2d_vplot(
        self,
        x_ohe: np.ndarray,
        *,
        cond: int = 0,
        rc_average: bool = True,
        bias_free: bool = False,
        scale: str = "expected",
        include_midpoints: bool = False,
        reduce: str = "none",
        batch_size: int = 32,
    ) -> dict[str, np.ndarray]:
        self.n_2d_calls += 1
        b = np.asarray(x_ohe).shape[0]
        left = np.full((b, 64, 64), self.fill_val, dtype=np.float32)
        right = np.full((b, 64, 64), self.fill_val * 2.0, dtype=np.float32)
        if self.emit_nan:
            left[0, 5, 5] = np.nan
            left[0, 5, 6] = np.inf
            right[0, 5, 7] = -np.inf
        res: dict[str, np.ndarray] = {"left": left, "right": right}
        if include_midpoints and self.provide_midpoints:
            res["midpoints"] = np.full((b, 64, 64), self.fill_val * 0.5, dtype=np.float32)
        return res


# ---------------------------------------------------------------------------
# C1: --models-root symlink escape blocked
# ---------------------------------------------------------------------------


def test_c1_models_root_symlink_escape_blocked(tmp_path: Path, monkeypatch):
    db_dir = _build_synthetic_db(tmp_path / "db")
    models_root = tmp_path / "models_root"
    run_dir = models_root / "runA"
    (run_dir / "model").mkdir(parents=True)
    outside = tmp_path / "outside"
    outside.mkdir()
    evil_pt = outside / "evil.pt"
    evil_pt.write_bytes(b"fake")
    symlink_pt = run_dir / "model" / "best.pt"
    symlink_pt.symlink_to(evil_pt)

    # Inject minimal fake pymisha_nn so load_cuthead_record runs without torch.
    fake_pmnn = types.ModuleType("pymisha_nn")
    fake_adapters = types.ModuleType("pymisha_nn.adapters")
    fake_adapters._resolve_cuthead_checkpoint_path = lambda _p: str(symlink_pt)
    fake_pmnn.adapters = fake_adapters
    monkeypatch.setitem(sys.modules, "pymisha_nn", fake_pmnn)
    monkeypatch.setitem(sys.modules, "pymisha_nn.adapters", fake_adapters)

    # 1. models.load_cuthead_record must reject resolved symlink escaping models_root
    with pytest.raises(PermissionError):
        models_mod.load_cuthead_record(
            run_dir,
            models_root=models_root,
            allow_runtime_load=True,
            from_cli=False,
        )

    # 2. engine.load_model(adapter="cuthead_runs", ...) must reject symlink escape in discovered runs
    monkeypatch.setattr(
        engine_models_mod,
        "discover_cuthead_directory",
        lambda _p, pymisha_nn_dir=None: {"runA": str(symlink_pt)},
    )
    app = create_app(db_dir, allow_runtime_model_load=True, models_root=models_root)
    with TestClient(app) as client:
        eng = client.app.state.engine
        with pytest.raises(PermissionError):
            eng.load_model(adapter="cuthead_runs", path=str(models_root), from_cli=False)
        r = client.post(
            "/api/models/load",
            json={"adapter": "cuthead_runs", "path": str(models_root)},
        )
        assert r.status_code == 403


# ---------------------------------------------------------------------------
# C2: --allow-unsafe-pickle does not leak into runtime HTTP loads
# ---------------------------------------------------------------------------


def test_c2_allow_unsafe_pickle_does_not_leak_to_runtime_http(tmp_path: Path, monkeypatch):
    db_dir = _build_synthetic_db(tmp_path / "db")
    legacy_pt = tmp_path / "legacy.torch"
    legacy_pt.write_bytes(b"fake")

    assert ModelLoadRequest(path=str(legacy_pt)).allow_unsafe_pickle is False

    seen: list[bool] = []

    def _fake_cherimoya(path, **kw):
        seen.append(bool(kw.get("allow_unsafe_pickle")))
        return models_mod.build_model_record(
            alias=kw.get("alias") or "legacy",
            adapter="cherimoya",
            path=str(path),
            runner=_Toy1DModel(),
        )

    monkeypatch.setattr(engine_models_mod, "load_cherimoya_record", _fake_cherimoya)
    app = create_app(
        db_dir,
        allow_runtime_model_load=True,
        allow_unsafe_pickle=True,
    )
    with TestClient(app) as client:
        eng = client.app.state.engine
        # Runtime call with allow_unsafe_pickle=None MUST default to False
        eng.load_model(adapter="cherimoya", path=str(legacy_pt), from_cli=False, allow_unsafe_pickle=None)
        assert seen[-1] is False

        # HTTP request omitting allow_unsafe_pickle MUST pass False
        r = client.post("/api/models/load", json={"adapter": "cherimoya", "path": str(legacy_pt)})
        assert r.status_code == 200, r.text
        assert seen[-1] is False

        # CLI startup load with allow_unsafe_pickle=None honors CLI flag
        eng.load_model(adapter="cherimoya", path=str(legacy_pt), from_cli=True, allow_unsafe_pickle=None)
        assert seen[-1] is True


# ---------------------------------------------------------------------------
# C3: Cached 2D V-plot tiles own their memory (no batch array views)
# ---------------------------------------------------------------------------


def test_c3_vplot_2d_cache_tiles_own_memory(tmp_path: Path):
    db_dir = _build_synthetic_db(tmp_path / "db")
    m2d = _Toy2DModel(cache_key="own_mem", provide_midpoints=True)
    eng = MishaEngine(db_dir, initial_models={"toy2d": m2d})
    try:
        with eng._lock:
            rec = eng._models["toy2d"]
            eng._tile_predict_2d_locked(
                rec,
                "chr1",
                0,
                256,
                bias_free=False,
                scale="expected",
                want_midpoints=True,
                edit_id=None,
            )
            assert len(eng._vplot_2d_cache) >= 2
            expected_bytes = 0
            for l_tile, r_tile, m_tile in eng._vplot_2d_cache.values():
                assert l_tile.base is None
                assert r_tile.base is None
                assert m_tile is not None and m_tile.base is None
                assert l_tile.flags["C_CONTIGUOUS"]
                expected_bytes += l_tile.nbytes + r_tile.nbytes + m_tile.nbytes
            assert eng._vplot_2d_cache_bytes == expected_bytes
    finally:
        eng.shutdown()


# ---------------------------------------------------------------------------
# H1: SameOriginCSRFMiddleware
# ---------------------------------------------------------------------------


def test_h1_same_origin_csrf_middleware(tmp_path: Path):
    db_dir = _build_synthetic_db(tmp_path / "db")
    app = create_app(db_dir)
    with TestClient(app, base_url="http://127.0.0.1:8765") as client:
        # Cross-site Sec-Fetch-Site blocked on bodyless POST & JSON mutations
        assert client.post("/api/reload", headers={"Sec-Fetch-Site": "cross-site"}).status_code == 403
        assert client.post("/api/models/cache/clear", headers={"Sec-Fetch-Site": "cross-site"}).status_code == 403
        assert (
            client.post(
                "/api/models/settings",
                json={"max_model_windows": 64},
                headers={"Sec-Fetch-Site": "cross-site"},
            ).status_code
            == 403
        )
        # Mismatched Origin, Origin: null, and mismatched port blocked
        assert client.post("/api/reload", headers={"Origin": "https://evil.example"}).status_code == 403
        assert client.post("/api/reload", headers={"Origin": "null"}).status_code == 403
        assert client.post("/api/reload", headers={"Origin": "http://127.0.0.1:9999"}).status_code == 403

        # Same-origin and headerless requests allowed
        assert client.post("/api/reload", headers={"Origin": "http://127.0.0.1:8765"}).status_code == 200
        assert (
            client.post(
                "/api/models/cache/clear",
                headers={"Origin": "http://127.0.0.1:8765", "Sec-Fetch-Site": "same-origin"},
            ).status_code
            == 200
        )
        assert client.post("/api/reload").status_code == 200
        assert client.get("/api/meta", headers={"Sec-Fetch-Site": "cross-site"}).status_code == 200


# ---------------------------------------------------------------------------
# H2, M3, M4: Worker state invalidation, stale heavy result, BrokenProcessPool, shutdown
# ---------------------------------------------------------------------------


def test_h2_m3_m4_worker_and_pool_lifecycle(tmp_path: Path, monkeypatch):
    # Build DB before monkeypatching pymisha.gsetroot.
    db_dir = _build_synthetic_db(tmp_path / "db")

    # M3: worker._ensure_db resets _STATE before gsetroot so partial failure forces clean reconnect
    calls: list[str] = []
    fail_once = {"flag": True}
    with monkeypatch.context() as mp:
        mp.setattr(worker_mod.pm, "gsetroot", lambda path: calls.append(f"root:{path}"))

        def _flaky_ds(path):
            calls.append(f"ds:{path}")
            if fail_once["flag"]:
                fail_once["flag"] = False
                raise RuntimeError("boom")

        mp.setattr(worker_mod.pm, "gdataset_load", _flaky_ds)
        mp.setitem(worker_mod._STATE, "root", "/old")
        mp.setitem(worker_mod._STATE, "datasets", ("old_ds",))
        mp.setitem(worker_mod._STATE, "catalog_version", 9)

        with pytest.raises(RuntimeError, match="boom"):
            worker_mod._ensure_db("/new", ["ds1"], 10)
        assert worker_mod._STATE["root"] is None
        assert worker_mod._STATE["datasets"] is None
        assert worker_mod._STATE["catalog_version"] is None

        # Next call must retry gsetroot("/new") and dataset load cleanly
        worker_mod._ensure_db("/new", ["ds1"], 10)
        assert calls[-2:] == ["root:/new", "ds:ds1"]

    # H2 & M4: engine._run_heavy stale catalog_version check, BrokenProcessPool no in-process fallback, shutdown guard
    eng = MishaEngine(db_dir)
    try:
        # 1. Stale result raised if catalog_version bumps while future is running
        class _StalePool:
            def submit(self, fn, *args):
                eng._catalog_version += 1
                fut = Future()
                fut.set_result("stale-value")
                return fut

            def shutdown(self, **_kw):
                pass

        with monkeypatch.context() as mp:
            stale_ctx = eng._worker_ctx()
            mp.setattr(eng, "_get_pool", lambda: _StalePool())
            with pytest.raises(StaleRequestError):
                eng._run_heavy(lambda _ctx: "ok", ctx=stale_ctx)

        # 2. BrokenProcessPool retries once, then raises RuntimeError without running in-process
        in_proc_called = []

        class _CrashingPool:
            def submit(self, fn, *args):
                fut = Future()
                fut.set_exception(BrokenProcessPool("OOM killed"))
                return fut

            def shutdown(self, **_kw):
                pass

        with monkeypatch.context() as mp:
            mp.setattr(eng, "_get_pool", lambda: _CrashingPool())
            mp.setattr(eng, "_discard_pool", lambda expected=None: None)
            fresh_ctx = eng._worker_ctx()
            with pytest.raises(RuntimeError, match="crashed"):
                eng._run_heavy(lambda _ctx: in_proc_called.append(True), ctx=fresh_ctx)
        assert in_proc_called == []
    finally:
        eng.shutdown()

    # 3. Post-shutdown _get_pool / warm_worker do not respawn a pool
    with pytest.raises(RuntimeError, match="shutting down"):
        eng._get_pool()
    eng.warm_worker()
    assert eng._pool is None


# ---------------------------------------------------------------------------
# H3: Alias replacement clears _vplot_2d_cache and increments _runner_uid
# ---------------------------------------------------------------------------


def test_h3_alias_replacement_clears_2d_cache_and_bumps_runner_uid(tmp_path: Path, monkeypatch):
    db_dir = _build_synthetic_db(tmp_path / "db")
    dummy_pt = tmp_path / "m.pt"
    dummy_pt.write_bytes(b"fake")
    m1 = _Toy2DModel(cache_key="same_key", fill_val=1.0)
    m2 = _Toy2DModel(cache_key="same_key", fill_val=7.0)

    eng = MishaEngine(db_dir, initial_models={"shared": m1})
    try:
        uid1 = eng._models["shared"]["_runner_uid"]
        out1 = eng.query_model_2d(
            "chr1", 0, 128, [{"id": "t", "model_alias": "shared", "feature": "cuts_left"}]
        )
        assert out1["tracks"][0]["max_val"] > 0
        assert len(eng._vplot_2d_cache) > 0
        val1 = out1["tracks"][0]["max_val"]

        monkeypatch.setattr(
            engine_models_mod,
            "load_cuthead_record",
            lambda path, **kw: models_mod.build_model_record(
                alias=kw.get("alias") or "shared",
                adapter="cuthead",
                path=str(path),
                runner=m2,
            ),
        )
        eng.load_model(adapter="cuthead", path=str(dummy_pt), alias="shared", from_cli=True)
        uid2 = eng._models["shared"]["_runner_uid"]
        assert uid2 > uid1
        assert len(eng._vplot_2d_cache) == 0

        out2 = eng.query_model_2d(
            "chr1", 0, 128, [{"id": "t", "model_alias": "shared", "feature": "cuts_left"}]
        )
        assert out2["tracks"][0]["max_val"] == pytest.approx(val1 * 7.0, rel=1e-4)
        assert m2.n_2d_calls >= 1
    finally:
        eng.shutdown()


# ---------------------------------------------------------------------------
# H4 & M2: reload_db, unload_dataset, switch_db rollback failure
# ---------------------------------------------------------------------------


def test_h4_m2_reload_unload_and_switch_db_rollback(tmp_path: Path, monkeypatch):
    db1 = _build_synthetic_db(tmp_path / "db1", genome_name="g1")
    db2 = _build_synthetic_db(tmp_path / "db2", genome_name="g2")
    outside_ds = _build_synthetic_db(tmp_path / "outside_ds", genome_name="out")
    db_root = tmp_path / "allowed"
    db_root.mkdir()

    # M2: reload_db prunes dangling user vtracks, clears caches, resets worker pool
    eng = MishaEngine(db1, db_root=db_root, allow_runtime_db_switch=True)
    try:
        eng.create_vtrack(name="vt_keep", src="sig.dense", func="avg")
        eng._user_vtracks["vt_dangling"] = {"name": "vt_dangling", "src": "deleted.track", "func": "avg"}
        reset_calls = []
        orig_reset = eng._reset_worker_pool_locked
        monkeypatch.setattr(eng, "_reset_worker_pool_locked", lambda: (reset_calls.append(1), orig_reset()))
        ver_before = eng._catalog_version
        eng._cytoband_cache["chr1"] = [{"start": 0, "end": 10}]
        eng.reload_db()
        assert "vt_keep" in eng._user_vtracks
        assert "vt_dangling" not in eng._user_vtracks
        assert eng._cytoband_cache == {}
        assert eng._catalog_version > ver_before
        assert len(reset_calls) == 1

        # H4 / Low: unload_dataset enforces db_root
        with pytest.raises(PermissionError):
            eng.unload_dataset(outside_ds)

        # H4: unload_dataset cleans caches and bumps catalog_version even if _load_catalog_locked fails
        inside_ds = _build_synthetic_db(db_root / "ds_in", genome_name="in")
        eng.datasets.append(str(inside_ds.resolve()))
        eng._cytoband_cache["chr1"] = [{"start": 0, "end": 10}]
        ver_u = eng._catalog_version
        monkeypatch.setattr(pm, "gdataset_unload", lambda _p: None, raising=False)
        monkeypatch.setattr(
            eng,
            "_load_catalog_locked",
            lambda: (_ for _ in ()).throw(RuntimeError("catalog boom")),
        )
        with pytest.raises(ValueError, match="catalog boom"):
            eng.unload_dataset(inside_ds)
        assert eng._cytoband_cache == {}
        assert eng._catalog_version > ver_u
    finally:
        eng.shutdown()

    # H4: switch_db rollback failure must NOT restore a lying prev_db snapshot
    pm.gsetroot(str(db1))
    eng2 = MishaEngine(db1, allow_runtime_db_switch=True)
    try:
        orig_gsetroot = pm.gsetroot
        prev_db = eng2.db_path

        def _gsetroot_fail_rollback(path):
            if str(path) == prev_db:
                raise RuntimeError("rollback gsetroot failed")
            return orig_gsetroot(path)

        with monkeypatch.context() as mp:
            mp.setattr(pm, "gsetroot", _gsetroot_fail_rollback)
            mp.setattr(
                eng2,
                "_load_catalog_locked",
                lambda: (_ for _ in ()).throw(RuntimeError("new_db catalog fail")),
            )
            restore_called = []
            orig_restore = eng2._restore_catalog_snapshot_locked
            mp.setattr(
                eng2,
                "_restore_catalog_snapshot_locked",
                lambda snap: (restore_called.append(snap), orig_restore(snap)),
            )
            with pytest.raises(ValueError, match="Rollback to .* also failed"):
                eng2.switch_db(db2)
            assert restore_called == []
    finally:
        pm.gsetroot(str(db1))
        eng2.shutdown()


# ---------------------------------------------------------------------------
# H5: query_signals isolates per-track and per-heatmap-row setup errors
# ---------------------------------------------------------------------------


def test_h5_query_signals_isolates_setup_errors(tmp_path: Path):
    db_dir = _build_synthetic_db(tmp_path / "db")
    m1d = _Toy1DModel()
    eng = MishaEngine(db_dir, initial_models={"toy1d": m1d})
    try:
        vt = eng.register_model_vtrack(model_alias="toy1d", head="gc", func="avg")
        res = eng.query_signals(
            "chr1",
            0,
            512,
            800,
            [
                {"id": "ok_track", "kind": "track", "track": "sig.dense", "binsize": 64},
                {"id": "bad_hm", "kind": "heatmap", "tracks": [vt["name"]], "func": "area", "binsize": 64},
                {"id": "bad_prior", "kind": "pwm", "pssm_id": "CTCF", "func": "pwm.max", "prior": 0.9, "binsize": 64},
                {"id": "bad_stride", "kind": "model", "model_alias": "toy1d", "head": "gc", "stride": "notint", "binsize": 64},
            ],
        )
        by_id = {t["id"]: t for t in res["tracks"]}
        assert "error" not in by_id["ok_track"]
        assert len(by_id["ok_track"]["values"]) == 8
        assert "error" in by_id["bad_hm"]
        assert "MODEL" in by_id["bad_hm"]["error"].upper() or "UNSUPPORTED" in by_id["bad_hm"]["error"].upper()
        assert "error" in by_id["bad_prior"]
        assert "error" in by_id["bad_stride"]
    finally:
        eng.shutdown()


# ---------------------------------------------------------------------------
# H6 & H8: query_model_2d NaN/Inf sanitization, missing midpoints error, edit warning
# ---------------------------------------------------------------------------


def test_h6_h8_query_model_2d_sanitization_midpoints_and_edit_warning(tmp_path: Path):
    db_dir = _build_synthetic_db(tmp_path / "db")
    m2d = _Toy2DModel(cache_key="nan_2d", emit_nan=True, provide_midpoints=False)
    app = create_app(db_dir, initial_models={"toy2d": m2d})
    with TestClient(app) as client:
        # H6: NaN/Inf sanitized to valid JSON (HTTP 200, no NaN/Inf tokens)
        r = client.post(
            "/api/models/vplot2d",
            json={
                "chrom": "chr1",
                "start": 0,
                "end": 128,
                "tracks": [{"id": "t_nan", "model_alias": "toy2d", "feature": "cuts"}],
            },
        )
        assert r.status_code == 200, r.text
        parsed = json.loads(r.text, parse_constant=lambda c: (_ for _ in ()).throw(ValueError(f"bad JSON {c}")))
        tr = parsed["tracks"][0]
        assert "error" not in tr
        assert all(math.isfinite(x) for x in tr["left_grid"])
        assert all(math.isfinite(x) for x in tr["right_grid"])
        assert math.isfinite(tr["max_val"]) and math.isfinite(tr["total_signal"])

        # H8: Length-changing anchored edit attaches warning in 2D query
        r_ed = client.post(
            "/api/edits",
            json={
                "name": "del_edit",
                "anchor": "center",
                "ops": [{"op": "delete", "chrom": "chr1", "start": 40, "end": 56}],
            },
        )
        assert r_ed.status_code == 200
        ed_id = r_ed.json()["edit"]["id"]
        r_2d_ed = client.post(
            "/api/models/vplot2d",
            json={
                "chrom": "chr1",
                "start": 0,
                "end": 128,
                "tracks": [{"id": "t_diff", "model_alias": "toy2d", "feature": "cuts", "edit_id": ed_id, "diff_mode": True}],
            },
        )
        assert r_2d_ed.status_code == 200
        tr_diff = r_2d_ed.json()["tracks"][0]
        assert tr_diff["mode"] == "density_diff"
        assert "warning" in tr_diff and "shift" in tr_diff["warning"].lower()


def test_h6_m13_query_model_2d_missing_midpoints_returns_error(tmp_path: Path):
    db_dir = _build_synthetic_db(tmp_path / "db")
    m2d = _Toy2DModel(cache_key="no_mid_2d", provide_midpoints=False)
    app = create_app(db_dir, initial_models={"toy2d": m2d})
    with TestClient(app) as client:
        r_mid = client.post(
            "/api/models/vplot2d",
            json={
                "chrom": "chr1",
                "start": 0,
                "end": 128,
                "tracks": [{"id": "t_mid", "model_alias": "toy2d", "feature": "midpoint"}],
            },
        )
        assert r_mid.status_code == 200
        assert "midpoint" in r_mid.json()["tracks"][0]["error"].lower()


# ---------------------------------------------------------------------------
# H7 & M15: pwm.count bidirectional density matches exact single-strand hits
# ---------------------------------------------------------------------------


def test_h7_m15_pwm_count_bidirect_density_matches_exact_hits(tmp_path: Path):
    chrom_len = 260_000
    buf = bytearray(b"A" * chrom_len)
    buf[100_000:100_006] = b"CAGCTA"  # near-match (0 exact hits at rel_thresh=0.85, inflates bidirect)
    buf[150_000:150_006] = b"TAGCTG"  # reverse complement of CAGCTA
    buf[200_000:200_006] = b"CAGCTG"  # exact palindrome Ebox hit (1 fwd + 1 rev = 2 single-strand hits)
    db_dir = _build_synthetic_db(tmp_path / "db_pwm", seq_bytes=bytes(buf), with_tracks=False)
    eng = MishaEngine(db_dir)
    try:
        # Exact counts across two halves (each <= 250 kb)
        h1 = eng.query_pssm_hits("Ebox_CAGCTG", "chr1", 0, 130_000, rel_thresh=0.85, strand_mode="both")
        h2 = eng.query_pssm_hits("Ebox_CAGCTG", "chr1", 130_000, 260_000, rel_thresh=0.85, strand_mode="both")
        assert h1["mode"] == "hits" and h1["total"] == 0
        assert h2["mode"] == "hits" and h2["total"] == 2
        exact_total = h1["total"] + h2["total"]

        # Density mode (> 250 kb) in query_pssm_hits must match exact single-strand total
        dens = eng.query_pssm_hits("Ebox_CAGCTG", "chr1", 0, 260_000, rel_thresh=0.85, strand_mode="bidirect")
        assert dens["mode"] == "density"
        assert dens["total"] == exact_total

        # query_signals pwm.count with strand_mode="both" / "bidirect" must match exact total
        sig = eng.query_signals(
            "chr1",
            0,
            260_000,
            1000,
            [
                {"id": "p_bi", "kind": "pwm", "pssm_id": "Ebox_CAGCTG", "func": "pwm.count", "strand_mode": "bidirect", "rel_thresh": 0.85, "binsize": 1000},
                {"id": "p_both", "kind": "pwm", "pssm_id": "Ebox_CAGCTG", "func": "pwm.count", "strand_mode": "both", "rel_thresh": 0.85, "binsize": 1000},
                {"id": "p_bad", "kind": "pwm", "pssm_id": "Ebox_CAGCTG", "func": "pwm.count", "strand_mode": "sideways", "rel_thresh": 0.85, "binsize": 1000},
            ],
        )
        by_id = {t["id"]: t for t in sig["tracks"]}
        assert sum(v for v in by_id["p_bi"]["values"] if v is not None) == exact_total
        assert sum(v for v in by_id["p_both"]["values"] if v is not None) == exact_total
        assert "error" in by_id["p_bad"]

        with pytest.raises(ValueError, match="strand_mode"):
            eng.query_pssm_hits("Ebox_CAGCTG", "chr1", 0, 1000, strand_mode="invalid")
    finally:
        eng.shutdown()


# ---------------------------------------------------------------------------
# H9 & H10: fragments min_len clamping, dedup overflow, chunked density parity
# ---------------------------------------------------------------------------


def test_h9_h10_fragments_clamping_dedup_and_chunked_density():
    series, exceeded = frags_mod._dedup_points(
        np.array([10.0, 10.0, 15.0]),
        np.array([70_000, 70_000, 70_001], dtype=np.int32),
        10,
        30,
        x_step=1.0,
        max_points=50,
    )
    assert exceeded is False
    assert list(zip(series["x"], series["y"], series["c"])) == [(10, 70_000, 2), (15, 70_001, 1)]

    rng = np.random.default_rng(11)
    n = 255_000
    starts = np.sort(rng.integers(0, 80_000, size=n, dtype=np.int32))
    lens = rng.integers(30, 220, size=n, dtype=np.int32)
    ends = starts + lens
    rec = {"alias": "chunk_t", "starts": {"chr1": starts}, "ends": {"chr1": ends}, "chrom_aliases": {"chr1": "chr1"}}

    # min_len clamping
    cl = frags_mod.query_fragment_window(rec, "chr1", 0, 1000, min_len=70_000, max_len=90_000, render_mode="density")
    assert cl["min_len"] == 4999 and cl["max_len"] == 5000

    # Bit-for-bit parity vs unchunked _bin_2d_grid
    s0, e0, lo, hi, wpx = 2_000, 78_000, 50, 200, 600
    pos_bins = max(1, min(e0 - s0, 600, max(200, wpx // 2)))
    len_bins = max(1, min(hi - lo + 1, 70))
    ok = (lens >= lo) & (lens <= hi)
    sv, ev, lv = starts[ok], ends[ok], lens[ok]
    kl = (sv >= s0) & (sv < e0)
    kr = (ev >= s0) & (ev < e0)
    mp = (sv.astype(np.float64) + ev.astype(np.float64)) * 0.5
    km = (mp >= s0) & (mp < e0)
    rl = frags_mod._bin_2d_grid(sv[kl].astype(np.float64), lv[kl], s0, e0, lo, hi, pos_bins, len_bins)
    rr = frags_mod._bin_2d_grid(ev[kr].astype(np.float64), lv[kr], s0, e0, lo, hi, pos_bins, len_bins)
    rm = frags_mod._bin_2d_grid(mp[km], lv[km], s0, e0, lo, hi, pos_bins, len_bins)

    for feat, exp_l, exp_r, exp_m in [
        ("cuts", rl, rr, None),
        ("cuts_left", rl, None, None),
        ("cuts_right", None, rr, None),
        ("midpoint", None, None, rm),
    ]:
        out = frags_mod.query_fragment_window(rec, "chr1", s0, e0, feature=feat, min_len=lo, max_len=hi, render_mode="density", width_px=wpx)
        if exp_m is not None:
            assert out["grid"] == exp_m.ravel().tolist()
        else:
            assert out["left_grid"] == (exp_l.ravel().tolist() if exp_l is not None else None)
            assert out["right_grid"] == (exp_r.ravel().tolist() if exp_r is not None else None)


# ---------------------------------------------------------------------------
# H11, M17, M18: models.py fixes
# ---------------------------------------------------------------------------


def test_h11_m17_m18_models_contracts():
    # H11: **kwargs honored + tensor-like outputs detached
    captured_kw: dict[str, Any] = {}

    class _FakeTensor:
        def __init__(self, arr: np.ndarray):
            self._arr = arr
            self.detached = False

        def detach(self):
            self.detached = True
            return self

        def cpu(self):
            return self

        def numpy(self):
            assert self.detached is True
            return self._arr

    class _KwRunner:
        out_window = 8
        seq_len = 16
        bin_size = 1
        track_names = ["t"]
        _fixed_bias_mean = 0.25

        def score(self, codes, heads=None):
            return {}

        def predict_2d_vplot(self, x_ohe, **kwargs):
            captured_kw.update(kwargs)
            arr = np.ones((x_ohe.shape[0], 4, 8), dtype=np.float32)
            return {"left": _FakeTensor(arr), "right": _FakeTensor(arr * 2), "midpoints": _FakeTensor(arr * 0.5)}

    rec = models_mod.build_model_record(alias="kw", adapter="cuthead", path="/x", runner=_KwRunner())
    # M18: build_model_record reads _fixed_bias_mean
    assert rec["bias_center"] == pytest.approx(0.25)

    L, R, M = models_mod.run_predict_2d_vplot(
        rec,
        np.zeros((2, 4, 16), dtype=np.float32),
        bias_free=True,
        scale="prob",
        include_midpoints=True,
    )
    assert captured_kw["bias_free"] is True
    assert captured_kw["include_midpoints"] is True
    assert captured_kw["scale"] == "prob"
    assert isinstance(L, np.ndarray) and isinstance(R, np.ndarray) and isinstance(M, np.ndarray)
    assert L.shape == (2, 4, 8) and M.shape == (2, 4, 8)

    # H11: unsupported bias_free=True raises ValueError
    class _NoBiasFreeRunner:
        out_window = 8
        seq_len = 16
        bin_size = 1
        track_names = ["t"]

        def score(self, codes, heads=None):
            return {}

        def predict_2d_vplot(self, x_ohe, cond=0):
            return {"left": np.zeros((1, 4, 8)), "right": np.zeros((1, 4, 8))}

    rec_nbf = models_mod.build_model_record(alias="nbf", adapter="cuthead", path="/x", runner=_NoBiasFreeRunner())
    with pytest.raises(ValueError, match="bias_free"):
        models_mod.run_predict_2d_vplot(rec_nbf, np.zeros((1, 4, 16), dtype=np.float32), bias_free=True)

    # M17: resample_2d_vplot_grid isolates NaN in out-of-range length bins
    grid = np.ones((10, 8), dtype=np.float32)
    grid[0, :] = np.nan  # model len 20..24 (outside [40, 60))
    grid[9, :] = np.inf  # model len 56..60 (keep row 9 finite? wait, test row 0 & 1 outside [40, 60))
    grid[9, :] = 1.0
    grid[1, :] = np.inf  # model len 24..28 (outside [40, 60))
    out = models_mod.resample_2d_vplot_grid(
        grid, model_len_min=20, model_len_step=4, min_len=40, max_len=60, pos_bins=8, len_bins=5
    )
    assert out.shape == (5, 8)
    assert np.all(np.isfinite(out))
    assert np.allclose(out, 1.0)

    import contextlib

    # M18: _patch_cuthead_v080_runner preserves NamedTuple & generator heads
    BaseOut = namedtuple("BaseOut", ["a", "b", "c", "d", "e", "f", "g"])
    seen_base = {}
    seen_heads = []

    class _DummyV080:
        cond = 1
        out_window = 8
        model = types.SimpleNamespace(
            local_heads=types.SimpleNamespace(
                dna_raw=lambda _x: (None, np.zeros((1, 2, 8), dtype=np.float32))
            )
        )

        def _autocast_ctx(self):
            return contextlib.nullcontext()

        def _local_dna(self, x_t):
            return x_t

        def _forward_from_base(self, x_t, base, heads):
            seen_base["val"] = base
            return {"ok": True}

        def _forward_dna_only(self, x_t, heads):
            seen_heads.append(list(heads))
            return {h: np.zeros((1, 8), dtype=np.float32) for h in heads}

    # Wrap with dummy detach/float attribute on numpy-like array
    class _Arr(np.ndarray):
        def detach(self):
            return self

        def float(self):
            return self

    dummy = _DummyV080()
    models_mod._patch_cuthead_v080_runner(dummy)
    b_in = BaseOut(np.zeros((1, 3, 8)), 1, 2, 3, None, None, 6)
    dummy._forward_from_base(None, b_in, ["a"])
    assert isinstance(seen_base["val"], BaseOut)
    assert seen_base["val"].a.shape == (1, 8)

    # Generator heads should not be exhausted before indexing
    dummy.model.local_heads.dna_raw = lambda _x: (None, np.zeros((1, 2, 8), dtype=np.float32).view(_Arr))
    res_gen = dummy._forward_dna_only(None, (h for h in ["x", "u_P"]))
    assert set(res_gen.keys()) == {"x", "u_P"}
    assert seen_heads[-1] == ["x"]

    # local_len < out_w raises ValueError
    dummy.model.local_heads.dna_raw = lambda _x: (None, np.zeros((1, 2, 4), dtype=np.float32).view(_Arr))
    with pytest.raises(ValueError, match="local_heads.dna_raw"):
        dummy._forward_dna_only(None, ["u_P"])


# ---------------------------------------------------------------------------
# H12, M19, M20: yaml_interop.py fixes
# ---------------------------------------------------------------------------


def test_h12_m19_m20_yaml_interop_regressions(tmp_path: Path):
    db_dir = _build_synthetic_db(tmp_path / "db")
    eng = MishaEngine(db_dir)
    try:
        # M19: 3-arg pmax / pmin become nested binary np.maximum / np.minimum
        assert yaml_mod.r_expr_to_py("pmax(a, b, c)") == "np.maximum(a, np.maximum(b, c))"
        assert yaml_mod.r_expr_to_py("pmin(x, y, z, na.rm=TRUE)") == "np.minimum(x, np.minimum(y, z))"

        # M19: unknown explicit --profile raises ValueError
        yp = tmp_path / "cfg.yaml"
        yp.write_text(
            "profiles:\n  local:\n    misha_root: /tmp\n",
            encoding="utf-8",
        )
        with pytest.raises(ValueError, match="Profile 'missing' not found"):
            yaml_mod.resolve_yaml_misha_root(yp, profile="missing")

        # H12: Chained pure-expression vtracks expand topologically (+ cycle warning)
        chained_yaml = """
vtracks:
  - name: vt_a
    src: sig.dense
    func: avg
  - name: vt_b
    expression: "vt_a + 1"
  - name: vt_c
    expression: "vt_b * 2"
  - name: vt_cyc1
    expression: "vt_cyc2 + 1"
  - name: vt_cyc2
    expression: "vt_cyc1 + 1"
panels:
  - name: p1
    height: auto
    ylim: [null, 10]
    tracks: [vt_c]
  - name: p2
    height: 80
    color: "#ff0000"
    tracks: [sig.dense]
  - name: p3
    height: 80
    color: "#00ff00"
    tracks: [sig.dense]
"""
        imp = yaml_mod.import_misha_browser_yaml(chained_yaml, eng)
        imp_tracks = imp["session"]["tracks"]
        expr_tr = next(t for t in imp_tracks if t.get("label") == "vt_c")
        assert "vt_b" not in expr_tr["expr"]
        assert "vt_a" in expr_tr["expr"]
        assert any("cycle" in w.lower() for w in imp["warnings"])
        # M20: partial ylim & height: auto don't crash (warn cleanly); duplicate track colors preserved
        assert any("ylim" in w.lower() for w in imp["warnings"])
        assert any("height" in w.lower() for w in imp["warnings"])
        p2_tr = next(t for t in imp_tracks if t.get("color") == "#ff0000")
        p3_tr = next(t for t in imp_tracks if t.get("color") == "#00ff00")
        assert p2_tr["track"] == "sig.dense" and p3_tr["track"] == "sig.dense"

        # M20: multiline string value starting with "y:" is NOT corrupted by YAML 1.1 key quoting
        session = {
            "locus": {"chrom": "chr1", "start": 0, "end": 512},
            "tracks": [
                {
                    "kind": "track",
                    "track": "sig.dense",
                    "label": "line1\ny: keep_me",
                    "binsize": 64,
                    "func": "avg",
                    "style": "line",
                    "color": "#38bdf8",
                },
                {
                    "kind": "heatmap",
                    "label": "hm1",
                    "tracks": ["sig.dense"],
                    "binsize": 128,
                    "func": "max",
                    "sshift": -10,
                    "eshift": 10,
                    "nanAsZero": True,
                },
            ],
            "vtracks": [],
        }
        out_yaml = yaml_mod.export_misha_browser_yaml(session, db_path=str(db_dir), genome="audit_syn")
        loaded = yaml.safe_load(out_yaml)
        assert loaded is not None
        assert "line1\ny: keep_me" in out_yaml or "y: keep_me" in yaml.safe_load(out_yaml)["panels"][0]["y_title"]
        assert '"y":' not in loaded["panels"][0]["y_title"]
        reimp = yaml_mod.import_misha_browser_yaml(out_yaml, eng)
        hm_tr = next(t for t in reimp["session"]["tracks"] if t["kind"] == "heatmap")
        assert hm_tr["func"] == "max"
        assert hm_tr["sshift"] == -10 and hm_tr["eshift"] == 10
        assert hm_tr["nanAsZero"] is True
        assert hm_tr["binsize"] == 128
    finally:
        eng.shutdown()


# ---------------------------------------------------------------------------
# M6, M7, M8, M12, M16, Low & synthetic-DB API tests
# ---------------------------------------------------------------------------


def test_m6_m7_m8_m12_m16_and_synthetic_api(tmp_path: Path, monkeypatch):
    db_dir = _build_synthetic_db(
        tmp_path / "db",
        chrom_len=120_000,
        with_sparse_dense_50k=True,
        with_2d_ivs=True,
    )
    m1d = _Toy1DModel()
    app = create_app(db_dir, initial_models={"toy1d": m1d})
    with TestClient(app) as client:
        eng = client.app.state.engine

        # M7: api_export_yaml uses get_export_context()
        ctx_calls = []
        orig_ctx = eng.get_export_context
        monkeypatch.setattr(eng, "get_export_context", lambda: (ctx_calls.append(1), orig_ctx())[1])
        r_exp = client.post(
            "/api/config/export-yaml",
            json={"session": {"locus": {"chrom": "chr1", "start": 0, "end": 512}, "tracks": [], "vtracks": []}},
        )
        assert r_exp.status_code == 200
        assert len(ctx_calls) == 1

        # M8: POST /api/models/{alias}/vtracks rolls back atomically on partial head failure
        r_bad_vt = client.post("/api/models/toy1d/vtracks", json={"heads": ["gc", "nonexistent_head"]})
        assert r_bad_vt.status_code == 400
        assert eng.list_model_vtracks() == []

        # Low: DELETE /api/vtracks/{name} on a model vtrack returns updated model_vtracks
        r_ok_vt = client.post("/api/models/toy1d/vtracks", json={"head": "gc", "name": "mv_gc_del"})
        assert r_ok_vt.status_code == 200
        assert any(v["name"] == "mv_gc_del" for v in r_ok_vt.json()["model_vtracks"])
        r_del_vt = client.delete("/api/vtracks/mv_gc_del")
        assert r_del_vt.status_code == 200
        assert "model_vtracks" in r_del_vt.json()
        assert all(v["name"] != "mv_gc_del" for v in r_del_vt.json()["model_vtracks"])

        # M12: query_intervals rejects 2D interval sets (400), strips ±Inf
        r_iv2d = client.get("/api/intervals", params={"name": "iv_2d_bad", "chrom": "chr1", "start": 0, "end": 1000})
        assert r_iv2d.status_code == 400
        r_iv1d = client.get("/api/intervals", params={"name": "iv_1d_inf", "chrom": "chr1", "start": 0, "end": 1000})
        assert r_iv1d.status_code == 200
        items = r_iv1d.json()["items"]
        assert len(items) == 3
        assert items[0]["score"] == 1.5
        assert "score" not in items[1] and "score" not in items[2]

        # M12: query_intervals clips boundary-straddling density midpoints
        # Put > MAX_INTERVALS_RETURNED (3000) intervals straddling [500, 1000)
        iv_many = pd.DataFrame(
            {
                "chrom": ["chr1"] * 3100,
                "start": np.full(3100, 0, dtype=np.int64),
                "end": np.full(3100, 600, dtype=np.int64),  # mid=300 < start=500!
            }
        )
        pm.gintervals_save(iv_many, "iv_straddle")
        r_strad = client.get("/api/intervals", params={"name": "iv_straddle", "chrom": "chr1", "start": 500, "end": 1000})
        assert r_strad.status_code == 200
        st_data = r_strad.json()
        assert st_data["mode"] == "density"
        assert sum(st_data["counts"]) == 3100

        # TrustedHostMiddleware (400 untrusted host)
        assert client.get("/api/meta", headers={"Host": "evil.example"}).status_code == 400
        assert client.get("/api/meta", headers={"Host": "localhost:8765"}).status_code == 200

        # X-View-Client / X-View-Seq 409 stale skipping
        hdr = {"X-View-Client": "syn-client"}
        assert client.post("/api/signals", json={"chrom": "chr1", "start": 0, "end": 512, "tracks": []}, headers={**hdr, "X-View-Seq": "5"}).status_code == 200
        assert client.post("/api/signals", json={"chrom": "chr1", "start": 0, "end": 512, "tracks": []}, headers={**hdr, "X-View-Seq": "4"}).status_code == 409

        # POST /api/reload
        assert client.post("/api/reload").status_code == 200

        # Zoom clamp (25,000 bins limit -> binsize=1 across 100,000 bp clamps to >= 4)
        r_clamp = client.post(
            "/api/signals",
            json={
                "chrom": "chr1",
                "start": 0,
                "end": 100_000,
                "tracks": [{"id": "c", "kind": "track", "track": "sig.dense", "binsize": 1, "func": "avg"}],
            },
        )
        assert r_clamp.status_code == 200
        tc = r_clamp.json()["tracks"][0]
        assert tc["clamped"] is True and tc["effective_binsize"] >= 4

        # Synthetic >50,000-point sparse native fallback (_mb_fb_* non-accumulation!)
        r_fb1 = client.post(
            "/api/signals",
            json={
                "chrom": "chr1",
                "start": 0,
                "end": 105_000,
                "tracks": [{"id": f"a_{i}", "kind": "track", "track": "sig.huge_sparse", "binsize": "native"} for i in range(3)],
            },
        )
        assert r_fb1.status_code == 200, r_fb1.text
        for tr in r_fb1.json()["tracks"]:
            assert tr["mode"] == "binned" and tr["clamped"] is True
        fb1 = {v for v in (pm.gvtrack_ls() or []) if str(v).startswith("_mb_fb_")}
        assert fb1 == {"_mb_fb_0", "_mb_fb_1", "_mb_fb_2"}

        r_fb2 = client.post(
            "/api/signals",
            json={
                "chrom": "chr1",
                "start": 0,
                "end": 105_000,
                "tracks": [{"id": f"b_{i}", "kind": "track", "track": "sig.huge_sparse", "binsize": "native"} for i in range(3)],
            },
        )
        assert r_fb2.status_code == 200
        fb2 = {v for v in (pm.gvtrack_ls() or []) if str(v).startswith("_mb_fb_")}
        assert fb2 == {"_mb_fb_0", "_mb_fb_1", "_mb_fb_2"}

        # Low: note_view_request handles negative seq without KeyError
        assert eng.note_view_request("brand-new-client", -5) == ("brand-new-client", -5)

        # Low: parse_locus handles "chr1:,"
        assert eng.parse_locus("chr1:,") is None

    # M16: pssm.py validations and parsers
    with pytest.raises(ValueError, match="finite"):
        pssm_mod.normalize_pssm_df(pd.DataFrame({"A": [np.inf, 1.0, 1.0], "C": [0.0, 0.0, 0.0], "G": [0.0, 0.0, 0.0], "T": [0.0, 0.0, 0.0]}))
    with pytest.raises(ValueError, match="prior"):
        pssm_mod.calibrate_pssm(pssm_mod.normalize_pssm_df(pd.DataFrame({"A": [1, 1, 1], "C": [0, 0, 0], "G": [0, 0, 0], "T": [0, 0, 0]})), prior=0.5)

    # Scientific notation matrix (must NOT mistake "1e-2" for header)
    sci_df = pssm_mod.parse_matrix_text("1e-2 0.9 0.04 0.05\n0.8 1e-2 0.09 0.1\n0.1 0.1 1e-2 0.79\n")
    assert len(sci_df) == 3 and np.allclose(sci_df.sum(axis=1), 1.0)

    # Trailing comma header
    tc_df = pssm_mod.parse_matrix_text("T, G, C, A,\n0.1, 0.2, 0.3, 0.4,\n0.2, 0.1, 0.3, 0.4,\n0.0, 0.0, 0.0, 1.0,\n")
    assert len(tc_df) == 3 and tc_df.loc[0, "A"] == pytest.approx(0.4)

    # 5-col position-indexed matrix with header
    pos_df = pssm_mod.parse_matrix_text("A C G T\n1 0.7 0.1 0.1 0.1\n2 0.1 0.7 0.1 0.1\n3 0.1 0.1 0.7 0.1\n")
    assert len(pos_df) == 3 and pos_df.loc[0, "A"] == pytest.approx(0.7)

    # Leading blank line HOMER motif
    homer = "\n\n>CAGCTG\tEbox\t8.0\n0.1\t0.8\t0.05\t0.05\n0.8\t0.1\t0.05\t0.05\n0.05\t0.05\t0.8\t0.1\n"
    parsed_h = pssm_mod.parse_motif_file_text(homer, fmt="auto")
    assert len(parsed_h) == 1

    # Invalid fmt rejected before writing temp file
    with pytest.raises(ValueError, match="Unsupported motif format"):
        pssm_mod.parse_motif_file_text(">foo\n1 2 3\n", fmt="bogus")


# ---------------------------------------------------------------------------
# H24: Frontend Node.js syntax + unit/smoke tests
# ---------------------------------------------------------------------------


def test_h24_frontend_node_syntax_and_unit_tests():
    node = shutil.which("node")
    if not node:
        pytest.skip("node not installed")

    static_dir = Path(__file__).resolve().parent.parent / "misha_browser" / "static"
    js_files = sorted(static_dir.glob("*.js"))
    assert len(js_files) >= 13

    # Syntax check all static JS files
    for p in js_files:
        chk = subprocess.run([node, "--check", str(p)], capture_output=True, text=True, check=False)
        assert chk.returncode == 0, f"node --check failed on {p.name}:\n{chk.stderr}"

    js_harness = r"""
const assert = require("node:assert/strict");
const crypto = require("node:crypto");
const fs = require("node:fs");
const path = require("node:path");
const vm = require("node:vm");

const staticDir = process.argv[1];
const rendererSrc = fs.readFileSync(path.join(staticDir, "renderer.js"), "utf8");
const appSrc = fs.readFileSync(path.join(staticDir, "app.js"), "utf8");
const MishaUtils = require(path.join(staticDir, "utils.js"));
const MishaSessions = require(path.join(staticDir, "sessions.js"));

// --- Recording Canvas Context ---
function makeCtx(ops, w, h) {
  const ctx = {
    fillStyle: "",
    strokeStyle: "",
    lineWidth: 1,
    globalAlpha: 1,
    font: "",
    textAlign: "",
    textBaseline: "",
    save() { ops.push({ op: "save" }); },
    restore() { ops.push({ op: "restore" }); },
    beginPath() { ops.push({ op: "beginPath" }); },
    closePath() { ops.push({ op: "closePath" }); },
    rect(x, y, rw, rh) { ops.push({ op: "rect", x, y, rw, rh }); },
    clip() { ops.push({ op: "clip" }); },
    moveTo(x, y) { ops.push({ op: "moveTo", x, y, strokeStyle: ctx.strokeStyle }); },
    lineTo(x, y) { ops.push({ op: "lineTo", x, y, strokeStyle: ctx.strokeStyle }); },
    stroke() { ops.push({ op: "stroke", strokeStyle: ctx.strokeStyle }); },
    fill() { ops.push({ op: "fill", fillStyle: ctx.fillStyle, globalAlpha: ctx.globalAlpha }); },
    fillRect(x, y, rw, rh) { ops.push({ op: "fillRect", x, y, rw, rh, fillStyle: ctx.fillStyle, globalAlpha: ctx.globalAlpha }); },
    strokeRect(x, y, rw, rh) { ops.push({ op: "strokeRect", x, y, rw, rh, strokeStyle: ctx.strokeStyle }); },
    fillText(text, x, y) { ops.push({ op: "fillText", text, x, y, fillStyle: ctx.fillStyle }); },
    arc(x, y, r) { ops.push({ op: "arc", x, y, r }); },
    setTransform() {},
    setLineDash() {},
    measureText(s) { return { width: String(s).length * 6 }; },
    createImageData(iw, ih) { return { width: iw, height: ih, data: new Uint8ClampedArray(iw * ih * 4) }; },
    putImageData(img) { ops.push({ op: "putImageData", data: Array.from(img.data) }); },
    drawImage() { ops.push({ op: "drawImage" }); },
    clearRect() {},
  };
  return ctx;
}

function makeCanvas(w = 100, h = 80) {
  const ops = [];
  const ctx = makeCtx(ops, w, h);
  return {
    ops,
    width: w,
    height: h,
    getBoundingClientRect: () => ({ width: w, height: h }),
    getContext: () => ctx,
  };
}

const win = {
  devicePixelRatio: 1,
  MishaRenderer: null,
};
const doc = {
  createElement: () => makeCanvas(100, 80),
};
vm.runInNewContext(rendererSrc, {
  window: win,
  document: doc,
  console,
  Math,
  Number,
  Array,
  Object,
  Map,
  Set,
  String,
  Boolean,
  Uint8ClampedArray,
  Float32Array,
  isFinite,
});
const R = win.MishaRenderer;
assert.ok(R, "MishaRenderer loaded");

// 1. computeSignalBounds empty flag
assert.equal(R.computeSignalBounds({}, null).empty, true);
assert.equal(R.computeSignalBounds({}, { error: "boom" }).empty, true);
assert.equal(R.computeSignalBounds({}, { mode: "zoom_in" }).empty, true);
assert.equal(R.computeSignalBounds({}, { zoom_required: true }).empty, true);
assert.equal(R.computeSignalBounds({}, { values: [null, NaN] }).empty, true);
assert.equal(R.computeSignalBounds({}, { values: [0, 5, 2] }).empty, false);

// 2. Off-screen bin culling in drawSignalTrack envelope (n > w * 1.15)
{
  const c = makeCanvas(100, 80);
  const n = 200;
  const starts = Array.from({ length: n }, (_, i) => (i < 100 ? -500 + i : 5000 + i));
  const ends = starts.map((s) => s + 1);
  const values = Array(n).fill(10);
  R.drawSignalTrack(
    c, 1000, 2000,
    { style: "bar", color: "#38bdf8" },
    { starts, ends, values },
    { min: 0, max: 10 },
    "dark", null, null
  );
  // Only background fillRect (0,0,100,80) — no signal spike bars in #38bdf8
  const spikeBars = c.ops.filter((o) => o.op === "fillRect" && o.fillStyle === "#38bdf8");
  assert.equal(spikeBars.length, 0, "off-screen bins must not paint edge spikes");
}

// 3. Off-screen bin culling in drawHeatmapTrack + fixed-scale "" guard
{
  const c = makeCanvas(100, 60);
  let capturedImg = null;
  const origCreate = doc.createElement;
  doc.createElement = () => {
    const oc = makeCanvas(100, 60);
    const octx = oc.getContext();
    const origPut = octx.putImageData;
    octx.putImageData = (img) => { capturedImg = img; origPut(img); };
    return oc;
  };
  R.drawHeatmapTrack(
    c, 1000, 2000,
    { colormap: "viridis", scaleMode: "fixed", yMin: "", yMax: "" },
    { tracks: ["t1"], starts: [0, 2500], ends: [100, 2600], rows: [[9, 9]] },
    "dark", null, null, null
  );
  doc.createElement = origCreate;
  assert.ok(capturedImg, "drawHeatmapTrack must render offscreen image buffer");
  for (let p = 0; p < capturedImg.data.length; p += 4) {
    assert.deepEqual(
      [capturedImg.data[p], capturedImg.data[p + 1], capturedImg.data[p + 2], capturedImg.data[p + 3]],
      [13, 18, 26, 255],
      "off-screen heatmap bins must not paint edge stripes"
    );
  }

  // Fixed-scale "" guard: yMin=""/yMax="" fall back to 0/10 rather than coercing to 0/0->0/1
  const c2 = makeCanvas(100, 60);
  R.drawHeatmapTrack(
    c2, 1000, 2000,
    { colormap: "viridis", scaleMode: "fixed", yMin: "", yMax: "" },
    { tracks: ["t1"], starts: [1000], ends: [2000], rows: [[5]] },
    "dark", null, null, null
  );
  const labelTexts = c2.ops.filter((o) => o.op === "fillText").map((o) => o.text);
  assert.ok(labelTexts.some((t) => String(t).includes("10")), "fixed scale yMax='' must fall back to 10, got " + JSON.stringify(labelTexts));
}

// 4. Half-open hitTestSignal, hitTestHeatmap, and drawEditMarkers
assert.equal(R.hitTestSignal(0, 100, 1000, 2000, { starts: [900], ends: [1000], values: [5] }), null);
assert.equal(R.hitTestHeatmap(0, 10, 100, 60, 1000, 2000, { tracks: ["t1"], starts: [900], ends: [1000], rows: [[5]] }), null);
{
  const c = makeCanvas(100, 80);
  R.drawSignalTrack(
    c, 1000, 2000,
    { style: "line", color: "#38bdf8" },
    { starts: [1000], ends: [2000], values: [1] },
    { min: 0, max: 2 },
    "dark", null, null,
    { editRanges: [{ start: 900, end: 1000 }, { start: 2000, end: 2100 }, { start: 2000, end: 2000 }] }
  );
  const editRects = c.ops.filter((o) => o.op === "fillRect" && String(o.fillStyle).includes("192, 132, 252"));
  assert.equal(editRects.length, 0, "half-open off-screen edits must not render");
}

// 5. NaN guard in drawFragmentsTrack
{
  const c = makeCanvas(100, 80);
  R.drawFragmentsTrack(
    c, 1000, 2000,
    { contrast: "bad", dotSize: "bad", dotAlpha: "bad", minLen: 20, maxLen: 300 },
    {
      mode: "scatter",
      min_len: 20,
      max_len: 300,
      n_fragments: 1,
      left: { x: [1500], y: [100], c: [2] },
      right: { x: [], y: [], c: [] },
    },
    "dark", null, null
  );
  for (const o of c.ops) {
    if ("x" in o) assert.ok(Number.isFinite(o.x), "fragment op x must be finite");
    if ("y" in o) assert.ok(Number.isFinite(o.y), "fragment op y must be finite");
    if ("globalAlpha" in o) assert.ok(Number.isFinite(o.globalAlpha), "fragment globalAlpha must be finite");
  }
}

// 6. Non-envelope area negative coloring
{
  const c = makeCanvas(100, 80);
  R.drawSignalTrack(
    c, 0, 100,
    { style: "area", color: "#38bdf8" },
    { starts: [0, 50], ends: [50, 100], values: [-5, -5] },
    { min: -10, max: 10 },
    "dark", null, null
  );
  const pal = R.getThemePalette("dark");
  const negFill = c.ops.some((o) => o.op === "fill" && o.fillStyle === pal.negSignal);
  assert.equal(negFill, true, "negative non-envelope area must use negSignal color");
}

// 7. Static hline transform under log2
{
  const c = makeCanvas(100, 100);
  R.drawSignalTrack(
    c, 0, 100,
    { style: "line", color: "#38bdf8", logScale: true, hlines: [{ y: 3, color: "#ff00ff" }] },
    { starts: [0, 50], ends: [50, 100], values: [0, 15] }, // log2(1+15)=4; log2(1+3)=2 (exact midpoint)
    { min: 0, max: 4 },
    "dark", null, null
  );
  const hlMoves = c.ops.filter((o) => o.op === "moveTo" && o.strokeStyle === "#ff00ff");
  assert.equal(hlMoves.length, 1, "log2-transformed static hline y=3 (2.0 in [0,4]) must be drawn");
}

// --- Extract clampRegion from app.js and load moved helpers via require() ---
function extractFn(src, name) {
  const re = new RegExp(`(?:async\\s+)?function\\s+${name}\\s*\\(`);
  const m = re.exec(src);
  if (!m) throw new Error(`Function not found: ${name}`);
  const braceStart = src.indexOf("{", m.index);
  let depth = 0;
  for (let i = braceStart; i < src.length; i++) {
    if (src[i] === "{") depth++;
    else if (src[i] === "}") {
      depth--;
      if (depth === 0) return src.slice(m.index, i + 1);
    }
  }
  throw new Error(`Unclosed function: ${name}`);
}

const clampCtx = {
  state: { chromSizes: { chr1: 100000 } },
  Number,
  Math,
};
vm.createContext(clampCtx);
vm.runInContext(extractFn(appSrc, "clampRegion"), clampCtx);

(async () => {
  let lastHashWritten = null;
  const origWindow = globalThis.window;
  const origHistory = globalThis.history;
  globalThis.window = { location: { hash: "#chr1:0-1000&v=old" } };
  globalThis.history = {
    replaceState(_s, _t, url) {
      lastHashWritten = url;
    },
  };
  try {
    const resolveChrom = (c) => (c === "chr1" ? "chr1" : null);
    const sessionState = {
      chrom: "chr1",
      start: 0,
      end: 1000,
      chromSizes: { chr1: 100000 },
      meta: { genome: "hg38", vtracks: [], seq_edits: [], pssms: [] },
      trackGroups: {},
      tracks: Array.from({ length: 600 }, (_, i) => ({
        id: `t${i}`,
        kind: "track",
        track: `track_${i}_${crypto.randomBytes(60).toString("base64url")}`,
      })),
      sessionReady: true,
      urlSyncSeq: 0,
      dbSwitchGen: 0,
      urlStateToken: "old",
    };
    const sessions = MishaSessions.create({
      state: sessionState,
      el: {},
      resolveChromName: resolveChrom,
      bytesToBase64Url: MishaUtils.bytesToBase64Url,
      base64UrlToBytes: MishaUtils.base64UrlToBytes,
      collectActiveModelVtracks: () => [],
      clampRegion: clampCtx.clampRegion,
    });

    // parseBedOrLociText handles thousands commas in whitespace-delimited, chr:start-end, and CSV inputs
    const parsedBed = MishaUtils.parseBedOrLociText(
      "chr1 1,000,000 1,001,000\nchr1:2,000-3,000\nchr1,4000,5000\nchr1,1,000,000,1,001,000\n",
      sessionState.chromSizes,
      resolveChrom
    );
    assert.equal(parsedBed.length, 4);
    assert.equal(parsedBed[0].start, 1000000);
    assert.equal(parsedBed[0].end, 1001000);
    assert.equal(parsedBed[1].start, 2000);
    assert.equal(parsedBed[1].end, 3000);
    assert.equal(parsedBed[2].start, 4000);
    assert.equal(parsedBed[2].end, 5000);
    assert.equal(parsedBed[3].start, 1000000);
    assert.equal(parsedBed[3].end, 1001000);

    // clampRegion swaps reversed bounds and guards NaN
    const swapped = clampCtx.clampRegion("chr1", 5000, 1000);
    assert.equal(swapped.start, 1000);
    assert.equal(swapped.end, 5000);
    const nanReg = clampCtx.clampRegion("chr1", NaN, 100);
    assert.equal(Number.isFinite(nanReg.start) && Number.isFinite(nanReg.end), true);

    // buildTrackTree uses null-prototype children (safe against Object.prototype keys)
    const tree = MishaUtils.buildTrackTree([{ name: "constructor.toString.leaf" }]);
    assert.equal(Object.getPrototypeOf(tree.children), null);
    assert.equal(tree.total, 1);
    assert.equal(tree.children.constructor.children.toString.leaves[0].shortName, "leaf");

    // syncUrlStateNow truncates >32 KB token and reports truncated: true
    const syncRes = await sessions.syncUrlStateNow();
    assert.equal(syncRes.ok, true);
    assert.equal(syncRes.truncated, true);
    assert.equal(sessionState.urlStateToken, "");
    assert.equal(lastHashWritten, "#chr1:0-1000");

    // decodeShareState rejects >4 MB zip bomb cleanly and handles invalid tokens
    const big = new Uint8Array(4 * 1024 * 1024 + 64 * 1024);
    big.fill(65);
    const cs = new CompressionStream("deflate-raw");
    const w = cs.writable.getWriter();
    const r = cs.readable.getReader();
    const chunks = [];
    const readAll = (async () => {
      while (true) {
        const { value, done } = await r.read();
        if (done) break;
        chunks.push(value);
      }
    })();
    await w.write(big);
    await w.close();
    await readAll;
    const totalLen = chunks.reduce((a, c) => a + c.byteLength, 0);
    const comp = new Uint8Array(totalLen);
    let off = 0;
    for (const ch of chunks) { comp.set(ch, off); off += ch.byteLength; }
    const bombTok = "z." + MishaUtils.bytesToBase64Url(comp);
    assert.equal(await sessions.decodeShareState(bombTok), null);
    assert.equal(await sessions.decodeShareState("z.!!!notbase64!!!"), null);

    console.log("NODE_JS_TESTS_OK");
  } finally {
    globalThis.window = origWindow;
    globalThis.history = origHistory;
  }
})().catch((err) => {
  console.error(err);
  process.exit(1);
});
"""

    res = subprocess.run(
        [node, "-e", js_harness, str(static_dir)],
        capture_output=True,
        text=True,
        check=False,
        timeout=30,
    )
    assert res.returncode == 0, f"Node JS tests failed:\nSTDOUT:\n{res.stdout}\nSTDERR:\n{res.stderr}"
    assert "NODE_JS_TESTS_OK" in res.stdout
