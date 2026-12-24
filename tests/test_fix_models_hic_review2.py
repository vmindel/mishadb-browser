"""Regression tests for ML model, Hi-C, 2D V-plot, fragment discovery, and cache fixes.

All tests run on synthetic temporary Misha DBs and pure-NumPy/Python doubles
(no ``torch``, ``pymisha_nn``, or ``pyvplot`` dependency).
"""

from __future__ import annotations

import asyncio
import json
import math
import threading
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import pymisha as pm
import pytest

from misha_browser import engine as engine_mod
from misha_browser import engine_models as engine_models_mod
from misha_browser import fragments as frags_mod
from misha_browser import models as models_mod
from misha_browser.engine import MishaEngine
from misha_browser.engine_hic import HicMixin
from misha_browser.server import create_app


def _build_db(
    db_dir: Path,
    *,
    chrom_len: int = 1024,
    seq: str | None = None,
    genome_name: str = "rev2_syn",
) -> Path:
    (db_dir / "tracks").mkdir(parents=True, exist_ok=True)
    (db_dir / "seq").mkdir(parents=True, exist_ok=True)
    if seq is None:
        seq = ("ACGT" * (chrom_len // 4) + "A" * (chrom_len % 4))[:chrom_len]
    else:
        chrom_len = len(seq)
    (db_dir / "chrom_sizes.txt").write_text(f"chr1\t{chrom_len}\n", encoding="utf-8")
    (db_dir / "seq" / "chr1.seq").write_bytes(seq.encode("ascii"))
    (db_dir / "genome_info.yaml").write_text(f"name: {genome_name}\n", encoding="utf-8")
    pm.CONFIG["multitasking"] = False
    pm.gsetroot(str(db_dir))
    starts = np.arange(0, (chrom_len // 64) * 64, 64, dtype=np.int64)
    if len(starts) > 0:
        ivs = pd.DataFrame({"chrom": ["chr1"] * len(starts), "start": starts, "end": starts + 64})
        pm.gtrack_create_dense("obs.sig", "Observed dense signal", ivs, np.linspace(0.0, 10.0, len(starts)), 64, 0.0)
    return db_dir


def _tri_get(tri: list[float | None], n: int, i: int, j: int) -> float | None:
    if i > j:
        i, j = j, i
    idx = i * n - (i * (i - 1)) // 2 + (j - i)
    return tri[idx]


class _FakeModel:
    """Minimal 1D + 2D V-plot + Hi-C model double with controllable cache_key & hook."""

    def __init__(
        self,
        *,
        seq_len: int = 128,
        out_window: int = 64,
        stride: int = 64,
        hic_bin_size: int = 16,
        cache_key: str | None = "fake_rev2",
        s_pair_override: int | None = None,
        flag_n_padding: bool = False,
        on_predict: Any = None,
    ) -> None:
        self.seq_len = seq_len
        self.bin_size = 1
        self.out_window = out_window
        self.stride = stride
        self.batch_size = 16
        self.track_names = ["sig"]
        self.cache_key = cache_key
        self.rc_average = False
        self.device = "cpu"
        self.vplot_len_min = 40
        self.vplot_len_step = 4
        self.vplot_n_len_bins = 16
        self.hic_bin_size = hic_bin_size
        self.s_pair_override = s_pair_override
        self.flag_n_padding = flag_n_padding
        self.on_predict = on_predict
        self.n_vplot_calls = 0
        self.n_hic_calls = 0

    def score(self, codes: np.ndarray, heads: list[str] | None = None) -> dict[str, np.ndarray]:
        arr = np.asarray(codes)
        return {"sig": np.ones((arr.shape[0], self.out_window), dtype=np.float32)}

    def predict_2d_vplot(self, x_ohe: np.ndarray) -> dict[str, np.ndarray]:
        self.n_vplot_calls += 1
        if self.on_predict is not None:
            self.on_predict("vplot", self.n_vplot_calls)
        arr = np.asarray(x_ohe, dtype=np.float32)
        b = arr.shape[0]
        # Drive intensity by GC fraction so edits produce non-zero deltas.
        mid = arr[:, :, 32 : 32 + self.out_window]
        gc = mid[:, 1, :] + mid[:, 2, :]
        left = np.broadcast_to(gc[:, None, :], (b, self.vplot_n_len_bins, self.out_window)).copy()
        right = (left * 2.0).astype(np.float32)
        return {"left": left, "right": right}

    def validate_contact_map(self, head: str) -> None:
        return None

    def predict_contact_maps(self, x_ohe: np.ndarray, heads: list[str], *, rc_average: bool = False) -> dict[str, np.ndarray]:
        self.n_hic_calls += 1
        if self.on_predict is not None:
            self.on_predict("hic", self.n_hic_calls)
        arr = np.asarray(x_ohe, dtype=np.float32)
        b, _, w = arr.shape
        s_pair = self.s_pair_override if self.s_pair_override is not None else (w // self.hic_bin_size)
        if s_pair == 0:
            return {h: np.empty((b, 0, 0), dtype=np.float32) for h in heads}
        bins = arr.reshape(b, 4, s_pair, self.hic_bin_size)
        a_frac = bins[:, 0, :, :].mean(axis=-1)
        is_all_n = bins.sum(axis=(1, 3)) == 0
        mat = a_frac[:, :, None] + a_frac[:, None, :]
        if self.flag_n_padding:
            # Mark any pair touching a pure-N bin with an unmistakable sentinel.
            n_pair = is_all_n[:, :, None] | is_all_n[:, None, :]
            mat = np.where(n_pair, 999.0, 1.0 + mat)
        mat = mat.astype(np.float32)
        return {h: mat for h in heads}


def _enable_hic(eng: MishaEngine, alias: str, bin_size: int = 16) -> None:
    eng._models[alias].update(supports_hic=True, hic_bin_size=bin_size)


async def _req(app: Any, method: str, path: str, *, body_json: dict[str, Any] | None = None) -> tuple[int, dict[str, Any]]:
    raw_body = json.dumps(body_json).encode("utf-8") if body_json is not None else b""
    headers = [(b"host", b"127.0.0.1")]
    if body_json is not None:
        headers.append((b"content-type", b"application/json"))
    scope = {
        "type": "http",
        "asgi": {"version": "3.0"},
        "http_version": "1.1",
        "method": method.upper(),
        "scheme": "http",
        "path": path,
        "raw_path": path.encode("ascii"),
        "query_string": b"",
        "headers": headers,
        "client": ("127.0.0.1", 12345),
        "server": ("127.0.0.1", 8765),
    }
    sent = False
    status_code = 500
    chunks: list[bytes] = []

    async def receive():
        nonlocal sent
        if not sent:
            sent = True
            return {"type": "http.request", "body": raw_body, "more_body": False}
        return {"type": "http.disconnect"}

    async def send(msg):
        nonlocal status_code
        if msg["type"] == "http.response.start":
            status_code = msg["status"]
        elif msg["type"] == "http.response.body":
            chunks.append(msg.get("body", b""))

    await app(scope, receive, send)
    raw = b"".join(chunks)
    return status_code, json.loads(raw.decode("utf-8")) if raw else {}


# ---------------------------------------------------------------------------
# 1. engine_hic.py: temp vtrack cleanup, symmetric folding, sparse O/E
# ---------------------------------------------------------------------------


def test_hic_temp_vtrack_cleanup_and_symmetric_folding(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    db_dir = _build_db(tmp_path / "db", chrom_len=50000)

    # Asymmetric rectangles track: (0,2)=10 vs (2,0)=2; (1,3)=-5 vs (3,1)=-1; (0,0)=4.
    rects = pm.gintervals_2d(
        ["chr1", "chr1", "chr1", "chr1", "chr1"],
        [0, 20000, 10000, 30000, 0],
        [10000, 30000, 20000, 40000, 10000],
        ["chr1", "chr1", "chr1", "chr1", "chr1"],
        [20000, 0, 30000, 10000, 0],
        [30000, 10000, 40000, 20000, 10000],
    )
    pm.gtrack_2d_create("hic.asym", "Asymmetric 2D rectangles", rects, [10.0, 2.0, -5.0, -1.0, 4.0])

    # Sparse points track with one contact on diagonal d=2 (3 pairs in 5x5 matrix).
    pts = pm.gintervals_2d(["chr1"], [15000], [15001], ["chr1"], [35000], [35001])
    pm.gtrack_2d_create("hic.sparse_pt", "Sparse 2D point", pts, [12.0])

    eng = MishaEngine(db_dir)
    try:
        res = eng.query_hic(
            "chr1",
            0,
            50000,
            [
                {"id": "mx", "kind": "misha_2d", "track": "hic.asym", "binsize": 10000, "func": "max"},
                {"id": "mn", "kind": "misha_2d", "track": "hic.asym", "binsize": 10000, "func": "min"},
                {"id": "av", "kind": "misha_2d", "track": "hic.asym", "binsize": 10000, "func": "avg"},
                {"id": "pt_oe", "kind": "misha_2d", "track": "hic.sparse_pt", "binsize": 10000, "func": "sum", "norm": "oe"},
            ],
        )
        by_id = {t["id"]: t for t in res["tracks"]}

        assert _tri_get(by_id["mx"]["tri_values"], 5, 0, 2) == pytest.approx(10.0)
        assert _tri_get(by_id["mx"]["tri_values"], 5, 1, 3) == pytest.approx(-1.0)
        assert _tri_get(by_id["mx"]["tri_values"], 5, 0, 0) == pytest.approx(4.0)

        assert _tri_get(by_id["mn"]["tri_values"], 5, 0, 2) == pytest.approx(2.0)
        assert _tri_get(by_id["mn"]["tri_values"], 5, 1, 3) == pytest.approx(-5.0)
        assert _tri_get(by_id["mn"]["tri_values"], 5, 0, 0) == pytest.approx(4.0)

        assert _tri_get(by_id["av"]["tri_values"], 5, 0, 2) == pytest.approx(6.0)
        assert _tri_get(by_id["av"]["tri_values"], 5, 1, 3) == pytest.approx(-3.0)
        assert _tri_get(by_id["av"]["tri_values"], 5, 0, 0) == pytest.approx(4.0)

        # Sparse points O/E counts missing bins as 0 in diagonal mean: mean_d = 12 / 3 = 4.0 -> positive log2 O/E.
        assert _tri_get(by_id["pt_oe"]["tri_values"], 5, 1, 3) > 1.0
        assert _tri_get(by_id["pt_oe"]["tri_values"], 5, 0, 2) is None
        assert _tri_get(by_id["pt_oe"]["tri_values"], 5, 2, 4) is None

        # Default _compute_hic_oe(mat) keeps non-points behavior unchanged (lone finite entry -> 0.0).
        lone = np.full((5, 5), np.nan, dtype=np.float64)
        lone[1, 3] = 12.0
        assert HicMixin._compute_hic_oe(lone)[1, 3] == pytest.approx(0.0)

        # Temporary vtrack must be removed even if pm.gextract raises.
        assert "_mb_hic_tmp" not in (pm.gvtrack_ls() or [])
        assert "__mb_hic_tmp__" not in (pm.gvtrack_ls() or [])
        seen_names: list[str] = []
        real_create = pm.gvtrack_create

        def _spy_create(nm: str, *args: Any, **kwargs: Any) -> Any:
            seen_names.append(nm)
            return real_create(nm, *args, **kwargs)

        with monkeypatch.context() as mp:
            mp.setattr(pm, "gvtrack_create", _spy_create)
            mp.setattr(pm, "gextract", lambda *_a, **_kw: (_ for _ in ()).throw(RuntimeError("boom")))
            err_res = eng.query_hic(
                "chr1",
                0,
                50000,
                [{"id": "fail", "kind": "misha_2d", "track": "hic.asym", "binsize": 10000, "func": "max"}],
            )
        assert seen_names == ["_mb_hic_tmp"]
        assert "boom" in err_res["tracks"][0]["error"]
        assert "_mb_hic_tmp" not in (pm.gvtrack_ls() or [])
    finally:
        eng.shutdown()


# ---------------------------------------------------------------------------
# 2. engine_hic.py: short chrom, chrom tail, empty matrix, edge cache & bypass
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    "chrom_len, q_start, q_end, expect_ws, expect_we, expect_gs, expect_ge",
    [
        # chrom_len=60 < W=128: centered win_start=-48 excludes pure-N bins [0,1,2,7] and keeps grid_start>=0.
        (60, 0, 60, -48, 80, 0, 60),
        # chrom_len=120 < W=128: rounding down to -16 would clip right end (112<120), so win_start falls back to 0.
        (120, 0, 120, 0, 128, 0, 120),
        # chrom_len=150 >= W=128, not multiple of pair_bin=16: tail query covers [130, 150) via win_start=22.
        # vis_s = max(0, 22, 130-32) = 98 -> b0 = (98-22)//16 = 4 -> grid_start = 22 + 4*16 = 86.
        (150, 130, 150, 22, 150, 86, 150),
    ],
)
def test_model_hic_short_chrom_and_tail_clipping(
    tmp_path: Path,
    chrom_len: int,
    q_start: int,
    q_end: int,
    expect_ws: int,
    expect_we: int,
    expect_gs: int,
    expect_ge: int,
) -> None:
    db_dir = _build_db(tmp_path / f"db_{chrom_len}", chrom_len=chrom_len, seq="A" * chrom_len)
    model = _FakeModel(seq_len=128, out_window=64, hic_bin_size=16, flag_n_padding=True)
    eng = MishaEngine(db_dir, initial_models={"m": model})
    try:
        _enable_hic(eng, "m", bin_size=16)
        tr = eng.query_hic(
            "chr1",
            q_start,
            q_end,
            [{"id": "h", "kind": "model_hic", "model_alias": "m", "head": "c:0"}],
        )["tracks"][0]
        assert "error" not in tr, tr
        assert tr["window_start"] == expect_ws
        assert tr["window_end"] == expect_we
        assert tr["grid_start"] == expect_gs
        assert tr["grid_end"] == expect_ge
        # Pure-N sentinel (999.0) must never leak into returned values or quantiles.
        assert tr["max"] < 10.0
        assert tr["p98"] < 10.0
        assert all(v is None or v < 10.0 for v in tr["tri_values"])
    finally:
        eng.shutdown()


def test_model_hic_tail_span_and_empty_pair_matrix(tmp_path: Path) -> None:
    db_dir = _build_db(tmp_path / "db", chrom_len=150, seq="A" * 150)
    m_span = _FakeModel(seq_len=128, out_window=64, hic_bin_size=16)
    m_empty = _FakeModel(seq_len=128, out_window=64, hic_bin_size=16, s_pair_override=0)
    eng = MishaEngine(db_dir, initial_models={"m": m_span, "empty": m_empty})
    try:
        _enable_hic(eng, "m", bin_size=16)
        _enable_hic(eng, "empty", bin_size=16)

        # Span [10, 135) has length 125 <= W=128 and crosses tail_aligned_end=128.
        tr = eng.query_hic(
            "chr1",
            10,
            135,
            [{"id": "h", "kind": "model_hic", "model_alias": "m", "head": "c:0"}],
        )["tracks"][0]
        assert "error" not in tr
        assert tr["window_start"] <= 10 and tr["window_end"] >= 135

        tr_empty = eng.query_hic(
            "chr1",
            10,
            80,
            [{"id": "e", "kind": "model_hic", "model_alias": "empty", "head": "c:0"}],
        )["tracks"][0]
        assert "error" not in tr_empty
        assert tr_empty["n_bins"] == 0
        assert tr_empty["tri_values"] == []
        assert tr_empty["count"] == 0
    finally:
        eng.shutdown()


def test_model_hic_edge_cache_reuse_diff_wt_reuse_and_cache_key_none_bypass(tmp_path: Path) -> None:
    db_dir = _build_db(tmp_path / "db", chrom_len=512, seq="A" * 256 + "T" * 256)
    m_cached = _FakeModel(seq_len=128, out_window=64, hic_bin_size=16, cache_key="cached_v1")
    m_nocache = _FakeModel(seq_len=128, out_window=64, hic_bin_size=16, cache_key=None)
    eng = MishaEngine(db_dir, initial_models={"mc": m_cached, "mn": m_nocache})
    try:
        _enable_hic(eng, "mc", bin_size=16)
        _enable_hic(eng, "mn", bin_size=16)

        # 1. Start edge (start=0): slightly panned query reuses cached window.
        eng.query_hic("chr1", 0, 64, [{"id": "h", "kind": "model_hic", "model_alias": "mc", "head": "c:0"}])
        assert m_cached.n_hic_calls == 1
        eng.query_hic("chr1", 0, 48, [{"id": "h", "kind": "model_hic", "model_alias": "mc", "head": "c:0"}])
        assert m_cached.n_hic_calls == 1

        # 2. Enabling diff_mode=True at the cached start edge reuses cached WT map (only 1 new call for edit!).
        eng.create_seq_edit(
            edit_id="ed_start",
            ops=[{"op": "implant", "chrom": "chr1", "start": 16, "end": 32, "seq": "T" * 16}],
        )
        tr_diff = eng.query_hic(
            "chr1",
            0,
            64,
            [{"id": "hd", "kind": "model_hic", "model_alias": "mc", "head": "c:0", "edit_id": "ed_start", "diff_mode": True}],
        )["tracks"][0]
        assert "error" not in tr_diff and tr_diff["is_diff"] is True
        assert m_cached.n_hic_calls == 2

        # 3. End edge (end=chrom_len): slightly panned query reuses cached window.
        eng.query_hic("chr1", 448, 512, [{"id": "h", "kind": "model_hic", "model_alias": "mc", "head": "c:0"}])
        assert m_cached.n_hic_calls == 3
        eng.query_hic("chr1", 464, 512, [{"id": "h", "kind": "model_hic", "model_alias": "mc", "head": "c:0"}])
        assert m_cached.n_hic_calls == 3

        # 4. In-memory AlphaGenome runners have cache_key=None, so _hic_cache still caches by runner_uid.
        eng.query_hic("chr1", 128, 192, [{"id": "h", "kind": "model_hic", "model_alias": "mn", "head": "c:0"}])
        eng.query_hic("chr1", 128, 192, [{"id": "h", "kind": "model_hic", "model_alias": "mn", "head": "c:0"}])
        assert m_nocache.n_hic_calls == 1
        assert any(k.alias == "mn" for k in eng._hic_cache)
    finally:
        eng.shutdown()


# ---------------------------------------------------------------------------
# 3. engine_hic.py & engine_vplot.py: pre-WT diff staleness + per-model cap_2d
# ---------------------------------------------------------------------------


def test_diff_mode_checks_staleness_before_wt_pass(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    db_dir = _build_db(tmp_path / "db", chrom_len=512)
    m_hic = _FakeModel(seq_len=128, out_window=64, hic_bin_size=16)
    m_vp = _FakeModel(seq_len=128, out_window=64, stride=64)
    eng = MishaEngine(db_dir, initial_models={"mh": m_hic, "mv": m_vp})
    try:
        _enable_hic(eng, "mh", bin_size=16)
        eng.create_seq_edit(
            edit_id="e1",
            ops=[{"op": "implant", "chrom": "chr1", "start": 140, "end": 144, "seq": "AAAA"}],
        )

        # Mutate e1 right AFTER mat_main returns (before mat_wt begins): pre-WT check must abort immediately.
        real_pred_hic = eng._predict_hic_window_locked

        def _pred_hic_then_mutate(rec, chrom, win_start, head, edit_id, view_token=None):
            res = real_pred_hic(rec, chrom, win_start, head, edit_id, view_token)
            if edit_id == "e1":
                eng.create_seq_edit(
                    edit_id="e1",
                    ops=[{"op": "implant", "chrom": "chr1", "start": 140, "end": 144, "seq": "GGGG"}],
                )
            return res

        with monkeypatch.context() as mp:
            mp.setattr(eng, "_predict_hic_window_locked", _pred_hic_then_mutate)
            res_h = eng.query_hic(
                "chr1",
                128,
                192,
                [{"id": "h", "kind": "model_hic", "model_alias": "mh", "head": "c:0", "edit_id": "e1", "diff_mode": True}],
            )["tracks"][0]
        assert "e1" in res_h["error"]
        assert m_hic.n_hic_calls == 1

        # Recreate e1 and test V-plot pre-WT check similarly.
        eng.create_seq_edit(
            edit_id="e1",
            ops=[{"op": "implant", "chrom": "chr1", "start": 140, "end": 144, "seq": "AAAA"}],
        )
        real_pred_vp = eng._tile_predict_2d_locked

        def _pred_vp_then_mutate(rec, chrom, start, end, **kwargs):
            res = real_pred_vp(rec, chrom, start, end, **kwargs)
            if kwargs.get("edit_id") == "e1":
                eng.create_seq_edit(
                    edit_id="e1",
                    ops=[{"op": "implant", "chrom": "chr1", "start": 140, "end": 144, "seq": "GGGG"}],
                )
            return res

        with monkeypatch.context() as mp:
            mp.setattr(eng, "_tile_predict_2d_locked", _pred_vp_then_mutate)
            res_v = eng.query_model_2d(
                "chr1",
                128,
                192,
                [{"id": "v", "model_alias": "mv", "feature": "cuts", "edit_id": "e1", "diff_mode": True}],
            )["tracks"][0]
        assert "e1" in res_v["error"]
        assert m_vp.n_vplot_calls == 1
    finally:
        eng.shutdown()


def test_vplot_respects_per_model_max_windows(tmp_path: Path) -> None:
    db_dir = _build_db(tmp_path / "db", chrom_len=1024)
    model = _FakeModel(seq_len=128, out_window=64, stride=64)
    eng = MishaEngine(db_dir, initial_models={"mv": model}, max_model_windows=128)
    try:
        eng._models["mv"]["max_windows"] = 2
        tr = eng.query_model_2d(
            "chr1",
            0,
            256,
            [{"id": "v", "model_alias": "mv", "feature": "cuts"}],
        )["tracks"][0]
        assert tr["mode"] == "zoom_in"
        assert tr["zoom_required"] is True
        assert tr["max_windows"] == 2
        assert model.n_vplot_calls == 0
    finally:
        eng.shutdown()


# ---------------------------------------------------------------------------
# 4. engine_models.py & engine.py: cache invalidation, anchors, load guard, .pth
# ---------------------------------------------------------------------------


def test_cache_invalidation_anchor_override_and_vtrack_overwrite(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    db_dir = _build_db(tmp_path / "db", chrom_len=512)
    model = _FakeModel(seq_len=128, out_window=64, stride=64, hic_bin_size=16)
    eng = MishaEngine(db_dir, initial_models={"m": model})
    try:
        _enable_hic(eng, "m", bin_size=16)
        eng.create_seq_edit(
            edit_id="e1",
            anchor="center",
            ops=[{"op": "implant", "chrom": "chr1", "start": 140, "end": 144, "seq": "AAAA"}],
        )
        eng.create_seq_edit(
            edit_id="e2",
            anchor="center",
            ops=[{"op": "implant", "chrom": "chr1", "start": 140, "end": 144, "seq": "TTTT"}],
        )
        for eid in (None, "e1", "e2"):
            eng.query_model_2d("chr1", 128, 192, [{"id": "v", "model_alias": "m", "edit_id": eid}])
            eng.query_hic("chr1", 128, 192, [{"id": "h", "kind": "model_hic", "model_alias": "m", "head": "c:0", "edit_id": eid}])

        clear_calls: list[int] = []
        monkeypatch.setattr(engine_models_mod, "_clear_gvtrack_cache_safe", lambda: clear_calls.append(1))
        monkeypatch.setattr(engine_mod, "_clear_gvtrack_cache_safe", lambda: clear_calls.append(1))

        # Register one vtrack inheriting edit anchor ("center") and one with explicit override ("left").
        eng.register_model_vtrack(model_alias="m", head="sig", name="vt_inherit", edit_id="e1")
        eng.register_model_vtrack(model_alias="m", head="sig", name="vt_override", edit_id="e1", anchor="left")

        # Updating e1's anchor to "right" must update vt_inherit, preserve vt_override, and clear gvtrack cache.
        clear_calls.clear()
        eng.create_seq_edit(
            edit_id="e1",
            anchor="right",
            ops=[{"op": "implant", "chrom": "chr1", "start": 140, "end": 144, "seq": "CCCC"}],
        )
        assert eng._model_vtracks["vt_inherit"]["anchor"] == "right"
        assert eng._model_vtracks["vt_override"]["anchor"] == "left"
        assert len(clear_calls) >= 1

        # Overwriting an existing model vtrack clears gvtrack cache.
        clear_calls.clear()
        eng.register_model_vtrack(model_alias="m", head="sig", name="vt_inherit", func="max", edit_id="e1")
        assert len(clear_calls) == 1

        # Updating stride only clears gvtrack cache.
        clear_calls.clear()
        eng.update_model("m", stride=32)
        assert len(clear_calls) == 1

        # Overwriting an existing user vtrack clears gvtrack cache.
        eng.create_vtrack(name="u_vt", src="obs.sig", func="avg")
        clear_calls.clear()
        eng.create_vtrack(name="u_vt", src="obs.sig", func="max")
        assert len(clear_calls) == 1

        # delete_seq_edit("e1") evicts ONLY e1 from both 2D caches and clears gvtrack cache.
        # (Re-populate all three after update_model(stride=32) above, which cleared m's caches.)
        for eid in (None, "e1", "e2"):
            eng.query_model_2d("chr1", 128, 192, [{"id": "v", "model_alias": "m", "edit_id": eid}])
            eng.query_hic("chr1", 128, 192, [{"id": "h", "kind": "model_hic", "model_alias": "m", "head": "c:0", "edit_id": eid}])
        clear_calls.clear()
        assert eng.delete_seq_edit("e1") is True
        assert {k.edit_sig.edit_id if k.edit_sig else None for k in eng._vplot_2d_cache} == {None, "e2"}
        assert {k.edit_sig.edit_id if k.edit_sig else None for k in eng._hic_cache} == {None, "e2"}
        assert eng._vplot_2d_cache_bytes == sum(l.nbytes + r.nbytes + (m.nbytes if m is not None else 0) for l, r, m in eng._vplot_2d_cache.values())
        assert eng._hic_cache_bytes == sum(a.nbytes for a in eng._hic_cache.values())
        assert len(clear_calls) == 1
    finally:
        eng.shutdown()


def test_load_model_discards_on_db_switch_and_discovers_pth(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    db_dir = _build_db(tmp_path / "db", chrom_len=512)
    mroot = tmp_path / "models"
    mroot.mkdir()
    (mroot / "alpha.safetensors").write_bytes(b"st")
    (mroot / "alpha.pth").write_bytes(b"pth_dup")
    (mroot / "beta.pth").write_bytes(b"pth_only")
    sub = mroot / "nested"
    sub.mkdir()
    (sub / "gamma.pth").write_bytes(b"nested_pth")
    ckpt = mroot / "dummy.pt"
    ckpt.write_bytes(b"fake")

    eng = MishaEngine(db_dir, allow_runtime_model_load=True, models_root=mroot)
    try:
        disc = eng.discover_models_in_dir(str(mroot), from_cli=False)
        ag_map = {item["name"]: Path(item["path"]).name for item in disc["alphagenome_weights"]}
        assert ag_map == {
            "alpha": "alpha.safetensors",
            "beta": "beta.pth",
            "gamma": "gamma.pth",
        }

        def _fake_load_switching_db(path: str, **kw: Any) -> dict[str, Any]:
            eng.db_path = str(tmp_path / "other_db")
            return models_mod.build_model_record(
                alias=kw.get("alias") or "sw",
                adapter="cuthead",
                path=str(path),
                runner=_FakeModel(),
            )

        monkeypatch.setattr(engine_models_mod, "load_cuthead_record", _fake_load_switching_db)
        with pytest.raises(RuntimeError, match="Database switched"):
            eng.load_model(adapter="cuthead", path=str(ckpt), alias="sw", from_cli=True)
        assert "sw" not in eng._models
    finally:
        eng.shutdown()


# ---------------------------------------------------------------------------
# 5. engine.py: heavy_query_timeout validation
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("bad", [float("nan"), float("inf"), float("-inf"), -1.0, threading.TIMEOUT_MAX * 2, "soon"])
def test_engine_rejects_invalid_heavy_query_timeout(tmp_path: Path, bad: Any) -> None:
    db_dir = _build_db(tmp_path / "db", chrom_len=256)
    with pytest.raises(ValueError, match="heavy_query_timeout"):
        MishaEngine(db_dir, heavy_query_timeout=bad)


@pytest.mark.parametrize("raw, expected", [(None, None), (0, None), (0.0, None), (12.5, 12.5)])
def test_engine_accepts_valid_heavy_query_timeout(tmp_path: Path, raw: Any, expected: float | None) -> None:
    db_dir = _build_db(tmp_path / "db", chrom_len=256)
    eng = MishaEngine(db_dir, heavy_query_timeout=raw)
    try:
        assert eng.heavy_query_timeout == expected
    finally:
        eng.shutdown()


# ---------------------------------------------------------------------------
# 6. models.py: edit integer validation & window-budget invariant
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    "bad_op",
    [
        {"op": "shuffle", "chrom": "chr1", "start": 10, "end": 30, "k": "abc"},
        {"op": "shuffle", "chrom": "chr1", "start": 10, "end": 30, "k": float("nan")},
        {"op": "shuffle", "chrom": "chr1", "start": 10, "end": 30, "k": float("inf")},
        {"op": "shuffle", "chrom": "chr1", "start": 10, "end": 30, "seed": "xyz"},
        {"op": "shuffle", "chrom": "chr1", "start": 10, "end": 30, "seed": float("inf")},
        {"op": "delete", "chrom": "chr1", "start": float("inf"), "end": 30},
        {"op": "delete", "chrom": "chr1", "start": 10, "end": float("inf")},
    ],
)
def test_build_sequence_edit_rejects_bad_numeric_fields_with_400(tmp_path: Path, bad_op: dict[str, Any]) -> None:
    db_dir = _build_db(tmp_path / "db", chrom_len=256)
    app = create_app(db_dir)
    try:
        st, _ = asyncio.run(_req(app, "POST", "/api/edits", body_json={"name": "bad", "ops": [bad_op]}))
        assert st == 400
    finally:
        app.state.engine.shutdown()


def test_window_budget_no_deadlock_and_tight_inverse() -> None:
    for out_span in (1, 64, 1000, 2048, 131_072):
        assert models_mod.max_span_for_windows(1, out_span, out_span) == 1
        assert models_mod.estimate_model_windows(1, out_span, out_span) == 1
        for cap in (1, 2, 3, 8, 32):
            span = models_mod.max_span_for_windows(cap, out_span, out_span)
            assert models_mod.estimate_model_windows(span, out_span, out_span) == cap
            assert models_mod.estimate_model_windows(span + 1, out_span, out_span) == cap + 1

    # Overlapping windows (out_span=128, stride=32): estimate matches worst-case tiling loop count.
    out_span, stride = 128, 32
    for span in (1, 31, 32, 33, 64, 128, 129, 250):
        est = models_mod.estimate_model_windows(span, out_span, stride)
        worst = 0
        for s in range(out_span, out_span + stride):
            t0 = max(0, ((s - out_span + stride) // stride) * stride)
            cnt = 0
            pos = t0
            while pos < s + span:
                cnt += 1
                pos += stride
            worst = max(worst, cnt)
        assert est >= worst and math.isfinite(est)


# ---------------------------------------------------------------------------
# 7. fragments.py: single-file discovery enforces .frags.npz suffix
# ---------------------------------------------------------------------------


def test_discover_fragment_files_single_file_enforces_frags_npz_suffix(tmp_path: Path) -> None:
    good = tmp_path / "sample.frags.npz"
    good.write_bytes(b"ok")
    generic_npz = tmp_path / "weights.npz"
    generic_npz.write_bytes(b"no")
    notes = tmp_path / "notes.txt"
    notes.write_text("hi", encoding="utf-8")
    hidden = tmp_path / ".hidden.frags.npz"
    hidden.write_bytes(b"hidden")

    found_good = frags_mod.discover_fragment_files(good, frags_root=tmp_path)
    assert [f["name"] for f in found_good] == ["sample.frags.npz"]
    assert frags_mod.discover_fragment_files(generic_npz, frags_root=tmp_path) == []
    assert frags_mod.discover_fragment_files(notes, frags_root=tmp_path) == []
    assert frags_mod.discover_fragment_files(hidden, frags_root=tmp_path) == []
