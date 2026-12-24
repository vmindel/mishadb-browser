"""Tests for multi-motif / multi-site in-silico sequence edit sets.

Covers appending non-overlapping sites via ``POST /api/edits`` with ``edit_id``,
round-trippable serialization of all edit op fields (including full ``seq`` > 200 bp,
``k``, and ``seed``), automatic 1D vtrack re-binding and 2D V-plot cache invalidation,
per-site removal, overlap rejection without corrupting existing edits, and presence
of the multi-motif UI controls in ``index.html``, ``app.js``, and ``styles.css``.
"""

from __future__ import annotations

import asyncio
import json
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import pymisha as pm
import pytest

from misha_browser.models import build_sequence_edit, extract_window_ohe_batch
from misha_browser.server import create_app


class ToySeqModel:
    """Pure-NumPy 1D sequence model (128 bp in -> 4 bins x 16 bp out)."""

    def __init__(self, cache_key: str | None = "toy_multi_1d_v1"):
        self.seq_len = 128
        self.bin_size = 16
        self.out_window = 4
        self.stride = 64
        self.batch_size = 16
        self.track_names = ["gc", "at", "mean_gc"]
        self.cache_key = cache_key
        self.rc_average = False
        self.device = "cpu"
        self.n_forward_passes = 0
        self.n_windows_scored = 0

    def score(self, codes: np.ndarray, heads: list[str] | None = None) -> dict[str, np.ndarray]:
        arr = np.asarray(codes)
        n = arr.shape[0]
        if not (n == 1 and bool(np.all(arr == 4))):
            self.n_forward_passes += 1
            self.n_windows_scored += n
        want = list(self.track_names) if heads is None else list(heads)
        mid = arr[:, 32:96].reshape(n, 4, 16)
        out: dict[str, np.ndarray] = {}
        if "gc" in want:
            out["gc"] = ((mid == 1) | (mid == 2)).mean(axis=2).astype(np.float32)
        if "at" in want:
            out["at"] = ((mid == 0) | (mid == 3)).mean(axis=2).astype(np.float32)
        if "mean_gc" in want:
            out["mean_gc"] = ((mid == 1) | (mid == 2)).mean(axis=(1, 2)).astype(np.float32)
        return out


class Toy2DVPlotModel:
    """Pure-NumPy 2D V-plot model (128 bp in -> 64 bp x 64 len bins out)."""

    def __init__(self, cache_key: str = "toy_multi_2d_v1"):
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
        self.n_forward_passes = 0
        self.n_windows_scored = 0
        self.n_2d_calls = 0

    def score(self, codes: np.ndarray, heads: list[str] | None = None) -> dict[str, np.ndarray]:
        arr = np.asarray(codes)
        n = arr.shape[0]
        mid = arr[:, 32:96]
        gc = ((mid == 1) | (mid == 2)).astype(np.float32)
        return {"cuts_1d": gc}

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
        arr = np.asarray(x_ohe, dtype=np.float32)
        b = arr.shape[0]
        mid = arr[:, :, 32:96]
        gc = mid[:, 1, :] + mid[:, 2, :]
        left = np.zeros((b, 64, 64), dtype=np.float32)
        right = np.zeros((b, 64, 64), dtype=np.float32)
        left[:, 10, :] = gc  # 80..84 bp -> display row 15 when min_len=20, step=4
        right[:, 20, :] = gc * 2.0  # 120..124 bp -> display row 25 when min_len=20, step=4
        return {"left": left, "right": right}


def _build_ml_db(db_dir: Path) -> Path:
    (db_dir / "tracks").mkdir(parents=True, exist_ok=True)
    (db_dir / "seq").mkdir(parents=True, exist_ok=True)
    (db_dir / "chrom_sizes.txt").write_text("chr1\t4096\n", encoding="utf-8")
    # 0..1024 pure AT; 1024..2048 pure GC; 2048..4096 ACGT alternating
    seq_bytes = (b"AT" * 512) + (b"GC" * 512) + (b"ACGT" * 512)
    assert len(seq_bytes) == 4096
    (db_dir / "seq" / "chr1.seq").write_bytes(seq_bytes)
    (db_dir / "genome_info.yaml").write_text("name: multi_edit_test\n", encoding="utf-8")

    pm.CONFIG["multitasking"] = False
    pm.gsetroot(str(db_dir))
    starts = np.arange(0, 4096, 64, dtype=np.int64)
    ivs = pd.DataFrame({"chrom": ["chr1"] * len(starts), "start": starts, "end": starts + 64})
    pm.gtrack_create_dense("obs.signal", "Observed dense signal", ivs, np.zeros(len(starts)), 64, 0.0)
    return db_dir


async def _req(
    app: Any,
    method: str,
    path: str,
    *,
    body_json: dict[str, Any] | None = None,
) -> tuple[int, dict[str, Any]]:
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

    async def receive():
        nonlocal sent
        if not sent:
            sent = True
            return {"type": "http.request", "body": raw_body, "more_body": False}
        return {"type": "http.disconnect"}

    status = 500
    chunks: list[bytes] = []

    async def send(msg):
        nonlocal status
        if msg["type"] == "http.response.start":
            status = msg["status"]
        elif msg["type"] == "http.response.body":
            chunks.append(msg.get("body", b""))

    await app(scope, receive, send)
    raw = b"".join(chunks)
    return status, json.loads(raw.decode("utf-8")) if raw else {}


def _to_payload_op(op: dict[str, Any]) -> dict[str, Any]:
    """Mirror frontend ``toEditPayloadOp`` reconstruction from serialized ``ed.ops``."""
    out: dict[str, Any] = {"op": op["op"], "chrom": op["chrom"], "start": op["start"]}
    if op["op"] != "insert":
        out["end"] = op["end"]
    if op["op"] == "shuffle":
        out["k"] = op["k"]
        out["seed"] = op["seed"]
    elif op["op"] in ("implant", "insert"):
        out["seq"] = op["seq"]
    return out


def _assert_1d_and_2d_delta(
    app: Any,
    ed_id: str,
    wt_vt: str,
    ko_vt: str,
    ko_bins: set[int],
    ko_cols: list[tuple[int, int]],
) -> None:
    st, sig = asyncio.run(
        _req(
            app,
            "POST",
            "/api/signals",
            body_json={
                "chrom": "chr1",
                "start": 1024,
                "end": 1280,
                "width_px": 1000,
                "tracks": [
                    {"id": "wt", "kind": "model", "model_alias": "toy1d", "head": "gc", "binsize": 16},
                    {"id": "ko", "kind": "model", "model_alias": "toy1d", "head": "gc", "edit_id": ed_id, "binsize": 16},
                    {"id": "delta", "kind": "expr", "expr": f"{ko_vt} - {wt_vt}", "binsize": 16},
                ],
            },
        )
    )
    assert st == 200
    by_id = {t["id"]: t for t in sig["tracks"]}
    assert by_id["wt"]["values"] == [1.0] * 16
    exp_ko = [0.0 if i in ko_bins else 1.0 for i in range(16)]
    exp_delta = [-1.0 if i in ko_bins else 0.0 for i in range(16)]
    assert by_id["ko"]["values"] == exp_ko, f"1D ko mismatch: {by_id['ko']['values']} != {exp_ko}"
    assert by_id["delta"]["values"] == exp_delta

    st, res2d = asyncio.run(
        _req(
            app,
            "POST",
            "/api/models/vplot2d",
            body_json={
                "chrom": "chr1",
                "start": 1024,
                "end": 1280,
                "width_px": 1000,
                "tracks": [
                    {
                        "id": "d2d",
                        "model_alias": "toy2d",
                        "feature": "cuts",
                        "min_len": 20,
                        "max_len": 300,
                        "edit_id": ed_id,
                        "diff_mode": True,
                    }
                ],
            },
        )
    )
    assert st == 200
    d2d = res2d["tracks"][0]
    assert d2d["mode"] == "density_diff"
    assert d2d["len_bins"] == 70
    assert d2d["pos_bins"] == 256
    dg = np.asarray(d2d["diff_grid"]).reshape(70, 256)
    exp_left = np.zeros(256, dtype=np.float32)
    exp_right = np.zeros(256, dtype=np.float32)
    for c0, c1 in ko_cols:
        exp_left[c0:c1] = -1.0
        exp_right[c0:c1] = -2.0
    assert np.allclose(dg[15, :], exp_left)
    assert np.allclose(dg[25, :], exp_right)


def test_multi_site_append_rebind_cache_invalidation_and_removal(tmp_path: Path):
    db_dir = _build_ml_db(tmp_path / "db")
    m1d = ToySeqModel(cache_key="toy_multi_1d_test")
    m2d = Toy2DVPlotModel(cache_key="toy_multi_2d_test")
    app = create_app(db_dir, initial_models={"toy1d": m1d, "toy2d": m2d}, max_model_windows=16)
    try:
        pm.gvtrack_cache_clear()

        # 1. Create a 1-site edit on [1040, 1056) (bin 1, cols 16..32)
        site1 = {"op": "implant", "chrom": "chr1", "start": 1040, "end": 1056, "seq": "A" * 16}
        st, ed_res = asyncio.run(
            _req(app, "POST", "/api/edits", body_json={"name": "multi_ko", "anchor": "center", "ops": [site1]})
        )
        assert st == 200
        ed = ed_res["edit"]
        ed_id = ed["id"]
        assert len(ed["ops"]) == 1

        # Register WT and Edited 1D vtracks ONCE
        st, wt_reg = asyncio.run(_req(app, "POST", "/api/models/toy1d/vtracks", body_json={"head": "gc", "func": "avg"}))
        assert st == 200
        st, ko_reg = asyncio.run(
            _req(app, "POST", "/api/models/toy1d/vtracks", body_json={"head": "gc", "func": "avg", "edit_id": ed_id})
        )
        assert st == 200
        wt_vt = wt_reg["created"][0]["name"]
        ko_vt = ko_reg["created"][0]["name"]

        _assert_1d_and_2d_delta(app, ed_id, wt_vt, ko_vt, {1}, [(16, 32)])
        calls_after_site1 = m2d.n_2d_calls
        assert calls_after_site1 >= 2  # initial KO + WT tiles computed
        # Repeat query hits the 2D tile cache without extra model forward passes
        _assert_1d_and_2d_delta(app, ed_id, wt_vt, ko_vt, {1}, [(16, 32)])
        assert m2d.n_2d_calls == calls_after_site1

        # 2. Append 2nd non-overlapping site [1104, 1120) (bin 5, cols 80..96) via edit_id
        site2 = {"op": "implant", "chrom": "chr1", "start": 1104, "end": 1120, "seq": "T" * 16}
        ops_2 = [_to_payload_op(o) for o in ed["ops"]] + [site2]
        st, ed_res2 = asyncio.run(
            _req(
                app,
                "POST",
                "/api/edits",
                body_json={"edit_id": ed_id, "name": "multi_ko", "anchor": "center", "ops": ops_2},
            )
        )
        assert st == 200
        ed2 = ed_res2["edit"]
        assert ed2["id"] == ed_id
        assert len(ed2["ops"]) == 2
        assert len(ed_res2["model_vtracks"]) == 2  # no duplicate vtracks created

        # Existing 1D vtracks and 2D delta update immediately without re-registration
        _assert_1d_and_2d_delta(app, ed_id, wt_vt, ko_vt, {1, 5}, [(16, 32), (80, 96)])
        calls_after_site2 = m2d.n_2d_calls
        assert calls_after_site2 > calls_after_site1  # edit update invalidated 2D cache
        _assert_1d_and_2d_delta(app, ed_id, wt_vt, ko_vt, {1, 5}, [(16, 32), (80, 96)])
        assert m2d.n_2d_calls == calls_after_site2

        # 3. Append 3rd non-overlapping site [1200, 1216) (bin 11, cols 176..192)
        site3 = {"op": "implant", "chrom": "chr1", "start": 1200, "end": 1216, "seq": "A" * 16}
        ops_3 = [_to_payload_op(o) for o in ed2["ops"]] + [site3]
        st, ed_res3 = asyncio.run(
            _req(
                app,
                "POST",
                "/api/edits",
                body_json={"edit_id": ed_id, "name": "multi_ko", "anchor": "center", "ops": ops_3},
            )
        )
        assert st == 200
        ed3 = ed_res3["edit"]
        assert ed3["id"] == ed_id
        assert len(ed3["ops"]) == 3
        assert len(ed_res3["model_vtracks"]) == 2

        _assert_1d_and_2d_delta(app, ed_id, wt_vt, ko_vt, {1, 5, 11}, [(16, 32), (80, 96), (176, 192)])
        calls_after_site3 = m2d.n_2d_calls
        assert calls_after_site3 > calls_after_site2

        # 4. Overlapping append returns 400 and leaves existing 3-site edit untouched
        bad_overlap = {"op": "implant", "chrom": "chr1", "start": 1110, "end": 1126, "seq": "A" * 16}
        st, _ = asyncio.run(
            _req(
                app,
                "POST",
                "/api/edits",
                body_json={
                    "edit_id": ed_id,
                    "name": "multi_ko",
                    "anchor": "center",
                    "ops": [_to_payload_op(o) for o in ed3["ops"]] + [bad_overlap],
                },
            )
        )
        assert st == 400
        st, listed = asyncio.run(_req(app, "GET", "/api/edits"))
        assert st == 200
        assert len(listed["seq_edits"]) == 1
        assert len(listed["seq_edits"][0]["ops"]) == 3
        _assert_1d_and_2d_delta(app, ed_id, wt_vt, ko_vt, {1, 5, 11}, [(16, 32), (80, 96), (176, 192)])
        assert m2d.n_2d_calls == calls_after_site3  # rejected edit left cache intact

        # 5. Remove site #2 ([1104, 1120)) via POST /api/edits with remaining 2 ops
        ops_rem = [_to_payload_op(ed3["ops"][0]), _to_payload_op(ed3["ops"][2])]
        st, ed_res_rem = asyncio.run(
            _req(
                app,
                "POST",
                "/api/edits",
                body_json={"edit_id": ed_id, "name": "multi_ko", "anchor": "center", "ops": ops_rem},
            )
        )
        assert st == 200
        assert len(ed_res_rem["edit"]["ops"]) == 2
        _assert_1d_and_2d_delta(app, ed_id, wt_vt, ko_vt, {1, 11}, [(16, 32), (176, 192)])
        assert m2d.n_2d_calls > calls_after_site3
    finally:
        app.state.engine.shutdown()


def test_roundtrip_fields_preserve_full_seq_k_seed_and_ops(tmp_path: Path):
    db_dir = _build_ml_db(tmp_path / "db")
    app = create_app(db_dir)
    try:
        long_implant = "A" * 240
        long_insert = "T" * 220
        initial_ops = [
            {"op": "implant", "chrom": "chr1", "start": 1500, "end": 1740, "seq": long_implant},
            {"op": "insert", "chrom": "chr1", "start": 1800, "seq": long_insert},
            {"op": "shuffle", "chrom": "chr1", "start": 1900, "end": 1932, "k": 3, "seed": 12345},
            {"op": "delete", "chrom": "chr1", "start": 1950, "end": 1966},
            {"op": "revcomp", "chrom": "chr1", "start": 2049, "end": 2068},
        ]
        st, res1 = asyncio.run(
            _req(app, "POST", "/api/edits", body_json={"name": "mixed_5", "anchor": "center", "ops": initial_ops})
        )
        assert st == 200
        ed1 = res1["edit"]
        assert len(ed1["ops"]) == 5

        op_imp, op_ins, op_shuf, op_del, op_rc = ed1["ops"]
        assert op_imp["seq"] == long_implant and len(op_imp["alt_seq"]) == 200 and len(op_imp["ref_seq"]) == 200
        assert op_ins["end"] == 1800 and op_ins["seq"] == long_insert and len(op_ins["alt_seq"]) == 200
        assert op_shuf["k"] == 3 and op_shuf["seed"] == 12345
        assert op_del["length_delta"] == -16 and op_del["alt_seq"] == ""
        assert op_rc["length_delta"] == 0 and op_rc["ref_seq"] != op_rc["alt_seq"]

        # Reconstruct payload exactly like the frontend and submit again with edit_id
        roundtrip_ops = [_to_payload_op(o) for o in ed1["ops"]]
        st, res2 = asyncio.run(
            _req(
                app,
                "POST",
                "/api/edits",
                body_json={"edit_id": ed1["id"], "name": ed1["name"], "anchor": ed1["anchor"], "ops": roundtrip_ops},
            )
        )
        assert st == 200
        ed2 = res2["edit"]
        assert ed2["id"] == ed1["id"]
        assert ed2["ops"] == ed1["ops"]
    finally:
        app.state.engine.shutdown()


def _build_nonperiodic_db(db_dir: Path, seed: int = 42, chrom_len: int = 4096) -> tuple[Path, str]:
    """Create a synthetic DB with a deterministic non-periodic ACGT sequence."""
    (db_dir / "tracks").mkdir(parents=True, exist_ok=True)
    (db_dir / "seq").mkdir(parents=True, exist_ok=True)
    (db_dir / "chrom_sizes.txt").write_text(f"chr1\t{chrom_len}\n", encoding="utf-8")
    rng = np.random.default_rng(seed)
    alphabet = np.frombuffer(b"ACGT", dtype=np.uint8)
    seq_bytes = alphabet[rng.integers(0, 4, size=chrom_len)].tobytes()
    (db_dir / "seq" / "chr1.seq").write_bytes(seq_bytes)
    (db_dir / "genome_info.yaml").write_text("name: nonperiodic_edit_test\n", encoding="utf-8")

    pm.CONFIG["multitasking"] = False
    pm.gsetroot(str(db_dir))
    starts = np.arange(0, chrom_len, 64, dtype=np.int64)
    ivs = pd.DataFrame({"chrom": ["chr1"] * len(starts), "start": starts, "end": starts + 64})
    pm.gtrack_create_dense("obs.signal", "Observed dense signal", ivs, np.zeros(len(starts)), 64, 0.0)
    return db_dir, seq_bytes.decode("ascii")


def _ohe_to_strings(x_ohe: np.ndarray) -> list[str]:
    alphabet = np.array(list("ACGTN"))
    has_base = x_ohe.sum(axis=1) > 0.5
    codes = np.where(has_base, x_ohe.argmax(axis=1), 4)
    return ["".join(alphabet[row]) for row in codes]


def _codes_to_strings(codes: np.ndarray) -> list[str]:
    alphabet = np.array(list("ACGTN"))
    return ["".join(alphabet[np.clip(row, 0, 4)]) for row in np.asarray(codes, dtype=np.int64)]


class _CodeCapture1DModel:
    """1D pymisha model that records the exact base codes fed to each window."""

    def __init__(self, seq_len: int = 128, out_window: int = 64):
        self.seq_len = seq_len
        self.bin_size = 1
        self.out_window = out_window
        self.stride = out_window
        self.batch_size = 16
        self.track_names = ["code"]
        self.cache_key = None
        self.captured: list[np.ndarray] = []

    def score(self, codes: np.ndarray, heads: list[str] | None = None) -> dict[str, np.ndarray]:
        arr = np.asarray(codes, dtype=np.int8)
        n = arr.shape[0]
        if not (n == 1 and bool(np.all(arr == 4))):
            self.captured.append(arr.copy())
        crop = (self.seq_len - self.out_window) // 2
        return {"code": arr[:, crop : crop + self.out_window].astype(np.float32)}


def test_center_straddling_same_length_edits_zero_shift(tmp_path: Path, monkeypatch):
    _db_dir, ref = _build_nonperiodic_db(tmp_path / "db")
    ws = 1000
    seq_len = 128
    wm = ws + seq_len // 2  # 1064
    chrom_len = len(ref)
    ops_cases = [
        ("implant", {"op": "implant", "chrom": "chr1", "start": wm - 10, "end": wm + 10, "seq": "A" * 20}),
        ("shuffle", {"op": "shuffle", "chrom": "chr1", "start": wm - 10, "end": wm + 10, "k": 2, "seed": 99}),
        ("revcomp", {"op": "revcomp", "chrom": "chr1", "start": wm - 10, "end": wm + 10}),
    ]
    for label, op in ops_cases:
        for anchor in ("center", "left", "right"):
            rec = build_sequence_edit(
                edit_id=f"strad_{label}_{anchor}",
                name=label,
                ops=[op],
                anchor=anchor,
                resolve_chrom_fn=lambda c: c if c == "chr1" else None,
                chrom_sizes={"chr1": chrom_len},
            )
            alt = rec["_literal_ops"][0][3]
            expected = ref[ws : wm - 10] + alt + ref[wm + 10 : ws + seq_len]
            assert len(expected) == seq_len

            # Primary pymisha path
            ohe_pm = extract_window_ohe_batch(
                "chr1", [ws], seq_len, chrom_len, literal_ops=rec["_literal_ops"], anchor=anchor
            )
            assert _ohe_to_strings(ohe_pm)[0] == expected, f"pymisha path shifted {label} anchor={anchor}"

            # Pure-Python fallback path
            with monkeypatch.context() as mp:
                mp.setattr(pm, "_model_vt", None)
                ohe_py = extract_window_ohe_batch(
                    "chr1", [ws], seq_len, chrom_len, literal_ops=rec["_literal_ops"], anchor=anchor
                )
            assert _ohe_to_strings(ohe_py)[0] == expected, f"fallback path shifted {label} anchor={anchor}"

    # Verify end-to-end 2D V-plot delta has exact zero shift around tile center
    db_dir_2d = _build_ml_db(tmp_path / "db2d")
    m2d = Toy2DVPlotModel(cache_key="toy_strad_2d_v1")
    app = create_app(db_dir_2d, initial_models={"toy2d": m2d}, max_model_windows=16)
    try:
        # Tile for [1024, 1088) has wm=1056; implant [1046, 1066) strictly straddles wm=1056
        st, ed_res = asyncio.run(
            _req(
                app,
                "POST",
                "/api/edits",
                body_json={
                    "name": "center_straddle",
                    "anchor": "center",
                    "ops": [{"op": "implant", "chrom": "chr1", "start": 1046, "end": 1066, "seq": "A" * 20}],
                },
            )
        )
        assert st == 200
        ed_id = ed_res["edit"]["id"]
        st, res2d = asyncio.run(
            _req(
                app,
                "POST",
                "/api/models/vplot2d",
                body_json={
                    "chrom": "chr1",
                    "start": 1024,
                    "end": 1088,
                    "width_px": 1000,
                    "tracks": [
                        {
                            "id": "d2d",
                            "model_alias": "toy2d",
                            "feature": "cuts",
                            "min_len": 40,
                            "max_len": 296,
                            "edit_id": ed_id,
                            "diff_mode": True,
                        }
                    ],
                },
            )
        )
        assert st == 200
        dg = np.asarray(res2d["tracks"][0]["diff_grid"]).reshape(64, 64)
        exp_left = np.zeros(64, dtype=np.float32)
        exp_left[22:42] = -1.0  # [1046, 1066) inside [1024, 1088)
        assert np.allclose(dg[10, :], exp_left)
        assert np.allclose(dg[20, :], exp_left * 2.0)
    finally:
        app.state.engine.shutdown()


def test_multi_delete_insert_unsorted_1d_2d_exact_parity(tmp_path: Path, monkeypatch):
    _db_dir, ref = _build_nonperiodic_db(tmp_path / "db")
    chrom_len = len(ref)
    # Deliberately unsorted (downstream appended before upstream) + two insertions at same coord
    # + length-changing implant straddling wm=1120 + delete straddling wm=1056 / ws=1056
    unsorted_ops = [
        {"op": "delete", "chrom": "chr1", "start": 1082, "end": 1094},
        {"op": "insert", "chrom": "chr1", "start": 1030, "seq": "GGCCAA"},
        {"op": "implant", "chrom": "chr1", "start": 1116, "end": 1126, "seq": "CCCC"},
        {"op": "insert", "chrom": "chr1", "start": 1030, "seq": "TTAC"},
        {"op": "delete", "chrom": "chr1", "start": 1010, "end": 1018},
        {"op": "delete", "chrom": "chr1", "start": 1052, "end": 1064},
    ]
    # plan_grid for [1024, 1152) with out_window=64, stride=64, seq_len=128 yields
    # pred spans [1024, 1088) and [1088, 1152) -> seq_starts [992, 1056].
    win_starts = [992, 1056]
    seq_len = 128

    for anchor in ("center", "left", "right"):
        rec = build_sequence_edit(
            edit_id=f"multi_indel_{anchor}",
            name="multi_indel",
            ops=unsorted_ops,
            anchor=anchor,
            resolve_chrom_fn=lambda c: c if c == "chr1" else None,
            chrom_sizes={"chr1": chrom_len},
        )
        # Verify stable sort preserved tie order of the two insertions at 1030
        ins_rows = rec["_df"][(rec["_df"]["start"] == 1030) & (rec["_df"]["end"] == 1030)]
        assert ins_rows["seq"].tolist() == ["GGCCAA", "TTAC"]

        # 1D pymisha model virtual track ground truth
        cap = _CodeCapture1DModel(seq_len=seq_len, out_window=64)
        pm.gvtrack_create("vt_cap", cap, head="code", stride=64, edits=rec["_df"], anchor=anchor)
        try:
            pm.gvtrack_cache_clear()
            _ = pm.gextract("vt_cap", pm.gintervals("chr1", 1024, 1152), iterator=1)
        finally:
            pm.gvtrack_rm("vt_cap")
        assert len(cap.captured) == 1 and cap.captured[0].shape == (2, seq_len)
        seqs_1d = _codes_to_strings(cap.captured[0])

        # 2D extract_window_ohe_batch primary pymisha path
        ohe_2d = extract_window_ohe_batch(
            "chr1", win_starts, seq_len, chrom_len, literal_ops=rec["_literal_ops"], anchor=anchor
        )
        seqs_2d = _ohe_to_strings(ohe_2d)
        assert seqs_2d == seqs_1d, f"1D vs 2D mismatch for anchor={anchor}:\n2D={seqs_2d}\n1D={seqs_1d}"

        # Pure-Python fallback must also match 1D pymisha identically!
        with monkeypatch.context() as mp:
            mp.setattr(pm, "_model_vt", None)
            ohe_fb = extract_window_ohe_batch(
                "chr1", win_starts, seq_len, chrom_len, literal_ops=rec["_literal_ops"], anchor=anchor
            )
        seqs_fb = _ohe_to_strings(ohe_fb)
        assert seqs_fb == seqs_1d, f"1D vs fallback mismatch for anchor={anchor}:\nFB={seqs_fb}\n1D={seqs_1d}"


def test_anchor_none_overwrite_and_widened_overlap_rejection(tmp_path: Path, monkeypatch):
    db_dir, ref = _build_nonperiodic_db(tmp_path / "db")
    chrom_len = len(ref)
    # plan_grid for [1024, 1088) with out_window=64, stride=64, seq_len=128 yields
    # a single window with seq_start=992 covering [992, 1120).
    ws = 992
    seq_len = 128

    ops = [
        {"op": "insert", "chrom": "chr1", "start": 1040, "seq": "AAAAA"},
        {"op": "delete", "chrom": "chr1", "start": 1060, "end": 1068},
    ]
    rec = build_sequence_edit(
        edit_id="anc_none",
        name="anc_none",
        ops=ops,
        anchor=None,
        resolve_chrom_fn=lambda c: c if c == "chr1" else None,
        chrom_sizes={"chr1": chrom_len},
    )
    # Expected anchor=None overwrite:
    # - insert "AAAAA" at 1040 overwrites [1040, 1045)
    # - delete [1060, 1068) overwrites [1060, 1068) with ref[1068:1076]
    expected = (
        ref[992:1040]
        + "AAAAA"
        + ref[1045:1060]
        + ref[1068:1076]
        + ref[1068:1120]
    )
    assert len(expected) == seq_len

    # Compare 1D pymisha model vtrack, 2D primary path, and 2D pure-Python fallback
    cap = _CodeCapture1DModel(seq_len=seq_len, out_window=64)
    pm.gvtrack_create("vt_none", cap, head="code", stride=64, edits=rec["_df"], anchor=None)
    try:
        pm.gvtrack_cache_clear()
        _ = pm.gextract("vt_none", pm.gintervals("chr1", 1024, 1088), iterator=1)
    finally:
        pm.gvtrack_rm("vt_none")
    assert len(cap.captured) == 1 and cap.captured[0].shape == (1, seq_len)
    assert _codes_to_strings(cap.captured[0])[0] == expected

    ohe_pm = extract_window_ohe_batch(
        "chr1", [ws], seq_len, chrom_len, literal_ops=rec["_literal_ops"], anchor=None
    )
    assert _ohe_to_strings(ohe_pm)[0] == expected

    with monkeypatch.context() as mp:
        mp.setattr(pm, "_model_vt", None)
        ohe_fb = extract_window_ohe_batch(
            "chr1", [ws], seq_len, chrom_len, literal_ops=rec["_literal_ops"], anchor=None
        )
    assert _ohe_to_strings(ohe_fb)[0] == expected

    # API widened-span overlap rejection (400) for anchor=None
    app = create_app(db_dir)
    try:
        # insert "AAAA" at 100 widens to [100, 104), clashing with [102, 104)
        st, _ = asyncio.run(
            _req(
                app,
                "POST",
                "/api/edits",
                body_json={
                    "name": "bad_ins_imp",
                    "anchor": None,
                    "ops": [
                        {"op": "insert", "chrom": "chr1", "start": 100, "seq": "AAAA"},
                        {"op": "implant", "chrom": "chr1", "start": 102, "end": 104, "seq": "CC"},
                    ],
                },
            )
        )
        assert st == 400

        # Two insertions at the same coordinate collide under anchor=None overwrite
        st, _ = asyncio.run(
            _req(
                app,
                "POST",
                "/api/edits",
                body_json={
                    "name": "bad_double_ins",
                    "anchor": None,
                    "ops": [
                        {"op": "insert", "chrom": "chr1", "start": 100, "seq": "AAAA"},
                        {"op": "insert", "chrom": "chr1", "start": 100, "seq": "TT"},
                    ],
                },
            )
        )
        assert st == 400

        # Longer implant [100, 102) -> 8 bp widens to [100, 108), clashing with [106, 110)
        st, _ = asyncio.run(
            _req(
                app,
                "POST",
                "/api/edits",
                body_json={
                    "name": "bad_long_imp",
                    "anchor": None,
                    "ops": [
                        {"op": "implant", "chrom": "chr1", "start": 100, "end": 102, "seq": "GGGGGGGG"},
                        {"op": "delete", "chrom": "chr1", "start": 106, "end": 110},
                    ],
                },
            )
        )
        assert st == 400

        # Adjacent non-overlapping widened spans [100, 104) and [104, 108) succeed
        st, _ = asyncio.run(
            _req(
                app,
                "POST",
                "/api/edits",
                body_json={
                    "name": "ok_adjacent",
                    "anchor": None,
                    "ops": [
                        {"op": "insert", "chrom": "chr1", "start": 100, "seq": "AAAA"},
                        {"op": "delete", "chrom": "chr1", "start": 104, "end": 108},
                    ],
                },
            )
        )
        assert st == 200
    finally:
        app.state.engine.shutdown()


def test_multi_motif_ui_elements_present():
    static_dir = Path(__file__).resolve().parent.parent / "misha_browser" / "static"
    html = (static_dir / "index.html").read_text(encoding="utf-8")
    js = "\n".join(p.read_text(encoding="utf-8") for p in sorted(static_dir.glob("*.js")))
    css = (static_dir / "styles.css").read_text(encoding="utf-8")

    # index.html controls
    assert 'id="ed-target-set"' in html
    assert 'id="ed-existing-preview"' in html
    assert "Create new edit set" in html
    assert 'id="btn-submit-ed"' in html

    # JS handlers & sidebar controls (app.js, models_ui.js, utils.js, codegen.js, etc.)
    for needle in (
        "ed-target-set",
        "ed-existing-preview",
        "Append to:",
        "Append Site & Re-Predict",
        "Apply Edit & Predict",
        'data-eact="add-site"',
        "+ Site",
        'data-eact="site-jump"',
        'data-eact="site-del"',
        "toEditPayloadOp",
        "targetEditId",
        "editHasViewportTracks",
        "sites",
        '"multi"',
    ):
        assert needle in js, f"Missing {needle!r} in static JS"

    # styles.css classes
    for cls in (".ed-existing-preview", ".ml-edit-sites", ".ml-edit-site-row", ".ml-pill.edit-count"):
        assert cls in css, f"Missing {cls!r} in styles.css"


if __name__ == "__main__":
    raise SystemExit(pytest.main([__file__, "-v"]))
