"""End-to-end tests for live ML model virtual tracks and in-silico sequence edits.

Tests real ``pymisha >= 0.31`` model virtual tracks (``gvtrack_create(..., head=..., edits=...)``)
using a deterministic pure-NumPy sequence model (no PyTorch checkpoint download required), plus
``CutHeadV4`` head introspection, directory discovery, security guards, CLI parsing, and YAML export.
"""

from __future__ import annotations

import asyncio
import json
from pathlib import Path
from types import SimpleNamespace
from typing import Any

import numpy as np
import pandas as pd
import pymisha as pm

from misha_browser.cli import parse_args
from misha_browser.models import (
    _patch_cuthead_v080_runner,
    inspect_cuthead_heads,
    load_model_from_python_spec,
    parse_cli_alias_path,
    recommended_heads_for,
    run_predict_2d_vplot,
)
from misha_browser.server import create_app
from misha_browser.yaml_interop import export_misha_browser_yaml


class ToySeqModel:
    """Pure-NumPy model conforming to pymisha >= 0.31's sequence model protocol.

    Takes 128 bp windows (codes 0..3 = A,C,G,T; 4 = N) and predicts the central 64 bp
    in 4 bins of 16 bp for three heads: ``gc`` (GC fraction), ``at`` (AT fraction),
    and ``mean_gc`` (scalar one-value-per-window broadcast).
    """

    def __init__(self, cache_key: str | None = "toy_seq_v1"):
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
        self.last_heads: list[str] | None = None

    def reset_stats(self) -> None:
        self.n_forward_passes = 0
        self.n_windows_scored = 0

    def score(self, codes: np.ndarray, heads: list[str] | None = None) -> dict[str, np.ndarray]:
        arr = np.asarray(codes)
        n = arr.shape[0]
        # Ignore pymisha's single-window all-N geometry probe in user-facing stats
        is_probe = n == 1 and bool(np.all(arr == 4))
        if not is_probe:
            self.n_forward_passes += 1
            self.n_windows_scored += n
        want = list(self.track_names) if heads is None else list(heads)
        self.last_heads = want

        mid = arr[:, 32:96].reshape(n, 4, 16)
        out: dict[str, np.ndarray] = {}
        if "gc" in want:
            out["gc"] = ((mid == 1) | (mid == 2)).mean(axis=2).astype(np.float32)
        if "at" in want:
            out["at"] = ((mid == 0) | (mid == 3)).mean(axis=2).astype(np.float32)
        if "mean_gc" in want:
            out["mean_gc"] = ((mid == 1) | (mid == 2)).mean(axis=(1, 2)).astype(np.float32)
        return out


def _build_ml_db(db_dir: Path) -> Path:
    """Create a real synthetic pymisha DB with varied GC content along chr1."""
    (db_dir / "tracks").mkdir(parents=True, exist_ok=True)
    (db_dir / "seq").mkdir(parents=True, exist_ok=True)
    (db_dir / "chrom_sizes.txt").write_text("chr1\t4096\n", encoding="utf-8")

    # Region 0..1024: pure AT; 1024..2048: pure GC; 2048..4096: ACGT alternating (50% GC)
    seq_bytes = (b"AT" * 512) + (b"GC" * 512) + (b"ACGT" * 512)
    assert len(seq_bytes) == 4096
    (db_dir / "seq" / "chr1.seq").write_bytes(seq_bytes)
    (db_dir / "genome_info.yaml").write_text("name: ml_test\n", encoding="utf-8")

    pm.CONFIG["multitasking"] = False
    pm.gsetroot(str(db_dir))

    starts = np.arange(0, 4096, 64, dtype=np.int64)
    ivs = pd.DataFrame({"chrom": ["chr1"] * len(starts), "start": starts, "end": starts + 64})
    vals = np.linspace(0.0, 10.0, len(starts), dtype=np.float64)
    pm.gtrack_create_dense("obs.signal", "Observed dense signal", ivs, vals, 64, 0.0)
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


def test_model_vtracks_signals_caching_and_heatmaps(tmp_path: Path):
    db_dir = _build_ml_db(tmp_path / "db")
    model = ToySeqModel(cache_key="toy_cache_test_1")
    app = create_app(db_dir, initial_models={"toy": model})
    try:
        pm.gvtrack_cache_clear()

        # 1. /api/meta advertises ML capabilities and the loaded model
        st, meta = asyncio.run(_req(app, "GET", "/api/meta"))
        assert st == 200
        assert meta["ml"]["supports_model_vtracks"] is True
        assert len(meta["models"]) == 1
        assert meta["models"][0]["alias"] == "toy"
        assert [h["name"] for h in meta["models"][0]["heads"]] == ["gc", "at", "mean_gc"]

        # 2. Register gc and at heads as pymisha virtual tracks
        st, reg = asyncio.run(
            _req(app, "POST", "/api/models/toy/vtracks", body_json={"heads": ["gc", "at"], "func": "avg"})
        )
        assert st == 200
        assert [c["name"] for c in reg["created"]] == ["toy_gc", "toy_at"]

        # 3. Query model tracks + live expression + heatmap in ONE /api/signals call
        # Span 960..1152 crosses the AT (0..1024) -> GC (1024..2048) boundary!
        st, sig = asyncio.run(
            _req(
                app,
                "POST",
                "/api/signals",
                body_json={
                    "chrom": "chr1",
                    "start": 960,
                    "end": 1152,
                    "width_px": 1000,
                    "tracks": [
                        {"id": "m_gc", "kind": "model", "model_alias": "toy", "head": "gc", "binsize": 16},
                        {"id": "m_at", "kind": "model", "model_alias": "toy", "head": "at", "binsize": 16},
                        {"id": "e_diff", "kind": "expr", "expr": "toy_gc - toy_at", "binsize": 16},
                        {"id": "hm_ml", "kind": "heatmap", "tracks": ["toy_gc", "toy_at"], "binsize": 16},
                    ],
                },
            )
        )
        assert st == 200
        by_id = {t["id"]: t for t in sig["tracks"]}

        # Verify exact sequence predictions across AT -> GC transition
        gc_vals = by_id["m_gc"]["values"]
        at_vals = by_id["m_at"]["values"]
        diff_vals = by_id["e_diff"]["values"]
        assert len(gc_vals) == 12  # (1152 - 960) / 16
        # First 4 bins [960..1024) are pure AT => gc=0, at=1, diff=-1
        assert gc_vals[:4] == [0.0, 0.0, 0.0, 0.0]
        assert at_vals[:4] == [1.0, 1.0, 1.0, 1.0]
        assert diff_vals[:4] == [-1.0, -1.0, -1.0, -1.0]
        # Remaining 8 bins [1024..1152) are pure GC => gc=1, at=0, diff=+1
        assert gc_vals[4:] == [1.0] * 8
        assert at_vals[4:] == [0.0] * 8
        assert diff_vals[4:] == [1.0] * 8

        # Heatmap contains both rows cleanly
        assert by_id["hm_ml"]["mode"] == "heatmap"
        assert by_id["hm_ml"]["row_tracks"] == ["toy_gc", "toy_at"]
        assert by_id["hm_ml"]["rows"][0] == gc_vals
        assert by_id["hm_ml"]["rows"][1] == at_vals

        # Shared forward pass: all 4 tracks used ONE single forward pass!
        passes_first = model.n_forward_passes
        assert passes_first == 1
        assert sig["model_stats"]["toy"]["n_forward_passes"] == 1

        # 4. Re-querying the same region hits pymisha's cache_key cache => ZERO new forward passes!
        st, sig2 = asyncio.run(
            _req(
                app,
                "POST",
                "/api/signals",
                body_json={
                    "chrom": "chr1",
                    "start": 976,
                    "end": 1136,
                    "width_px": 1000,
                    "tracks": [
                        {"id": "m_gc", "kind": "model", "model_alias": "toy", "head": "gc", "binsize": 16},
                    ],
                },
            )
        )
        assert st == 200
        assert model.n_forward_passes == passes_first

        # 5. Clearing cache forces a fresh forward pass
        st, clr = asyncio.run(
            _req(app, "POST", "/api/models/cache/clear", body_json={"reset_stats": True})
        )
        assert st == 200
        assert clr["cleared"] is True
        assert model.n_forward_passes == 0
        st, _ = asyncio.run(
            _req(
                app,
                "POST",
                "/api/signals",
                body_json={
                    "chrom": "chr1",
                    "start": 976,
                    "end": 1136,
                    "width_px": 1000,
                    "tracks": [
                        {"id": "m_gc", "kind": "model", "model_alias": "toy", "head": "gc", "binsize": 16},
                    ],
                },
            )
        )
        assert st == 200
        assert model.n_forward_passes == 1
    finally:
        app.state.engine.shutdown()


def test_window_budget_guard_prevents_large_inference(tmp_path: Path):
    db_dir = _build_ml_db(tmp_path / "db")
    model = ToySeqModel(cache_key="toy_budget_test")
    app = create_app(db_dir, initial_models={"toy": model}, max_model_windows=3)
    try:
        pm.gvtrack_cache_clear()
        st, _ = asyncio.run(
            _req(app, "POST", "/api/models/toy/vtracks", body_json={"head": "gc", "func": "avg"})
        )
        assert st == 200

        # Span 0..2000 with out_span=64, stride=64 needs ~33 windows (> max_model_windows=3)
        st, sig = asyncio.run(
            _req(
                app,
                "POST",
                "/api/signals",
                body_json={
                    "chrom": "chr1",
                    "start": 0,
                    "end": 2000,
                    "width_px": 1000,
                    "tracks": [
                        {"id": "disk", "kind": "track", "track": "obs.signal", "binsize": 64},
                        {"id": "m1", "kind": "model", "model_alias": "toy", "head": "gc", "binsize": 16},
                        {"id": "e1", "kind": "expr", "expr": "toy_gc * 2", "binsize": 16},
                        {"id": "h1", "kind": "heatmap", "tracks": ["toy_gc", "obs.signal"], "binsize": 64},
                    ],
                },
            )
        )
        assert st == 200
        by_id = {t["id"]: t for t in sig["tracks"]}
        # Disk track succeeds normally
        assert by_id["disk"]["mode"] == "binned"
        # All three model-dependent tracks return zoom_in without running inference
        for tid in ("m1", "e1", "h1"):
            assert by_id[tid]["mode"] == "zoom_in"
            assert by_id[tid]["zoom_required"] is True
            assert by_id[tid]["needed_windows"] > 3
            assert by_id[tid]["max_windows"] == 3
        assert model.n_forward_passes == 0

        # Raising the window limit via /api/models/settings allows the query
        st, upd = asyncio.run(_req(app, "POST", "/api/models/settings", body_json={"max_model_windows": 64}))
        assert st == 200
        assert upd["max_model_windows"] == 64
        st, sig2 = asyncio.run(
            _req(
                app,
                "POST",
                "/api/signals",
                body_json={
                    "chrom": "chr1",
                    "start": 0,
                    "end": 2000,
                    "width_px": 1000,
                    "tracks": [{"id": "m1", "kind": "model", "model_alias": "toy", "head": "gc", "binsize": 64}],
                },
            )
        )
        assert st == 200
        assert sig2["tracks"][0]["mode"] == "binned"
        assert model.n_forward_passes >= 1
    finally:
        app.state.engine.shutdown()


def test_in_silico_sequence_edits_end_to_end(tmp_path: Path):
    db_dir = _build_ml_db(tmp_path / "db")
    model = ToySeqModel(cache_key="toy_edit_test")
    app = create_app(db_dir, initial_models={"toy": model})
    try:
        pm.gvtrack_cache_clear()
        # 1. Implant pure AAAA over a pure-GC bin [1088, 1104) (16 bp)
        st, ed_res = asyncio.run(
            _req(
                app,
                "POST",
                "/api/edits",
                body_json={
                    "name": "ko_gc_bin",
                    "anchor": "center",
                    "ops": [{"op": "implant", "chrom": "chr1", "start": 1088, "end": 1104, "seq": "A" * 16}],
                },
            )
        )
        assert st == 200
        ed_id = ed_res["edit"]["id"]
        assert ed_res["edit"]["ops"][0]["ref_seq"] == "GC" * 8
        assert ed_res["edit"]["ops"][0]["alt_seq"] == "A" * 16

        # Register WT and KO vtracks
        st, wt_reg = asyncio.run(
            _req(app, "POST", "/api/models/toy/vtracks", body_json={"head": "gc", "func": "avg"})
        )
        assert st == 200
        st, ko_reg = asyncio.run(
            _req(app, "POST", "/api/models/toy/vtracks", body_json={"head": "gc", "func": "avg", "edit_id": ed_id})
        )
        assert st == 200
        wt_name = wt_reg["created"][0]["name"]
        ko_name = ko_reg["created"][0]["name"]

        # Extract WT, KO, and Delta in one batched pass
        st, sig = asyncio.run(
            _req(
                app,
                "POST",
                "/api/signals",
                body_json={
                    "chrom": "chr1",
                    "start": 1024,
                    "end": 1152,
                    "width_px": 1000,
                    "tracks": [
                        {"id": "wt", "kind": "model", "model_alias": "toy", "head": "gc", "binsize": 16},
                        {"id": "ko", "kind": "model", "model_alias": "toy", "head": "gc", "edit_id": ed_id, "binsize": 16},
                        {"id": "delta", "kind": "expr", "expr": f"{ko_name} - {wt_name}", "binsize": 16},
                    ],
                },
            )
        )
        assert st == 200
        by_id = {t["id"]: t for t in sig["tracks"]}
        # 8 bins across [1024..1152): bin index 4 is [1088..1104)
        assert by_id["wt"]["values"] == [1.0] * 8
        expected_ko = [1.0, 1.0, 1.0, 1.0, 0.0, 1.0, 1.0, 1.0]
        expected_delta = [0.0, 0.0, 0.0, 0.0, -1.0, 0.0, 0.0, 0.0]
        assert by_id["ko"]["values"] == expected_ko
        assert by_id["delta"]["values"] == expected_delta

        # 2. Test shuffle (no torch needed!), delete, insert, and revcomp creation
        for op_payload in (
            {"op": "shuffle", "chrom": "chr1", "start": 2048, "end": 2080, "k": 2, "seed": 7},
            {"op": "delete", "chrom": "chr1", "start": 2100, "end": 2116},
            {"op": "insert", "chrom": "chr1", "start": 2150, "seq": "GGGGCCCC"},
            {"op": "revcomp", "chrom": "chr1", "start": 2200, "end": 2220},
        ):
            st, r = asyncio.run(
                _req(app, "POST", "/api/edits", body_json={"name": op_payload["op"], "anchor": "center", "ops": [op_payload]})
            )
            assert st == 200, f"Edit {op_payload['op']} failed: {r}"

        # 3. Overlapping edits are rejected cleanly
        st, _ = asyncio.run(
            _req(
                app,
                "POST",
                "/api/edits",
                body_json={
                    "name": "bad_overlap",
                    "ops": [
                        {"op": "delete", "chrom": "chr1", "start": 100, "end": 120},
                        {"op": "delete", "chrom": "chr1", "start": 110, "end": 130},
                    ],
                },
            )
        )
        assert st == 400

        # 4. Deleting an edit also removes its edited model vtracks
        st, del_res = asyncio.run(_req(app, "DELETE", f"/api/edits/{ed_id}"))
        assert st == 200
        assert all(v["edit_id"] != ed_id for v in del_res["model_vtracks"])
    finally:
        app.state.engine.shutdown()


def test_model_update_unload_and_worker_isolation(tmp_path: Path):
    db_dir = _build_ml_db(tmp_path / "db")
    model = ToySeqModel(cache_key="toy_update_test")
    app = create_app(db_dir, initial_models={"toy": model})
    try:
        st, _ = asyncio.run(
            _req(app, "POST", "/api/models/toy/vtracks", body_json={"head": "gc", "func": "avg"})
        )
        assert st == 200

        # PATCH stride works; invalid stride is rejected
        st, upd = asyncio.run(_req(app, "PATCH", "/api/models/toy", body_json={"stride": 32, "batch_size": 8}))
        assert st == 200
        assert upd["model"]["stride"] == 32
        assert upd["model"]["batch_size"] == 8

        st, _ = asyncio.run(_req(app, "PATCH", "/api/models/toy", body_json={"stride": 17}))
        assert st == 400

        # Whole-genome quantile/screen on model vtrack is rejected cleanly
        st, _ = asyncio.run(
            _req(app, "POST", "/api/quantile", body_json={"expr": "toy_gc", "percentile": 0.9, "chrom": None})
        )
        assert st == 400
        st, _ = asyncio.run(
            _req(app, "POST", "/api/screen", body_json={"expr": "toy_gc > 0.5", "chrom": None, "iterator": 16})
        )
        assert st == 400

        # Bounded single-chrom quantile on model vtrack runs in-process and succeeds
        st, q_res = asyncio.run(
            _req(app, "POST", "/api/quantile", body_json={"expr": "toy_gc", "percentile": 0.9, "chrom": "chr1", "iterator": 64})
        )
        assert st == 200
        assert q_res["value"] is not None and q_res["value"] >= 0.5

        # Regular DB track gscreen in spawned worker process is completely unaffected by loaded ML models
        st, scr = asyncio.run(
            _req(app, "POST", "/api/screen", body_json={"expr": "obs.signal > 8.0", "chrom": "chr1", "iterator": 64})
        )
        assert st == 200
        assert scr["total"] > 0

        # Unload model cleanly removes vtracks
        st, unl = asyncio.run(_req(app, "DELETE", "/api/models/toy"))
        assert st == 200
        assert unl["models"] == []
        assert unl["model_vtracks"] == []
    finally:
        app.state.engine.shutdown()


def test_discover_security_cli_loader_and_yaml_export(tmp_path: Path):
    db_dir = _build_ml_db(tmp_path / "db")

    # Build a fake run-root directory with 2 CutHeadV4 runs + 1 Cherimoya .torch file
    models_root = tmp_path / "models_root"
    (models_root / "AR_WT" / "model").mkdir(parents=True)
    (models_root / "AR_WT" / "model" / "AR_WT.best.pt").write_bytes(b"fake")
    (models_root / "AR_DBD" / "model").mkdir(parents=True)
    (models_root / "AR_DBD" / "model" / "best.pt").write_bytes(b"fake")
    (models_root / "klf5_pooled.torch").write_bytes(b"fake")
    outside_dir = tmp_path / "outside"
    outside_dir.mkdir()

    # 1. Discovery within models_root works; outside models_root returns 403
    app_scoped = create_app(db_dir, allow_runtime_model_load=True, models_root=models_root)
    try:
        st, disc = asyncio.run(_req(app_scoped, "POST", "/api/models/discover", body_json={"path": str(models_root)}))
        assert st == 200
        assert [r["name"] for r in disc["cuthead_runs"]] == ["AR_DBD", "AR_WT"]
        assert [c["name"] for c in disc["cherimoya_checkpoints"]] == ["klf5_pooled"]

        st, _ = asyncio.run(_req(app_scoped, "POST", "/api/models/discover", body_json={"path": str(outside_dir)}))
        assert st == 403
    finally:
        app_scoped.state.engine.shutdown()

    # 2. Non-loopback default (allow_runtime_model_load=False) blocks runtime loads with 403
    app_locked = create_app(db_dir, allow_runtime_model_load=False)
    try:
        st, _ = asyncio.run(
            _req(app_locked, "POST", "/api/models/load", body_json={"adapter": "cuthead", "path": str(models_root)})
        )
        assert st == 403
    finally:
        app_locked.state.engine.shutdown()

    # 3. CLI parsing & Python factory loader
    ns = parse_args([
        "--db", str(db_dir),
        "--cuthead", "wt=/tmp/wt.best.pt",
        "--cuthead-runs", "/tmp/ladder",
        "--cherimoya", "ch=/tmp/ch.torch",
        "--device", "mps",
        "--amp", "none",
        "--model-batch-size", "16",
        "--model-max-windows", "64",
        "--no-rc-average",
    ])
    assert ns.cuthead == ["wt=/tmp/wt.best.pt"]
    assert ns.cuthead_runs == ["/tmp/ladder"]
    assert ns.cherimoya == ["ch=/tmp/ch.torch"]
    assert ns.device == "mps"
    assert ns.model_batch_size == 16
    assert ns.model_max_windows == 64
    assert ns.no_rc_average is True
    assert parse_cli_alias_path("wt=/a/b/wt.best.pt") == ("wt", "/a/b/wt.best.pt")
    assert parse_cli_alias_path("/a/b/wt.best.pt") == (None, "/a/b/wt.best.pt")

    loader_py = tmp_path / "my_loader.py"
    loader_py.write_text(
        "import numpy as np\n"
        "class M:\n"
        "    seq_len, bin_size, track_names = 64, 16, ['h0']\n"
        "    def score(self, codes):\n"
        "        return np.zeros((len(codes), 2, 1), dtype=np.float32)\n"
        "def make():\n"
        "    return M()\n",
        encoding="utf-8",
    )
    alias, loaded_obj = load_model_from_python_spec(f"custom_m={loader_py}:make")
    assert alias == "custom_m"
    assert loaded_obj.seq_len == 64

    # 4. Static CutHeadV4 head introspection (multiscale + bank + legacy batch bias_center)
    fake_runner = SimpleNamespace(
        _has_bank=True,
        _K=4,
        _is_multiscale=True,
        _has_pillar_strand=True,
        _requires_bias_center=True,
    )
    heads = inspect_cuthead_heads(fake_runner)
    head_map = {h["name"]: h for h in heads}
    assert head_map["G_tether_tilde"]["dna_only"] is True
    assert head_map["G_tether_tilde"]["disabled_reason"] is None
    assert head_map["G"]["dna_only"] is False
    assert head_map["occ_dna:3"]["group"] == "bank"
    assert head_map["log_beta_L"]["disabled_reason"] is not None
    assert head_map["log_beta_L_raw"]["disabled_reason"] is None
    assert head_map["cuts_1d"]["group"] == "profile"
    assert head_map["cuts_1d"]["dna_only"] is False
    assert head_map["cuts_1d"]["disabled_reason"] is not None
    assert head_map["cuts_left"]["disabled_reason"] is not None
    assert head_map["cuts_right"]["disabled_reason"] is not None
    rec_legacy = recommended_heads_for({"adapter": "cuthead", "is_multiscale": True, "heads": heads})
    assert "cuts_1d" not in rec_legacy and rec_legacy[0] == "G_tether_tilde"

    fake_ema_runner = SimpleNamespace(
        _has_bank=False,
        _K=0,
        _is_multiscale=True,
        _has_pillar_strand=True,
        _requires_bias_center=False,
    )
    ema_heads = inspect_cuthead_heads(fake_ema_runner)
    ema_map = {h["name"]: h for h in ema_heads}
    for cname in ("cuts_1d", "cuts_left", "cuts_right"):
        assert ema_map[cname]["group"] == "profile"
        assert ema_map[cname]["disabled_reason"] is None
    rec_ema = recommended_heads_for({"adapter": "cuthead", "is_multiscale": True, "heads": ema_heads})
    assert rec_ema[0] == "cuts_1d"

    # 5. YAML export cleanly omits live model tracks with an explanatory comment
    yaml_out = export_misha_browser_yaml(
        {
            "locus": {"chrom": "chr1", "start": 0, "end": 1000},
            "tracks": [
                {"kind": "track", "track": "obs.signal", "label": "obs"},
                {"kind": "model", "modelAlias": "toy", "head": "gc", "label": "toy:gc"},
            ],
            "vtracks": [],
        },
        db_path=str(db_dir),
        genome="ml_test",
    )
    assert "live ML model virtual track(s) were omitted" in yaml_out
    assert "obs.signal" in yaml_out


def test_index_html_and_reload_preserve_models(tmp_path: Path):
    db_dir = _build_ml_db(tmp_path / "db")
    model = ToySeqModel(cache_key="toy_reload_test")
    app = create_app(db_dir, initial_models={"toy": model})
    try:
        async def _get_text(path: str) -> tuple[int, str]:
            scope = {
                "type": "http",
                "asgi": {"version": "3.0"},
                "http_version": "1.1",
                "method": "GET",
                "scheme": "http",
                "path": path,
                "raw_path": path.encode("ascii"),
                "query_string": b"",
                "headers": [(b"host", b"127.0.0.1")],
                "client": ("127.0.0.1", 12345),
                "server": ("127.0.0.1", 8765),
            }
            sent = False

            async def receive():
                nonlocal sent
                if not sent:
                    sent = True
                    return {"type": "http.request", "body": b"", "more_body": False}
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
            return status, b"".join(chunks).decode("utf-8")

        st, html = asyncio.run(_get_text("/"))
        assert st == 200
        assert "btn-open-model" in html
        assert "panel-models" in html
        assert "model-modal" in html
        static_dir = Path(__file__).resolve().parent.parent / "misha_browser" / "static"
        js_names = sorted(p.name for p in static_dir.glob("*.js"))
        assert len(js_names) >= 13
        for name in js_names:
            assert f"/static/{name}?v=" in html, f"Missing cache-busted script tag for {name}"
        assert "/static/styles.css?v=" in html

        # Register a model vtrack, reload DB, and confirm model + vtrack still score cleanly
        st, reg = asyncio.run(
            _req(app, "POST", "/api/models/toy/vtracks", body_json={"head": "gc", "func": "avg"})
        )
        assert st == 200
        st, rel = asyncio.run(_req(app, "POST", "/api/reload"))
        assert st == 200
        assert any(m["alias"] == "toy" for m in rel["models"])
        assert len(rel["model_vtracks"]) == 1

        st, sig = asyncio.run(
            _req(
                app,
                "POST",
                "/api/signals",
                body_json={
                    "chrom": "chr1",
                    "start": 1024,
                    "end": 1152,
                    "width_px": 1000,
                    "tracks": [{"id": "m1", "kind": "model", "model_alias": "toy", "head": "gc", "binsize": 16}],
                },
            )
        )
        assert st == 200
        assert sig["tracks"][0]["values"] == [1.0] * 8
    finally:
        app.state.engine.shutdown()


def test_temp_model_vtracks_cleanup_rc_cache_stride_and_v080_clone(tmp_path: Path):
    import copy
    from dataclasses import dataclass

    db_dir = _build_ml_db(tmp_path / "db")
    model = ToySeqModel(cache_key="toy_cleanup_rc_test")
    app = create_app(db_dir, initial_models={"toy": model})
    try:
        pm.gvtrack_cache_clear()
        st, _ = asyncio.run(
            _req(app, "POST", "/api/models/toy/vtracks", body_json={"head": "gc", "func": "avg"})
        )
        assert st == 200

        # 1. Non-default func/shift creates temp _mb_q_* model vtrack, which must be cleaned up immediately.
        #    Invalid stride returns per-track error without failing sibling tracks.
        st, sig = asyncio.run(
            _req(
                app,
                "POST",
                "/api/signals",
                body_json={
                    "chrom": "chr1",
                    "start": 1024,
                    "end": 1152,
                    "width_px": 1000,
                    "tracks": [
                        {"id": "m_tmp", "kind": "model", "model_alias": "toy", "head": "gc", "func": "max", "sshift": -16, "binsize": 16},
                        {"id": "m_bad_stride", "kind": "model", "model_alias": "toy", "head": "gc", "stride": 17, "binsize": 16},
                    ],
                },
            )
        )
        assert st == 200
        by_id = {t["id"]: t for t in sig["tracks"]}
        assert by_id["m_tmp"]["mode"] == "binned"
        assert "error" in by_id["m_bad_stride"] and "stride=17" in by_id["m_bad_stride"]["error"]
        assert not any(v.startswith("_mb_q_") for v in pm.gvtrack_ls())

        # 2. Toggling rc_average clears pymisha's session cache so predictions re-run.
        passes_before = model.n_forward_passes
        st, _ = asyncio.run(_req(app, "PATCH", "/api/models/toy", body_json={"rc_average": True}))
        assert st == 200
        st, _ = asyncio.run(
            _req(
                app,
                "POST",
                "/api/signals",
                body_json={
                    "chrom": "chr1",
                    "start": 1024,
                    "end": 1152,
                    "width_px": 1000,
                    "tracks": [{"id": "m1", "kind": "model", "model_alias": "toy", "head": "gc", "binsize": 16}],
                },
            )
        )
        assert st == 200
        assert model.n_forward_passes > passes_before
    finally:
        app.state.engine.shutdown()

    # 3. _patch_cuthead_v080_runner stays bound to the cloned instance even when _with_cond uses copy.copy()
    @dataclass
    class _FakeBase:
        O: np.ndarray
        P_nuc: np.ndarray
        h_nuc: np.ndarray

    class _FakeV080Runner:
        def __init__(self, cond: int = 0):
            self.cond = cond

        def _forward_from_base(self, x_t, base, heads):
            return {"O": base.O, "cond_seen": self.cond}

        def _with_cond(self, new_cond: int):
            cloned = copy.copy(self)
            cloned.cond = new_cond
            return cloned

    r0 = _patch_cuthead_v080_runner(_FakeV080Runner(cond=0))
    r1 = r0._with_cond(1)
    # 3D (B=1, n_cond=2, L=4): cond 0 has 1.0, cond 1 has 2.0
    o3d = np.stack([np.full((1, 4), 1.0), np.full((1, 4), 2.0)], axis=1)
    base = _FakeBase(O=o3d, P_nuc=o3d * 0.5, h_nuc=o3d * 0.25)
    out0 = r0._forward_from_base(None, base, ["O"])
    out1 = r1._forward_from_base(None, base, ["O"])
    assert out0["cond_seen"] == 0 and np.all(out0["O"] == 1.0)
    assert out1["cond_seen"] == 1 and np.all(out1["O"] == 2.0)


class Toy2DVPlotModel(ToySeqModel):
    """ToySeqModel extended with deterministic ``predict_2d_vplot`` (64 x 4 bp len bins, 40..296 bp)."""

    def __init__(self, cache_key: str = "toy_2d_v1"):
        super().__init__(cache_key=cache_key)
        self.seq_len = 128
        self.bin_size = 1
        self.out_window = 64
        self.stride = 64
        self.vplot_len_min = 40
        self.vplot_len_step = 4
        self.vplot_n_len_bins = 64
        self.n_2d_calls = 0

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
        arr = np.asarray(x_ohe, dtype=np.float32)  # (B, 4, 128)
        b = arr.shape[0]
        # Central 64 bp GC indicator drives left cuts at bin 10 (80..84 bp) and right cuts at bin 20 (120..124 bp)
        mid = arr[:, :, 32:96]  # (B, 4, 64)
        gc = mid[:, 1, :] + mid[:, 2, :]  # (B, 64) in {0, 1}
        mult = 0.5 if bias_free else 1.0
        if scale == "prob":
            mult *= 0.01
        left = np.zeros((b, 64, 64), dtype=np.float32)
        right = np.zeros((b, 64, 64), dtype=np.float32)
        left[:, 10, :] = gc * mult
        right[:, 20, :] = gc * mult * 2.0
        out: dict[str, np.ndarray] = {"left": left, "right": right}
        if include_midpoints:
            mp = np.zeros((b, 64, 64), dtype=np.float32)
            mp[:, 15, :] = gc * mult * 1.5
            out["midpoints"] = mp
        return out


def test_predicted_2d_vplot_tiling_cache_alignment_edit_delta_and_cap(tmp_path: Path):
    db_dir = _build_ml_db(tmp_path / "db")
    model = Toy2DVPlotModel()
    app = create_app(db_dir, initial_models={"toy2d": model}, max_model_windows=8)
    try:
        st, meta = asyncio.run(_req(app, "GET", "/api/meta"))
        assert st == 200
        mmeta = meta["models"][0]
        assert mmeta["supports_2d"] is True
        assert mmeta["vplot_len_min"] == 40
        assert mmeta["vplot_len_max"] == 296
        assert mmeta["vplot_len_step"] == 4

        # 1. Query [992, 1056) across AT (0..1024) -> GC (1024..2048) boundary with 20..300 bp Y range
        st, res = asyncio.run(
            _req(
                app,
                "POST",
                "/api/models/vplot2d",
                body_json={
                    "chrom": "chr1",
                    "start": 992,
                    "end": 1056,
                    "width_px": 1000,
                    "tracks": [
                        {"id": "p_cuts", "model_alias": "toy2d", "feature": "cuts", "min_len": 20, "max_len": 300},
                        {"id": "p_mid", "model_alias": "toy2d", "feature": "midpoint", "min_len": 20, "max_len": 300},
                    ],
                },
            )
        )
        assert st == 200
        by_id = {t["id"]: t for t in res["tracks"]}
        p_cuts = by_id["p_cuts"]
        assert p_cuts["mode"] == "density"
        assert p_cuts["predicted"] is True
        assert p_cuts["is_continuous"] is True
        assert p_cuts["pos_bins"] == 64  # exact 1 bp resolution for 64 bp span
        assert p_cuts["len_bins"] == 70  # (300 - 20) / 4 = 70 aligned 4-bp bins!

        gl = np.asarray(p_cuts["left_grid"]).reshape(70, 64)
        gr = np.asarray(p_cuts["right_grid"]).reshape(70, 64)
        # Rows 0..4 cover [20, 40) bp (below model_len_min=40) => exact zeros!
        assert np.all(gl[:5, :] == 0.0)
        assert np.all(gr[:5, :] == 0.0)
        # Left signal at model bin 10 (80..84 bp) lands on display row 15 = (80 - 20) / 4!
        # First 32 cols [992..1024) are AT (0.0); last 32 cols [1024..1056) are GC (1.0)
        assert np.allclose(gl[15, :32], 0.0)
        assert np.allclose(gl[15, 32:], 1.0)
        # Right signal at model bin 20 (120..124 bp) lands on display row 25 = (120 - 20) / 4!
        assert np.allclose(gr[25, :32], 0.0)
        assert np.allclose(gr[25, 32:], 2.0)

        p_mid = by_id["p_mid"]
        gm = np.asarray(p_mid["grid"]).reshape(70, 64)
        assert np.allclose(gm[20, 32:], 1.5)  # bin 15 (100..104 bp) -> display row 20

        # 2. Re-querying a sub-window hits the 2D LRU cache => ZERO new 2D forward passes!
        calls_before = model.n_2d_calls
        st, _ = asyncio.run(
            _req(
                app,
                "POST",
                "/api/models/vplot2d",
                body_json={
                    "chrom": "chr1",
                    "start": 1000,
                    "end": 1048,
                    "width_px": 1000,
                    "tracks": [
                        {"id": "p_cuts", "model_alias": "toy2d", "feature": "cuts", "min_len": 40, "max_len": 296},
                    ],
                },
            )
        )
        assert st == 200
        assert model.n_2d_calls == calls_before

        # 3. In-silico edit + signed 2D Delta (KO - WT) shows exact negative delta over knocked-out GC span
        st, ed_res = asyncio.run(
            _req(
                app,
                "POST",
                "/api/edits",
                body_json={
                    "name": "ko_2d",
                    "anchor": "center",
                    "ops": [{"op": "implant", "chrom": "chr1", "start": 1030, "end": 1046, "seq": "A" * 16}],
                },
            )
        )
        assert st == 200
        ed_id = ed_res["edit"]["id"]
        st, dres = asyncio.run(
            _req(
                app,
                "POST",
                "/api/models/vplot2d",
                body_json={
                    "chrom": "chr1",
                    "start": 1024,
                    "end": 1056,
                    "width_px": 1000,
                    "tracks": [
                        {"id": "d2d", "model_alias": "toy2d", "feature": "cuts", "min_len": 20, "max_len": 300, "edit_id": ed_id, "diff_mode": True},
                    ],
                },
            )
        )
        assert st == 200
        d2d = dres["tracks"][0]
        assert d2d["mode"] == "density_diff"
        dg = np.asarray(d2d["diff_grid"]).reshape(70, 32)
        # Edited bases [1030..1046) correspond to cols 6..22: left row 15 loses 1.0, right row 25 loses 2.0
        assert np.allclose(dg[15, 6:22], -1.0)
        assert np.allclose(dg[25, 6:22], -2.0)
        assert np.allclose(dg[15, :6], 0.0)
        assert np.allclose(dg[15, 22:], 0.0)

        # 4. Wide viewport exceeds 2D window cap => returns zoom_in cleanly
        st, zres = asyncio.run(
            _req(
                app,
                "POST",
                "/api/models/vplot2d",
                body_json={
                    "chrom": "chr1",
                    "start": 0,
                    "end": 2048,
                    "width_px": 1000,
                    "tracks": [{"id": "z", "model_alias": "toy2d"}],
                },
            )
        )
        assert st == 200
        assert zres["tracks"][0]["mode"] == "zoom_in"
        assert zres["tracks"][0]["zoom_required"] is True

        # 5. YAML export cleanly omits model_2d tracks
        yaml_out = export_misha_browser_yaml(
            {
                "locus": {"chrom": "chr1", "start": 0, "end": 1000},
                "tracks": [{"kind": "model_2d", "modelAlias": "toy2d", "label": "toy2d (pred 2D)"}],
                "vtracks": [],
            },
            db_path=str(db_dir),
            genome="ml_test",
        )
        assert "live ML model virtual track(s) were omitted" in yaml_out
    finally:
        app.state.engine.shutdown()


def test_patch_cuthead_v080_compat_dna_only_wide_no_shift():
    import contextlib
    import pytest

    torch = pytest.importorskip("torch")

    class _FakeLocalHeads:
        def dna_raw(self, x_loc):
            assert x_loc.shape[-1] == 2114
            idx = torch.arange(2114, dtype=torch.float32)
            u_p_all = torch.stack([idx, idx + 10000.0], dim=0).unsqueeze(0)  # (1, 2, 2114)
            return (None, u_p_all, None)

    class _FakeWideRunner:
        def __init__(self, cond: int = 0):
            self.seq_len = 2314
            self.out_window = 1000
            self.cond = cond
            self.model = SimpleNamespace(local_heads=_FakeLocalHeads())

        def _autocast_ctx(self):
            return contextlib.nullcontext()

        def _local_dna(self, x_t):
            return x_t[:, :, 100:2214]

        def _forward_dna_only(self, x_t, heads):
            return {h: torch.zeros((x_t.shape[0], 1000)) for h in heads}

    runner = _patch_cuthead_v080_runner(_FakeWideRunner(cond=1))
    x_wide = torch.zeros((1, 4, 2314), dtype=torch.float32)
    out = runner._forward_dna_only(x_wide, ["u_P"])
    up = out["u_P"]
    assert up.shape == (1, 1000)
    # Must slice 557:1557 of the 2114-bp local tensor, NOT 657:1657 using seq_len=2314!
    expected = torch.arange(557, 1557, dtype=torch.float32) + 10000.0
    assert torch.equal(up[0], expected)


def test_predicted_2d_vplot_overlapping_stride_tiling_consistency(tmp_path: Path):
    db_dir = _build_ml_db(tmp_path / "db")
    model = Toy2DVPlotModel(cache_key="toy_2d_overlap_stride_v1")
    model.stride = 32  # half of out_window=64 -> overlapping tiles averaged across boundaries
    app = create_app(db_dir, initial_models={"toy2d": model}, max_model_windows=16)
    try:
        # Implant a motif spanning the tile boundary at 1024..1030 and another at 1056
        st, ed_res = asyncio.run(
            _req(
                app,
                "POST",
                "/api/edits",
                body_json={
                    "name": "boundary_imp",
                    "anchor": "center",
                    "ops": [
                        {"op": "implant", "chrom": "chr1", "start": 1020, "end": 1028, "seq": "A" * 8},
                        {"op": "implant", "chrom": "chr1", "start": 1052, "end": 1060, "seq": "T" * 8},
                    ],
                },
            )
        )
        assert st == 200
        ed_id = ed_res["edit"]["id"]

        def _query_vp(q_start: int, q_end: int) -> tuple[np.ndarray, np.ndarray]:
            st_q, res_q = asyncio.run(
                _req(
                    app,
                    "POST",
                    "/api/models/vplot2d",
                    body_json={
                        "chrom": "chr1",
                        "start": q_start,
                        "end": q_end,
                        "width_px": 1000,
                        "tracks": [
                            {
                                "id": "p",
                                "model_alias": "toy2d",
                                "feature": "cuts",
                                "min_len": 40,
                                "max_len": 296,
                                "edit_id": ed_id,
                            }
                        ],
                    },
                )
            )
            assert st_q == 200
            tr = res_q["tracks"][0]
            span = q_end - q_start
            gl = np.asarray(tr["left_grid"], dtype=np.float32).reshape(tr["len_bins"], span)
            gr = np.asarray(tr["right_grid"], dtype=np.float32).reshape(tr["len_bins"], span)
            return gl, gr

        # Two shifted viewports crossing multiple 32-bp stride tile boundaries
        gl1, gr1 = _query_vp(980, 1084)   # tiles start at 960, 992, 1024, 1056
        gl2, gr2 = _query_vp(1004, 1108)  # tiles start at 992, 1024, 1056, 1088

        # Overlapping genomic interval [1004, 1084) must be bit-for-bit identical
        assert np.allclose(gl1[:, 24:104], gl2[:, :80])
        assert np.allclose(gr1[:, 24:104], gr2[:, :80])

        # Verify exact GC profile across the edited boundaries (1024..1028 and 1052..1060 knocked out)
        expected_gc = np.array(
            [0.0 if (p < 1024 or 1024 <= p < 1028 or 1052 <= p < 1060) else 1.0 for p in range(980, 1084)],
            dtype=np.float32,
        )
        assert np.allclose(gl1[10, :], expected_gc)
        assert np.allclose(gr1[20, :], expected_gc * 2.0)
    finally:
        app.state.engine.shutdown()


def test_run_predict_2d_vplot_legacy_bias_center_guard_and_frozen_center():
    import pytest

    fake_legacy = SimpleNamespace(
        _requires_bias_center=True,
        _fixed_bias_mean=None,
        rc_average=False,
        batch_size=4,
        predict_2d_vplot=lambda x, bias_free=False, **kw: {
            "left": np.full((len(x), 2, 4), 1.0 if bias_free else 9.0, dtype=np.float32),
            "right": np.full((len(x), 2, 4), 2.0 if bias_free else 9.0, dtype=np.float32),
        },
    )
    rec = {"alias": "legacy", "runner": fake_legacy, "cond": 0, "rc_average": False, "batch_size": 4}
    x = np.zeros((1, 4, 8), dtype=np.float32)

    with pytest.raises(ValueError, match="bias_center"):
        run_predict_2d_vplot(rec, x, bias_free=False)

    left, right, mid = run_predict_2d_vplot(rec, x, bias_free=True)
    assert np.all(left == 1.0) and np.all(right == 2.0) and mid is None

    torch = pytest.importorskip("torch")

    class _FakeBatchBias:
        center_mode = "batch"

        def _raw(self, x_t):
            return torch.full((x_t.shape[0], x_t.shape[-1]), 3.5, dtype=torch.float32)

        def forward(self, x_t):
            z = torch.zeros((x_t.shape[0], x_t.shape[-1]), dtype=torch.float32)
            return z, z

        def __call__(self, x_t):
            return self.forward(x_t)

    bias_mod = _FakeBatchBias()
    assert "forward" not in bias_mod.__dict__

    class _FakeCalibratedRunner:
        _requires_bias_center = False
        _fixed_bias_mean = 1.5
        rc_average = False
        batch_size = 4
        model = SimpleNamespace(mnase_bias=bias_mod)

        def predict_2d_vplot(self, x_arr, bias_free=False, **kw):
            xt = torch.from_numpy(x_arr)
            lbL, lbR = self.model.mnase_bias(xt)
            return {
                "left": lbL[:, None, :4].expand(-1, 2, -1).numpy(),
                "right": lbR[:, None, :4].expand(-1, 2, -1).numpy(),
            }

    rec_cal = {"alias": "cal", "runner": _FakeCalibratedRunner(), "cond": 0, "rc_average": False, "batch_size": 4}
    left_c, right_c, _ = run_predict_2d_vplot(rec_cal, x, bias_free=False)
    assert np.allclose(left_c, 2.0) and np.allclose(right_c, 2.0)
    assert "forward" not in bias_mod.__dict__

    # Verify temporary bias override is also cleaned up if predict_2d_vplot raises.
    class _ExplodingCalibratedRunner(_FakeCalibratedRunner):
        def predict_2d_vplot(self, x_arr, bias_free=False, **kw):
            assert "forward" in self.model.mnase_bias.__dict__
            raise RuntimeError("boom")

    rec_boom = {"alias": "boom", "runner": _ExplodingCalibratedRunner(), "cond": 0, "rc_average": False, "batch_size": 4}
    with pytest.raises(RuntimeError, match="boom"):
        run_predict_2d_vplot(rec_boom, x, bias_free=False)
    assert "forward" not in bias_mod.__dict__
