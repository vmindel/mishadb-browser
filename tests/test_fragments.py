"""End-to-end tests for 2D pyvplot FragmentStore (.frags.npz) tracks."""

from __future__ import annotations

import asyncio
import json
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import pymisha as pm
import pytest

from misha_browser.cli import parse_args
from misha_browser.fragments import _dedup_points
from misha_browser.server import create_app
from misha_browser.yaml_interop import export_misha_browser_yaml

pv = pytest.importorskip("pyvplot")


def _build_frag_db(db_dir: Path) -> Path:
    (db_dir / "tracks").mkdir(parents=True, exist_ok=True)
    (db_dir / "seq").mkdir(parents=True, exist_ok=True)
    (db_dir / "chrom_sizes.txt").write_text("chr1\t10000\n", encoding="utf-8")
    (db_dir / "seq" / "chr1.seq").write_bytes(b"ACGT" * 2500)
    (db_dir / "genome_info.yaml").write_text("name: frag_test\n", encoding="utf-8")
    pm.CONFIG["multitasking"] = False
    pm.gsetroot(str(db_dir))
    return db_dir


def _build_sample_store(out_path: Path, chrom: str = "chr1") -> Path:
    # 5 synthetic fragments:
    #  - two identical 100 bp fragments at [1000, 1100) (tests deduplication count c=2)
    #  - one 50 bp fragment at [1020, 1070)
    #  - one 200 bp fragment starting before window [900, 1100) (left outside [1000,1200), right inside!)
    #  - one 450 bp fragment at [1010, 1460) (filtered out when max_len=300)
    starts = np.array([900, 1000, 1000, 1010, 1020], dtype=np.int32)
    ends = np.array([1100, 1100, 1100, 1460, 1070], dtype=np.int32)
    store = pv.FragmentStore.from_arrays({chrom: starts}, {chrom: ends}, assay="chec")
    store.save(str(out_path))
    return out_path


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


def test_fragment_store_scatter_density_and_chrom_alias(tmp_path: Path):
    db_dir = _build_frag_db(tmp_path / "db")
    # Save store with bare chrom "1" to verify chrom normalization against DB "chr1"
    npz_path = _build_sample_store(tmp_path / "sample.frags.npz", chrom="1")
    app = create_app(db_dir, initial_frag_stores=[("demo", npz_path)])
    try:
        st, meta = asyncio.run(_req(app, "GET", "/api/meta"))
        assert st == 200
        assert meta["fragment_caps"]["pyvplot_available"] is True
        assert len(meta["fragments"]) == 1
        assert meta["fragments"][0]["alias"] == "demo"
        assert meta["fragments"][0]["n_fragments"] == 5

        # 1. Cut-ends scatter over [1000, 1200) with len 20..300:
        #    - [900, 1100): len=200, left=900 (outside), right=1100 (inside!)
        #    - [1000, 1100) x2: len=100, left=1000 (c=2), right=1100 (c=2)
        #    - [1020, 1070): len=50, left=1020 (c=1), right=1070 (c=1)
        #    - [1010, 1460): len=450 (excluded by max_len=300)
        st, res = asyncio.run(
            _req(
                app,
                "POST",
                "/api/fragments/query",
                body_json={
                    "chrom": "chr1",
                    "start": 1000,
                    "end": 1200,
                    "width_px": 1000,
                    "tracks": [
                        {"id": "f1", "alias": "demo", "feature": "cuts", "min_len": 20, "max_len": 300, "render_mode": "scatter"},
                        {"id": "f2", "alias": "demo", "feature": "midpoint", "min_len": 20, "max_len": 300, "render_mode": "scatter"},
                        {"id": "f3", "alias": "demo", "feature": "cuts", "min_len": 20, "max_len": 300, "render_mode": "density"},
                    ],
                },
            )
        )
        assert st == 200
        by_id = {t["id"]: t for t in res["tracks"]}

        f1 = by_id["f1"]
        assert f1["mode"] == "scatter"
        assert f1["n_fragments"] == 4
        left_pts = list(zip(f1["left"]["x"], f1["left"]["y"], f1["left"]["c"]))
        right_pts = list(zip(f1["right"]["x"], f1["right"]["y"], f1["right"]["c"]))
        assert (1000, 100, 2) in left_pts
        assert (1020, 50, 1) in left_pts
        assert len(left_pts) == 2
        assert (1070, 50, 1) in right_pts
        assert (1100, 100, 2) in right_pts
        assert (1100, 200, 1) in right_pts

        # Midpoint mode: [900,1100)->1000.0 (inside!), [1000,1100)x2->1050.0, [1020,1070)->1045.0
        f2 = by_id["f2"]
        assert f2["mode"] == "scatter"
        assert f2["n_fragments"] == 4
        assert sum(f2["mid"]["c"]) == 4

        # Density 2D grid preserves exact total cut counts
        f3 = by_id["f3"]
        assert f3["mode"] == "density"
        assert sum(f3["left_grid"]) == 3
        assert sum(f3["right_grid"]) == 4
    finally:
        app.state.engine.shutdown()


def test_fragment_discover_load_unload_security_cli_and_yaml(tmp_path: Path):
    db_dir = _build_frag_db(tmp_path / "db")
    frags_dir = tmp_path / "frags_root"
    frags_dir.mkdir()
    outside_npz = _build_sample_store(tmp_path / "outside.frags.npz")
    inside_npz = _build_sample_store(frags_dir / "yeast_FL.frags.npz")

    app = create_app(db_dir, allow_runtime_model_load=True, frags_root=frags_dir)
    try:
        # Discover inside allowed root
        st, disc = asyncio.run(_req(app, "POST", "/api/fragments/discover", body_json={"path": str(frags_dir)}))
        assert st == 200
        assert len(disc["files"]) == 1
        assert disc["files"][0]["alias"] == "yeast_FL"

        # Reject loading outside --frags-root
        st, _ = asyncio.run(_req(app, "POST", "/api/fragments/load", body_json={"path": str(outside_npz)}))
        assert st == 403

        # Load inside --frags-root
        st, loaded = asyncio.run(_req(app, "POST", "/api/fragments/load", body_json={"path": str(inside_npz)}))
        assert st == 200
        assert loaded["loaded"][0]["alias"] == "yeast_FL"

        # Unload cleanly
        st, unl = asyncio.run(_req(app, "DELETE", "/api/fragments/yeast_FL"))
        assert st == 200
        assert unl["fragments"] == []
    finally:
        app.state.engine.shutdown()

    # CLI flags
    ns = parse_args([
        "--db", str(db_dir),
        "--frags", f"fl={inside_npz}",
        "--frags-dir", str(frags_dir),
        "--frags-root", str(frags_dir),
    ])
    assert ns.frags == [f"fl={inside_npz}"]
    assert ns.frags_dir == [str(frags_dir)]
    assert ns.frags_root == str(frags_dir)

    # YAML export omits 2D fragment tracks with explanatory comment
    yaml_out = export_misha_browser_yaml(
        {
            "locus": {"chrom": "chr1", "start": 0, "end": 1000},
            "tracks": [{"kind": "fragments", "fragAlias": "yeast_FL", "label": "yeast_FL (cuts)"}],
            "vtracks": [],
        },
        db_path=str(db_dir),
        genome="frag_test",
    )
    assert "2D pyvplot fragment track(s) were omitted" in yaml_out


def test_fragment_policy_isolation_discovery_pillar_subsample_and_empty_density(tmp_path: Path):
    db_dir = _build_frag_db(tmp_path / "db")
    frags_dir = tmp_path / "frags_only"
    frags_dir.mkdir()
    inside_npz = _build_sample_store(frags_dir / "yeast_FL.frags.npz")
    # Unrelated generic .npz should NOT appear in directory discovery
    np.savez(frags_dir / "weights.npz", arr=np.array([1, 2, 3]))

    # Non-loopback with --frags-root ONLY: fragment load allowed under frags_dir,
    # model load remains strictly forbidden (403).
    app = create_app(
        db_dir,
        allow_runtime_model_load=False,
        allow_runtime_frag_load=True,
        frags_root=frags_dir,
    )
    try:
        st, disc = asyncio.run(_req(app, "POST", "/api/fragments/discover", body_json={"path": str(frags_dir)}))
        assert st == 200
        assert [f["name"] for f in disc["files"]] == ["yeast_FL.frags.npz"]

        # Non-existent path outside frags_root must return 403 (not 400/404 file-existence oracle)
        st, _ = asyncio.run(
            _req(app, "POST", "/api/fragments/load", body_json={"path": str(tmp_path / "does_not_exist.frags.npz")})
        )
        assert st == 403

        # Model loading must stay blocked (403) even though frags_root is configured
        st, _ = asyncio.run(
            _req(app, "POST", "/api/models/load", body_json={"adapter": "cuthead", "path": str(frags_dir)})
        )
        assert st == 403

        # Load inside frags_root succeeds; querying missing chrom in density mode returns consistent schema
        st, _ = asyncio.run(_req(app, "POST", "/api/fragments/load", body_json={"path": str(inside_npz)}))
        assert st == 200
        # Load an empty-chrom store check via a second chrom not in store
        app.state.engine._frag_stores["yeast_FL"]["chrom_aliases"] = {}
        st, empty_res = asyncio.run(
            _req(
                app,
                "POST",
                "/api/fragments/query",
                body_json={
                    "chrom": "chr1",
                    "start": 1000,
                    "end": 2000,
                    "tracks": [{"id": "fd", "alias": "yeast_FL", "feature": "cuts", "render_mode": "density"}],
                },
            )
        )
        assert st == 200
        tr = empty_res["tracks"][0]
        assert tr["mode"] == "density"
        assert tr["pos_bins"] == 0
        assert tr["len_bins"] == 0
        assert tr["n_fragments"] == 0
    finally:
        app.state.engine.shutdown()

    # Pillar-preserving subsampling in _dedup_points keeps high-count pillars and stays sorted by x
    bg_x = np.arange(1000, 1200, dtype=np.float64)
    bg_y = np.full(len(bg_x), 100, dtype=np.int32)
    pillar_coords = [1013, 1057, 1101, 1149, 1188]
    pil_x = np.repeat(np.array(pillar_coords, dtype=np.float64), 25)
    pil_y = np.full(len(pil_x), 80, dtype=np.int32)
    series, exceeded = _dedup_points(
        np.concatenate([bg_x, pil_x]),
        np.concatenate([bg_y, pil_y]),
        1000,
        1200,
        x_step=1.0,
        max_points=30,
    )
    assert exceeded is True
    assert len(series["x"]) == 30
    assert series["x"] == sorted(series["x"])
    pts = set(zip(series["x"], series["y"], series["c"]))
    for px in pillar_coords:
        assert (px, 80, 25) in pts
