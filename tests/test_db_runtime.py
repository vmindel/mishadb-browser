"""End-to-end tests for runtime dataset mounting and live root DB switching.

Builds real temporary pymisha DBs (``db1`` on ``chr1``, ``db2`` on ``chrA``,
and same-genome dataset ``ds1`` on ``chr1``) and exercises:
- CLI ``--db-root`` and ``--allow-db-switch`` flag parsing
- ``/api/meta`` and ``/api/db`` capability advertisement (``db_caps``)
- ``POST /api/db/discover`` (classifying root DBs and datasets; 403 outside ``db_root``)
- ``POST /api/datasets/load`` (signals, worker ``gscreen``, idempotency, preserving vtracks/models)
- ``POST /api/datasets/unload`` (native unload and ``gsetroot`` rebuild fallback)
- ``POST /api/db/switch`` (cross-genome switch + worker ``gscreen`` + rollback on corrupt DB)
- Security policy enforcement when ``allow_runtime_db_switch=False`` or outside ``db_root``

Run with ``pytest tests/test_db_runtime.py -v`` (or ``python tests/test_db_runtime.py``).
"""

from __future__ import annotations

import shutil
from pathlib import Path

import numpy as np
import pandas as pd
import pymisha as pm
import pytest
from fastapi.testclient import TestClient

from misha_browser.cli import parse_args
from misha_browser.server import create_app


def _make_dense_db(
    db_dir: Path,
    *,
    chrom: str,
    chrom_len: int,
    genome_name: str,
    track_name: str,
    fill_value: float,
    keep_seq: bool = True,
) -> Path:
    (db_dir / "tracks").mkdir(parents=True, exist_ok=True)
    (db_dir / "seq").mkdir(parents=True, exist_ok=True)
    (db_dir / "chrom_sizes.txt").write_text(f"{chrom}\t{chrom_len}\n", encoding="utf-8")
    (db_dir / "seq" / f"{chrom}.seq").write_bytes(b"ACGT" * (chrom_len // 4))
    (db_dir / "genome_info.yaml").write_text(f"name: {genome_name}\n", encoding="utf-8")

    pm.CONFIG["multitasking"] = False
    pm.gsetroot(str(db_dir))

    starts = np.arange(0, chrom_len, 64, dtype=np.int64)
    ivs = pd.DataFrame(
        {"chrom": [chrom] * len(starts), "start": starts, "end": starts + 64}
    )
    vals = np.full(len(starts), fill_value, dtype=np.float64)
    pm.gtrack_create_dense(track_name, f"Synthetic {track_name}", ivs, vals, 64, 0.0)

    if not keep_seq:
        shutil.rmtree(db_dir / "seq")
    return db_dir


@pytest.fixture()
def db_layout(tmp_path: Path) -> dict[str, Path]:
    root = tmp_path / "allowed"
    outside = tmp_path / "outside"
    root.mkdir()
    outside.mkdir()

    db1 = _make_dense_db(
        root / "db1",
        chrom="chr1",
        chrom_len=4096,
        genome_name="synth_g1",
        track_name="track_a",
        fill_value=3.5,
        keep_seq=True,
    )
    db2 = _make_dense_db(
        root / "db2",
        chrom="chrA",
        chrom_len=4096,
        genome_name="synth_g2",
        track_name="track_b",
        fill_value=11.5,
        keep_seq=True,
    )
    ds1 = _make_dense_db(
        root / "ds1",
        chrom="chr1",
        chrom_len=4096,
        genome_name="synth_g1_ds",
        track_name="ds_track_1",
        fill_value=7.25,
        keep_seq=False,
    )
    # Minimal dataset-shaped directory for discovery testing
    ds_only = root / "ds_only"
    (ds_only / "tracks").mkdir(parents=True)

    # Corrupt root DB (has chrom_sizes.txt, invalid contents) for rollback test
    corrupt = root / "corrupt_db"
    corrupt.mkdir()
    (corrupt / "chrom_sizes.txt").write_text("bad_chrom\tnot_an_int\n", encoding="utf-8")

    # Empty non-DB directory
    empty = root / "not_a_db"
    empty.mkdir()

    # Valid DB outside db_root for security boundary checks
    ext_db = _make_dense_db(
        outside / "ext_db",
        chrom="chr1",
        chrom_len=4096,
        genome_name="synth_ext",
        track_name="ext_track",
        fill_value=1.0,
        keep_seq=True,
    )

    return {
        "root": root,
        "outside": outside,
        "db1": db1,
        "db2": db2,
        "ds1": ds1,
        "ds_only": ds_only,
        "corrupt": corrupt,
        "empty": empty,
        "ext_db": ext_db,
    }


def _track_names(meta: dict) -> set[str]:
    return {t["name"] for t in meta.get("tracks", [])}


def _extract_single(client: TestClient, track: str, chrom: str = "chr1", start: int = 0, end: int = 1024):
    r = client.post(
        "/api/signals",
        json={
            "chrom": chrom,
            "start": start,
            "end": end,
            "width_px": 400,
            "tracks": [{"id": "t0", "kind": "track", "track": track, "binsize": 64, "func": "avg"}],
        },
    )
    assert r.status_code == 200, r.text
    return r.json()["tracks"][0]


def test_cli_db_root_flags():
    args = parse_args(["--db", "/tmp/db1", "--db-root", "/tmp/roots", "--allow-db-switch"])
    assert args.db == "/tmp/db1"
    assert args.db_root == "/tmp/roots"
    assert args.allow_db_switch is True

    defaults = parse_args(["--db", "/tmp/db1"])
    assert defaults.db_root is None
    assert defaults.allow_db_switch is False


def test_discover_and_caps(db_layout: dict[str, Path]):
    app = create_app(
        db_layout["db1"],
        allow_runtime_db_switch=True,
        db_root=db_layout["root"],
    )
    with TestClient(app) as client:
        meta = client.get("/api/meta").json()
        caps = meta["db_caps"]
        assert caps["allow_runtime_db_switch"] is True
        assert Path(caps["db_root"]) == db_layout["root"].resolve()
        assert Path(caps["db_path"]) == db_layout["db1"].resolve()
        assert caps["datasets"] == []

        db_info = client.get("/api/db").json()
        assert db_info["db_caps"] == caps

        disc = client.post("/api/db/discover", json={"path": str(db_layout["root"])})
        assert disc.status_code == 200, disc.text
        payload = disc.json()
        db_names = {d["name"] for d in payload["databases"]}
        ds_names = {d["name"] for d in payload["datasets"]}
        assert {"db1", "db2"}.issubset(db_names)
        assert {"ds1", "ds_only"}.issubset(ds_names)

        # Outside db_root -> 403
        r_out = client.post("/api/db/discover", json={"path": str(db_layout["outside"])})
        assert r_out.status_code == 403

        # Missing directory -> 400
        r_miss = client.post("/api/db/discover", json={"path": str(db_layout["root"] / "does_not_exist")})
        assert r_miss.status_code == 400


def test_dataset_load_screen_and_unload(db_layout: dict[str, Path], monkeypatch):
    app = create_app(
        db_layout["db1"],
        allow_runtime_db_switch=True,
        db_root=db_layout["root"],
    )
    with TestClient(app) as client:
        eng = app.state.engine

        # Create a session user vtrack on root track_a and insert a stub model entry
        r_vt = client.post(
            "/api/vtracks",
            json={"name": "vt_root_keep", "src": "track_a", "func": "avg"},
        )
        assert r_vt.status_code == 200, r_vt.text
        eng._models["stub_model"] = {
            "alias": "stub_model",
            "adapter": "custom",
            "runner": None,
            "path": None,
            "device": "cpu",
            "amp_dtype": None,
            "rc_average": False,
            "batch_size": 1,
            "heads": [],
            "seq_len": 64,
            "bin_size": 1,
            "out_window": 64,
            "out_span": 64,
            "stride": 64,
        }

        # Mount ds1
        r_load = client.post("/api/datasets/load", json={"path": str(db_layout["ds1"])})
        assert r_load.status_code == 200, r_load.text
        meta = r_load.json()
        assert meta["already_loaded"] is False
        assert str(db_layout["ds1"].resolve()) in meta["datasets"]
        assert "ds_track_1" in _track_names(meta)
        assert "track_a" in _track_names(meta)

        # Idempotent re-load
        r_dup = client.post("/api/datasets/load", json={"path": str(db_layout["ds1"])})
        assert r_dup.status_code == 200, r_dup.text
        assert r_dup.json()["already_loaded"] is True

        # Existing vtrack and model survived mounting
        assert any(v["name"] == "vt_root_keep" for v in eng.list_vtracks())
        assert "stub_model" in eng._models

        # Exact signal extraction from mounted dataset and existing vtrack
        sig_ds = _extract_single(client, "ds_track_1", chrom="chr1")
        assert "error" not in sig_ds
        assert np.allclose(sig_ds["values"], 7.25)

        sig_vt = client.post(
            "/api/signals",
            json={
                "chrom": "chr1",
                "start": 0,
                "end": 1024,
                "width_px": 400,
                "tracks": [{"id": "v0", "kind": "expr", "expr": "vt_root_keep", "binsize": 64}],
            },
        ).json()["tracks"][0]
        assert "error" not in sig_vt
        assert np.allclose(sig_vt["values"], 3.5)

        # Worker process gscreen sees the newly mounted dataset track
        r_scr = client.post(
            "/api/screen",
            json={"expr": "ds_track_1 > 5.0", "chrom": "chr1", "iterator": 64, "max_regions": 20},
        )
        assert r_scr.status_code == 200, r_scr.text
        assert r_scr.json()["total"] > 0

        # Unload ds1
        r_unl = client.post("/api/datasets/unload", json={"path": str(db_layout["ds1"])})
        assert r_unl.status_code == 200, r_unl.text
        after = r_unl.json()
        assert "ds_track_1" not in _track_names(after)
        assert str(db_layout["ds1"].resolve()) not in after["datasets"]
        assert "track_a" in _track_names(after)
        assert "stub_model" in eng._models

        sig_a = _extract_single(client, "track_a", chrom="chr1")
        assert "error" not in sig_a
        assert np.allclose(sig_a["values"], 3.5)

        # Unloading an unmounted dataset returns 400
        assert client.post("/api/datasets/unload", json={"path": str(db_layout["ds1"])}).status_code == 400

        # Re-load and exercise the fallback rebuild path when gdataset_unload fails
        assert client.post("/api/datasets/load", json={"path": str(db_layout["ds1"])}).status_code == 200

        def _fail_unload(_path: str) -> None:
            raise RuntimeError("simulated missing/broken gdataset_unload")

        monkeypatch.setattr(pm, "gdataset_unload", _fail_unload, raising=False)
        r_fb = client.post("/api/datasets/unload", json={"path": str(db_layout["ds1"])})
        assert r_fb.status_code == 200, r_fb.text
        assert "ds_track_1" not in _track_names(r_fb.json())
        sig_vt_after = client.post(
            "/api/signals",
            json={
                "chrom": "chr1",
                "start": 0,
                "end": 1024,
                "width_px": 400,
                "tracks": [{"id": "v0", "kind": "expr", "expr": "vt_root_keep", "binsize": 64}],
            },
        ).json()["tracks"][0]
        assert "error" not in sig_vt_after
        assert np.allclose(sig_vt_after["values"], 3.5)


def test_db_switch_and_rollback(db_layout: dict[str, Path]):
    app = create_app(
        db_layout["db1"],
        allow_runtime_db_switch=True,
        db_root=db_layout["root"],
    )
    with TestClient(app) as client:
        # Set up a vtrack on db1 to verify rollback preserves it
        assert (
            client.post(
                "/api/vtracks",
                json={"name": "vt_db1", "src": "track_a", "func": "avg"},
            ).status_code
            == 200
        )

        # Invalid (non-DB) dir -> 400, db1 intact
        r_empty = client.post("/api/db/switch", json={"db_path": str(db_layout["empty"])})
        assert r_empty.status_code == 400
        meta_still = client.get("/api/meta").json()
        assert Path(meta_still["db_path"]) == db_layout["db1"].resolve()
        assert "track_a" in _track_names(meta_still)

        # Corrupt DB (bad chrom_sizes.txt) -> 400, rollback leaves db1 & vt_db1 healthy
        r_bad = client.post("/api/db/switch", json={"db_path": str(db_layout["corrupt"])})
        assert r_bad.status_code == 400
        meta_rb = client.get("/api/meta").json()
        assert Path(meta_rb["db_path"]) == db_layout["db1"].resolve()
        assert "track_a" in _track_names(meta_rb)
        sig_vt = client.post(
            "/api/signals",
            json={
                "chrom": "chr1",
                "start": 0,
                "end": 1024,
                "width_px": 400,
                "tracks": [{"id": "v0", "kind": "expr", "expr": "vt_db1", "binsize": 64}],
            },
        ).json()["tracks"][0]
        assert "error" not in sig_vt and np.allclose(sig_vt["values"], 3.5)

        # Switch db1 -> db2 (chr1 -> chrA, track_a -> track_b)
        r_sw = client.post("/api/db/switch", json={"db_path": str(db_layout["db2"])})
        assert r_sw.status_code == 200, r_sw.text
        meta2 = r_sw.json()
        assert [c["chrom"] for c in meta2["chromosomes"]] == ["chrA"]
        assert "track_b" in _track_names(meta2)
        assert "track_a" not in _track_names(meta2)
        assert meta2["vtracks"] == []

        sig_b = _extract_single(client, "track_b", chrom="chrA")
        assert "error" not in sig_b
        assert np.allclose(sig_b["values"], 11.5)

        r_scr2 = client.post(
            "/api/screen",
            json={"expr": "track_b > 10.0", "chrom": "chrA", "iterator": 64, "max_regions": 20},
        )
        assert r_scr2.status_code == 200, r_scr2.text
        assert r_scr2.json()["total"] > 0

        # Switch back db2 -> db1 with ds1 mounted atomically
        r_back = client.post(
            "/api/db/switch",
            json={"db_path": str(db_layout["db1"]), "datasets": [str(db_layout["ds1"])]},
        )
        assert r_back.status_code == 200, r_back.text
        meta_back = r_back.json()
        assert {"track_a", "ds_track_1"}.issubset(_track_names(meta_back))
        assert [c["chrom"] for c in meta_back["chromosomes"]] == ["chr1"]


def test_security_policy(db_layout: dict[str, Path]):
    # Disabled runtime DB switching rejects all four endpoints with 403
    app_off = create_app(db_layout["db1"], allow_runtime_db_switch=False)
    with TestClient(app_off) as client:
        assert client.get("/api/db").json()["db_caps"]["allow_runtime_db_switch"] is False
        assert client.post("/api/db/discover", json={"path": str(db_layout["root"])}).status_code == 403
        assert client.post("/api/datasets/load", json={"path": str(db_layout["ds1"])}).status_code == 403
        assert client.post("/api/datasets/unload", json={"path": str(db_layout["ds1"])}).status_code == 403
        assert client.post("/api/db/switch", json={"db_path": str(db_layout["db2"])}).status_code == 403

    # Restricted db_root rejects paths outside it with 403 (does NOT inherit models_root)
    app_root = create_app(
        db_layout["db1"],
        allow_runtime_db_switch=True,
        db_root=db_layout["root"],
    )
    with TestClient(app_root) as client:
        assert Path(client.get("/api/db").json()["db_caps"]["db_root"]) == db_layout["root"].resolve()
        assert client.post("/api/db/discover", json={"path": str(db_layout["outside"])}).status_code == 403
        assert client.post("/api/datasets/load", json={"path": str(db_layout["ext_db"])}).status_code == 403
        assert client.post("/api/db/switch", json={"db_path": str(db_layout["ext_db"])}).status_code == 403

    # models_root alone neither sets db_root nor enables runtime DB switching
    app_models_only = create_app(
        db_layout["db1"],
        allow_runtime_db_switch=True,
        models_root=db_layout["root"],
    )
    with TestClient(app_models_only) as client:
        assert client.get("/api/db").json()["db_caps"]["db_root"] is None


def test_non_loopback_cli_db_switch_requires_explicit_flags(
    db_layout: dict[str, Path], monkeypatch, capsys
):
    from misha_browser import cli

    captured: list = []

    def _fake_run(app, **_kwargs):
        captured.append(app)

    monkeypatch.setattr(cli.uvicorn, "run", _fake_run)

    # --allow-model-load / --models-root alone MUST NOT enable DB switching on non-loopback host
    cli.main(
        [
            "--db",
            str(db_layout["db1"]),
            "--host",
            "0.0.0.0",
            "--allowed-host",
            "testserver",
            "--allow-model-load",
            "--models-root",
            str(db_layout["root"]),
            "--no-token",
            "--no-open",
        ]
    )
    app_ml = captured.pop()
    with TestClient(app_ml) as client:
        caps = client.get("/api/db").json()["db_caps"]
        assert caps["allow_runtime_db_switch"] is False
        assert caps["db_root"] is None
        assert client.post("/api/db/discover", json={"path": str(db_layout["root"])}).status_code == 403
        assert client.post("/api/datasets/load", json={"path": str(db_layout["ds1"])}).status_code == 403
        assert client.post("/api/db/switch", json={"db_path": str(db_layout["db2"])}).status_code == 403

    # --db-root explicitly enables scoped DB switching
    cli.main(
        [
            "--db",
            str(db_layout["db1"]),
            "--host",
            "0.0.0.0",
            "--allowed-host",
            "testserver",
            "--db-root",
            str(db_layout["root"]),
            "--no-token",
            "--no-open",
        ]
    )
    app_root = captured.pop()
    with TestClient(app_root) as client:
        caps = client.get("/api/db").json()["db_caps"]
        assert caps["allow_runtime_db_switch"] is True
        assert Path(caps["db_root"]) == db_layout["root"].resolve()
        assert client.post("/api/db/switch", json={"db_path": str(db_layout["ext_db"])}).status_code == 403

    # --allow-db-switch without --db-root warns on stderr
    capsys.readouterr()
    cli.main(
        [
            "--db",
            str(db_layout["db1"]),
            "--host",
            "0.0.0.0",
            "--allowed-host",
            "testserver",
            "--allow-db-switch",
            "--no-token",
            "--no-open",
        ]
    )
    err = capsys.readouterr().err
    app_open = captured.pop()
    with TestClient(app_open) as client:
        caps = client.get("/api/db").json()["db_caps"]
        assert caps["allow_runtime_db_switch"] is True
        assert caps["db_root"] is None
    assert "--allow-db-switch" in err and "--db-root" in err


def test_unload_dataset_prunes_dangling_vtrack_native_and_fallback(
    db_layout: dict[str, Path], monkeypatch
):
    app = create_app(
        db_layout["db1"],
        allow_runtime_db_switch=True,
        db_root=db_layout["root"],
    )
    with TestClient(app) as client:
        eng = app.state.engine

        # Path 1: native gdataset_unload
        assert client.post("/api/datasets/load", json={"path": str(db_layout["ds1"])}).status_code == 200
        assert (
            client.post(
                "/api/vtracks",
                json={"name": "vt_root_stay", "src": "track_a", "func": "avg"},
            ).status_code
            == 200
        )
        assert (
            client.post(
                "/api/vtracks",
                json={"name": "vt_ds_dangling", "src": "ds_track_1", "func": "avg"},
            ).status_code
            == 200
        )

        r_unl = client.post("/api/datasets/unload", json={"path": str(db_layout["ds1"])})
        assert r_unl.status_code == 200, r_unl.text
        vt_names = {v["name"] for v in eng.list_vtracks()}
        assert "vt_ds_dangling" not in vt_names
        assert "vt_root_stay" in vt_names

        r_scr = client.post(
            "/api/screen",
            json={"expr": "track_a > 1.0", "chrom": "chr1", "iterator": 64, "max_regions": 20},
        )
        assert r_scr.status_code == 200, r_scr.text
        assert r_scr.json()["total"] > 0

        # Path 2: fallback gsetroot rebuild when gdataset_unload fails
        assert client.post("/api/datasets/load", json={"path": str(db_layout["ds1"])}).status_code == 200
        assert (
            client.post(
                "/api/vtracks",
                json={"name": "vt_ds_dangling_fb", "src": "ds_track_1", "func": "avg"},
            ).status_code
            == 200
        )

        def _fail_unload(_path: str) -> None:
            raise RuntimeError("simulated missing/broken gdataset_unload")

        monkeypatch.setattr(pm, "gdataset_unload", _fail_unload, raising=False)
        r_fb = client.post("/api/datasets/unload", json={"path": str(db_layout["ds1"])})
        assert r_fb.status_code == 200, r_fb.text
        vt_names_fb = {v["name"] for v in eng.list_vtracks()}
        assert "vt_ds_dangling_fb" not in vt_names_fb
        assert "vt_root_stay" in vt_names_fb

        r_scr_fb = client.post(
            "/api/screen",
            json={"expr": "track_a > 1.0", "chrom": "chr1", "iterator": 64, "max_regions": 20},
        )
        assert r_scr_fb.status_code == 200, r_scr_fb.text
        assert r_scr_fb.json()["total"] > 0


def test_switch_db_clears_frag_stores_and_rolls_back_bad_second_dataset(
    db_layout: dict[str, Path], monkeypatch
):
    # Create a valid chrA dataset so switching db1 -> db2 succeeds on gsetroot(db2)
    # and the 1st dataset load before failing on the 2nd dataset.
    ds_g2 = _make_dense_db(
        db_layout["root"] / "ds_g2",
        chrom="chrA",
        chrom_len=4096,
        genome_name="synth_g2_ds",
        track_name="ds_track_2",
        fill_value=9.0,
        keep_seq=False,
    )
    app = create_app(
        db_layout["db1"],
        allow_runtime_db_switch=True,
        db_root=db_layout["root"],
    )
    with TestClient(app) as client:
        eng = app.state.engine
        assert (
            client.post(
                "/api/vtracks",
                json={"name": "vt_db1_keep", "src": "track_a", "func": "avg"},
            ).status_code
            == 200
        )
        # Seed a dummy fragment store entry representing an old-genome .frags.npz
        with eng._frag_lock:
            eng._frag_stores["old_frags"] = {
                "alias": "old_frags",
                "path": "/tmp/old.frags.npz",
                "starts": {},
                "ends": {},
                "chroms": ["chr1"],
                "chrom_aliases": {"chr1": "chr1"},
                "n_fragments": 0,
                "n_chroms": 1,
                "assay": "chec",
                "is_stranded": False,
                "max_len": 300,
            }

        # Fail while loading the 2nd dataset after gsetroot(db2) and loading ds_g2 succeed
        real_ds_load = pm.gdataset_load
        ds_g2_str = str(ds_g2.resolve())
        bad_ds_str = str(db_layout["ds_only"].resolve())
        seen_loads: list[str] = []

        def _fail_second_ds(path: str):
            res = str(Path(path).resolve())
            seen_loads.append(res)
            if res == bad_ds_str:
                raise RuntimeError("simulated incompatible 2nd dataset")
            return real_ds_load(path)

        monkeypatch.setattr(pm, "gdataset_load", _fail_second_ds)
        r_fail = client.post(
            "/api/db/switch",
            json={"db_path": str(db_layout["db2"]), "datasets": [ds_g2_str, bad_ds_str]},
        )
        assert r_fail.status_code == 400
        assert seen_loads == [ds_g2_str, bad_ds_str]
        monkeypatch.setattr(pm, "gdataset_load", real_ds_load)

        # db1 tracks, vt_db1_keep, and old_frags must all remain intact after rollback
        meta_rb = client.get("/api/meta").json()
        assert Path(meta_rb["db_path"]) == db_layout["db1"].resolve()
        assert "track_a" in _track_names(meta_rb)
        assert "track_b" not in _track_names(meta_rb)
        assert any(v["name"] == "vt_db1_keep" for v in eng.list_vtracks())
        with eng._frag_lock:
            assert "old_frags" in eng._frag_stores
        sig_vt = client.post(
            "/api/signals",
            json={
                "chrom": "chr1",
                "start": 0,
                "end": 1024,
                "width_px": 400,
                "tracks": [{"id": "v0", "kind": "expr", "expr": "vt_db1_keep", "binsize": 64}],
            },
        ).json()["tracks"][0]
        assert "error" not in sig_vt and np.allclose(sig_vt["values"], 3.5)

        # Successful switch to a different DB clears _frag_stores
        r_ok = client.post("/api/db/switch", json={"db_path": str(db_layout["db2"])})
        assert r_ok.status_code == 200, r_ok.text
        with eng._frag_lock:
            assert eng._frag_stores == {}


if __name__ == "__main__":
    raise SystemExit(pytest.main([__file__, "-v"]))
