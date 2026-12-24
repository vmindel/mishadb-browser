"""End-to-end API tests against a connected Misha DB.

By default they run on the small synthetic DB built by ``conftest.py``. Set
``MISHA_BROWSER_TEST_DB=/path/to/db`` (or keep a ``./db`` symlink in the repo root) to run
them against a real DB instead; that DB needs dense and sparse tracks, ``exons``,
``cytoband`` and ``cres`` (or ``rmsk``) interval sets, and a ``chr1`` of at least 4 Mb (e.g. mm10).
Run with ``pytest`` (or ``python tests/test_api.py``).
"""

from __future__ import annotations

import os
from pathlib import Path

import pytest
import yaml
from fastapi.testclient import TestClient

from misha_browser.server import create_app


LOCAL_DB = Path(__file__).resolve().parent.parent / "db"


@pytest.fixture(scope="module")
def db_path(request):
    override = os.environ.get("MISHA_BROWSER_TEST_DB")
    if override:
        if not Path(override).exists():
            pytest.skip(f"MISHA_BROWSER_TEST_DB not found: {override}")
        return Path(override)
    return LOCAL_DB if LOCAL_DB.exists() else request.getfixturevalue("synthetic_db")


@pytest.fixture(scope="module")
def client(pymisha_sandbox, db_path):
    app = create_app(db_path)
    with TestClient(app) as c:  # context manager runs lifespan (worker start/stop)
        yield c


@pytest.fixture(scope="module")
def meta(client):
    return client.get("/api/meta").json()


@pytest.fixture(scope="module")
def dense_t(meta):
    return next(t["name"] for t in meta["tracks"] if t["type"] == "dense")


@pytest.fixture(scope="module")
def sparse_t(meta):
    return next(t["name"] for t in meta["tracks"] if t["type"] == "sparse")


@pytest.fixture(scope="module")
def chrom_sizes(meta):
    return {c["chrom"]: c["size"] for c in meta["chromosomes"]}


@pytest.fixture(scope="module")
def side_chrom(chrom_sizes):
    """A small chromosome for quantile / screen queries (chr19 where it exists)."""
    return "chr19" if "chr19" in chrom_sizes else list(chrom_sizes)[-1]


@pytest.fixture(scope="module")
def gene(client, chrom_sizes):
    """The first gene on chr1 with at least three exons."""
    r = client.get("/api/genes", params={"chrom": "chr1", "start": 0, "end": chrom_sizes["chr1"]}).json()
    return next(g for g in r["genes"] if len(g["exons"]) >= 3)


@pytest.fixture(scope="module")
def ebox_pos(client, chrom_sizes):
    """Start of a CAGCTG site in the second half of chr1, found in the DB's own sequence."""
    step = 50_000
    for start in range(chrom_sizes["chr1"] // 2, chrom_sizes["chr1"] - step, step):
        r = client.get("/api/sequence", params={"chrom": "chr1", "start": start, "end": start + step})
        offset = r.json()["sequence"].upper().find("CAGCTG")
        if offset >= 0:
            return start + offset
    pytest.fail("no CAGCTG site found in the second half of chr1")


def _signals(client, tracks, chrom="chr1", start=3_670_000, end=3_680_000, width_px=1200, headers=None):
    r = client.post(
        "/api/signals",
        json={"chrom": chrom, "start": start, "end": end, "width_px": width_px, "tracks": tracks},
        headers=headers or {},
    )
    return r


def test_static_assets(client):
    static_dir = Path(__file__).resolve().parent.parent / "misha_browser" / "static"
    js_names = sorted(p.name for p in static_dir.glob("*.js"))
    assert len(js_names) >= 13
    for path in ["/", "/static/styles.css", *(f"/static/{name}" for name in js_names)]:
        r = client.get(path)
        assert r.status_code == 200, f"GET {path} failed: {r.status_code}"
        assert len(r.text) > 100


def test_meta(meta, db_path):
    info = db_path / "genome_info.yaml"
    named = (yaml.safe_load(info.read_text()) or {}).get("name") if info.exists() else None
    assert meta["genome"] == (named or db_path.resolve().name)
    assert len(meta["tracks"]) > 0
    assert meta["has_cytoband"] is True
    assert meta["has_genes"] is True


def test_cytobands(client, chrom_sizes):
    cyto = client.get("/api/cytobands", params={"chrom": "chr1"}).json()
    assert cyto["size"] == chrom_sizes["chr1"]
    assert all(0 <= b["start"] < b["end"] <= cyto["size"] for b in cyto["bands"])
    assert len(cyto["bands"]) > 10


def test_sequence(client):
    r_seq = client.get("/api/sequence", params={"chrom": "chr1", "start": 3_671_450, "end": 3_671_550})
    assert r_seq.status_code == 200
    seq = r_seq.json()
    assert seq["too_wide"] is False and len(seq["sequence"]) == 100
    assert seq["start"] == 3_671_450 and seq["end"] == 3_671_550
    assert set(seq["sequence"].upper()) <= {"A", "C", "G", "T", "N"}

    r_10k = client.get("/api/sequence", params={"chrom": "chr1", "start": 3_670_000, "end": 3_680_000})
    assert r_10k.status_code == 200
    seq_10k = r_10k.json()
    assert seq_10k["too_wide"] is False and len(seq_10k["sequence"]) == 10_000
    assert set(seq_10k["sequence"].upper()) <= {"A", "C", "G", "T", "N"}

    r_wide = client.get("/api/sequence", params={"chrom": "chr1", "start": 3_600_000, "end": 3_700_000})
    assert r_wide.status_code == 200
    seq_wide = r_wide.json()
    assert seq_wide["too_wide"] is True
    assert not seq_wide.get("sequence")


def test_gene_models(client, gene):
    window = {"chrom": "chr1", "start": max(0, gene["start"] - 1_000), "end": gene["end"] + 1_000}
    genes = client.get("/api/genes", params=window).json()
    matched = [g for g in genes["genes"] if g["geneName"] == gene["geneName"]]
    assert len(matched) == 1
    # Exons are shared between transcripts via ';'-joined names; each model must be a
    # real transcript, never a joined list.
    assert ";" not in matched[0]["name"]
    assert len(matched[0]["exons"]) >= 3

    all_tx = client.get("/api/genes", params={**window, "collapse": False}).json()
    assert all(";" not in g["name"] for g in all_tx["genes"])


def test_intervals(client, meta):
    # A set with features around 3.6 Mb and more than 3,000 on chr1: cCREs, or repeats.
    name = next((n for n in ("cres", "rmsk") if n in meta["intervals"]), None)
    if name is None:
        pytest.skip("DB has neither a 'cres' nor an 'rmsk' interval set")
    iv_small = client.get("/api/intervals", params={"name": name, "chrom": "chr1", "start": 3_600_000, "end": 3_700_000}).json()
    assert iv_small["mode"] == "items" and iv_small["total"] > 0
    iv_wide = client.get("/api/intervals", params={"name": name, "chrom": "chr1", "start": 0, "end": 195_000_000}).json()
    assert iv_wide["mode"] == "density" and iv_wide["total"] > 3_000


def test_signals_batched(client, dense_t, sparse_t):
    r = _signals(
        client,
        [
            {"id": "t_auto", "kind": "track", "track": dense_t, "binsize": "auto", "func": "avg"},
            {"id": "t_1bp", "kind": "track", "track": sparse_t, "binsize": 1, "func": "sum"},
            {"id": "t_native", "kind": "track", "track": sparse_t, "binsize": "native", "func": "sum"},
            {"id": "t_expr", "kind": "expr", "expr": f"np.log2(np.where(np.isnan({dense_t}), 0, {dense_t}) + 1)", "binsize": 20},
            {"id": "t_nan0", "kind": "expr", "expr": dense_t, "binsize": 20, "nan_as_zero": True},
            {"id": "t_bad", "kind": "expr", "expr": "nonexistent_track_xyz + 1", "binsize": 20},
        ],
    )
    assert r.status_code == 200, r.text
    res = r.json()
    by_id = {t["id"]: t for t in res["tracks"]}
    assert "error" not in by_id["t_auto"] and by_id["t_auto"]["mode"] == "binned"
    assert by_id["t_auto"]["effective_binsize"] >= 1
    assert len(by_id["t_auto"]["values"]) == len(by_id["t_auto"]["starts"]) == len(by_id["t_auto"]["ends"]) > 0
    assert "error" not in by_id["t_1bp"] and by_id["t_1bp"]["mode"] == "binned"
    assert by_id["t_1bp"]["effective_binsize"] == 1
    assert len(by_id["t_1bp"]["values"]) == 10_000
    assert "error" not in by_id["t_native"] and by_id["t_native"]["mode"] == "sparse_native"
    n_pts = len(by_id["t_native"]["values"])
    assert len(by_id["t_native"]["starts"]) == n_pts and len(by_id["t_native"]["ends"]) == n_pts
    assert "error" not in by_id["t_expr"] and by_id["t_expr"]["effective_binsize"] == 20
    assert len(by_id["t_expr"]["values"]) == 500
    assert all(v is None or v >= 0.0 for v in by_id["t_expr"]["values"])
    assert "error" not in by_id["t_nan0"] and len(by_id["t_nan0"]["values"]) == 500
    assert None not in by_id["t_nan0"]["values"]
    assert isinstance(by_id["t_bad"].get("error"), str) and len(by_id["t_bad"]["error"]) > 0


def test_zoom_clamp(client, sparse_t):
    res = _signals(
        client,
        [{"id": "t_c", "kind": "track", "track": sparse_t, "binsize": 1, "func": "sum"}],
        start=3_000_000,
        end=4_000_000,
    ).json()
    tc = res["tracks"][0]
    assert tc["clamped"] is True and tc["effective_binsize"] >= 40


def test_stale_viewport_request_skipped(client, dense_t):
    tracks = [{"id": "t", "kind": "track", "track": dense_t, "binsize": "auto"}]
    hdr = {"X-View-Client": "pytest-client"}
    assert _signals(client, tracks, headers={**hdr, "X-View-Seq": "10"}).status_code == 200
    # An older sequence number from the same client is superseded -> 409.
    assert _signals(client, tracks, headers={**hdr, "X-View-Seq": "9"}).status_code == 409
    # Other clients and header-less requests are unaffected.
    assert _signals(client, tracks, headers={"X-View-Client": "other", "X-View-Seq": "1"}).status_code == 200
    assert _signals(client, tracks).status_code == 200


def test_untrusted_host_rejected(client):
    assert client.get("/api/meta", headers={"Host": "evil.example"}).status_code == 400
    assert client.get("/api/meta", headers={"Host": "localhost:8765"}).status_code == 200


def test_vtracks(client, dense_t):
    r = client.post("/api/vtracks", json={"name": "test_flank_sum", "src": dense_t, "func": "sum", "sshift": -500, "eshift": 500})
    assert r.status_code == 200, r.text
    vt_sig = _signals(client, [{"id": "t_vt", "kind": "expr", "expr": "test_flank_sum", "binsize": 100}]).json()
    assert "error" not in vt_sig["tracks"][0] and len(vt_sig["tracks"][0]["values"]) == 100
    assert client.delete("/api/vtracks/test_flank_sum").status_code == 200

    r = client.post(
        "/api/vtracks",
        json={"name": "cg_frac_250bp", "src": None, "func": "kmer.frac", "kmer": "CG", "strand": 1, "sshift": -250, "eshift": 250},
    )
    assert r.status_code == 200, r.text
    km = _signals(client, [{"id": "t_km", "kind": "expr", "expr": "cg_frac_250bp", "binsize": 100}], end=3_675_000, width_px=1000).json()
    assert "error" not in km["tracks"][0] and km["tracks"][0]["max"] > 0
    assert client.delete("/api/vtracks/cg_frac_250bp").status_code == 200


def test_search(client, gene):
    symbol = gene["geneName"]
    sr_gene = client.get("/api/search", params={"q": symbol}).json()
    assert any(r["type"] == "gene" and r["label"].lower() == symbol.lower() for r in sr_gene["results"])
    sr_loc = client.get("/api/search", params={"q": "chr1:3,670,000-3,680,000"}).json()
    assert sr_loc["results"][0]["type"] == "locus" and sr_loc["results"][0]["start"] == 3_670_000


def test_quantile_and_screen(client, dense_t, side_chrom):
    import math

    qr = client.post("/api/quantile", json={"expr": dense_t, "percentile": 0.99, "chrom": side_chrom})
    assert qr.status_code == 200, qr.text
    q_res = qr.json()
    assert q_res["percentile"] == 0.99 and q_res["value"] is not None
    assert math.isfinite(float(q_res["value"]))

    r = client.post(
        "/api/screen",
        json={"expr": f"{dense_t} > {q_res['value']}", "chrom": side_chrom, "iterator": 20, "max_regions": 50, "rank_track": dense_t},
    )
    assert r.status_code == 200, r.text
    data = r.json()
    assert data["total"] >= len(data["regions"]) > 0
    assert len(data["regions"]) <= 50
    assert data["ranked"] is True
    for reg in data["regions"]:
        assert reg["chrom"] == side_chrom and reg["start"] < reg["end"]
    scores = [x["score"] for x in data["regions"] if x.get("score") is not None]
    assert len(scores) == len(data["regions"])
    assert scores == sorted(scores, reverse=True)


def test_screen_uses_session_vtracks(client, dense_t, side_chrom):
    """gscreen runs in the worker process, which must see session virtual tracks."""
    assert client.post("/api/vtracks", json={"name": "scr_vt", "src": dense_t, "func": "max"}).status_code == 200
    try:
        r = client.post("/api/screen", json={"expr": "scr_vt > 0.5", "chrom": side_chrom, "iterator": 1000, "max_regions": 5})
        assert r.status_code == 200, r.text
        data = r.json()
        assert isinstance(data["regions"], list)
        assert data["total"] >= len(data["regions"])
        assert len(data["regions"]) <= 5
        for reg in data["regions"]:
            assert reg["chrom"] == side_chrom and reg["start"] < reg["end"]
    finally:
        client.delete("/api/vtracks/scr_vt")
    r = client.post("/api/screen", json={"expr": "scr_vt > 0.5", "chrom": side_chrom, "iterator": 1000, "max_regions": 5})
    assert r.status_code == 400  # removed from the worker too


def test_heavy_jobs_fall_back_in_process(client, dense_t, side_chrom, monkeypatch):
    """If the worker process cannot be used, quantile/screen run in-process without resetting main vtracks."""
    import pymisha as pm

    eng = client.app.state.engine
    assert client.post("/api/vtracks", json={"name": "fb_keep_vt", "src": dense_t, "func": "max"}).status_code == 200
    try:
        def broken_pool():
            raise PermissionError("semaphores disabled")

        monkeypatch.setattr(eng, "_get_pool", broken_pool)
        r = client.post("/api/quantile", json={"expr": "fb_keep_vt", "percentile": 0.5, "chrom": side_chrom})
        assert r.status_code == 200 and r.json()["value"] is not None
        assert "fb_keep_vt" in (pm.gvtrack_ls() or [])
    finally:
        client.delete("/api/vtracks/fb_keep_vt")


def test_heavy_job_errors_are_not_retried(client, monkeypatch):
    """An OSError raised by the job itself must propagate once, not trigger a
    worker restart and an in-process rerun."""
    from concurrent.futures import Future

    eng = client.app.state.engine
    submits = []

    class FakePool:
        def submit(self, fn, *args):
            submits.append(fn)
            fut = Future()
            fut.set_exception(FileNotFoundError("track file missing"))
            return fut

        def shutdown(self, **_kw):
            pass

    def in_process_run(*_a, **_kw):
        raise AssertionError("job must not be rerun in-process")

    monkeypatch.setattr(eng, "_get_pool", lambda: FakePool())
    monkeypatch.setattr(eng, "_discard_pool", lambda: submits.append("discard"))
    with pytest.raises(FileNotFoundError):
        eng._run_heavy(in_process_run)
    assert submits == [in_process_run]


def test_pssms(client, ebox_pos):
    pssms = client.get("/api/pssms").json()["pssms"]
    assert len(pssms) >= 8 and any(p["id"] == "CTCF" for p in pssms)

    p_add = client.post("/api/pssms", json={"fmt": "iupac", "content": "CACGTG", "name": "MYC_Ebox", "prior": 0.01})
    assert p_add.status_code == 200, p_add.text
    myc_id = p_add.json()["created"][0]["id"]

    # A custom motif must never overwrite a builtin one with the same id.
    clash = client.post("/api/pssms", json={"fmt": "iupac", "content": "ACGTAC", "name": "CTCF"}).json()
    clash_id = clash["created"][0]["id"]
    assert clash_id != "CTCF"
    ctcf = next(p for p in clash["pssms"] if p["id"] == "CTCF")
    assert ctcf["source"] == "builtin" and ctcf["length"] == 19

    hits = client.get(
        "/api/pssm/hits",
        params={"pssm_id": "Ebox_CAGCTG", "chrom": "chr1", "start": ebox_pos - 2_000, "end": ebox_pos + 3_000, "rel_thresh": 0.85},
    ).json()
    assert hits["mode"] == "hits" and hits["total"] >= 1
    assert all(h["strand"] in (1, -1) and len(h["seq"]) == 6 for h in hits["hits"])

    dens = client.get(
        "/api/pssm/hits",
        params={"pssm_id": "Ebox_CAGCTG", "chrom": "chr1", "start": ebox_pos - 500_000, "end": ebox_pos + 500_000, "rel_thresh": 0.90},
    ).json()
    assert dens["mode"] == "density" and len(dens["counts"]) > 10

    pwm_start = ebox_pos // 100 * 100 - 500  # bin-aligned window around the site
    pwm = _signals(
        client,
        [
            {"id": "pwm_20", "kind": "pwm", "pssm_id": "CTCF", "func": "pwm.max", "strand_mode": "bidirect", "binsize": 20},
            {"id": "pwm_1bp", "kind": "pwm", "pssm_id": "Ebox_CAGCTG", "func": "pwm.max", "strand_mode": "fwd", "binsize": 1},
            {"id": "pwm_cnt", "kind": "pwm", "pssm_id": "Ebox_CAGCTG", "func": "pwm.count", "strand_mode": "bidirect", "rel_thresh": 0.85, "binsize": 50},
        ],
        chrom="chr1",
        start=pwm_start,
        end=pwm_start + 1_000,
    ).json()
    by_id = {t["id"]: t for t in pwm["tracks"]}
    assert "error" not in by_id["pwm_20"] and len(by_id["pwm_20"]["values"]) == 50
    assert "error" not in by_id["pwm_1bp"] and len(by_id["pwm_1bp"]["values"]) == 1_000
    assert "error" not in by_id["pwm_cnt"] and len(by_id["pwm_cnt"]["values"]) == 20

    for pid in (myc_id, clash_id):
        assert client.delete(f"/api/pssms/{pid}").status_code == 200


def test_native_fallback_vtracks_do_not_accumulate(client, sparse_t):
    import pymisha as pm

    first_ids = [{"id": f"round1_{i}", "kind": "track", "track": sparse_t, "binsize": "native"} for i in range(3)]
    second_ids = [{"id": f"round2_{i}", "kind": "track", "track": sparse_t, "binsize": "native"} for i in range(3)]
    r1 = _signals(client, first_ids, start=3_000_000, end=3_400_000)
    assert r1.status_code == 200, r1.text
    for tr in r1.json()["tracks"]:
        assert "error" not in tr
    fb_after_1 = {v for v in (pm.gvtrack_ls() or []) if str(v).startswith("_mb_fb_")}

    r2 = _signals(client, second_ids, start=3_000_000, end=3_400_000)
    assert r2.status_code == 200, r2.text
    for tr in r2.json()["tracks"]:
        assert "error" not in tr
    fb_after_2 = {v for v in (pm.gvtrack_ls() or []) if str(v).startswith("_mb_fb_")}

    assert fb_after_1.issubset({"_mb_fb_0", "_mb_fb_1", "_mb_fb_2"})
    assert fb_after_2 == fb_after_1
    assert len(fb_after_2) <= 3


def test_reload(client, meta, gene):
    after = client.post("/api/reload").json()
    assert after["has_genes"] is True and len(after["chromosomes"]) == len(meta["chromosomes"])
    # Gene search index is rebuilt after reload.
    sr = client.get("/api/search", params={"q": gene["geneName"]}).json()
    assert any(r["type"] == "gene" for r in sr["results"])


if __name__ == "__main__":
    raise SystemExit(pytest.main([__file__, "-v"]))
