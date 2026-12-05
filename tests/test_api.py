"""End-to-end API verification against the connected Misha DB."""

from __future__ import annotations

from pathlib import Path

from fastapi.testclient import TestClient

from misha_browser.server import create_app


DB_PATH = Path(__file__).resolve().parent.parent / "db"


def run_all() -> None:
    app = create_app(DB_PATH)
    client = TestClient(app)

    # 1. Static frontend assets
    for path in ["/", "/static/styles.css", "/static/renderer.js", "/static/app.js"]:
        r = client.get(path)
        assert r.status_code == 200, f"GET {path} failed: {r.status_code}"
        assert len(r.text) > 100
    print("[PASS] Static frontend assets served")

    # 2. Metadata
    meta = client.get("/api/meta").json()
    assert meta["genome"] == "mm10"
    assert len(meta["tracks"]) > 0
    assert meta["has_cytoband"] is True
    assert meta["has_genes"] is True
    dense_t = next(t["name"] for t in meta["tracks"] if t["type"] == "dense")
    sparse_t = next(t["name"] for t in meta["tracks"] if t["type"] == "sparse")
    print(f"[PASS] /api/meta: {meta['genome']}, {len(meta['tracks'])} tracks, {len(meta['intervals'])} interval sets")

    # 3. Cytobands
    cyto = client.get("/api/cytobands", params={"chrom": "chr1"}).json()
    assert cyto["size"] > 100_000_000
    assert len(cyto["bands"]) > 10
    print(f"[PASS] /api/cytobands: chr1 has {len(cyto['bands'])} bands")

    # 4. Reference DNA sequence (100bp + 10kb FASTA + >50kb guard)
    seq = client.get("/api/sequence", params={"chrom": "chr1", "start": 3_671_450, "end": 3_671_550}).json()
    assert seq["too_wide"] is False
    assert len(seq["sequence"]) == 100
    seq_10k = client.get("/api/sequence", params={"chrom": "chr1", "start": 3_670_000, "end": 3_680_000}).json()
    assert seq_10k["too_wide"] is False and len(seq_10k["sequence"]) == 10_000
    seq_wide = client.get("/api/sequence", params={"chrom": "chr1", "start": 3_600_000, "end": 3_700_000}).json()
    assert seq_wide["too_wide"] is True
    print(f"[PASS] /api/sequence: 100bp='{seq['sequence'][:20]}...', 10kb FASTA + 50kb wide guard OK")

    # 5. Composite Gene Models
    genes = client.get("/api/genes", params={"chrom": "chr1", "start": 3_150_000, "end": 3_700_000}).json()
    assert genes["total"] >= 1
    assert any(g["geneName"] == "Xkr4" for g in genes["genes"])
    print(f"[PASS] /api/genes: {genes['total']} genes in window (includes Xkr4)")

    # 6. Interval set (items + density modes)
    iv_small = client.get("/api/intervals", params={"name": "cres", "chrom": "chr1", "start": 3_600_000, "end": 3_700_000}).json()
    assert iv_small["mode"] == "items" and iv_small["total"] > 0
    iv_wide = client.get("/api/intervals", params={"name": "cres", "chrom": "chr1", "start": 0, "end": 195_000_000}).json()
    assert iv_wide["mode"] == "density" and iv_wide["total"] > 3_000
    print(f"[PASS] /api/intervals: cres items={iv_small['total']}, whole-chr1 density={iv_wide['total']}")

    # 7. Batched signal extraction (auto, 1bp, native sparse, live expr, zoom-clamp, error isolation)
    sig_req = {
        "chrom": "chr1",
        "start": 3_670_000,
        "end": 3_680_000,
        "width_px": 1200,
        "tracks": [
            {"id": "t_auto", "kind": "track", "track": dense_t, "binsize": "auto", "func": "avg"},
            {"id": "t_1bp", "kind": "track", "track": sparse_t, "binsize": 1, "func": "sum"},
            {"id": "t_native", "kind": "track", "track": sparse_t, "binsize": "native", "func": "sum"},
            {"id": "t_expr", "kind": "expr", "expr": f"np.log2(np.where(np.isnan({dense_t}), 0, {dense_t}) + 1)", "binsize": 20},
            {"id": "t_bad", "kind": "expr", "expr": "nonexistent_track_xyz + 1", "binsize": 20},
        ],
    }
    sig_res = client.post("/api/signals", json=sig_req).json()
    by_id = {t["id"]: t for t in sig_res["tracks"]}
    assert "error" not in by_id["t_auto"] and len(by_id["t_auto"]["values"]) > 0
    assert "error" not in by_id["t_1bp"] and by_id["t_1bp"]["effective_binsize"] == 1 and len(by_id["t_1bp"]["values"]) == 10_000
    assert "error" not in by_id["t_native"] and by_id["t_native"]["mode"] == "sparse_native"
    assert "error" not in by_id["t_expr"] and by_id["t_expr"]["effective_binsize"] == 20
    assert "error" in by_id["t_bad"]
    print("[PASS] /api/signals: auto, 1bp (10k bins), sparse_native, live expr, and error isolation OK")

    # 8. Zoom clamp safeguard when 1bp requested on 1Mb span
    clamp_res = client.post(
        "/api/signals",
        json={
            "chrom": "chr1",
            "start": 3_000_000,
            "end": 4_000_000,
            "width_px": 1200,
            "tracks": [{"id": "t_c", "kind": "track", "track": sparse_t, "binsize": 1, "func": "sum"}],
        },
    ).json()
    tc = clamp_res["tracks"][0]
    assert tc["clamped"] is True and tc["effective_binsize"] >= 40
    print(f"[PASS] /api/signals zoom guard: 1bp on 1Mb clamped to {tc['effective_binsize']}bp")

    # 9. Virtual track lifecycle + plotting
    vt_create = client.post(
        "/api/vtracks",
        json={"name": "test_flank_sum", "src": dense_t, "func": "sum", "sshift": -500, "eshift": 500},
    )
    assert vt_create.status_code == 200, vt_create.text
    vt_sig = client.post(
        "/api/signals",
        json={
            "chrom": "chr1",
            "start": 3_670_000,
            "end": 3_680_000,
            "width_px": 1200,
            "tracks": [{"id": "t_vt", "kind": "expr", "expr": "test_flank_sum", "binsize": 100}],
        },
    ).json()
    assert "error" not in vt_sig["tracks"][0] and len(vt_sig["tracks"][0]["values"]) == 100
    vt_del = client.delete("/api/vtracks/test_flank_sum")
    assert vt_del.status_code == 200

    # Sequence k-mer vtrack (src=None, kmer="CG", strand=1, +-250bp)
    vt_kmer = client.post(
        "/api/vtracks",
        json={"name": "cg_frac_250bp", "src": None, "func": "kmer.frac", "kmer": "CG", "strand": 1, "sshift": -250, "eshift": 250},
    )
    assert vt_kmer.status_code == 200, vt_kmer.text
    km_sig = client.post(
        "/api/signals",
        json={
            "chrom": "chr1",
            "start": 3_670_000,
            "end": 3_675_000,
            "width_px": 1000,
            "tracks": [{"id": "t_km", "kind": "expr", "expr": "cg_frac_250bp", "binsize": 100}],
        },
    ).json()
    assert "error" not in km_sig["tracks"][0] and km_sig["tracks"][0]["max"] > 0
    assert client.delete("/api/vtracks/cg_frac_250bp").status_code == 200
    print("[PASS] /api/vtracks: signal + kmer.frac create -> query -> delete OK")

    # 10. Gene & locus search
    sr_gene = client.get("/api/search", params={"q": "Hand1"}).json()
    assert any(r["type"] == "gene" and r["label"].lower() == "hand1" for r in sr_gene["results"])
    sr_loc = client.get("/api/search", params={"q": "chr1:3,670,000-3,680,000"}).json()
    assert sr_loc["results"][0]["type"] == "locus" and sr_loc["results"][0]["start"] == 3_670_000
    print(f"[PASS] /api/search: Hand1 -> {sr_gene['results'][0]['chrom']}:{sr_gene['results'][0]['start']}-{sr_gene['results'][0]['end']}")

    # 11. Quantile helper (percentiles=0.99)
    q_res = client.post(
        "/api/quantile",
        json={"expr": dense_t, "percentile": 0.99, "chrom": "chr19"},
    ).json()
    assert q_res["percentile"] == 0.99
    print(f"[PASS] /api/quantile: chr19 99th %ile = {q_res['value']}")

    # 12. PSSM library, IUPAC + JASPAR import, oriented hits + density, and PWM score tracks (1bp & 20bp)
    pssms = client.get("/api/pssms").json()["pssms"]
    assert len(pssms) >= 8 and any(p["id"] == "CTCF" for p in pssms)

    # Create IUPAC motif
    p_add = client.post(
        "/api/pssms",
        json={"fmt": "iupac", "content": "CACGTG", "name": "MYC_Ebox", "prior": 0.01},
    )
    assert p_add.status_code == 200, p_add.text
    myc_id = p_add.json()["created"][0]["id"]

    # Oriented motif hits (zoomed in)
    hits_res = client.get(
        "/api/pssm/hits",
        params={"pssm_id": "Ebox_CAGCTG", "chrom": "chr11", "start": 57_826_700, "end": 57_831_700, "rel_thresh": 0.85},
    ).json()
    assert hits_res["mode"] == "hits" and hits_res["total"] >= 1
    assert all(h["strand"] in (1, -1) and len(h["seq"]) == 6 for h in hits_res["hits"])

    # Zoomed-out pwm.count density mode (> 250 kb)
    dens_res = client.get(
        "/api/pssm/hits",
        params={"pssm_id": "Ebox_CAGCTG", "chrom": "chr11", "start": 57_000_000, "end": 58_000_000, "rel_thresh": 0.90},
    ).json()
    assert dens_res["mode"] == "density" and len(dens_res["counts"]) > 10

    # Continuous PWM score tracks via /api/signals (both 20bp vtrack & fast 1bp gseq_pwm path)
    pwm_sig = client.post(
        "/api/signals",
        json={
            "chrom": "chr11",
            "start": 57_828_000,
            "end": 57_829_000,
            "width_px": 1200,
            "tracks": [
                {"id": "pwm_20", "kind": "pwm", "pssm_id": "CTCF", "func": "pwm.max", "strand_mode": "bidirect", "binsize": 20},
                {"id": "pwm_1bp", "kind": "pwm", "pssm_id": "Ebox_CAGCTG", "func": "pwm.max", "strand_mode": "fwd", "binsize": 1},
                {"id": "pwm_cnt", "kind": "pwm", "pssm_id": "Ebox_CAGCTG", "func": "pwm.count", "strand_mode": "bidirect", "rel_thresh": 0.85, "binsize": 50},
            ],
        },
    ).json()
    p_by_id = {t["id"]: t for t in pwm_sig["tracks"]}
    assert "error" not in p_by_id["pwm_20"] and len(p_by_id["pwm_20"]["values"]) == 50
    assert "error" not in p_by_id["pwm_1bp"] and len(p_by_id["pwm_1bp"]["values"]) == 1_000
    assert "error" not in p_by_id["pwm_cnt"] and len(p_by_id["pwm_cnt"]["values"]) == 20

    # Cleanup custom motif
    p_del = client.delete(f"/api/pssms/{myc_id}")
    assert p_del.status_code == 200
    print(f"[PASS] /api/pssms & /api/pssm/hits: {hits_res['total']} oriented E-box hits, density + 1bp/20bp PWM scores OK")

    # 13. Live gscreen peak navigator (with C++ max-signal ranking)
    scr_res = client.post(
        "/api/screen",
        json={
            "expr": f"{dense_t} > {q_res['value']}",
            "chrom": "chr19",
            "iterator": 20,
            "max_regions": 50,
            "rank_track": dense_t,
        },
    )
    assert scr_res.status_code == 200, scr_res.text
    scr_data = scr_res.json()
    assert scr_data["total"] > 0 and len(scr_data["regions"]) > 0
    scores_list = [r["score"] for r in scr_data["regions"] if r.get("score") is not None]
    assert scores_list == sorted(scores_list, reverse=True), "Screened peaks should be ranked descending by max score"
    print(f"[PASS] /api/screen: chr19 found {scr_data['total']} peaks, top max={scores_list[0]}")


if __name__ == "__main__":
    run_all()
    print("\nALL TESTS PASSED")
