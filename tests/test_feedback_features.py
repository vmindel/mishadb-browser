"""Synthetic-DB tests for bug fixes, gzip middleware, heatmaps, and misha.browser YAML interop.

These tests build a tiny temporary pymisha DB on the fly (no external DB required) and
reproduce:
- chrom_sizes.txt listing bare chroms (1, X) while seq/chr*.seq normalizes to chr1, chrX
- UCSC knownGene exon columns (kgID, geneSymbol)
- GZipMiddleware response compression
- Batched multi-track heatmap queries (kind="heatmap")
- tanaylab/misha.browser YAML export, import, round-trip, and --config startup
"""

from __future__ import annotations

import asyncio
import gzip
import json
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import pymisha as pm
import yaml

from misha_browser.cli import parse_args
from misha_browser.engine import MishaEngine
from misha_browser.server import create_app
from misha_browser.yaml_interop import (
    export_misha_browser_yaml,
    import_misha_browser_yaml,
    py_expr_to_r,
    r_color_to_hex,
    r_expr_to_py,
    resolve_yaml_misha_root,
)


def _build_synthetic_db(db_dir: Path, n_metacells: int = 15) -> Path:
    """Create a real pymisha DB with bare chrom_sizes (1, X) + chr*.seq + knownGene exons."""
    (db_dir / "tracks").mkdir(parents=True, exist_ok=True)
    (db_dir / "seq").mkdir(parents=True, exist_ok=True)

    # Bare names in chrom_sizes.txt, chr-prefixed .seq files -> reproduces main lab DB mismatch
    (db_dir / "chrom_sizes.txt").write_text("1\t20000\nX\t10000\n", encoding="utf-8")
    (db_dir / "seq" / "chr1.seq").write_bytes(b"ACGT" * 5000)
    (db_dir / "seq" / "chrX.seq").write_bytes(b"TGCA" * 2500)
    (db_dir / "genome_info.yaml").write_text("name: synth_mm10\n", encoding="utf-8")

    pm.CONFIG["multitasking"] = False
    pm.gsetroot(str(db_dir))

    # Create dense metacell tracks on chr1 (bin size 100 bp)
    starts = np.arange(0, 20000, 100, dtype=np.int64)
    ends = starts + 100
    ivs = pd.DataFrame({"chrom": ["chr1"] * len(starts), "start": starts, "end": ends})
    for i in range(1, n_metacells + 1):
        vals = np.zeros(len(starts), dtype=np.float64)
        peak_bin = 20 + i * 5
        vals[peak_bin : peak_bin + 4] = float(i * 2.5)
        pm.gtrack_create_dense(
            f"gast.atac.mc_{i}",
            f"Metacell {i} ATAC",
            ivs,
            vals,
            100,
            0.0,
        )

    # Create one sparse track
    sp_ivs = pd.DataFrame(
        {
            "chrom": ["chr1", "chr1", "chr1"],
            "start": [1000, 1050, 2500],
            "end": [1001, 1051, 2501],
        }
    )
    pm.gtrack_create_sparse("assay.cuts", "Sparse cuts", sp_ivs, np.array([3.0, 7.0, 2.0]))

    # Create UCSC knownGene-style exons set (kgID + geneSymbol, NOT name/geneName)
    exons_df = pd.DataFrame(
        {
            "chrom": ["chr1", "chr1", "chr1", "chr1", "chr1", "chrX"],
            "start": [1000, 1400, 1000, 5000, 5600, 2000],
            "end": [1200, 1800, 1200, 5200, 6000, 2400],
            "strand": [1, 1, 1, -1, -1, 1],
            "kgID": [
                "uc001aaa.1",
                "uc001aaa.1",
                "uc001aaa.2",
                "uc001bbb.1",
                "uc001bbb.1",
                "uc009xxx.1",
            ],
            "geneSymbol": ["Sox2", "Sox2", "Sox2", "Oct4", "Oct4", "Xist"],
        }
    )
    pm.gintervals_save(exons_df, "intervs.global.exon")

    tss_df = pd.DataFrame(
        {
            "chrom": ["chr1", "chr1", "chrX"],
            "start": [1000, 6000, 2000],
            "end": [1001, 6001, 2001],
            "strand": [1, -1, 1],
            "geneSymbol": ["Sox2", "Oct4", "Xist"],
        }
    )
    pm.gintervals_save(tss_df, "intervs.global.tss")

    return db_dir


async def _asgi_request(
    app: Any,
    method: str,
    path: str,
    *,
    query_string: str = "",
    body: bytes = b"",
    headers: list[tuple[bytes, bytes]] | None = None,
) -> tuple[int, dict[str, str], bytes]:
    """Minimal dependency-free ASGI caller (works without httpx)."""
    req_headers = [
        (b"host", b"127.0.0.1"),
    ]
    if headers:
        req_headers.extend(headers)

    scope = {
        "type": "http",
        "asgi": {"version": "3.0"},
        "http_version": "1.1",
        "method": method.upper(),
        "scheme": "http",
        "path": path,
        "raw_path": path.encode("ascii"),
        "query_string": query_string.encode("ascii"),
        "headers": req_headers,
        "client": ("127.0.0.1", 12345),
        "server": ("127.0.0.1", 8765),
    }

    sent = False

    async def receive():
        nonlocal sent
        if not sent:
            sent = True
            return {"type": "http.request", "body": body, "more_body": False}
        return {"type": "http.disconnect"}

    status = 500
    resp_headers: dict[str, str] = {}
    chunks: list[bytes] = []

    async def send(msg):
        nonlocal status
        if msg["type"] == "http.response.start":
            status = msg["status"]
            for k, v in msg.get("headers", []):
                resp_headers[k.decode("latin1").lower()] = v.decode("latin1")
        elif msg["type"] == "http.response.body":
            chunks.append(msg.get("body", b""))

    await app(scope, receive, send)
    return status, resp_headers, b"".join(chunks)


def test_chrom_normalization_and_knowngene_exons(tmp_path: Path):
    db_dir = _build_synthetic_db(tmp_path / "db")

    # Confirm raw gdb_info has bare chrom names ("1", "X") while engine normalizes to "chr1", "chrX"
    raw_chroms = pm.gdb_info()["chromosomes"]["chrom"].tolist()
    assert raw_chroms == ["1", "X"]

    eng = MishaEngine(db_dir)
    try:
        assert [c["chrom"] for c in eng.chromosomes] == ["chr1", "chrX"]
        assert eng.resolve_chrom("1") == "chr1"
        assert eng.resolve_chrom("chr1") == "chr1"
        assert eng.resolve_chrom("X") == "chrX"

        # Gene models from UCSC knownGene (kgID, geneSymbol) must NOT collapse into 1 nameless gene
        collapsed = eng.query_genes("chr1", 0, 10000, collapse_isoforms=True)
        assert [g["geneName"] for g in collapsed["genes"]] == ["Sox2", "Oct4"]
        assert len(collapsed["genes"][0]["exons"]) == 2
        assert collapsed["genes"][0]["name"] == "uc001aaa.1"
        assert len(collapsed["genes"][1]["exons"]) == 2

        all_iso = eng.query_genes("chr1", 0, 10000, collapse_isoforms=False)
        assert len(all_iso["genes"]) == 3  # 2 Sox2 isoforms + 1 Oct4 isoform

        # Bare chrom queries also resolve cleanly
        assert len(eng.query_genes("1", 0, 10000)["genes"]) == 2

        # Gene search must succeed (never 500) and find Sox2 & Xist
        hits = eng.search_genes("sox")
        assert any(h["type"] == "gene" and h["label"] == "Sox2" and h["chrom"] == "chr1" for h in hits)
        hits_x = eng.search_genes("Xist")
        assert any(h["label"] == "Xist" and h["chrom"] == "chrX" for h in hits_x)

        # Locus parsing handles both bare and chr-prefixed inputs
        assert eng.parse_locus("1:100-500")["chrom"] == "chr1"
        assert eng.parse_locus("chr1:100-500")["chrom"] == "chr1"
    finally:
        eng.shutdown()


def test_nameless_exons_do_not_collapse(tmp_path: Path):
    db_dir = _build_synthetic_db(tmp_path / "db", n_metacells=2)
    # Overwrite exons with a minimal set lacking both geneName/geneSymbol and name/kgID
    bare_exons = pd.DataFrame(
        {
            "chrom": ["chr1", "chr1"],
            "start": [1000, 9000],
            "end": [1200, 9200],
            "strand": [1, 1],
        }
    )
    pm.gintervals_save(bare_exons, "exons")

    eng = MishaEngine(db_dir)
    try:
        res = eng.query_genes("chr1", 0, 15000, collapse_isoforms=True)
        assert len(res["genes"]) == 2
        assert res["genes"][0]["end"] == 1200
        assert res["genes"][1]["start"] == 9000
    finally:
        eng.shutdown()


def test_gzip_middleware_and_heatmap_api(tmp_path: Path):
    db_dir = _build_synthetic_db(tmp_path / "db", n_metacells=15)
    app = create_app(db_dir)
    try:
        # 1. /api/meta should be gzip-compressed when client accepts gzip
        status, headers, raw_body = asyncio.run(
            _asgi_request(
                app,
                "GET",
                "/api/meta",
                headers=[(b"accept-encoding", b"gzip")],
            )
        )
        assert status == 200
        assert headers.get("content-encoding") == "gzip"
        meta = json.loads(gzip.decompress(raw_body).decode("utf-8"))
        assert meta["genome"] == "synth_mm10"
        assert [c["chrom"] for c in meta["chromosomes"]] == ["chr1", "chrX"]
        assert len(meta["tracks"]) >= 16

        # 2. /api/search must return 200 on bare chrom_sizes DB
        status_s, _, body_s = asyncio.run(_asgi_request(app, "GET", "/api/search", query_string="q=Sox2"))
        assert status_s == 200
        sres = json.loads(body_s.decode("utf-8"))
        assert any(r["label"] == "Sox2" for r in sres["results"])

        # 3. Heatmap query + sibling regular track in one /api/signals call
        mc_tracks = [f"gast.atac.mc_{i}" for i in range(1, 16)] + ["gast.atac.does_not_exist"]
        payload = json.dumps(
            {
                "chrom": "chr1",
                "start": 0,
                "end": 12000,
                "width_px": 1000,
                "tracks": [
                    {
                        "id": "hm_1",
                        "kind": "heatmap",
                        "tracks": mc_tracks,
                        "binsize": 100,
                        "func": "avg",
                    },
                    {
                        "id": "sig_1",
                        "kind": "track",
                        "track": "gast.atac.mc_1",
                        "binsize": 100,
                        "func": "avg",
                    },
                ],
            }
        ).encode("utf-8")

        status_h, _, body_h = asyncio.run(
            _asgi_request(
                app,
                "POST",
                "/api/signals",
                body=payload,
                headers=[(b"content-type", b"application/json")],
            )
        )
        assert status_h == 200
        resp = json.loads(body_h.decode("utf-8"))
        by_id = {t["id"]: t for t in resp["tracks"]}

        hm = by_id["hm_1"]
        assert hm["mode"] == "heatmap"
        assert hm["count"] == 15
        assert len(hm["rows"]) == 15
        assert hm["row_names"][0] == "mc_1"
        assert hm["row_tracks"][0] == "gast.atac.mc_1"
        assert "gast.atac.does_not_exist" in hm["row_errors"]
        assert len(hm["starts"]) == 120
        assert len(hm["rows"][0]) == 120
        assert hm["max"] >= 37.5
        assert hm["p98"] is not None

        sig = by_id["sig_1"]
        assert sig["mode"] == "binned"
        assert sig["track_type"] == "dense"
        assert sig["native_bin_size"] == 100
    finally:
        app.state.engine.shutdown()


def test_yaml_interop_roundtrip_and_silicus_style_import(tmp_path: Path):
    db_dir = _build_synthetic_db(tmp_path / "db", n_metacells=14)
    eng = MishaEngine(db_dir)
    try:
        # Verify dotted vtrack creation works
        vt = eng.create_vtrack("obs.mc1", src="gast.atac.mc_1", func="sum", sshift=-100, eshift=100)
        assert vt["name"] == "obs.mc1"

        session = {
            "version": 1,
            "genome": eng.genome_name,
            "db_path": eng.db_path,
            "locus": {"chrom": "chr1", "start": 1000, "end": 8000},
            "vtracks": [
                vt,
                {"name": "cg_frac", "src": None, "func": "kmer.frac", "kmer": "CG", "strand": 1, "sshift": -100, "eshift": 100},
            ],
            "tracks": [
                {"kind": "genes", "label": "Gene Models", "height": 80, "color": "#60a5fa"},
                {"kind": "interval", "intervalName": "intervs.global.tss", "label": "TSS", "height": 50, "color": "#14b8a6"},
                {
                    "kind": "track",
                    "track": "gast.atac.mc_1",
                    "label": "MC1",
                    "binsize": 100,
                    "func": "avg",
                    "style": "line",
                    "color": "#E41A1C",
                    "height": 90,
                    "scaleMode": "fixed",
                    "yMin": 0,
                    "yMax": 10,
                    "logScale": True,
                    "smoothWindow": 5,
                    "zscore": False,
                    "hlines": [{"y": 6, "color": "#000000", "linetype": "solid", "label": "Threshold"}],
                    "nanAsZero": False,
                    "sshift": 0,
                    "eshift": 0,
                },
                {
                    "kind": "expr",
                    "label": "Diff",
                    "expr": "np.log2(gast.atac.mc_1 + 1) - np.log2(gast.atac.mc_2 + 1)",
                    "binsize": 100,
                    "style": "area",
                    "color": "#377EB8",
                    "height": 90,
                    "scaleMode": "auto",
                },
                {
                    "kind": "heatmap",
                    "label": "ATAC Metacells",
                    "tracks": [f"gast.atac.mc_{i}" for i in range(1, 15)],
                    "binsize": 100,
                    "func": "avg",
                    "colormap": "magma",
                    "transform": "log2",
                    "scaleMode": "p98",
                    "height": 180,
                },
            ],
        }

        yaml_text = export_misha_browser_yaml(
            session,
            db_path=eng.db_path,
            genome=eng.genome_name,
            gene_sets={"exons": eng.exons_set, "tss": eng.tss_set, "label_field": "geneSymbol"},
        )

        # Ensure YAML 1.1 boolean key trap is avoided for R's yaml::read_yaml()
        assert '"y": 6.0' in yaml_text
        parsed = yaml.safe_load(yaml_text)
        assert parsed["profiles"]["local"]["misha_root"] == eng.db_path
        assert parsed["start"]["coords"] == {"chrom": "chr1", "start": 1000, "end": 8000}
        assert parsed["ui"]["smooth_window_default"] == 1
        assert len(parsed["panels"]) == 5
        # Smoothed panel carries explicit smooth_window; heatmap panel strips shared prefix for facet_by
        assert parsed["panels"][2]["smooth_window"] == 5
        assert parsed["panels"][4]["facet_by"] == "row"
        assert "grouping" in parsed["panels"][4]

        # Round-trip import back into mishadb-browser session
        reimp = import_misha_browser_yaml(yaml_text, eng)
        rsess = reimp["session"]
        assert rsess["locus"] == {"chrom": "chr1", "start": 1000, "end": 8000}
        kinds = [t["kind"] for t in rsess["tracks"]]
        assert kinds == ["genes", "interval", "track", "expr", "heatmap"]
        tr_sig = rsess["tracks"][2]
        assert tr_sig["smoothWindow"] == 5
        assert tr_sig["logScale"] is True
        assert tr_sig["scaleMode"] == "fixed"
        assert tr_sig["hlines"][0]["y"] == 6.0
        tr_hm = rsess["tracks"][4]
        assert tr_hm["colormap"] == "magma"
        assert tr_hm["transform"] == "log2"
        assert len(tr_hm["tracks"]) == 14

        # Import a silicus.yaml-style misha.browser config (start.gene, R colors, R exprs, vlines)
        silicus_yaml = f"""
profiles:
  local:
    misha_root: {eng.db_path}
start:
  gene: Sox2
  span_bp: 4000
plot:
  iterator: 100
  extraction_mode: fixed
colors:
  mc1: darkorange
  norm: "#00CED1"
  _default: grey50
vtracks:
  - name: norm.mc1
    src: gast.atac.mc_1
    func: sum
    sshift: -100
    eshift: 100
    expression: "pmax(norm.mc1, 0)"
  - name: missing.vt
    src: does.not.exist
    func: sum
panels:
  - name: genes
    type: annotation
    exon_source: intervs.global.exon
    color: navy
  - name: signal
    type: data
    tracks: [norm.mc1, gast.atac.mc_2]
    transforms:
      - type: smooth
        window: 8
      - type: zscore
    plot_type: histogram
    ylim: [0, 5]
    hlines:
      - "y": 2.5
        color: grey30
        label: "Mid"
      - stat: mean
        color: blue
vlines:
  - name: peaks
    source: file
    file: peaks.csv
"""
        sil = import_misha_browser_yaml(silicus_yaml, eng)
        assert sil["session"]["locus"]["chrom"] == "chr1"
        assert sil["session"]["locus"]["end"] - sil["session"]["locus"]["start"] == 4000
        assert any("missing.vt" in w for w in sil["warnings"])
        assert any("vlines" in w for w in sil["warnings"])
        expr_tr = next(t for t in sil["session"]["tracks"] if t["kind"] == "expr")
        assert expr_tr["expr"] == "np.maximum(norm.mc1, 0)"
        assert expr_tr["style"] == "bar"
        assert expr_tr["smoothWindow"] == 8
        assert expr_tr["zscore"] is True
        assert len(expr_tr["hlines"]) == 2

        # Verify CLI --config & resolve_yaml_misha_root + create_app(initial_config=...)
        cfg_file = tmp_path / "view.yaml"
        cfg_file.write_text(silicus_yaml, encoding="utf-8")
        assert resolve_yaml_misha_root(cfg_file) == eng.db_path
        args = parse_args(["--config", str(cfg_file), "--no-open"])
        assert args.config == str(cfg_file)
        assert args.db is None

        app = create_app(db_dir, initial_config=cfg_file)
        try:
            st, _, body = asyncio.run(_asgi_request(app, "GET", "/api/meta"))
            assert st == 200
            m = json.loads(body.decode("utf-8"))
            assert "initial_session" in m
            assert len(m["initial_session"]["tracks"]) == 3

            # Verify /api/config/export-yaml and /api/config/import-yaml HTTP endpoints
            st_e, _, body_e = asyncio.run(
                _asgi_request(
                    app,
                    "POST",
                    "/api/config/export-yaml",
                    body=json.dumps({"session": session}).encode("utf-8"),
                    headers=[(b"content-type", b"application/json")],
                )
            )
            assert st_e == 200
            exp_data = json.loads(body_e.decode("utf-8"))
            assert '"y": 6.0' in exp_data["yaml"]

            st_i, _, body_i = asyncio.run(
                _asgi_request(
                    app,
                    "POST",
                    "/api/config/import-yaml",
                    body=json.dumps({"yaml": exp_data["yaml"]}).encode("utf-8"),
                    headers=[(b"content-type", b"application/json")],
                )
            )
            assert st_i == 200
            imp_data = json.loads(body_i.decode("utf-8"))
            assert len(imp_data["session"]["tracks"]) == 5
        finally:
            app.state.engine.shutdown()
    finally:
        eng.shutdown()


def test_color_and_expression_helpers():
    assert r_color_to_hex("grey50") == "#808080"
    assert r_color_to_hex("darkorange") == "#ff8c00"
    assert r_color_to_hex("#123456") == "#123456"
    assert py_expr_to_r("np.log2(np.where(np.isnan(a), 0, a) + 1)") == "log2(ifelse(is.na(a), 0, a) + 1)"
    assert r_expr_to_py("pmax(log2(ifelse(is.na(a), 0, a) + 1), 0)") == "np.maximum(np.log2(np.where(np.isnan(a), 0, a) + 1), 0)"


def test_interval_colour_columns_described():
    """Interval sets report which columns the UI can colour by (categories vs numeric range)."""
    df = pd.DataFrame(
        {
            "chrom": ["chr1"] * 5,
            "start": [0, 10, 20, 30, 40],
            "end": [5, 15, 25, 35, 45],
            "class": ["pELS", "dELS", "PLS", "dELS", None],
            "strand": [1, -1, 1, 1, -1],
            "score": [0.5, np.inf, 2.0, np.nan, 9.0],
            "name": [f"peak_{i}" for i in range(5)],
            "empty": [None] * 5,
        }
    )
    cols = {c["name"]: c for c in MishaEngine._describe_interval_columns(df)}
    assert set(cols) == {"class", "strand", "score", "name"}
    assert cols["class"] == {"name": "class", "kind": "cat", "values": ["PLS", "dELS", "pELS"]}
    assert cols["strand"] == {"name": "strand", "kind": "cat", "values": ["-1", "1"]}
    assert cols["score"]["kind"] == "num"
    assert 0.5 <= cols["score"]["lo"] < cols["score"]["hi"] <= 9.0
    json.dumps(list(cols.values()), allow_nan=False)

    # Free-text id columns with many distinct values are not offered as categories
    many = pd.DataFrame({"start": range(100), "end": range(1, 101), "id": [f"id{i}" for i in range(100)]})
    assert MishaEngine._describe_interval_columns(many) == []
