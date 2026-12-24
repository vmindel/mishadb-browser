"""End-to-end backend & frontend tests for 2D Hi-C tracks (Misha 2D + AlphaGenome contact_maps)."""

from __future__ import annotations

import asyncio
import json
import shutil
import subprocess
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import pymisha as pm
import pytest

from misha_browser.server import create_app

STATIC_DIR = Path(__file__).resolve().parent.parent / "misha_browser" / "static"


def _make_mini_ag_with_hic() -> Any:
    import torch
    import torch.nn as nn

    class _Mini1DHead(nn.Module):
        def __init__(self, num_tracks: int, resolutions: tuple[int, ...], offset: float = 0.0):
            super().__init__()
            self.num_tracks = num_tracks
            self.resolutions = sorted(resolutions)
            self.offset = offset

        def forward(self, emb_dict, organism_index, return_scaled=False, channels_last=True):
            out = {}
            for res in self.resolutions:
                if res not in emb_dict:
                    continue
                emb = emb_dict[res]
                B, _, S = emb.shape
                y = emb[:, 0:1, :].float().expand(B, self.num_tracks, S) + self.offset
                out[res] = y.transpose(1, 2) if channels_last else y
            return out

    class _MiniContactHead(nn.Module):
        def __init__(self, num_tracks: int = 4) -> None:
            super().__init__()
            self.num_tracks = num_tracks

        def forward(self, pair_embeddings, organism_index, channels_last=True):
            B, S1, S2, _ = pair_embeddings.shape
            base = pair_embeddings[..., 0].float()
            ch = torch.arange(self.num_tracks, device=pair_embeddings.device, dtype=torch.float32).view(1, 1, 1, -1) * 0.2
            out = base.unsqueeze(-1).expand(B, S1, S2, self.num_tracks) + ch
            return out.permute(0, 3, 1, 2).contiguous() if not channels_last else out

    class _MiniAGWithHic(nn.Module):
        def __init__(self) -> None:
            super().__init__()
            self.p = nn.Parameter(torch.zeros(1))
            self.heads = nn.ModuleDict({"dnase": _Mini1DHead(2, (1, 128), 1.0)})
            self.splice_sites_classification_head = None
            self.splice_sites_usage_head = None
            self.contact_maps_head = _MiniContactHead(num_tracks=4)

        def encode(self, dna_sequence, organism_index, *, resolutions=None, channels_last=True):
            B, S, _ = dna_sequence.shape
            need_1bp = resolutions is None or 1 in resolutions
            a = dna_sequence[:, :, 0]
            t = dna_sequence[:, :, 3]
            e1 = torch.stack([a, t], dim=1)
            e128 = e1.view(B, 2, S // 128, 128).mean(dim=-1)
            s_pair = S // 2048
            a_2k = a.view(B, s_pair, 2048).mean(dim=-1)
            pair_mat = 0.5 * (a_2k.unsqueeze(2) + a_2k.unsqueeze(1)) + 2.0 * (a_2k.unsqueeze(2) * a_2k.unsqueeze(1))
            epair = pair_mat.unsqueeze(-1).expand(B, s_pair, s_pair, 8).contiguous()
            out = {
                "embeddings_128bp": e128.transpose(1, 2) if channels_last else e128,
                "embeddings_pair": epair,
            }
            if need_1bp:
                out["embeddings_1bp"] = e1.transpose(1, 2) if channels_last else e1
            return out

    return _MiniAGWithHic()


def _build_2d_db(db_dir: Path) -> Path:
    fa = db_dir.parent / "test_hic.fa"
    # 65,536 bp chr1: first 32,768 bp T, second 32,768 bp A
    fa.write_text(">chr1\n" + ("T" * 32768) + ("A" * 32768) + "\n", encoding="utf-8")
    pm.gdb_create(str(db_dir), str(fa))
    pm.CONFIG["multitasking"] = False
    pm.gsetroot(str(db_dir))

    # 1. Symmetric rectangles Hi-C track (10 kb bins across 0..50 kb) with strong loop at (1, 3)
    s1, e1, s2, e2, vals = [], [], [], [], []
    for i in range(5):
        for j in range(5):
            if i == j:
                v = 5.0
            elif (i, j) in ((1, 3), (3, 1)):
                v = 20.0
            elif abs(i - j) == 2:
                v = 1.0
            else:
                v = 2.0
            s1.append(i * 10000)
            e1.append((i + 1) * 10000)
            s2.append(j * 10000)
            e2.append((j + 1) * 10000)
            vals.append(v)
    rects = pm.gintervals_2d(["chr1"] * len(s1), s1, e1, ["chr1"] * len(s2), s2, e2)
    pm.gtrack_2d_create("hic.sym", "Synthetic symmetric Hi-C", rects, vals)

    # 2. One-sided 1x1 sparse contacts (one in upper triangle, one only in lower triangle)
    pts = pm.gintervals_2d(
        ["chr1", "chr1"],
        [1000, 35000],
        [1001, 35001],
        ["chr1", "chr1"],
        [25000, 5000],
        [25001, 5001],
    )
    pm.gtrack_2d_create("hic.onesided", "One-sided 2D contacts", pts, [7.0, 11.0])
    return db_dir


def _write_meta(path: Path) -> Path:
    rows = [
        {"track_index": 0, "track_name": "EFO:1 DNase", "output_type": "dnase", "organism": "mouse", "strand": ".", "biosample_name": "ES-E14", "assay_title": "DNase-seq"},
        {"track_index": 0, "track_name": "4dn:4DNFI1", "output_type": "contact_maps", "organism": "mouse", "strand": ".", "biosample_name": "mESC", "assay_title": "Micro-C"},
        {"track_index": 1, "track_name": "4dn:4DNFI2", "output_type": "contact_maps", "organism": "mouse", "strand": ".", "biosample_name": "46C", "assay_title": "in situ Hi-C"},
        {"track_index": 2, "track_name": "Padding", "output_type": "contact_maps", "organism": "mouse", "strand": "."},
    ]
    pd.DataFrame(rows).to_csv(path, sep="\t", index=False)
    return path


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
    payload = json.loads(b"".join(chunks).decode("utf-8")) if chunks else {}
    return status_code, payload


def _tri_get(tri: list[float | None], n: int, i: int, j: int) -> float | None:
    if i > j:
        i, j = j, i
    idx = i * n - (i * (i - 1)) // 2 + (j - i)
    return tri[idx]


def test_misha_2d_hic_api(tmp_path: Path) -> None:
    db_dir = _build_2d_db(tmp_path / "db")
    app = create_app(db_path=db_dir)

    async def run() -> None:
        # 1. /api/meta exposes native Misha 2D tracks in tracks_2d (and not in 1D tracks)
        st, meta = await _req(app, "GET", "/api/meta")
        assert st == 200
        names_2d = {t["name"] for t in meta["tracks_2d"]}
        assert {"hic.sym", "hic.onesided"}.issubset(names_2d)
        assert all(t["name"] not in names_2d for t in meta["tracks"])

        # 2. Query Misha 2D symmetric track (raw avg + O/E normalization) and one-sided points track
        st, res = await _req(
            app,
            "POST",
            "/api/hic",
            body_json={
                "chrom": "chr1",
                "start": 0,
                "end": 50000,
                "tracks": [
                    {"id": "raw", "kind": "misha_2d", "track": "hic.sym", "binsize": 10000, "func": "avg", "norm": "none"},
                    {"id": "oe", "kind": "misha_2d", "track": "hic.sym", "binsize": 10000, "func": "avg", "norm": "oe"},
                    {"id": "pts", "kind": "misha_2d", "track": "hic.onesided", "binsize": 10000, "func": "sum", "norm": "none"},
                ],
            },
        )
        assert st == 200
        raw_t, oe_t, pts_t = res["tracks"]
        assert "error" not in raw_t and raw_t["n_bins"] == 5 and raw_t["bin_size"] == 10000
        assert _tri_get(raw_t["tri_values"], 5, 0, 0) == pytest.approx(5.0)
        assert _tri_get(raw_t["tri_values"], 5, 1, 3) == pytest.approx(20.0)
        assert _tri_get(raw_t["tri_values"], 5, 0, 2) == pytest.approx(1.0)

        # Under O/E, loop (1, 3) (20 vs diagonal mean ~7.33) is strongly positive; (0, 2) (1 vs 7.33) is negative!
        assert oe_t["is_symmetric_norm"] is True
        assert _tri_get(oe_t["tri_values"], 5, 1, 3) > 1.0
        assert _tri_get(oe_t["tri_values"], 5, 0, 2) < -1.0

        # One-sided track: both (1k, 25k) -> bin (0, 2) and lower-triangle (35k, 5k) -> bin (0, 3) appear in upper tri!
        assert "error" not in pts_t
        assert _tri_get(pts_t["tri_values"], 5, 0, 2) == pytest.approx(7.0)
        assert _tri_get(pts_t["tri_values"], 5, 0, 3) == pytest.approx(11.0)

        # Temporary Hi-C vtrack must be cleaned up after the query
        assert "_mb_hic_tmp" not in (pm.gvtrack_ls() or [])
        assert "__mb_hic_tmp__" not in (pm.gvtrack_ls() or [])

    try:
        asyncio.run(run())
    finally:
        app.state.engine.shutdown()


def test_alphagenome_hic_api(tmp_path: Path) -> None:
    pytest.importorskip("torch")
    AlphaGenomeRunner = pytest.importorskip("pymisha_nn.alphagenome").AlphaGenomeRunner

    db_dir = _build_2d_db(tmp_path / "db")
    meta_p = _write_meta(tmp_path / "meta_mouse.tsv")
    runner = AlphaGenomeRunner(
        _make_mini_ag_with_hic(),
        organism="mouse",
        in_window=8192,
        out_span=4096,
        resolution=1,
        metadata_path=meta_p,
        device="cpu",
        amp_dtype=None,
    )
    app = create_app(db_path=db_dir, initial_models={"ag_m": runner})

    async def run() -> None:
        # 1. /api/meta exposes AlphaGenome hic_heads
        st, meta = await _req(app, "GET", "/api/meta")
        assert st == 200
        m0 = meta["models"][0]
        assert m0["supports_hic"] is True
        assert m0["hic_bin_size"] == 2048
        hic_head_names = [h["name"] for h in m0["hic_heads"]]
        assert hic_head_names == ["contact_maps:mean", "contact_maps:0", "contact_maps:1"]

        # 2. Query AlphaGenome predicted Hi-C + covering-window cache reuse
        st, ag1 = await _req(
            app,
            "POST",
            "/api/hic",
            body_json={
                "chrom": "chr1",
                "start": 28672,
                "end": 36864,
                "tracks": [
                    {"id": "ag_c0", "kind": "model_hic", "model_alias": "ag_m", "head": "contact_maps:0"},
                    {"id": "ag_mean", "kind": "model_hic", "model_alias": "ag_m", "head": "contact_maps:mean"},
                ],
            },
        )
        assert st == 200
        c0, cm = ag1["tracks"]
        assert "error" not in c0 and c0["predicted"] is True and c0["bin_size"] == 2048
        assert c0["n_bins"] == 4
        # Left side (T-rich) < Right side (A-rich)
        assert _tri_get(c0["tri_values"], 4, 3, 3) > _tri_get(c0["tri_values"], 4, 0, 0) + 1.0
        # Mean across ch0 & ch1 (offset 0.0 & 0.2) == ch0 + 0.1
        assert _tri_get(cm["tri_values"], 4, 3, 3) == pytest.approx(_tri_get(c0["tri_values"], 4, 3, 3) + 0.1, abs=1e-4)
        fwd_after = ag1["model_stats"]["ag_m"]["n_forward_passes"]
        assert fwd_after == 1  # Both heads shared the exact same pair embedding!

        # Zooming inside the already-cached window costs 0 extra forward passes!
        st, ag2 = await _req(
            app,
            "POST",
            "/api/hic",
            body_json={
                "chrom": "chr1",
                "start": 30000,
                "end": 34000,
                "tracks": [{"id": "ag_c0", "kind": "model_hic", "model_alias": "ag_m", "head": "contact_maps:0"}],
            },
        )
        assert st == 200
        assert ag2["model_stats"]["ag_m"]["n_forward_passes"] == fwd_after

        # 3. In-silico edit + Δ Hi-C (Edited - WT)
        st, ed_res = await _req(
            app,
            "POST",
            "/api/edits",
            body_json={
                "name": "implant_A_2k",
                "anchor": "center",
                "ops": [{"op": "implant", "chrom": "chr1", "start": 28672, "end": 30720, "seq": "A" * 2048}],
            },
        )
        assert st == 200
        eid = ed_res["edit"]["id"]
        st, diff_res = await _req(
            app,
            "POST",
            "/api/hic",
            body_json={
                "chrom": "chr1",
                "start": 28672,
                "end": 36864,
                "tracks": [
                    {
                        "id": "ag_diff",
                        "kind": "model_hic",
                        "model_alias": "ag_m",
                        "head": "contact_maps:0",
                        "edit_id": eid,
                        "diff_mode": True,
                    }
                ],
            },
        )
        assert st == 200
        dt = diff_res["tracks"][0]
        assert "error" not in dt and dt["is_diff"] is True
        # Bin 0 changed from all-T to all-A -> self-contact (0, 0) rises strongly, distant (3, 3) unchanged (0.0)
        assert _tri_get(dt["tri_values"], 4, 0, 0) > 1.0
        assert _tri_get(dt["tri_values"], 4, 3, 3) == pytest.approx(0.0, abs=1e-4)

        # 4. Cache clear succeeds cleanly
        st, clr = await _req(app, "POST", "/api/models/cache/clear", body_json={"reset_stats": True})
        assert st == 200 and clr["cleared"] is True

    try:
        asyncio.run(run())
    finally:
        app.state.engine.shutdown()


def test_hic_renderer_hit_test_and_ui_persistence() -> None:
    html = (STATIC_DIR / "index.html").read_text(encoding="utf-8")
    css = (STATIC_DIR / "styles.css").read_text(encoding="utf-8")
    for tok in (
        'id="hic-tracks-section"',
        'id="hic-track-list"',
        'id="count-hic-tracks"',
        'id="ed-plot-hic-wrap"',
        'id="ed-plot-hic"',
        'id="ed-hic-head"',
    ):
        assert tok in html, f"Missing HTML token: {tok}"
    for tok in (".pill-2d", ".hic-track-list"):
        assert tok in css, f"Missing CSS token: {tok}"

    node = shutil.which("node")
    if not node:
        pytest.skip("node not installed")

    renderer_js = STATIC_DIR / "renderer.js"
    app_js = STATIC_DIR / "app.js"
    for f in (renderer_js, app_js):
        chk = subprocess.run([node, "--check", str(f)], capture_output=True, text=True)
        assert chk.returncode == 0, f"node --check failed on {f.name}: {chk.stderr}"

    harness = r"""
const fs = require("fs");
const vm = require("vm");
const assert = require("assert");

const rendererSrc = fs.readFileSync(process.argv[1], "utf8");
const appSrc = fs.readFileSync(process.argv[2], "utf8");

function makeCanvas(w, h) {
  const ops = [];
  const ctx = {
    font: "", fillStyle: "", strokeStyle: "", lineWidth: 1, textBaseline: "", textAlign: "",
    imageSmoothingEnabled: true,
    setTransform() {},
    fillRect(x, y, rw, rh) { ops.push({ op: "fillRect", x, y, rw, rh, fillStyle: this.fillStyle }); },
    strokeRect() {},
    beginPath() {},
    moveTo(x, y) { ops.push({ op: "moveTo", x, y, strokeStyle: this.strokeStyle }); },
    lineTo(x, y) { ops.push({ op: "lineTo", x, y, strokeStyle: this.strokeStyle }); },
    quadraticCurveTo(cx, cy, x, y) { ops.push({ op: "quadraticCurveTo", cx, cy, x, y, strokeStyle: this.strokeStyle }); },
    rect() {},
    clip() {},
    arc() {},
    fill() {},
    stroke() { ops.push({ op: "stroke", strokeStyle: this.strokeStyle }); },
    setLineDash() {},
    save() {},
    restore() {},
    measureText(s) { return { width: String(s).length * 6 }; },
    fillText(t, x, y) { ops.push({ op: "fillText", t: String(t), x, y }); },
    createImageData(iw, ih) { return { width: iw, height: ih, data: new Uint8ClampedArray(iw * ih * 4) }; },
    putImageData(img) { ops.push({ op: "putImageData", nonZeroAlpha: img.data.filter((_, i) => i % 4 === 3 && img.data[i] > 0).length }); },
    drawImage() { ops.push({ op: "drawImage" }); },
  };
  return {
    width: w, height: h, ops,
    getBoundingClientRect() { return { width: w, height: h }; },
    getContext() { return ctx; },
  };
}

const sandbox = {
  window: { devicePixelRatio: 1 },
  document: {
    createElement(tag) {
      if (tag === "canvas") return makeCanvas(200, 100);
      return {};
    },
  },
  Math, Number, String, Array, Object, Set, Map, Float64Array, Int32Array, Uint8Array, Uint8ClampedArray,
  parseInt, parseFloat, isNaN, isFinite,
};
vm.createContext(sandbox);
vm.runInContext(rendererSrc, sandbox);
const R = sandbox.window.MishaRenderer;

// 5x5 upper triangle over 0..50,000 bp (10 kb bins), loop at (1, 3) = 20.0
const tri = [
  5, 2, 1, 2, 2,
     5, 2, 20, 2,
        5, 2, 1,
           5, 2,
              5,
];
const hicData = {
  n_bins: 5,
  bin_size: 10000,
  grid_start: 0,
  grid_end: 50000,
  tri_values: tri,
  min: 1,
  max: 20,
  p95: 18,
  p98: 20,
  abs_p98: 20,
  max_abs: 20,
  count: 15,
  is_diff: false,
  predicted: false,
};

// 1. Render upright & inverted & diff & arcs & triangle+arcs
for (const cfg of [
  { orientation: "upright", colormap: "fall", scaleMode: "p98", displayMode: "triangle" },
  { orientation: "inverted", colormap: "fall", scaleMode: "p98", displayMode: "triangle" },
  { orientation: "upright", colormap: "bwr", scaleMode: "p98", transform: "log1p", displayMode: "triangle" },
]) {
  const c = makeCanvas(500, 160);
  R.drawHicTrack(c, 0, 50000, cfg, hicData, "dark", 250, 90, null, {});
  assert.ok(c.ops.some((o) => o.op === "drawImage"), "Hi-C triangle track must rasterize ImageData");
}

// 1b. Arcs-only and Triangle+Arcs modes draw quadratic Bezier curves; loop (1, 3)=20 is top-ranked!
{
  const arcs = R.extractHicArcs(hicData, { arcTopK: 10, arcRank: "enriched" }, 0, 50000, 50000);
  assert.ok(arcs.length >= 1, "extractHicArcs must return arcs");
  const topArc = arcs[arcs.length - 1]; // sorted ascending so strongest paints last (on top)
  assert.equal(topArc.i, 1);
  assert.equal(topArc.j, 3);
  assert.equal(topArc.value, 20);

  const cArc = makeCanvas(500, 160);
  R.drawHicTrack(cArc, 0, 50000, { displayMode: "arcs", orientation: "upright", colormap: "fall" }, hicData, "dark", null, null, null, {});
  assert.ok(cArc.ops.some((o) => o.op === "quadraticCurveTo"), "arcs mode must draw Bezier curves");
  assert.ok(!cArc.ops.some((o) => o.op === "drawImage"), "arcs-only mode must not draw triangle ImageData");

  const cBoth = makeCanvas(500, 160);
  R.drawHicTrack(cBoth, 0, 50000, { displayMode: "both", orientation: "inverted", colormap: "fall" }, hicData, "dark", null, null, null, {});
  assert.ok(cBoth.ops.some((o) => o.op === "drawImage"), "both mode must draw triangle");
  assert.ok(cBoth.ops.some((o) => o.op === "quadraticCurveTo"), "both mode must overlay Bezier curves");

  // Arc hit-testing: apex of arc (1, 3) is at x=250, yUpright = 6 + (1 - 0.4)*148
  const yApexUp = 6 + (1 - 0.4) * 148;
  const hitArcUp = R.hitTestHic(hicData, { displayMode: "arcs", orientation: "upright" }, 250, yApexUp, 500, 160, 0, 50000);
  assert.ok(hitArcUp && hitArcUp.isArc, "arcs hitTestHic must detect arc apex (upright)");
  assert.equal(hitArcUp.i, 1);
  assert.equal(hitArcUp.j, 3);
  assert.equal(hitArcUp.value, 20);

  const yApexInv = 6 + 0.4 * 148;
  const hitArcInv = R.hitTestHic(hicData, { displayMode: "arcs", orientation: "inverted" }, 250, yApexInv, 500, 160, 0, 50000);
  assert.ok(hitArcInv && hitArcInv.isArc, "arcs hitTestHic must detect arc apex (inverted)");
  assert.equal(hitArcInv.i, 1);
  assert.equal(hitArcInv.j, 3);
}

// 2. Hit-test exact bin (1, 3) midpoint (bp1=15000, bp2=35000 -> mid=25000, dist=20000)
// In 500x160 canvas (HIC_PAD_TOP=6, HIC_PAD_BOT=6 -> plotH=148), span=50000, maxDist=50000:
// fracDist = 20000 / 50000 = 0.4; xPx = 250
const yUpright = 6 + (1 - 0.4) * 148;
const hitUp = R.hitTestHic(hicData, { orientation: "upright" }, 250, yUpright, 500, 160, 0, 50000);
assert.ok(hitUp, "upright hitTestHic must hit bin (1, 3)");
assert.equal(hitUp.i, 1);
assert.equal(hitUp.j, 3);
assert.equal(hitUp.value, 20);
assert.ok(Math.abs(hitUp.dist - 20000) <= 500);

const yInverted = 6 + 0.4 * 148;
const hitInv = R.hitTestHic(hicData, { orientation: "inverted" }, 250, yInverted, 500, 160, 0, 50000);
assert.ok(hitInv, "inverted hitTestHic must hit bin (1, 3)");
assert.equal(hitInv.i, 1);
assert.equal(hitInv.j, 3);
assert.equal(hitInv.value, 20);

// 3. drawAnchorGuides draws 2 vertical lines at bp1 and bp2
const cGuide = makeCanvas(500, 80);
R.drawAnchorGuides(cGuide, 0, 50000, { bp1: 15000, bp2: 35000 }, "dark");
const guideMoves = cGuide.ops.filter((o) => o.op === "moveTo");
assert.equal(guideMoves.length, 2);
assert.equal(Math.round(guideMoves[0].x), 151);
assert.equal(Math.round(guideMoves[1].x), 351);

// 4. Share URL encode/decode roundtrip preserves hic and model_hic tracks
function extractFn(src, name) {
  const re = new RegExp(`(?:async\\s+)?function\\s+${name}\\s*\\(`);
  const m = re.exec(src);
  if (!m) throw new Error(`Function not found: ${name}`);
  const parenStart = src.indexOf("(", m.index);
  let pDepth = 0, parenEnd = -1;
  for (let i = parenStart; i < src.length; i++) {
    if (src[i] === "(") pDepth++;
    else if (src[i] === ")") { pDepth--; if (pDepth === 0) { parenEnd = i; break; } }
  }
  const braceStart = src.indexOf("{", parenEnd);
  let depth = 0;
  for (let i = braceStart; i < src.length; i++) {
    if (src[i] === "{") depth++;
    else if (src[i] === "}") { depth--; if (depth === 0) return src.slice(m.index, i + 1); }
  }
  throw new Error(`Unclosed function: ${name}`);
}

const shareCode = [
  "const MAX_DECOMPRESSED_BYTES = 4 * 1024 * 1024;",
  extractFn(appSrc, "bytesToBase64Url"),
  extractFn(appSrc, "base64UrlToBytes"),
  extractFn(appSrc, "compactTrackForUrl"),
  extractFn(appSrc, "encodeShareState"),
  extractFn(appSrc, "decodeShareState"),
].join("\n\n");

(async () => {
  const ctx = {
    state: {
      meta: { genome: "hg38", vtracks: [], seq_edits: [], pssms: [] },
      trackGroups: { g1: { id: "g1", label: "3D Panel", color: "#f97316", collapsed: false, sharedScale: false } },
      tracks: [
        {
          id: "h1", kind: "hic", track: "hic.sym", label: "Exp Hi-C", groupId: "g1",
          binsize: 10000, func: "sum", norm: "oe", colormap: "bwr", orientation: "upright",
          maxDist: 500000, transform: "none", scaleMode: "p95", contrast: 1.5, height: 190,
        },
        {
          id: "h2", kind: "model_hic", modelAlias: "ag_human", head: "contact_maps:0",
          editId: "ed1", diffMode: true, label: "Delta Hi-C", groupId: "g1",
          colormap: "bwr", displayMode: "arcs", arcTopK: 120, arcRank: "raw",
          orientation: "inverted", maxDist: 500000, scaleMode: "p98", contrast: 1.25, height: 180,
        },
      ],
    },
    collectActiveModelVtracks: () => [],
    CompressionStream, DecompressionStream, TextEncoder, TextDecoder, Uint8Array,
    JSON, Array, Object, Set, Number, Math, String, Boolean, Promise, atob, btoa,
  };
  vm.createContext(ctx);
  vm.runInContext(shareCode, ctx);

  const tok = await ctx.encodeShareState();
  const dec = await ctx.decodeShareState(tok);
  assert.ok(dec && dec.tracks.length === 2);
  assert.equal(dec.tracks[0].kind, "hic");
  assert.equal(dec.tracks[0].norm, "oe");
  assert.equal(dec.tracks[0].maxDist, 500000);
  assert.equal(dec.tracks[0].groupId, "g1");
  assert.equal(dec.tracks[1].kind, "model_hic");
  assert.equal(dec.tracks[1].diffMode, true);
  assert.equal(dec.tracks[1].displayMode, "arcs");
  assert.equal(dec.tracks[1].arcTopK, 120);
  assert.equal(dec.tracks[1].arcRank, "raw");
  assert.equal(dec.tracks[1].orientation, "inverted");
  assert.equal(dec.tracks[1].editId, "ed1");
  console.log("HIC_FRONTEND_TESTS_OK");
})().catch((err) => {
  console.error(err);
  process.exit(1);
});
"""
    res = subprocess.run([node, "-e", harness, str(renderer_js), str(app_js)], capture_output=True, text=True, timeout=30)
    assert res.returncode == 0, f"Hi-C frontend tests failed:\nSTDOUT:\n{res.stdout}\nSTDERR:\n{res.stderr}"
    assert "HIC_FRONTEND_TESTS_OK" in res.stdout
