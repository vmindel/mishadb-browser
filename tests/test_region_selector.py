"""Tests for the region selector (app.js): pixel/genome mapping, text parsing, region-scoped code, wiring.

The functions are extracted from app.js and run under node, as in test_pygt_snippet.
"""

import json
import shutil
import subprocess

import pytest

from test_pygt_snippet import APP_JS, HARNESS, INDEX_HTML, RENDERER_JS, STATIC

STYLES_CSS = STATIC / "styles.css"

REGION_FNS = r"""
const regionCtx = {};
vm.createContext(regionCtx);
vm.runInContext(
  ["regionFromPixels", "regionToPixels", "parseRegionText", "formatRegion"].map((n) => extractFn(appSrc, n)).join("\n\n"),
  regionCtx
);
const call = (expr) => vm.runInContext(expr, regionCtx);

// buildCodeForRegion runs against the same hand-built state as the snippet builders.
function buildForRegion(state, region, signalData, which = "buildPygtSnippet") {
  const ctx = { state, console };
  vm.createContext(ctx);
  vm.runInContext(
    [
      ...["CCRE_COLORS", "IV_CAT_PALETTE", "IV_AUTO_COLUMNS", "STAIN_COLORS_DARK", "STAIN_COLORS_LIGHT"]
        .map((n) => extractConst(rendererSrc, n)),
      ...["resolveIntervalColorBy", "intervalCategoryColor", "getThemePalette"].map((n) => extractFn(rendererSrc, n)),
      "var R = { resolveIntervalColorBy, intervalCategoryColor, getThemePalette };",
      extractConst(appSrc, "PYGT_HELPERS"),
      extractConst(appSrc, "PYGT_HELPER_ORDER"),
      extractConst(appSrc, "PYGT_CMAPS"),
      extractConst(appSrc, "PYGT_HIT_COLORS"),
      ...["sanitizeIdent", "pyCommentText", "isTrackInCollapsedGroup", "getActiveEditRanges", "collectActiveModelVtracks",
          "buildPymishaSnippet", "buildPygtSnippet", "buildCodeForRegion"].map((n) => extractFn(appSrc, n)),
    ].join("\n\n"),
    ctx
  );
  ctx.region = region;
  ctx.signalData = signalData;
  return vm.runInContext(`buildCodeForRegion(${which}, region, signalData)`, ctx);
}
"""


def _node(body: str):
    node = shutil.which("node")
    if not node:
        pytest.skip("node not installed")
    script = (
        HARNESS
        + REGION_FNS
        + "\nconst result = (() => {\n"
        + body
        + "\n})();\nPromise.resolve(result).then((r) => process.stdout.write(JSON.stringify(r === undefined ? null : r)));\n"
    )
    res = subprocess.run(
        [node, "-e", script, str(APP_JS), str(RENDERER_JS)], capture_output=True, text=True, timeout=30
    )
    assert res.returncode == 0, f"STDOUT:\n{res.stdout}\nSTDERR:\n{res.stderr}"
    return json.loads(res.stdout)


def test_dragged_pixels_become_whole_bases():
    out = _node(r"""
      return {
        // 1000 px showing 10 kb: 10 bp per pixel.
        plain: call("regionFromPixels(100, 250, 1000, 20000, 30000, 1e6)"),
        reversed: call("regionFromPixels(250, 100, 1000, 20000, 30000, 1e6)"),
        // Dragging past either canvas edge stops at the view edge.
        pastEdges: call("regionFromPixels(-40, 5000, 1000, 20000, 30000, 1e6)"),
        // Zoomed in to 20 bp, a 30 px drag inside one base still selects that base.
        oneBase: call("regionFromPixels(500, 530, 1000, 100, 120, 1e6)"),
        // The last base of the chromosome can be selected, and nothing beyond it.
        chromEnd: call("regionFromPixels(990, 1000, 1000, 900, 1000, 1000)"),
        zeroWidthAtEnd: call("regionFromPixels(1000, 1000, 1000, 900, 1000, 1000)"),
      };
    """)
    assert out["plain"] == {"start": 21000, "end": 22500}
    assert out["reversed"] == out["plain"]
    assert out["pastEdges"] == {"start": 20000, "end": 30000}
    assert out["oneBase"] == {"start": 110, "end": 111}
    assert out["chromEnd"] == {"start": 999, "end": 1000}
    assert out["zeroWidthAtEnd"] == {"start": 999, "end": 1000}


def test_region_follows_the_view():
    out = _node(r"""
      const r = { chrom: "chr1", start: 21000, end: 22500 };
      return {
        inView: call(`regionToPixels(${JSON.stringify(r)}, "chr1", 20000, 30000, 1000)`),
        // Panned so only the right half of the region is still on screen.
        clipped: call(`regionToPixels(${JSON.stringify(r)}, "chr1", 21750, 31750, 1000)`),
        offLeft: call(`regionToPixels(${JSON.stringify(r)}, "chr1", 22500, 32500, 1000)`),
        offRight: call(`regionToPixels(${JSON.stringify(r)}, "chr1", 11000, 21000, 1000)`),
        otherChrom: call(`regionToPixels(${JSON.stringify(r)}, "chr2", 20000, 30000, 1000)`),
        none: call(`regionToPixels(null, "chr1", 20000, 30000, 1000)`),
        // Zoomed far out the region is under a pixel wide; it is still drawn, 3 px wide, where it is.
        tiny: call(`regionToPixels(${JSON.stringify(r)}, "chr1", 0, 10000000, 1000)`),
      };
    """)
    assert out["inView"] == {"x0": 100, "x1": 250}
    assert out["clipped"] == {"x0": 0, "x1": 75}
    assert out["offLeft"] is None and out["offRight"] is None
    assert out["otherChrom"] is None and out["none"] is None
    assert out["tiny"]["x1"] - out["tiny"]["x0"] == pytest.approx(3)
    assert (out["tiny"]["x0"] + out["tiny"]["x1"]) / 2 == pytest.approx(2.175)


def test_pixel_round_trip_is_exact_at_base_resolution():
    # At 10 px per base the band must sit exactly on the bases that were selected.
    out = _node(r"""
      const r = call("regionFromPixels(203, 478, 1000, 5000, 5100, 1e6)");
      const px = call(`regionToPixels(${JSON.stringify({ chrom: "c", ...r })}, "c", 5000, 5100, 1000)`);
      return { r, px };
    """)
    assert out["r"] == {"start": 5020, "end": 5048}
    assert out["px"] == {"x0": 200, "x1": 480}


def test_region_text_parsing():
    out = _node(r"""
      const sizes = JSON.stringify({ chr1: 1000000, chrX: 5000 });
      const p = (t, d = "chr1") => call(`parseRegionText(${JSON.stringify(t)}, ${JSON.stringify(d)}, ${sizes})`);
      return {
        full: p("chr1:1,000-2,000"),
        spaces: p("  chrX : 10 - 20 "),
        bare: p("1000-2000", "chrX"),
        spaceSep: p("1000 2000"),
        dots: p("chr1:5..9"),
        formatted: call(`formatRegion({ chrom: "chr1", start: 1000, end: 2000 })`),
        bad: [
          p("chr1:2000-1000"),   // reversed
          p("chr1:1000-1000"),   // empty
          p("chrX:10-6000"),     // past the chromosome end
          p("chr9:1-10"),        // unknown chromosome
          p("chr1:abc-10"),
          p("Hand1"),
          p(""),
          p(null),
          p("chr1:10-20; rm -rf"),
        ],
      };
    """)
    assert out["full"] == {"chrom": "chr1", "start": 1000, "end": 2000}
    assert out["spaces"] == {"chrom": "chrX", "start": 10, "end": 20}
    assert out["bare"] == {"chrom": "chrX", "start": 1000, "end": 2000}
    assert out["spaceSep"] == {"chrom": "chr1", "start": 1000, "end": 2000}
    assert out["dots"] == {"chrom": "chr1", "start": 5, "end": 9}
    # What "Copy coordinates" gives parses back to the same region.
    assert out["formatted"] == "chr1:1000-2000"
    assert out["bad"] == [None] * 9


REGION_STATE = r"""
  const state = makeState();
  state.tracks = [
    { id: "a", kind: "track", track: "chip.k27ac", label: "K27ac", func: "avg", binsize: "auto", color: "#ff0000",
      height: 80, style: "area", scaleMode: "auto" },
    { id: "iv", kind: "interval", intervalName: "anno.cre", label: "CREs", color: "#f59e0b", height: 40, colorBy: "class" },
  ];
  state.data.signals = { a: { effective_binsize: 50 } };
  state.data.intervals = { "anno.cre": { mode: "items", columns: [{ name: "class", kind: "cat", values: ["PLS", "dELS"] }], items: [
    { start: 10500, end: 10800, class: "PLS" },
    { start: 21000, end: 21400, class: "dELS" },
  ] } };
  state.meta.seq_edits = [{ id: "e1", name: "KO", ops: [
    { op: "shuffle", chrom: "chr1", start: 12000, end: 12020 },
    { op: "shuffle", chrom: "chr1", start: 21100, end: 21120 },
  ] }];
"""


def test_code_for_region_uses_the_region_and_its_bin_size():
    out = _node(REGION_STATE + r"""
      const before = JSON.stringify(state);
      const region = { chrom: "chr1", start: 21000, end: 21500 };
      const code = buildForRegion(state, region, { a: { effective_binsize: 2 } });
      const plain = buildForRegion(state, region, { a: { effective_binsize: 2 } }, "buildPymishaSnippet");
      const noServer = buildForRegion(state, region, null);
      return { code, plain, noServer, restored: JSON.stringify(state) === before };
    """)
    code = out["code"]
    compile(code, "<region pygt>", "exec")
    compile(out["plain"], "<region pymisha>", "exec")
    assert 'region = pygt.Region("chr1", 21000, 21500)' in code
    assert 'vp = pm.gintervals("chr1", 21000, 21500)' in out["plain"]
    # The bin size is the one the server gives for the region, not the view's 50 bp.
    assert "iterator=2" in code and "iterator=50" not in code
    assert "iterator=2" in out["plain"]
    # Only what lies inside the region is carried over: one edit, one interval category.
    assert "pygt.highlight(axes, [(21100, 21120)]" in code and "12000" not in code
    assert '"dELS"' in code and '"PLS"' not in code
    assert code.rstrip().endswith('fig.savefig("chr1_21000_21500.png", dpi=200, bbox_inches="tight")')
    # Without a server answer the track's own bin size is used ("auto" falls back to 20).
    assert "iterator=20" in out["noServer"]
    # The live view is exactly as it was.
    assert out["restored"] is True


def test_code_for_region_restores_the_view_when_the_builder_throws():
    out = _node(REGION_STATE + r"""
      const before = JSON.stringify(state);
      const ctx = { state, console, region: { chrom: "chr1", start: 21000, end: 21500 } };
      vm.createContext(ctx);
      vm.runInContext(extractFn(appSrc, "buildCodeForRegion"), ctx);
      let message = null;
      try {
        vm.runInContext(`buildCodeForRegion(() => { throw new Error("boom " + state.start); }, region, null)`, ctx);
      } catch (err) {
        message = err.message;
      }
      return { message, restored: JSON.stringify(state) === before };
    """)
    assert out["message"] == "boom 21000"
    assert out["restored"] is True


def test_view_code_highlights_the_selected_region():
    out = _node(REGION_STATE + r"""
      state.region = { chrom: "chr1", start: 21000, end: 21500 };
      const inView = build(state);
      state.region = { chrom: "chr2", start: 21000, end: 21500 };
      const otherChrom = build(state);
      state.region = { chrom: "chr1", start: 40000, end: 41000 };
      const offView = build(state);
      state.region = null;
      const noRegion = build(state);
      return { inView, otherChrom, offView, noRegion };
    """)
    compile(out["inView"], "<view pygt>", "exec")
    line = 'pygt.highlight(axes, [(21000, 21500)], color="#0284c7")  # selected region'
    assert line in out["inView"]
    # It is the whole view that is plotted; the region is only marked.
    assert 'region = pygt.Region("chr1", 10000, 30000)' in out["inView"]
    assert out["inView"].index(line) < out["inView"].index("fig.savefig(")
    for key in ("otherChrom", "offView", "noRegion"):
        assert "# selected region" not in out[key]


def test_region_selector_is_wired():
    html = INDEX_HTML.read_text()
    app = APP_JS.read_text()
    css = STYLES_CSS.read_text()
    ids = [
        "btn-region", "region-popover", "region-input", "region-size", "act-region-zoom", "act-region-coords",
        "act-region-fasta", "act-region-code", "act-region-pygt", "act-region-mutate", "act-region-reselect",
        "act-region-clear",
    ]
    for elem_id in ids:
        assert html.count(f'id="{elem_id}"') == 1, elem_id
        assert f'getElementById("{elem_id}")' in app, elem_id
    # Every canvas draws the region through the one overlay path, and none still reads the raw drag.
    start = app.index("function redrawAll()")
    redraw = app[start : app.index("\n  }\n", start)]
    assert "const sel = currentSelectionPx();" in redraw
    assert "state.selection" not in redraw
    # Alt + drag and the armed button select; Shift + drag still box-zooms.
    assert 'dragMode = regionArmed || e.altKey ? "region" : e.shiftKey ? "select" : "pan";' in app
    # The menu actions reach the existing features.
    assert 'openModelModal("perturb", { chrom: r.chrom, start: r.start, end: r.end })' in app
    assert "copyFasta(state.region)" in app
    assert 'copyRegionCode(buildPygtSnippet, "pygenomic_tracks plot code")' in app
    assert 'copyRegionCode(buildPymishaSnippet, "pymisha Python snippet")' in app
    # The region query has its own client id, so it cannot cancel the view's queries (or be cancelled by them).
    assert '"X-View-Client": `${VIEW_CLIENT_ID}:region`' in app
    # A database switch drops the region; the menu closes with the other top menus.
    assert "state.region = null;\n    state.regionArmed = false;\n    syncRegionUi();" in app
    assert "el.addPopover, el.regionPopover]" in app
    assert ".region-popover {" in css and "body.region-armed .track-canvas-wrap" in css


def test_model_track_bin_sizes_match_the_server_plan_without_running_a_model():
    # engine_signals.py: auto bin = ceil(span / clamp(1.25 * width, 200, 2400)); model tracks never go below the
    # model's own bin; every track is held to <= 25,000 bins (heatmaps: width-many bins, <= 2,000).
    out = _node(r"""
      const state = {
        modelMap: { ag: { bin_size: 128 }, ch: { bin_size: 1 } },
        meta: { model_vtracks: [{ name: "ag_dnase", model_alias: "ag" }, { name: "ch_cuts", model_alias: "ch" }] },
      };
      const ctx = { state };
      vm.createContext(ctx);
      vm.runInContext(extractFn(appSrc, "modelTrackRegionBin"), ctx);
      const bin = (t, span, w = 1400) => { ctx.t = t; return vm.runInContext(`modelTrackRegionBin(t, ${span}, ${w})`, ctx); };
      return {
        chAuto20kb: bin({ kind: "model", modelAlias: "ch", binsize: "auto" }, 20000),       // ceil(20000 / 1750) = 12
        chAuto1kb: bin({ kind: "model", modelAlias: "ch", binsize: "auto" }, 1000),         // native 1
        agAuto20kb: bin({ kind: "model", modelAlias: "ag" }, 20000),                        // native 128 wins
        agAuto1Mb: bin({ kind: "model", modelAlias: "ag", binsize: "auto" }, 1000000),      // ceil(1e6 / 1750) = 572
        agNative: bin({ kind: "model", modelAlias: "ag", binsize: "native" }, 1000000),
        fixed: bin({ kind: "model", modelAlias: "ag", binsize: "50" }, 20000),
        fixedClamped: bin({ kind: "model", modelAlias: "ch", binsize: 1 }, 100000),         // ceil(1e5 / 25000) = 4
        narrowCanvas: bin({ kind: "model", modelAlias: "ch", binsize: "auto" }, 20000, 100), // width floor 300 -> 375 bins
        exprBoth: bin({ kind: "expr", expr: "ag_dnase - ch_cuts", binsize: "auto" }, 1000), // finest model: 1
        exprAg: bin({ kind: "expr", expr: "log2(ag_dnase + 1)", binsize: "auto" }, 1000),   // 128
        heatmap: bin({ kind: "heatmap", tracks: ["ag_dnase"], binsize: "auto" }, 20000),    // ceil(20000 / 1200) = 17
        heatmapWide: bin({ kind: "heatmap", tracks: ["ag_dnase"], binsize: 1 }, 20000),     // ceil(20000 / 2000) = 10
      };
    """)
    assert out == {
        "chAuto20kb": 12, "chAuto1kb": 1, "agAuto20kb": 128, "agAuto1Mb": 572, "agNative": 128, "fixed": 50,
        "fixedClamped": 4, "narrowCanvas": 54, "exprBoth": 1, "exprAg": 128, "heatmap": 17, "heatmapWide": 10,
    }


def test_region_fasta_is_exactly_the_region():
    # The server widens windows under 10 bp; the copied FASTA must still be the selected bases.
    out = _node(r"""
      const copied = [];
      const status = [];
      const urls = [];
      const ctx = {
        state: { chrom: "chr1", start: 100, end: 200, meta: { genome: "mm10" } },
        setStatus: (s) => status.push(s),
        copyTextToClipboard: async (text) => { copied.push(text); },
        apiJson: async (url) => {
          urls.push(url);
          const q = new URL(url, "http://x").searchParams;
          const s = Number(q.get("start")), e = Number(q.get("end"));
          const all = "ACGTACGTACGGTTAACCGGACGTACGTACGGTTAACCGG".repeat(10);
          // As clamp_region does: fewer than 10 bp becomes the 10 bp around the middle.
          const [ws, we] = e - s < 10 ? [Math.floor((s + e) / 2) - 5, Math.floor((s + e) / 2) + 5] : [s, e];
          return { chrom: q.get("chrom"), start: ws, end: we, sequence: all.slice(ws, we) };
        },
        encodeURIComponent, Number,
      };
      vm.createContext(ctx);
      vm.runInContext(extractFn(appSrc, "copyFasta").replace(/^function/, "async function"), ctx);
      const all = "ACGTACGTACGGTTAACCGGACGTACGTACGGTTAACCGG".repeat(10);
      return (async () => {
        await vm.runInContext(`copyFasta({ chrom: "chr1", start: 12, end: 16 })`, ctx);   // 4 bp region
        await vm.runInContext(`copyFasta({ chrom: "chr1", start: 20, end: 60 })`, ctx);   // 40 bp region
        await vm.runInContext(`copyFasta()`, ctx);                                        // the view
        await vm.runInContext(`copyFasta({ chrom: "chr1", start: 0, end: 60000 })`, ctx); // too wide
        return { copied, urls, status, want: [all.slice(12, 16), all.slice(20, 60), all.slice(100, 200)] };
      })();
    """)
    assert out is not None
    copied, want = out["copied"], out["want"]
    assert copied[0] == f">mm10|chr1:12-16\n{want[0]}\n"
    assert copied[1] == f">mm10|chr1:20-60\n{want[1]}\n"
    header, *lines = copied[2].strip().split("\n")
    assert header == ">mm10|chr1:100-200" and "".join(lines) == want[2] and len(lines[0]) == 80
    # The over-wide region is refused before any request is made.
    assert len(copied) == 3 and len(out["urls"]) == 3
    assert out["status"][-1] == "Select \u2264 50 kb to copy DNA FASTA"


def test_parse_region_text_resolves_chrom_aliases():
    out = _node(r"""
      const sChr = JSON.stringify({ chr1: 1000, chrX: 1000 });
      const sBare = JSON.stringify({ "1": 1000 });
      return {
        addChr: call(`parseRegionText("1:100-200", "chr1", ${sChr})`),
        stripChr: call(`parseRegionText("chr1:100-200", "1", ${sBare})`),
        caseChr: call(`parseRegionText("chrx:10-20", "chr1", ${sChr})`),
        caseAlias: call(`parseRegionText("x:10-20", "chr1", ${sChr})`),
        proto: call(`parseRegionText("toString:10-20", "chr1", ${sChr})`),
      };
    """)
    assert out["addChr"] == {"chrom": "chr1", "start": 100, "end": 200}
    assert out["stripChr"] == {"chrom": "1", "start": 100, "end": 200}
    assert out["caseChr"] == {"chrom": "chrX", "start": 10, "end": 20}
    assert out["caseAlias"] == {"chrom": "chrX", "start": 10, "end": 20}
    assert out["proto"] is None


def test_code_for_region_clears_cross_chrom_intervals_and_hic():
    out = _node(REGION_STATE + r"""
      state.tracks.push({ id: "h1", kind: "hic", track: "hic.mat", label: "Hi-C", binsize: 10000 });
      state.data.hic = { h1: { effective_binsize: 50000 } };
      const cross = buildForRegion(state, { chrom: "chr2", start: 100, end: 500 }, null);
      const outside = buildForRegion(state, { chrom: "chr1", start: 40000, end: 41000 }, null);
      const inside = buildForRegion(state, { chrom: "chr1", start: 21000, end: 21500 }, null);
      return { cross, outside, inside };
    """)
    for key in ("cross", "outside"):
        code = out[key]
        compile(code, f"<{key}>", "exec")
        assert '"PLS"' not in code and '"dELS"' not in code
        assert "iterator=[10000, 10000]" in code
        assert "50000" not in code
    compile(out["inside"], "<inside>", "exec")
    assert '"dELS"' in out["inside"] and '"PLS"' not in out["inside"]
    assert "iterator=[10000, 10000]" in out["inside"] and "50000" not in out["inside"]


def test_fetch_region_signals_skips_collapsed_and_preserves_model_hints():
    out = _node(r"""
      let sentBody = null;
      const state = makeState({
        trackGroups: { g: { id: "g", collapsed: true } },
        modelMap: { ch: { bin_size: 1 } },
        tracks: [
          { id: "d1", kind: "track", track: "chip.a", label: "A", binsize: "auto" },
          { id: "d_hid", kind: "track", track: "chip.hid", label: "H", binsize: "auto", groupId: "g" },
          { id: "m1", kind: "model", modelAlias: "ch", head: "delta", binsize: "auto" },
          { id: "m_hm", kind: "heatmap", tracks: ["ch_a", "ch_b"], binsize: "auto" },
        ],
      });
      state.data.signals = {
        m1: { values: [0.1, -0.5, 0.2] },
        m_hm: { row_names: ["Alpha", "Beta"] },
      };
      const ctx = {
        state,
        VIEW_CLIENT_ID: "vc",
        regionQuerySeq: 0,
        getCanvasWidth: () => 1000,
        isTrackInCollapsedGroup: (t) => Boolean(t && t.groupId && state.trackGroups[t.groupId]?.collapsed),
        isModelSignalTrack: (t) => t.id === "m1" || t.id === "m_hm",
        buildSignalTrackReq: (t) => ({ id: t.id, kind: t.kind }),
        apiJson: async (_url, opts) => {
          sentBody = JSON.parse(opts.body);
          return { tracks: [{ id: "d1", effective_binsize: 10 }] };
        },
      };
      vm.createContext(ctx);
      vm.runInContext(
        ["modelTrackRegionBin", "fetchRegionSignals"].map((n) => extractFn(appSrc, n)).join("\n\n"),
        ctx
      );
      return ctx.fetchRegionSignals({ chrom: "chr1", start: 1000, end: 2000 }).then((res) => ({ res, sentBody }));
    """)
    assert [t["id"] for t in out["sentBody"]["tracks"]] == ["d1"]
    assert "d_hid" not in out["res"]
    assert out["res"]["m_hm"]["row_names"] == ["Alpha", "Beta"]
    assert any(v < 0 for v in out["res"]["m1"]["values"])


def test_region_ui_guards_wiring():
    app = APP_JS.read_text(encoding="utf-8")
    assert "function showRegionMenu(anchor = null) {\n    if (!state.region) return;\n    syncRegionUi();" in app
    assert "if (state.activePopoverTrackId || (el.trackPopover && !el.trackPopover.classList.contains(\"hidden\"))) {" in app
    pop_close_idx = app.index("closeTrackPopover();\n          return;\n        }\n        // Esc typed into a form field")
    esc_clear_idx = app.index("setRegion(null);", pop_close_idx)
    assert pop_close_idx < esc_clear_idx
    assert 'wrap.addEventListener("dblclick", (e) => {\n      if (state.regionArmed) return;' in app
    assert 'window.addEventListener("blur", onBlur);' in app
    assert 'ok = document.execCommand("copy");' in app
