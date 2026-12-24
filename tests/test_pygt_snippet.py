"""Tests for the "Copy pygenomic_tracks plot code" export (buildPygtSnippet in app.js).

The builder is extracted from app.js and run under node against a hand-built browser state;
every generated script must also compile as Python.
"""

import json
import shutil
import subprocess
from pathlib import Path

import pytest

STATIC = Path(__file__).resolve().parent.parent / "misha_browser" / "static"
APP_JS = STATIC / "app.js"
RENDERER_JS = STATIC / "renderer.js"
INDEX_HTML = STATIC / "index.html"

HARNESS = r"""
const fs = require("fs");
const vm = require("vm");
const appSrc = fs.readFileSync(process.argv[1], "utf8");
const rendererSrc = fs.readFileSync(process.argv[2], "utf8");

function matchClose(src, open, openCh, closeCh) {
  let depth = 0;
  for (let i = open; i < src.length; i++) {
    if (src[i] === openCh) depth++;
    else if (src[i] === closeCh) { depth--; if (depth === 0) return i; }
  }
  throw new Error("unclosed " + openCh);
}
function extractFn(src, name) {
  const m = new RegExp(`(?:async\\s+)?function\\s+${name}\\s*\\(`).exec(src);
  if (!m) throw new Error(`Function not found: ${name}`);
  const parenEnd = matchClose(src, src.indexOf("(", m.index), "(", ")");
  const braceStart = src.indexOf("{", parenEnd);
  return src.slice(m.index, matchClose(src, braceStart, "{", "}") + 1);
}
function extractConst(src, name) {
  const m = new RegExp(`const\\s+${name}\\s*=\\s*`).exec(src);
  if (!m) throw new Error(`Const not found: ${name}`);
  const open = m.index + m[0].length;
  const ch = src[open];
  const end = matchClose(src, open, ch, ch === "{" ? "}" : "]");
  return `var ${name} = ${src.slice(open, end + 1)};`;
}

function makeState(extra = {}) {
  return Object.assign({
    chrom: "chr1", start: 10000, end: 30000, theme: "dark", showEditBands: true,
    meta: { genome: "mm10", db_path: "/db/mm10", datasets: [], vtracks: [], seq_edits: [], model_vtracks: [] },
    tracks: [], trackGroups: {}, pssmMap: {}, modelMap: {}, fragMap: {},
    data: { signals: {}, pssmHits: {}, intervals: {}, hic: {}, fragments: {} },
  }, extra);
}

function build(state, which = "buildPygtSnippet") {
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
          "buildPymishaSnippet", "buildPygtSnippet"].map((n) => extractFn(appSrc, n)),
    ].join("\n\n"),
    ctx
  );
  return vm.runInContext(`${which}()`, ctx);
}

const CTCF = { id: "CTCF", name: "CTCF (MA0139)", prior: 0.01, length: 3,
               matrix: [[0.1, 0.7, 0.1, 0.1], [0.25, 0.25, 0.25, 0.25], [0.05, 0.05, 0.85, 0.05]] };
"""


def _snippet(body: str) -> str:
    """Run `body` (JS that returns a state, or a string) and return the generated text."""
    node = shutil.which("node")
    if not node:
        pytest.skip("node not installed")
    script = HARNESS + "\nconst result = (() => {\n" + body + "\n})();\n" + (
        "process.stdout.write(JSON.stringify(typeof result === 'string' ? result : build(result)));\n"
    )
    res = subprocess.run(
        [node, "-e", script, str(APP_JS), str(RENDERER_JS)], capture_output=True, text=True, timeout=30
    )
    assert res.returncode == 0, f"STDOUT:\n{res.stdout}\nSTDERR:\n{res.stderr}"
    return json.loads(res.stdout)


def _compiles(code: str) -> str:
    compile(code, "<pygt snippet>", "exec")
    return code


def _plot_lines(code: str) -> list[str]:
    return [ln for ln in code.splitlines() if ln.startswith(("pygt.", "heatmap_rows(", "axes["))]


def test_signal_tracks_carry_display_settings():
    code = _compiles(_snippet(r"""
      const state = makeState();
      state.tracks = [
        { id: "a", kind: "track", track: "chip.k27ac", label: "K27ac", func: "avg", binsize: "auto", color: "#ff0000",
          height: 80, style: "area", scaleMode: "fixed", yMin: 0, yMax: 12.5, hlines: [{ y: 3 }, { y: "" }] },
        { id: "b", kind: "track", track: "chec.sparse", label: "ChEC", func: "sum", binsize: "1", color: "#00ff00",
          height: 160, style: "line", scaleMode: "auto", smoothWindow: 5, logScale: true, zscore: true },
        { id: "c", kind: "expr", expr: "chip.a - chip.b", label: "A minus B", color: "#0000ff", height: 40,
          style: "bar", scaleMode: "auto", logScale: true, hlines: [{ y: 7 }] },
      ];
      state.data.signals = { a: { effective_binsize: 50 }, b: { effective_binsize: 50 }, c: { effective_binsize: 50 } };
      return state;
    """))
    assert "import pygenomic_tracks as pygt" in code
    assert 'region = pygt.Region("chr1", 10000, 30000)' in code
    assert 'pm.gsetroot("/db/mm10")' in code
    # The sparse track's "sum" needs a helper virtual track, as in the pymisha snippet.
    assert 'pm.gvtrack_create("vt_ChEC_0", src="chec.sparse", func="sum")' in code
    assert 'colnames=["K27ac", "ChEC", "A_minus_B"]' in code
    assert "fig, axes = pygt.figure(region, heights=[1, 2, 0.5], width=10)" in code
    assert (
        'pygt.signal(df, axes[0], region, value="K27ac", color="#ff0000", ylim=(0, 12.5), label="K27ac")' in code
    )
    assert 'axes[0].axhline(3, color="0.5", linewidth=0.6, linestyle="--")' in code
    assert 'df["ChEC"] = browser_transform(df["ChEC"], smooth=5, log=True, zscore=True)' in code
    assert 'pygt.signal(df, axes[1], region, value="ChEC", color="#00ff00", fill=False, label="ChEC")' in code
    # Reference lines move with the log transform: sign(7) * log2(7 + 1) = 3.
    assert "axes[2].axhline(3, " in code
    assert "def browser_transform(" in code
    assert "def motif_hits(" not in code and "def heatmap_rows(" not in code
    assert code.index("def browser_transform(") < code.index("pm.gsetroot(") < code.index("pygt.figure(")
    assert code.rstrip().endswith('fig.savefig("chr1_10000_30000.png", dpi=200, bbox_inches="tight")')


def test_group_scale_tracks_share_ylim():
    code = _compiles(_snippet(r"""
      const state = makeState();
      const mk = (id, scaleMode) => ({ id, kind: "track", track: "t." + id, label: id, func: "avg", color: "#123456",
                                       height: 80, style: "area", scaleMode });
      state.tracks = [mk("a", "group:g1"), mk("b", "auto"), mk("c", "group:g1"), mk("d", "group:g2")];
      return state;
    """))
    assert "pygt.shared_ylim([axes[0], axes[2]])" in code
    # A group with a single visible member has nothing to share with.
    assert code.count("pygt.shared_ylim(") == 1


def test_pwm_score_and_hit_tracks():
    code = _compiles(_snippet(r"""
      const state = makeState({ pssmMap: { CTCF } });
      state.tracks = [
        { id: "p1", kind: "pwm", pssmId: "CTCF", label: "CTCF score", func: "pwm.max", strandMode: "bidirect",
          prior: 0.01, color: "#aa00aa", height: 78, style: "area", scaleMode: "auto" },
        { id: "p2", kind: "pwm", pssmId: "CTCF", label: "CTCF fwd", func: "pwm", strandMode: "fwd",
          prior: 0.02, color: "#aa00aa", height: 78, style: "area", scaleMode: "auto" },
        { id: "p3", kind: "pwm", pssmId: "CTCF", label: "CTCF count", func: "pwm.count", strandMode: "both",
          prior: 0.01, relThresh: 0.9, color: "#aa00aa", height: 78, style: "bar", scaleMode: "auto" },
        { id: "h1", kind: "pssm_hits", pssmId: "CTCF", label: "CTCF hits", relThresh: 0.85, prior: 0.01,
          strandMode: "rev", color: "#0ea5e9", height: 52 },
      ];
      state.data.signals = { p1: { effective_binsize: 40 } };
      state.data.pssmHits = { h1: { mode: "density" } };
      return state;
    """))
    # The matrix is written out once and shared by every track that uses the motif.
    assert code.count("pssm_ctcf = pd.DataFrame([") == 1
    assert "    [0.1, 0.7, 0.1, 0.1]," in code and '], columns=list("ACGT"))' in code
    assert (
        'pm.gvtrack_create("pwm_ctcf", src=None, func="pwm.max", pssm=pssm_ctcf, prior=0.01, bidirect=True)' in code
    )
    assert 'pwm_ctcf = pm.gextract("pwm_ctcf", intervals=vp, iterator=40, colnames=["pwm_ctcf"])' in code
    assert (
        'pm.gvtrack_create("pwm_ctcf_2", src=None, func="pwm", pssm=pssm_ctcf, prior=0.02, bidirect=False, strand=1)'
        in code
    )
    # Two-strand counts: one single-strand virtual track per strand, added together.
    thr = "score_thresh=motif_threshold(pssm_ctcf, 0.9, prior=0.01))"
    assert f'"pwm_ctcf_3_fwd", src=None, func="pwm.count", pssm=pssm_ctcf, prior=0.01, bidirect=False, strand=1, {thr}' in code
    assert f'"pwm_ctcf_3_rev", src=None, func="pwm.count", pssm=pssm_ctcf, prior=0.01, bidirect=False, strand=-1, {thr}' in code
    assert 'pm.gextract("(pwm_ctcf_3_fwd) + (pwm_ctcf_3_rev)", intervals=vp, iterator=20' in code
    assert "hits_ctcf = motif_hits(pssm_ctcf, region, rel_thresh=0.85, prior=0.01, strands=(-1,))" in code
    # Hits take the browser's strand colours, not the track colour.
    assert (
        'pygt.intervals(hits_ctcf, axes[3], region, color_by="strand", palette={"+": "#0ea5e9", "-": "#f43f5e"}, '
        'strand="strand", label="CTCF hits")' in code
    )
    # Log-odds scores are negative, so score tracks get the browser's negative colour; counts do not.
    assert 'value="pwm_ctcf", color="#aa00aa", neg_color="#e11d48", label="CTCF score")' in code
    assert 'value="pwm_ctcf_3", color="#aa00aa", label="CTCF count")' in code
    assert "hit-density summary" in code
    assert "def motif_threshold(" in code and "def motif_hits(" in code
    assert len(_plot_lines(code)) >= 4


def test_intervals_genes_heatmap_and_skipped_tracks():
    code = _compiles(_snippet(r"""
      const state = makeState();
      state.trackGroups = { g: { id: "g", collapsed: true } };
      state.tracks = [
        { id: "g1", kind: "genes", label: "Gene Models", height: 82, collapseIsoforms: false },
        { id: "i1", kind: "interval", intervalName: "rmsk", label: "Repeats", color: "#888888", height: 48, colorBy: "auto" },
        { id: "i2", kind: "interval", intervalName: "peaks.set", label: "Peaks", color: "#ff8800", height: 48, colorBy: "score" },
        { id: "i3", kind: "interval", intervalName: "rmsk", label: "Repeats plain", color: "#888888", height: 48, colorBy: "none" },
        { id: "hm1", kind: "heatmap", label: "Histone marks", tracks: ["chip.k4me3", "chip.k27ac"], height: 160,
          transform: "zscore", scaleMode: "p98", func: "auto" },
        { id: "hm2", kind: "heatmap", label: "Fixed", tracks: ["chip.k4me1"], height: 80, colormap: "magma",
          transform: "log2", scaleMode: "fixed", yMin: 0, yMax: 4, showLabels: false },
        { id: "v1", kind: "hic", track: "hic.mesc", label: "Hi-C", binsize: 10000 },
        { id: "x1", kind: "track", track: "hidden.track", label: "Hidden", func: "avg", color: "#000000", groupId: "g" },
      ];
      state.data.intervals = {
        rmsk: { columns: [{ name: "class", kind: "cat", values: ["LINE", "SINE"] }] },
        "peaks.set": { columns: [{ name: "score", kind: "num", lo: 1.5, hi: 40 }] },
      };
      return state;
    """))
    assert 'pygt.genes("mm10", axes[0], region, transcripts="all", label="Gene Models")' in code
    # One load per interval set, however many tracks draw it.
    assert code.count('iv_rmsk = pm.gintervals_load("rmsk", chrom=region.chrom)') == 1
    assert 'pygt.intervals(iv_rmsk, axes[1], region, color="#888888", color_by="class", legend=True, label="Repeats")' in code
    assert (
        'pygt.intervals(iv_peaks_set, axes[2], region, color="#ff8800", color_by="score", palette="viridis", '
        'vmin=1.5, vmax=40, label="Peaks")' in code
    )
    assert 'pygt.intervals(iv_rmsk, axes[3], region, color="#888888", label="Repeats plain")' in code
    assert 'hm = df[["k4me3", "k27ac"]].to_numpy(dtype=float).T' in code
    assert "np.nanstd(hm, axis=1, keepdims=True)" in code
    assert "hm_hi = max(abs(hm_lo), abs(hm_hi)); hm_lo = -hm_hi" in code
    assert (
        'heatmap_rows(axes[4], df, hm, ["k4me3", "k27ac"], cmap="RdBu_r", vmin=hm_lo, vmax=hm_hi, '
        'label="Histone marks", scale_label="z-score")' in code
    )
    assert "hm_2 = np.sign(hm_2) * np.log2(np.abs(hm_2) + 1)" in code
    assert 'heatmap_rows(axes[5], df, hm_2, [], cmap="magma", vmin=0, vmax=4, label="Fixed", scale_label="log2")' in code
    # Colour-mapped tracks get a colour scale beside them: heatmaps from their helper, a numeric interval colouring here.
    assert "def side_colorbar(" in code and "    side_colorbar(ax, mesh, scale_label)" in code
    assert (
        'side_colorbar(axes[2], mpl.cm.ScalarMappable(mpl.colors.Normalize(1.5, 40), "viridis"), "score")' in code
    )
    assert code.split("\n\n")[0].splitlines()[1] == "import matplotlib as mpl"
    assert code.count("side_colorbar(axes[") == 1
    assert "fig, axes = pygt.figure(region, heights=[1.02, 0.6, 0.6, 0.6, 2, 1], width=10)" in code
    # 2D tracks keep their data extraction and are listed, not silently dropped.
    assert 'hic_mesc = pm.gextract("hic.mesc", intervals=vp_2d' in code
    assert "# Not drawn:" in code and "#   Hi-C: Hi-C map" in code
    # A track inside a collapsed group is not plotted.
    assert 'value="Hidden"' not in code


def test_sequence_strip_edits_and_empty_view():
    code = _compiles(_snippet(r"""
      const state = makeState({ start: 10000, end: 10300 });
      state.meta.seq_edits = [{ id: "e1", name: "del", ops: [
        { op: "delete", chrom: "chr1", start: 10100, end: 10120 },
        { op: "delete", chrom: "chr1", start: 90000, end: 90010 },
        { op: "delete", chrom: "chr2", start: 10100, end: 10120 },
      ] }];
      state.tracks = [{ id: "a", kind: "track", track: "t.a", label: "a", func: "avg", color: "#123456", height: 80 }];
      return state;
    """))
    assert "seq = pm.gseq_extract(vp)[0]" in code
    assert "pygt.sequence(seq, axes[0], region)" in code
    assert "heights=[0.3, 1]" in code
    # Only the edit on this chromosome that overlaps the view is highlighted.
    assert 'pygt.highlight(axes, [(10100, 10120)], color="gold")' in code

    empty = _compiles(_snippet("return makeState();"))
    assert "pygt.figure(" not in empty and "fig.savefig" not in empty
    assert "no track in the current view" in empty


def test_models_are_rebuilt_including_alphagenome():
    state_js = r"""
      const state = makeState();
      state.modelMap = { ag: { adapter: "alphagenome", path: "/w/model.safetensors", organism: "mouse",
                               seq_len: 131072, out_span: 65536, resolution: 1, metadata_path: "/w/meta.parquet",
                               rc_average: false, stride: 65536 } };
      state.meta.model_vtracks = [{ name: "ag_dnase", model_alias: "ag", head: "dnase:3", func: "avg", stride: 1 }];
      state.tracks = [{ id: "m", kind: "model", modelAlias: "ag", head: "dnase:3", vtrackName: "ag_dnase",
                        label: "AG DNase", color: "#22c55e", height: 80, style: "area", scaleMode: "auto" }];
    """
    runner = (
        'runner_ag = pmnn.AlphaGenomeRunner("/w/model.safetensors", organism="mouse", in_window=131072, '
        'out_span=65536, resolution=1, metadata_path="/w/meta.parquet", rc_average=False, stride=65536, track_names=["dnase:3"])'
    )
    code = _compiles(_snippet(state_js + "return state;"))
    assert runner in code
    assert 'pm.gvtrack_create("ag_dnase", runner_ag, head="dnase:3", func="avg", stride=1)' in code
    assert 'pygt.signal(df, axes[0], region, value="AG_DNase", color="#22c55e", label="AG DNase")' in code
    # Imports are gathered at the top, each once.
    head = code.split("\n\n")[0].splitlines()
    assert head[1:] == [
        "import numpy as np",
        "import pandas as pd",
        "import pymisha as pm",
        "import pymisha_nn as pmnn",
        "import pygenomic_tracks as pygt",
    ]
    assert code.count("import pymisha_nn as pmnn") == 1

    plain = _compiles(_snippet(state_js + 'return build(state, "buildPymishaSnippet");'))
    assert runner in plain
    assert "pygt" not in plain


def test_labels_cannot_break_out_of_the_generated_code():
    state_js = r"""
      const state = makeState({ pssmMap: { CTCF: Object.assign({}, CTCF, { name: "evil\nimport os" }) } });
      state.meta.genome = "mm10\nimport os";
      state.modelMap = { "odd\nimport os": { adapter: "custom" } };
      state.tracks = [
        { id: "a", kind: "track", track: "t.a", label: "x\")\nimport os  # \"", func: "avg",
          color: "red\"); import os; (\"", height: 80, hlines: [{ y: 1, color: "red\nimport os" }] },
        { id: "h", kind: "pssm_hits", pssmId: "CTCF", label: "hits\nimport os", color: "#0ea5e9" },
        { id: "g", kind: "genes", label: "Genes\rimport os" },
        { id: "m", kind: "model", modelAlias: "odd\nimport os", head: "h", label: "m", color: "#111111" },
        { id: "v", kind: "model_2d", modelAlias: "odd\nimport os", editId: "e1\nimport os", label: "pred\nimport os" },
      ];
      state.data.signals = { a: { error: "boom\nimport os" } };
    """
    for which in ("buildPygtSnippet", "buildPymishaSnippet"):
        code = _compiles(_snippet(state_js + f'return build(state, "{which}");'))
        assert not any(ln.strip().startswith("import os") for ln in code.splitlines()), which
    pygt = _snippet(state_js + "return state;")
    assert 'color="#38bdf8"' in pygt  # an unsafe colour falls back to the default
    assert 'axhline(1, color="0.5"' in pygt  # and an unsafe line colour to grey


def test_copy_menu_is_wired():
    assert 'id="act-copy-pygt"' in INDEX_HTML.read_text()
    app = APP_JS.read_text()
    assert 'getElementById("act-copy-pygt")' in app
    assert "copyGeneratedCode(buildPygtSnippet," in app


def test_model_runners_list_the_heads_their_tracks_use():
    """pymisha rejects a model virtual track whose head is not in the runner's track_names."""
    code = _compiles(_snippet(r"""
      const state = makeState();
      state.modelMap = {
        ch: { adapter: "cuthead", path: "/m/cut.pt", cond: 1, rc_average: true, stride: 500 },
        cm: { adapter: "cherimoya", path: "/m/cher.pt", track_idx: 2, rc_average: false, stride: 250 },
      };
      state.meta.model_vtracks = [
        { name: "ch_cuts", model_alias: "ch", head: "cuts", func: "avg", stride: 500 },
        { name: "ch_mid", model_alias: "ch", head: "midpoint", func: "avg", stride: 500 },
        { name: "cm_prof", model_alias: "cm", head: "profile", func: "sum", stride: 250 },
      ];
      state.tracks = [
        { id: "a", kind: "model", modelAlias: "ch", head: "cuts", vtrackName: "ch_cuts", label: "cuts", color: "#111111" },
        { id: "b", kind: "model", modelAlias: "cm", head: "profile", vtrackName: "cm_prof", label: "profile", color: "#222222" },
      ];
      return state;
    """))
    assert (
        'runner_ch = pmnn.CutHeadV4Runner("/m/cut.pt", cond=1, rc_average=True, stride=500, '
        'track_names=["cuts", "midpoint"])' in code
    )
    assert (
        'runner_cm = pmnn.CherimoyaRunner("/m/cher.pt", track_idx=2, rc_average=False, stride=250, '
        'track_names=["profile"])' in code
    )
    assert 'pygt.signal(df, axes[1], region, value="profile", color="#222222", label="profile")' in code


def test_fragment_vplots_are_drawn_with_pyvplot():
    code = _compiles(_snippet(r"""
      const state = makeState();
      state.fragMap = { chec: { path: "/f/chec.frags.npz", chroms: ["1", "2"] } };
      state.tracks = [
        { id: "f1", kind: "fragments", fragAlias: "chec", feature: "cuts", minLen: 20, maxLen: 300, renderMode: "auto",
          dotSize: 2.2, dotAlpha: 0.48, label: "ChEC cuts", height: 156 },
        { id: "f2", kind: "fragments", fragAlias: "chec", feature: "cuts_left", minLen: 0, maxLen: 9000,
          renderMode: "scatter", dotSize: 4, dotAlpha: 0.9, label: "left ends", height: 78 },
        { id: "f3", kind: "fragments", fragAlias: "chec", feature: "midpoint", minLen: 40, maxLen: 180,
          renderMode: "density", label: "midpoints", height: 156 },
        { id: "f4", kind: "fragments", fragAlias: "chec", feature: "midpoint", minLen: 20, maxLen: 300,
          renderMode: "auto", label: "as shown", height: 156 },
        { id: "p1", kind: "model_2d", modelAlias: "ch", feature: "cuts", label: "predicted", height: 156 },
      ];
      // The browser's own answer wins over the configured mode: f4 is shown binned.
      state.data.fragments = { f4: { mode: "density", pos_bins: 500, len_bins: 70 } };
      return state;
    """))
    assert "import pyvplot as pv" in code.split("\n\n")[0]
    # One load per store, restricted to the viewed chromosome under the store's own name for it.
    assert code.count('store_chec = pv.FragmentStore.load("/f/chec.frags.npz", chroms=["1"])') == 1
    assert 'lv_chec_0 = store_chec.locus_vplot(("1", 10000, 30000), feature="cuts", len_range=(20, 300))' in code
    # Lengths are clamped as the server clamps them (0 becomes 1); left ends are pyvplot's "cuts_plus".
    assert 'lv_chec_1 = store_chec.locus_vplot(("1", 10000, 30000), feature="cuts_plus", len_range=(1, 5000))' in code
    assert 'vplot_track(axes[0], lv_chec_0, region, (20, 300), label="ChEC cuts", size=8.1796, alpha=0.48)' in code
    assert 'vplot_track(axes[1], lv_chec_1, region, (1, 5000), label="left ends", size=27.04, alpha=0.9)' in code
    # 20 kb over at most 600 columns is 34 bp per column; 141 lengths over 70 rows is 3 bp per row.
    assert 'vplot_track(axes[2], lv_chec_2, region, (40, 180), label="midpoints", density=(34, 3))' in code
    assert 'vplot_track(axes[3], lv_chec_3, region, (20, 300), label="as shown", density=(40, 5))' in code
    assert "def vplot_track(" in code
    # A binned V-plot gets a colour scale; the helper it calls is defined before it.
    assert 'side_colorbar(ax, ax.images[-1], "fragments")' in code
    assert code.index("def side_colorbar(") < code.index("def vplot_track(")
    assert "heights=[1.95, 0.97, 1.95, 1.95]" in code
    # Predicted V-plots are still listed, observed ones no longer are.
    assert "#   predicted: model-predicted V-plot" in code
    assert "ChEC cuts:" not in code.split("# Not drawn:")[1]


def test_reference_lines_follow_the_transforms():
    code = _compiles(_snippet(r"""
      const state = makeState();
      const mk = (id, extra) => Object.assign({ id, kind: "track", track: "t." + id, label: id, func: "avg",
                                                color: "#123456", height: 80, style: "area", scaleMode: "auto" }, extra);
      state.tracks = [
        // z-scored: a fixed line is placed with the mean and SD from before the z-score.
        mk("z", { logScale: true, zscore: true, hlines: [{ y: 7 }] }),
        // statistic lines are computed from the plotted values, with the browser's rank rules.
        mk("s", { hlines: [{ stat: "mean" }, { stat: "median", linetype: "solid" },
                           { stat: "quantile", q: 0.9, color: "rgb(255, 0, 128)", linetype: "dotted" },
                           { stat: "quantile_global" }, 5, null, { y: "" }] }),
        mk("zs", { zscore: true, hlines: [{ stat: "mean" }] }),
      ];
      return state;
    """))
    assert 'df["z"] = browser_transform(df["z"], log=True)' in code
    assert 'z_stats = (df["z"].mean(), df["z"].std(ddof=0))' in code
    assert 'df["z"] = browser_transform(df["z"], zscore=True)' in code
    assert code.index("z_stats = ") < code.index('browser_transform(df["z"], zscore=True)')
    assert (
        'axes[0].axhline(((3 - z_stats[0]) / z_stats[1] if z_stats[1] > 1e-12 else 0.0), color="0.5", linewidth=0.6, linestyle="--")'
        in code
    )
    assert 'axes[1].axhline(df["s"].mean(), color="0.5", linewidth=0.6, linestyle="--")' in code
    assert 'axes[1].axhline(df["s"].quantile(0.5, interpolation="higher"), color="0.5", linewidth=0.6, linestyle="-")' in code
    assert (
        'axes[1].axhline(df["s"].quantile(0.9, interpolation="lower"), color="#ff0080", linewidth=0.6, linestyle=":")'
        in code
    )
    assert 'axes[1].axhline(df["s"].quantile(0.95, interpolation="lower"), ' in code
    # Entries the browser itself ignores (bare numbers, empty values) draw nothing.
    assert code.count("axes[1].axhline(") == 4
    # No fixed line: the z-score stays one call, and the line is the mean of the z-scored values.
    assert 'df["zs"] = browser_transform(df["zs"], zscore=True)' in code and "zs_stats" not in code
    assert 'axes[2].axhline(df["zs"].mean(), ' in code


def test_values_below_zero_take_the_negative_colour():
    code = _compiles(_snippet(r"""
      const state = makeState();
      const mk = (id, extra) => Object.assign({ id, kind: "track", track: "t." + id, label: id, func: "avg",
                                                color: "#123456", height: 80, style: "bar", scaleMode: "auto" }, extra);
      state.tracks = [mk("pos"), mk("neg"), mk("zed", { zscore: true }), mk("line", { style: "line", zscore: true }),
                      mk("zoom"), mk("short", { color: "#abc" }), mk("alpha", { color: "#11223344" })];
      state.data.signals = {
        pos: { values: [0, 1, null, 2] }, neg: { values: [1, null, -0.5] },
        zoom: { mode: "zoom_in", zoom_required: true },
      };
      return state;
    """))
    assert 'value="pos", color="#123456", label="pos")' in code
    assert 'value="neg", color="#123456", neg_color="#e11d48", label="neg")' in code
    assert 'value="zed", color="#123456", neg_color="#e11d48", label="zed")' in code
    # A line is one colour in the browser too.
    assert 'value="line", color="#123456", fill=False, label="line")' in code
    assert '# The browser asks to zoom in before it computes "zoom"' in code
    # Short and 8-digit hex colours are valid in matplotlib and pass through.
    assert 'value="short", color="#abc"' in code and 'value="alpha", color="#11223344"' in code


def test_intervals_keep_browser_colours_and_names():
    code = _compiles(_snippet(r"""
      const state = makeState();
      state.meta.genome = "";
      state.tracks = [
        { id: "i1", kind: "interval", intervalName: "rmsk", label: "Repeats", color: "#888888", height: 48, colorBy: "auto" },
        { id: "i2", kind: "interval", intervalName: "ccre", label: "cCREs", color: "#888888", height: 48, colorBy: "class" },
        { id: "g1", kind: "genes", label: "Gene Models", height: 82 },
      ];
      state.data.intervals = {
        rmsk: { columns: [{ name: "class", kind: "cat", values: ["LINE", "SINE", "LTR"] }],
                items: [{ start: 10100, end: 10200, name: "B1", class: "SINE" }, { start: 10150, end: 10300, name: "L1", class: "LINE" },
                        { start: 20000, end: 20100, class: "SINE" }] },
        ccre: { columns: [{ name: "class", kind: "cat", values: ["PLS", "dELS"] }],
                items: Array.from({ length: 200 }, (_, i) => ({ start: i, end: i + 1, class: i % 2 ? "PLS" : "dELS" })) },
      };
      return state;
    """))
    # Categories in view get the browser's colour for them (by position in the column's value list)...
    assert (
        'pygt.intervals(iv_rmsk, axes[0], region, color="#888888", color_by="class", '
        'palette={"SINE": "#f97316", "LINE": "#38bdf8"}, legend=True, label_by="name", label="Repeats")' in code
    )
    # ...or its fixed cCRE colour; with more than 160 features in view the browser prints no names.
    assert (
        'pygt.intervals(iv_ccre, axes[1], region, color="#888888", color_by="class", '
        'palette={"dELS": "#eab308", "PLS": "#ef4444"}, legend=True, label="cCREs")' in code
    )
    # The two named repeats overlap, so they need two rows: the track is made tall enough for both.
    assert "heights=[0.69, 0.6]" in code
    # Without a genome name there is no annotation to fetch: the gene track is listed, not drawn.
    assert "pygt.genes(" not in code
    assert "#   Gene Models: genome name unknown" in code


def test_heatmap_scaling_matches_the_browser():
    code = _compiles(_snippet(r"""
      const state = makeState();
      const mk = (id, extra) => Object.assign({ id, kind: "heatmap", label: id, tracks: ["a.b.x", "a.b.y"], height: 156,
                                                func: "auto", transform: "none", scaleMode: "p98" }, extra);
      state.tracks = [mk("z", { transform: "zscore" }), mk("row", { scaleMode: "row", colormap: "magma" }),
                      mk("rowdiv", { scaleMode: "row", colormap: "rdbu" })];
      state.data.signals = { row: { effective_binsize: 20, row_names: ["x (rep1)", "y (rep1)"] } };
      return state;
    """))
    # A constant row z-scores to zeros, not NaN.
    assert "hm_sd = np.nanstd(hm, axis=1, keepdims=True)" in code
    assert "/ np.where(hm_sd > 1e-12, hm_sd, np.inf)" in code
    # Per-row scale: from min(0, low) to the row's high, or symmetric for a diverging map.
    assert "hm_2_lo, hm_2_hi = np.fmin(np.nanmin(hm_2, axis=1, keepdims=True), 0), np.nanmax(hm_2, axis=1, keepdims=True)" in code
    assert "hm_2 = (hm_2 - hm_2_lo) / np.where(hm_2_hi > hm_2_lo, hm_2_hi - hm_2_lo, 1)" in code
    assert "hm_3 = hm_3 / np.fmax(np.nanmax(np.abs(hm_3), axis=1, keepdims=True), 1e-6)" in code
    assert 'heatmap_rows(axes[1], df, hm_2, ["x (rep1)", "y (rep1)"], cmap="magma", vmin=0, vmax=1, label="row", scale_label="per row")' in code
    assert 'heatmap_rows(axes[2], df, hm_3, ["x", "y"], cmap="RdBu_r", vmin=-1, vmax=1, label="rowdiv", scale_label="per row")' in code


def test_plain_pymisha_snippet_keeps_imports_in_one_block():
    code = _compiles(_snippet(r"""
      const state = makeState();
      state.fragMap = { chec: { path: "/f/chec.frags.npz", chroms: ["chr1"] } };
      state.modelMap = { ch: { adapter: "cuthead", path: "/m/cut.pt", cond: 0, rc_average: true, stride: 500 } };
      state.meta.model_vtracks = [{ name: "ch_cuts", model_alias: "ch", head: "cuts", func: "avg", stride: 500, edit_id: "e1", anchor: null }];
      state.meta.seq_edits = [{ id: "e1", name: "ins", ops: [{ op: "insert", chrom: "chr1", start: 10100, seq: "ACGT" }] }];
      state.tracks = [
        { id: "m", kind: "model", modelAlias: "ch", head: "cuts", vtrackName: "ch_cuts", label: "cuts", color: "#111111" },
        { id: "f", kind: "fragments", fragAlias: "chec", feature: "cuts", minLen: 20, maxLen: 300, label: "frags" },
      ];
      return build(state, "buildPymishaSnippet");
    """))
    assert code.split("\n\n")[0].splitlines() == [
        "import numpy as np",
        "import pandas as pd",
        "import pymisha as pm",
        "import pymisha_nn as pmnn",
        "import pyvplot as pv",
    ]
    assert code.count("import ") == 5
    assert 'store_chec = pv.FragmentStore.load("/f/chec.frags.npz", chroms=["chr1"])' in code


def test_interval_categorical_cast_and_none_guard():
    code = _compiles(_snippet(r"""
      const state = makeState();
      state.tracks = [
        { id: "i1", kind: "interval", intervalName: "states", label: "States", color: "#888888", height: 54, colorBy: "state_id" },
        { id: "i2", kind: "interval", intervalName: "states", label: "States 2", color: "#888888", height: 54, colorBy: "state_id" },
        { id: "i3", kind: "interval", intervalName: "scores", label: "Scores", color: "#ff8800", height: 54, colorBy: "score" },
      ];
      state.data.intervals = {
        states: { columns: [{ name: "state_id", kind: "cat", values: [1, 2, 3] }],
                  items: [{ start: 10100, end: 10200, state_id: 1 }, { start: 10300, end: 10400, state_id: 2 }] },
        scores: { columns: [{ name: "score", kind: "num", lo: 0, hi: 10 }], items: [] },
      };
      return state;
    """))
    assert code.count('iv_states = pm.gintervals_load("states", chrom=region.chrom)') == 1
    assert 'if iv_states is None: iv_states = pd.DataFrame(columns=["chrom", "start", "end"])' in code
    cast_line = 'if "state_id" in iv_states.columns: iv_states = iv_states.assign(**{"state_id": iv_states["state_id"].astype(str)})'
    assert code.count(cast_line) == 1
    assert 'if iv_scores is None: iv_scores = pd.DataFrame(columns=["chrom", "start", "end"])' in code
    assert 'iv_scores["score"].astype(str)' not in code


def test_heatmap_empty_vtrack_sparse_and_all_nan_safety():
    code = _compiles(_snippet(r"""
      const state = makeState({
        trackMap: {
          "sp.track": { type: "sparse" },
          "dn.track": { type: "dense" },
        },
      });
      state.meta.vtracks = [{ name: "u_vt", src: "dn.track", func: "avg" }];
      state.meta.model_vtracks = [{ name: "m_vt", model_alias: "m", head: "h", func: "avg", stride: 1 }];
      state.modelMap = { m: { adapter: "cuthead", path: "/m.pt", stride: 100 } };
      state.tracks = [
        { id: "hm_empty", kind: "heatmap", label: "Empty", tracks: [], func: "auto" },
        { id: "hm_mix", kind: "heatmap", label: "Mix", tracks: ["sp.track", "u_vt", "m_vt"], func: "auto",
          sshift: -10, scaleMode: "p98" },
        { id: "hm_mm", kind: "heatmap", label: "MM", tracks: ["dn.track"], func: "auto", scaleMode: "minmax" },
      ];
      return state;
    """))
    assert "pm.gextract([]" not in code
    assert 'src="u_vt"' not in code
    assert 'src="m_vt"' not in code
    assert 'pm.gvtrack_create("vt_track_0", src="sp.track", func="sum", sshift=-10)' in code
    assert "if table is None or len(table) == 0 or mat.size == 0:" in code
    assert "if vmin is None or vmax is None or not np.isfinite(vmin) or not np.isfinite(vmax) or vmax <= vmin:" in code
    assert "np.isfinite(hm).any()" in code
    assert "np.isfinite(hm_2).any()" in code
    assert "Empty: no extracted columns" in code


def test_runner_edit_hic_collapsed_and_track_overrides_parity():
    code = _compiles(_snippet(r"""
      const state = makeState({ pssmMap: { CTCF } });
      state.trackGroups = { gcol: { id: "gcol", collapsed: true } };
      state.modelMap = {
        ch: { adapter: "cuthead", path: "/m/cut.pt", cond: true, rc_average: true, stride: null, bias_center: 0.42 },
        cm: { adapter: "cherimoya", path: "/m/cher.pt", track_idx: 1, rc_average: false },
        ag: { adapter: "alphagenome", path: "/m/ag.safetensors", organism: "mouse", seq_len: 131072, resolution: 1 },
        hid: { adapter: "cuthead", path: "/m/hid.pt", stride: 200 },
      };
      state.meta.seq_edits = [{ id: "e1", name: "shuf", ops: [{ op: "shuffle", chrom: "chr1", start: 10100, end: 10200, k: 2, seed: 7 }] }];
      state.meta.model_vtracks = [
        { name: "ch_cuts", model_alias: "ch", head: "cuts", func: "avg", stride: null },
        { name: "cm_prof", model_alias: "cm", head: "prof", func: "avg", stride: 100 },
        { name: "hid_h", model_alias: "hid", head: "h", func: "avg", stride: 200 },
      ];
      state.tracks = [
        { id: "mh", kind: "model_hic", modelAlias: "ag", head: "contact_maps:0", label: "AG HiC" },
        { id: "m1", kind: "model", modelAlias: "ch", head: "cuts", vtrackName: "ch_cuts", label: "ch", func: "max", sshift: -5, eshift: 15, color: "#111111" },
        { id: "m2", kind: "model", modelAlias: "cm", head: "prof", vtrackName: "cm_prof", label: "cm", color: "#222222" },
        { id: "mh_col", kind: "model", modelAlias: "hid", head: "h", vtrackName: "hid_h", label: "hidden_m", groupId: "gcol" },
        { id: "h1", kind: "hic", track: "a.contacts", label: "H1", binsize: 10000 },
        { id: "h2", kind: "hic", track: "b.contacts", label: "H2", binsize: 10000 },
        { id: "hc", kind: "hic", track: "c.contacts", label: "HC", binsize: 10000, groupId: "gcol" },
        { id: "p1", kind: "pwm", pssmId: "CTCF", label: "PWM shift", func: "pwm.count", strandMode: "both",
          prior: 0.01, relThresh: 0.85, sshift: -10, eshift: 20, nanAsZero: true, color: "#aa00aa" },
      ];
      return state;
    """))
    assert 'runner_ch = pmnn.CutHeadV4Runner("/m/cut.pt", cond=True, rc_average=True, bias_center=0.42, track_names=["cuts"])' in code
    assert 'runner_cm = pmnn.CherimoyaRunner("/m/cher.pt", track_idx=1, rc_average=False, track_names=["prof"])' in code
    assert 'runner_ag = pmnn.AlphaGenomeRunner(' in code
    assert 'pm.gvtrack_create("ch_cuts", runner_ch, head="cuts", func="avg")' in code
    assert 'pm.gvtrack_create("vt_ch_0", runner_ch, head="cuts", func="max", sshift=-5, eshift=15)' in code
    assert 'pm.gseq_shuffle(pm.gseq_extract(pm.gintervals("chr1", 10100, 10200))[0].upper(), k=2, seed=7)' in code
    assert 'runner_hid' not in code and 'hid_h' not in code
    assert 'hic_contacts = pm.gextract("a.contacts"' in code
    assert 'hic_contacts_2 = pm.gextract("b.contacts"' in code
    assert 'c.contacts' not in code
    assert 'sshift=-10, eshift=20)' in code
    assert 'np.nan_to_num(((pwm_ctcf_fwd) + (pwm_ctcf_rev)), nan=0.0, posinf=np.inf, neginf=-np.inf)' in code


def test_pygt_used_vars_seeded_from_pymisha_snippet():
    code = _compiles(_snippet(r"""
      const state = makeState({ pssmMap: { CTCF } });
      state.tracks = [
        { id: "h1", kind: "hic", track: "a.ctcf", label: "H1", binsize: 10000 },
        { id: "iv1", kind: "interval", intervalName: "foo", label: "foo", color: "#888888" },
      ];
      state.modelMap = {};
      return state;
    """))
    assert 'hic_ctcf = pm.gextract("a.ctcf"' in code
    app = APP_JS.read_text(encoding="utf-8")
    assert "const m = /^([A-Za-z_][A-Za-z0-9_]*)\\s*=/.exec(line);" in app
    assert "if (m) usedVars.add(m[1]);" in app
