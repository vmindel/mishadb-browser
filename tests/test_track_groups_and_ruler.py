"""Frontend tests for Track Groups and compact kb/Mb ruler formatting."""

from __future__ import annotations

import shutil
import subprocess
from pathlib import Path

import pytest

STATIC_DIR = Path(__file__).resolve().parent.parent / "misha_browser" / "static"


def test_static_html_and_css_for_track_groups():
    html = (STATIC_DIR / "index.html").read_text(encoding="utf-8")
    css = (STATIC_DIR / "styles.css").read_text(encoding="utf-8")

    for html_token in (
        'id="act-add-group"',
        'id="btn-new-group-sidebar"',
        'data-mtab="group"',
        'id="mpanel-group"',
        'id="grp-label"',
        'id="grp-color"',
        'id="grp-filter"',
        'id="btn-grp-add-matched"',
        'id="btn-grp-clear"',
        'id="grp-avail-list"',
        'id="grp-selected-list"',
        'id="grp-style"',
        'id="grp-binsize"',
        'id="grp-height"',
        'id="grp-shared-scale"',
        'id="btn-save-grp"',
    ):
        assert html_token in html, f"Missing HTML token: {html_token}"

    for css_token in (
        ".toolbar-3col",
        ".track-group-block",
        ".track-group-header",
        ".track-group-title",
        ".track-group-count",
        ".group-scale-pill",
        ".track-group-actions",
        ".track-group-body",
    ):
        assert css_token in css, f"Missing CSS rule: {css_token}"


def test_js_syntax_and_ruler_formatting_and_collision_guard():
    node = shutil.which("node")
    if not node:
        pytest.skip("node not installed")

    renderer_js = STATIC_DIR / "renderer.js"
    app_js = STATIC_DIR / "app.js"

    for js_file in (renderer_js, app_js):
        chk = subprocess.run([node, "--check", str(js_file)], capture_output=True, text=True)
        assert chk.returncode == 0, f"node --check failed on {js_file.name}: {chk.stderr}"

    harness = r"""
const fs = require("fs");
const vm = require("vm");
const assert = require("assert");

const rendererSrc = fs.readFileSync(process.argv[1], "utf8");
const sandbox = {
  window: { devicePixelRatio: 1 },
  Math, Number, String, Array, Object, Set, Map, Float64Array, Int32Array, Uint8Array, Uint8ClampedArray,
  parseInt, parseFloat, isNaN, isFinite,
};
vm.createContext(sandbox);
vm.runInContext(rendererSrc, sandbox);
const R = sandbox.window.MishaRenderer;
assert.equal(typeof R.formatRulerCoord, "function", "formatRulerCoord must be exported");

// 1. Direct formatRulerCoord checks across bp, kb, and Mb scales
assert.equal(R.formatRulerCoord(0, 1e6, 2e8), "0");
assert.equal(R.formatRulerCoord(1250, 100, 5000), "1,250");
assert.equal(R.formatRulerCoord(100000500, 500, 100002000), "100,000,500");
assert.equal(R.formatRulerCoord(50000, 10000, 500000), "50 kb");
assert.equal(R.formatRulerCoord(500000, 50000, 500000), "500 kb");
assert.equal(R.formatRulerCoord(1500, 1000, 10000), "1.5 kb");
assert.equal(R.formatRulerCoord(10000000, 5000000, 200000000), "10 Mb");
assert.equal(R.formatRulerCoord(240000000, 20000000, 248956422), "240 Mb");
assert.equal(R.formatRulerCoord(1500000, 500000, 5000000), "1.5 Mb");
assert.equal(R.formatRulerCoord(100005000, 5000, 100020000), "100.005 Mb");
assert.equal(R.formatRulerCoord(100010000, 10000, 100050000), "100.01 Mb");
assert.equal(R.formatRulerCoord(100100000, 100000, 100500000), "100.1 Mb");
assert.equal(R.formatRulerCoord(100000000, 5000, 100020000), "100 Mb");

// 2. Canvas drawRuler sweep across zoom levels and viewport widths
function makeRulerCanvas(w, h) {
  const texts = [];
  const ctx = {
    font: "",
    fillStyle: "",
    strokeStyle: "",
    lineWidth: 1,
    textBaseline: "",
    setTransform() {},
    fillRect() {},
    beginPath() {},
    moveTo() {},
    lineTo() {},
    stroke() {},
    save() {},
    restore() {},
    // Monospace 10.5px char width ~ 6.4 px/char
    measureText(s) { return { width: String(s).length * 6.4 }; },
    fillText(text, x, y) {
      const tw = String(text).length * 6.4;
      texts.push({ text: String(text), x, y, width: tw, right: x + tw });
    },
  };
  return {
    width: w,
    height: h,
    texts,
    getBoundingClientRect() { return { width: w, height: h }; },
    getContext() { return ctx; },
  };
}

const cases = [
  { name: "500bp zoom-in", start: 0, end: 500, expectUnit: null },
  { name: "2kb at 100Mb", start: 100000000, end: 100002000, expectUnit: null },
  { name: "500kb window", start: 0, end: 500000, expectUnit: "kb" },
  { name: "100kb around 100Mb", start: 99950000, end: 100050000, expectUnit: "Mb" },
  { name: "10kb ending on exact 100Mb", start: 99990000, end: 100000000, expectUnit: "Mb" },
  { name: "10Mb window", start: 0, end: 10000000, expectUnit: "Mb" },
  { name: "249Mb chr1", start: 0, end: 248956422, expectUnit: "Mb" },
];

for (const w of [360, 800, 1400]) {
  for (const tc of cases) {
    const c = makeRulerCanvas(w, 28);
    R.drawRuler(c, tc.start, tc.end, "dark", null, null, null);
    assert.ok(
      c.texts.length >= 1,
      `${tc.name} @ w=${w}: expected at least 1 tick label, got 0`
    );
    if (w >= 800) {
      assert.ok(
        c.texts.length >= 3,
        `${tc.name} @ w=${w}: expected >= 3 tick labels, got ${c.texts.length}`
      );
    }
    let prevRight = -Infinity;
    for (const t of c.texts) {
      assert.ok(t.x > 4, `${tc.name} @ w=${w}: label "${t.text}" clipped on left (x=${t.x})`);
      assert.ok(
        t.right <= w - 4 + 1e-6,
        `${tc.name} @ w=${w}: label "${t.text}" clipped on right (right=${t.right}, w=${w})`
      );
      assert.ok(
        t.x >= prevRight + 10 - 1e-6,
        `${tc.name} @ w=${w}: label "${t.text}" collides with previous (x=${t.x}, prevRight=${prevRight})`
      );
      prevRight = t.right;
    }
    if (tc.expectUnit) {
      const nonZero = c.texts.filter((t) => t.text !== "0");
      assert.ok(nonZero.length > 0, `${tc.name} @ w=${w}: expected non-zero labels`);
      for (const t of nonZero) {
        assert.ok(
          t.text.endsWith(" " + tc.expectUnit),
          `${tc.name} @ w=${w}: expected "${t.text}" to end with " ${tc.expectUnit}"`
        );
      }
    }
  }
}

console.log("RULER_TESTS_OK");
"""
    res = subprocess.run(
        [node, "-e", harness, str(renderer_js)],
        capture_output=True,
        text=True,
        timeout=30,
    )
    assert res.returncode == 0, f"Ruler tests failed:\nSTDOUT:\n{res.stdout}\nSTDERR:\n{res.stderr}"
    assert "RULER_TESTS_OK" in res.stdout


def test_track_group_js_logic_and_persistence():
    node = shutil.which("node")
    if not node:
        pytest.skip("node not installed")

    app_js = STATIC_DIR / "app.js"

    harness = r"""
const fs = require("fs");
const vm = require("vm");
const assert = require("assert");

const appSrc = fs.readFileSync(process.argv[1], "utf8");

function extractFn(src, name) {
  const re = new RegExp(`(?:async\\s+)?function\\s+${name}\\s*\\(`);
  const m = re.exec(src);
  if (!m) throw new Error(`Function not found: ${name}`);
  const parenStart = src.indexOf("(", m.index);
  let pDepth = 0;
  let parenEnd = -1;
  for (let i = parenStart; i < src.length; i++) {
    if (src[i] === "(") pDepth++;
    else if (src[i] === ")") {
      pDepth--;
      if (pDepth === 0) {
        parenEnd = i;
        break;
      }
    }
  }
  if (parenEnd < 0) throw new Error(`Unclosed params for function: ${name}`);
  const braceStart = src.indexOf("{", parenEnd);
  let depth = 0;
  for (let i = braceStart; i < src.length; i++) {
    if (src[i] === "{") depth++;
    else if (src[i] === "}") {
      depth--;
      if (depth === 0) return src.slice(m.index, i + 1);
    }
  }
  throw new Error(`Unclosed function: ${name}`);
}

const fns = [
  "isTrackInCollapsedGroup",
  "isScalableSignalTrack",
  "normalizeTrackGroupContiguity",
  "getTopLevelTrackUnits",
  "createTrackFromSourceName",
  "addTrackGroup",
  "updateTrackGroup",
  "toggleGroupCollapse",
  "toggleGroupSharedScale",
  "ungroupTrackGroup",
  "removeTrackGroup",
  "moveTrackGroup",
  "assignTrackToGroup",
  "cancelKindFetch",
  "dropTrackData",
  "removeTrack",
  "moveTrack",
  "pruneTracksReferencingVtracks",
  "bytesToBase64Url",
  "base64UrlToBytes",
  "compactTrackForUrl",
  "encodeShareState",
  "decodeShareState",
  "serializeSession",
];

const code = [
  "const MAX_GROUP_TRACKS = 60;",
  "const MAX_DECOMPRESSED_BYTES = 4 * 1024 * 1024;",
  ...fns.map((n) => extractFn(appSrc, n)),
].join("\n\n");

(async () => {
  let idSeq = 0;
  let fetchCalls = 0;
  let redrawCalls = 0;
  let renderCalls = 0;
  const ctx = {
    state: {
      chrom: "chr1",
      start: 1000,
      end: 50000,
      meta: {
        genome: "hg38",
        db_path: "/db/hg38",
        vtracks: [{ name: "vt_smooth", src: "t1", func: "avg" }],
        model_vtracks: [
          { name: "ag_dnase", model_alias: "ag", head: "dnase:0", func: "avg", edit_id: null },
        ],
        seq_edits: [],
        pssms: [],
      },
      trackMap: {
        t1: { name: "t1", type: "dense", bin_size: 20, description: "Track 1" },
        t2: { name: "t2", type: "sparse", bin_size: null, description: "Track 2" },
        t3: { name: "t3", type: "dense", bin_size: 20, description: "Track 3" },
        t4: { name: "t4", type: "dense", bin_size: 20, description: "Track 4" },
      },
      modelMap: {
        ag: { alias: "ag", heads: [{ name: "dnase:0", label: "K562 DNase", scalar: false }] },
      },
      tracks: [
        { id: "loose_top", kind: "track", track: "t4", label: "t4", scaleMode: "auto", color: "#111111", height: 80 },
      ],
      trackGroups: {},
      data: { signals: {}, fragments: {}, hic: {}, pssmHits: {} },
      modelPending: {},
      model2dPending: {},
      hicPending: {},
      hitBoxes: {},
      activePopoverTrackId: null,
    },
    genId: (p) => `${p}_${++idSeq}`,
    nextColor: () => "#38bdf8",
    safeColor: (c) => c || "#38bdf8",
    markUserEdited: () => {},
    renderTrackList: () => { renderCalls++; },
    syncSidebarActiveStates: () => {},
    scheduleFetch: () => { fetchCalls++; },
    redrawAll: () => { redrawCalls++; },
    closeTrackPopover: () => { ctx.state.activePopoverTrackId = null; },
    isModelSignalTrack: (t) => t.kind === "model",
    setStatus: () => {},
    collectActiveModelVtracks: () => [],
    CompressionStream,
    DecompressionStream,
    TextEncoder,
    TextDecoder,
    Uint8Array,
    JSON, Array, Object, Set, Map, Number, Math, RegExp, String, Boolean, Promise,
    parseInt, atob, btoa,
  };
  vm.createContext(ctx);
  vm.runInContext(code, ctx);

  // 1. Add a Track Group with shared scale + mixed DB track + vtrack + model vtrack
  const grp = ctx.addTrackGroup(["t1", "t2", "ag_dnase"], {
    label: "ChEC Panel",
    color: "#f97316",
    sharedScale: true,
    height: 72,
  });
  assert.ok(grp && grp.id);
  assert.equal(ctx.state.tracks.length, 4);
  const members = ctx.state.tracks.slice(1);
  assert.deepEqual(members.map((t) => t.kind), ["track", "track", "model"]);
  assert.ok(members.every((t) => t.groupId === grp.id));
  assert.ok(members.every((t) => t.scaleMode === `group:${grp.id}`));
  assert.ok(members.every((t) => t.height === 72));

  // 2. Move entire group UP past loose_top as a single unit
  ctx.moveTrackGroup(grp.id, -1);
  assert.deepEqual(
    ctx.state.tracks.map((t) => t.groupId || t.id),
    [grp.id, grp.id, grp.id, "loose_top"]
  );

  // 3. Loose track moving UP jumps over the entire group block without splitting it
  ctx.moveTrack("loose_top", -1);
  assert.deepEqual(
    ctx.state.tracks.map((t) => t.groupId || t.id),
    ["loose_top", grp.id, grp.id, grp.id]
  );

  // 4. Move track inside group reorders within group; stepping past boundary detaches cleanly
  const firstMemberId = ctx.state.tracks[1].id;
  const secondMemberId = ctx.state.tracks[2].id;
  ctx.moveTrack(firstMemberId, +1);
  assert.equal(ctx.state.tracks[1].id, secondMemberId);
  assert.equal(ctx.state.tracks[2].id, firstMemberId);
  assert.equal(ctx.state.tracks[2].groupId, grp.id);

  // Detach top member upward past group boundary
  ctx.moveTrack(secondMemberId, -1);
  assert.equal(ctx.state.tracks[1].id, secondMemberId);
  assert.equal(ctx.state.tracks[1].groupId, undefined);
  assert.equal(ctx.state.tracks[1].scaleMode, "auto");
  assert.equal(ctx.state.tracks.filter((t) => t.groupId === grp.id).length, 2);

  // 5. Assign detached track back into group (re-adopts sharedScale & contiguity)
  ctx.assignTrackToGroup(secondMemberId, grp.id);
  assert.equal(ctx.state.tracks.filter((t) => t.groupId === grp.id).length, 3);
  const reattached = ctx.state.tracks.find((t) => t.id === secondMemberId);
  assert.equal(reattached.groupId, grp.id);
  assert.equal(reattached.scaleMode, `group:${grp.id}`);

  // 6. Collapse and expand group
  const fetchesBefore = fetchCalls;
  ctx.toggleGroupCollapse(grp.id);
  assert.equal(ctx.state.trackGroups[grp.id].collapsed, true);
  assert.equal(ctx.isTrackInCollapsedGroup(reattached), true);
  assert.equal(fetchCalls, fetchesBefore, "collapsing should not fetch");
  ctx.toggleGroupCollapse(grp.id);
  assert.equal(ctx.state.trackGroups[grp.id].collapsed, false);
  assert.equal(fetchCalls, fetchesBefore + 1, "expanding must trigger fetch");

  // 7. Toggle shared Y-scale off and back on
  ctx.toggleGroupSharedScale(grp.id);
  assert.equal(ctx.state.trackGroups[grp.id].sharedScale, false);
  assert.ok(ctx.state.tracks.filter((t) => t.groupId === grp.id).every((t) => t.scaleMode === "auto"));
  ctx.toggleGroupSharedScale(grp.id);
  assert.equal(ctx.state.trackGroups[grp.id].sharedScale, true);
  assert.ok(
    ctx.state.tracks.filter((t) => t.groupId === grp.id).every((t) => t.scaleMode === `group:${grp.id}`)
  );

  // 8. Contiguity normalization heals scattered members and strips dangling groupIds
  const mIds = ctx.state.tracks.filter((t) => t.groupId === grp.id).map((t) => t.id);
  const loose = ctx.state.tracks.find((t) => t.id === "loose_top");
  const m0 = ctx.state.tracks.find((t) => t.id === mIds[0]);
  const m1 = ctx.state.tracks.find((t) => t.id === mIds[1]);
  const m2 = ctx.state.tracks.find((t) => t.id === mIds[2]);
  loose.groupId = "nonexistent_grp";
  ctx.state.tracks = [m0, loose, m1, m2];
  ctx.normalizeTrackGroupContiguity();
  assert.equal(loose.groupId, undefined);
  assert.deepEqual(ctx.state.tracks.map((t) => t.id), [m0.id, m1.id, m2.id, "loose_top"]);

  // 9. Update group tracks in-place (replace m1 with t3 & reorder)
  ctx.updateTrackGroup(grp.id, {
    label: "Renamed Panel",
    color: "#22c55e",
    sharedScale: true,
    selectedItems: [
      { trackId: m2.id, source: m2.track || m2.vtrackName },
      { trackId: null, source: "t3" },
    ],
  });
  assert.equal(ctx.state.trackGroups[grp.id].label, "Renamed Panel");
  const updatedMembers = ctx.state.tracks.filter((t) => t.groupId === grp.id);
  assert.equal(updatedMembers.length, 2);
  assert.equal(updatedMembers[0].id, m2.id);
  assert.equal(updatedMembers[1].track, "t3");

  // 10. Session serialization & Share URL encode/decode roundtrip preserve trackGroups
  const sess = ctx.serializeSession();
  assert.equal(sess.trackGroups.length, 1);
  assert.equal(sess.trackGroups[0].id, grp.id);
  assert.equal(sess.trackGroups[0].label, "Renamed Panel");
  assert.equal(sess.trackGroups[0].sharedScale, true);

  const token = await ctx.encodeShareState();
  const decoded = await ctx.decodeShareState(token);
  assert.ok(decoded, "decodeShareState should succeed");
  assert.equal(decoded.trackGroups.length, 1);
  assert.equal(decoded.trackGroups[0].id, grp.id);
  assert.equal(decoded.trackGroups[0].label, "Renamed Panel");
  assert.equal(decoded.trackGroups[0].sharedScale, true);
  assert.equal(decoded.tracks.filter((t) => t.groupId === grp.id).length, 2);

  // 11. Ungroup keeps member tracks, deletes group container, resets group:<gid> scaleMode
  ctx.ungroupTrackGroup(grp.id);
  assert.equal(ctx.state.trackGroups[grp.id], undefined);
  assert.equal(ctx.state.tracks.length, 3);
  assert.ok(ctx.state.tracks.every((t) => !t.groupId && t.scaleMode === "auto"));

  // 12. Remove group deletes both container and member tracks
  const grp2 = ctx.addTrackGroup(["t1", "vt_smooth"], { label: "Temp Group" });
  assert.equal(ctx.state.tracks.length, 5);
  ctx.removeTrackGroup(grp2.id);
  assert.equal(ctx.state.trackGroups[grp2.id], undefined);
  assert.equal(ctx.state.tracks.length, 3);

  // 13. pruneTracksReferencingVtracks prunes empty group when its only member is pruned
  const grp3 = ctx.addTrackGroup(["ag_dnase"], { label: "Only Model" });
  assert.ok(ctx.state.trackGroups[grp3.id]);
  const pruned = ctx.pruneTracksReferencingVtracks(["ag_dnase"], (t) => t.vtrackName === "ag_dnase");
  assert.equal(pruned.mutated, true);
  assert.equal(ctx.state.trackGroups[grp3.id], undefined);

  console.log("TRACK_GROUP_TESTS_OK");
})().catch((err) => {
  console.error(err);
  process.exit(1);
});
"""
    res = subprocess.run(
        [node, "-e", harness, str(app_js)],
        capture_output=True,
        text=True,
        timeout=30,
    )
    assert res.returncode == 0, f"Track group JS tests failed:\nSTDOUT:\n{res.stdout}\nSTDERR:\n{res.stderr}"
    assert "TRACK_GROUP_TESTS_OK" in res.stdout
