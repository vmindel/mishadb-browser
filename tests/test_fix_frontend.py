"""Behavioural tests for the frontend review fixes (functions extracted from app.js)."""

import shutil
import subprocess
from pathlib import Path

import pytest

APP_JS = Path(__file__).resolve().parent.parent / "misha_browser" / "static" / "app.js"

PREAMBLE = r"""
const fs = require("fs");
const vm = require("vm");
const assert = require("assert");
const appSrc = fs.readFileSync(process.argv[1], "utf8");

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

function load(ctx, names) {
  vm.createContext(ctx);
  vm.runInContext(names.map((n) => extractFn(appSrc, n)).join("\n\n"), ctx);
  return ctx;
}

const plain = (v) => JSON.parse(JSON.stringify(v));
const sleep = (ms) => new Promise((r) => setTimeout(r, ms));

function makeState(extra = {}) {
  return Object.assign({
    chrom: "chr1", start: 0, end: 50000, chromSizes: { chr1: 100000 },
    meta: { genome: "g", db_path: "/db", vtracks: [], seq_edits: [], pssms: [], tracks: [], intervals: [] },
    trackMap: {}, track2dMap: {}, pssmMap: {}, modelMap: {},
    tracks: [], trackGroups: {}, hitBoxes: {},
    data: { signals: {}, fragments: {}, hic: {}, pssmHits: {}, intervals: {}, genes: null, sequence: null },
    modelPending: {}, model2dPending: {}, hicPending: {},
    fetchTimer: null, abortCtrl: null,
    modelFetchTimer: null, modelAbortCtrl: null, modelViewSeq: 0,
    model2dFetchTimer: null, model2dAbortCtrl: null, model2dViewSeq: 0,
    hicFetchTimer: null, hicAbortCtrl: null, hicViewSeq: 0,
    fetchedWidthPx: 0, resizeTimer: null, statusNotice: "",
    saveTimer: null, sessionReady: false, suppressAutoSaveUntilEdit: false,
    hicHoverAnchors: null, history: [], historyIdx: -1, theme: "dark",
    colorIdx: 0, nextId: 1,
  }, extra);
}

const SESSION_FNS = [
  "cancelKindFetch", "cancelViewportFetches", "isSessionEntry", "sessionEntries",
  "applySignalDisplayDefaults", "applyHicDisplayDefaults", "applySession",
  "safeNum", "safeColor", "clampRegion",
];

function sessionCtx(state, extra = {}) {
  let id = 0;
  const log = { status: [], api: [] };
  const ctx = Object.assign({
    state, log,
    MAX_HEATMAP_TRACKS: 64,
    genId: (p) => `${p}_${++id}`,
    nextColor: () => "#38bdf8",
    closeTrackPopover: () => {},
    normalizeTrackGroupContiguity: () => {},
    syncModelIndexes: () => {},
    renderSidebar: () => {},
    renderTrackList: () => {},
    syncTopbar: () => {},
    scheduleUrlStateSync: () => {},
    scheduleFetch: () => {},
    fetchCytobands: () => {},
    resolveChromName: (c) => (c === "chr1" ? "chr1" : null),
    setStatus: (m) => log.status.push(m),
    apiJson: async (url) => { log.api.push(url); return {}; },
    toEditPayloadOp: (op) => ({ op: op.op, start: op.start }),
    console: { warn: () => {}, log: () => {} },
    clearTimeout, setTimeout, AbortController, encodeURIComponent,
  }, extra);
  return ctx;
}
"""


def _run_node(body: str) -> None:
    node = shutil.which("node")
    if not node:
        pytest.skip("node not installed")
    script = PREAMBLE + "\n(async () => {\n" + body + "\nconsole.log('FIX_FRONTEND_OK');\n})()" + (
        ".catch((err) => { console.error(err); process.exit(1); });\n"
    )
    res = subprocess.run([node, "-e", script, str(APP_JS)], capture_output=True, text=True, timeout=30)
    assert res.returncode == 0, f"STDOUT:\n{res.stdout}\nSTDERR:\n{res.stderr}"
    assert "FIX_FRONTEND_OK" in res.stdout


def test_session_restore_cancels_every_viewport_fetch():
    _run_node(r"""
  const state = makeState();
  const fired = [];
  const ctrls = {};
  for (const [key, ctrlKey] of [["fetchTimer", "abortCtrl"], ["modelFetchTimer", "modelAbortCtrl"],
                                ["model2dFetchTimer", "model2dAbortCtrl"], ["hicFetchTimer", "hicAbortCtrl"]]) {
    state[key] = setTimeout(() => fired.push(key), 5);
    ctrls[ctrlKey] = state[ctrlKey] = new AbortController();
  }
  state.modelPending = { a: true };
  state.model2dPending = { b: true };
  state.hicPending = { c: true };
  state.hicHoverAnchors = { bp1: 1, bp2: 2 };
  state.hicViewSeq = 7;
  const ctx = load(sessionCtx(state), SESSION_FNS);
  assert.equal(await ctx.applySession({ tracks: [] }), true);
  await sleep(30);
  assert.deepEqual(fired, []);
  for (const [name, c] of Object.entries(ctrls)) assert.equal(c.signal.aborted, true, name);
  for (const k of ["modelPending", "model2dPending", "hicPending"]) assert.deepEqual(plain(state[k]), {}, k);
  assert.equal(state.hicHoverAnchors, null);
  assert.equal(state.hicViewSeq, 7, "sequence counters must not be reset");
""")


def test_malformed_session_entries_are_skipped():
    _run_node(r"""
  const state = makeState({ trackMap: { t1: { type: "dense", bin_size: 20 } } });
  state.meta.has_genes = true;
  const ctx = load(sessionCtx(state), SESSION_FNS);
  const junk = [null, 5, "x", [], true];
  const ok = await ctx.applySession({
    tracks: [...junk, { kind: "track", track: "t1", hlines: [null, { y: 1 }] }, { kind: "genes" }],
    trackGroups: [null, "g"],
    vtracks: [null],
    seqEdits: [null, { id: "e1", ops: [null] }],
    modelVtracks: 5,
    customPssms: "abc",
  });
  assert.equal(ok, true);
  assert.deepEqual(plain(state.tracks.map((t) => t.kind)), ["track", "genes"]);
  assert.deepEqual(plain(state.tracks[0].hlines), [{ y: 1 }]);
  assert.deepEqual(plain(state.trackGroups), {});
  assert.deepEqual(ctx.log.api, [], "nothing malformed may reach the backend");
  assert.match(state.statusNotice, /^Session warning: /);
  assert.equal(state.sessionReady, true);

  // Non-array containers must not throw either.
  assert.equal(await ctx.applySession({ tracks: [], vtracks: {}, seqEdits: {}, trackGroups: 3 }), true);
""")


def test_restored_track_display_defaults():
    _run_node(r"""
  const state = makeState({
    trackMap: { d: { type: "dense" }, s: { type: "sparse" } },
    track2dMap: { h: {} },
  });
  const ctx = load(sessionCtx(state), SESSION_FNS);
  await ctx.applySession({ tracks: [
    { kind: "track", track: "d" }, { kind: "track", track: "s" }, { kind: "expr", expr: "d+1" },
    { kind: "hic", track: "h" }, { kind: "model_hic", modelAlias: "m", editId: "e", diffMode: true },
  ] });
  const [d, s, e, hic, mhic] = state.tracks;
  assert.deepEqual([d.style, s.style, e.style], ["area", "bar", "area"]);
  for (const t of [d, s, e]) {
    assert.equal(t.scaleMode, "auto");
    assert.equal(t.smoothWindow, 0);
    assert.equal(t.zscore, false);
    assert.deepEqual(plain(t.hlines), []);
  }
  for (const t of [hic, mhic]) {
    assert.deepEqual(
      [t.displayMode, t.arcTopK, t.arcRank, t.orientation, t.maxDist, t.transform, t.scaleMode, t.contrast],
      ["triangle", 80, "enriched", "upright", "auto", "none", "p98", 1]
    );
  }
  assert.deepEqual([hic.colormap, mhic.colormap], ["fall", "bwr"]);
""")


def test_failed_restore_falls_back_and_keeps_autosave():
    _run_node(r"""
  const state = makeState({
    trackMap: { d: { type: "dense" }, s: { type: "sparse" } },
  });
  state.meta.has_genes = true;
  state.meta.tracks = [{ name: "d", type: "dense" }, { name: "s", type: "sparse" }];
  const writes = [];
  const ctx = sessionCtx(state, {
    localStorage: { setItem: (k, v) => writes.push(v) },
    sessionStorageKey: () => "k",
    serializeSession: () => ({ tracks: state.tracks }),
    syncSidebarActiveStates: () => {},
  });
  // The real autosave path runs from both renderTrackList and scheduleFetch.
  ctx.renderTrackList = () => ctx.scheduleAutoSave();
  ctx.scheduleFetch = () => ctx.scheduleAutoSave();
  load(ctx, [...SESSION_FNS, "scheduleAutoSave", "markUserEdited", "addSignalTrack",
             "loadDefaultStarterTracks", "cancelPendingSaves", "applySessionOrStarters"]);

  // JSON-expressible input that makes applySession throw (string conversion of `kind`).
  const poison = JSON.parse('{"tracks":[{"kind":{"toString":1}}]}');
  for (const bad of [poison, { nope: 1 }]) {
    assert.equal(await ctx.applySessionOrStarters(bad, {}), false);
    await sleep(350);
    assert.deepEqual(writes, [], "the stored autosave must be preserved");
    assert.deepEqual(plain(state.tracks.map((t) => t.kind)), ["genes", "track", "track"]);
    assert.equal(state.sessionReady, true);
    assert.equal(state.suppressAutoSaveUntilEdit, true);
    assert.match(ctx.log.status.at(-1), /Could not restore session/);
  }

  // Positive control: the next user edit re-enables autosave.
  ctx.markUserEdited();
  ctx.scheduleAutoSave();
  await sleep(350);
  assert.equal(writes.length, 1);
""")


def test_starter_tracks_notice_when_no_track_is_typed():
    _run_node(r"""
  const added = [];
  const state = makeState();
  const ctx = load({
    state,
    genId: (p) => p,
    addSignalTrack: (n) => added.push(n),
  }, ["loadDefaultStarterTracks"]);

  state.meta = { has_genes: true, tracks: [{ name: "a", type: "unknown" }] };
  ctx.loadDefaultStarterTracks();
  assert.deepEqual(added, []);
  assert.deepEqual(plain(state.tracks.map((t) => t.kind)), ["genes"]);
  assert.match(state.statusNotice, /add tracks from/);

  state.statusNotice = "";
  state.meta = { tracks: [{ name: "a", type: "unknown" }, { name: "b", type: "sparse" }] };
  ctx.loadDefaultStarterTracks();
  assert.deepEqual(added, ["b"]);
  assert.equal(state.statusNotice, "");

  state.meta = { tracks: [] };
  ctx.loadDefaultStarterTracks();
  assert.equal(state.statusNotice, "");
""")


def test_fetch_status_shows_notice_once_and_records_width():
    _run_node(r"""
  const state = makeState({ statusNotice: "hello notice" });
  const status = [];
  const ctx = load({
    state, VIEW_SEQ: 0, VIEW_CLIENT_ID: "c",
    R: { formatCoord: String, formatBp: String },
    getCanvasWidth: () => 777,
    isTrackInCollapsedGroup: () => false,
    isModelSignalTrack: () => false,
    scheduleModelFetch: () => {}, scheduleModel2dFetch: () => {}, scheduleHicFetch: () => {},
    updateTrackBadges: () => {}, redrawAll: () => {},
    setStatus: (m) => status.push(m),
    performance, AbortController,
  }, ["fetchViewportData"]);
  await ctx.fetchViewportData(true);
  assert.equal(state.fetchedWidthPx, 777);
  assert.match(status.at(-1), /hello notice$/);
  await ctx.fetchViewportData(true);
  assert.doesNotMatch(status.at(-1), /hello notice/);
""")


def test_viewport_schedulers():
    _run_node(r"""
  const calls = [];
  const status = [];
  const stats = [];
  const state = makeState();
  const ctx = {
    state,
    VIEW_CLIENT_ID: "vc",
    R: { formatCoord: String, formatBp: (n) => `${n}bp` },
    apiJson: (url, opts) => new Promise((resolve, reject) => calls.push({ url, opts, resolve, reject })),
    updateTrackBadges: () => {}, redrawAll: () => {},
    setStatus: (m) => status.push(m),
    applyModelStats: (s) => stats.push(s),
    performance, AbortController, setTimeout, clearTimeout,
  };
  const names = ["buildSignalTrackReq", "scheduleModelFetch", "scheduleModel2dFetch", "scheduleHicFetch"];
  if (/function scheduleKindFetch\(/.test(appSrc)) names.push("cancelKindFetch", "scheduleKindFetch");
  load(ctx, names);

  const signalReq = {
    id: "a", kind: "model", track: null, tracks: null, expr: null, pssm_id: null, model_alias: "m",
    head: "h", edit_id: null, vtrack_name: null, stride: null, strand_mode: "bidirect", prior: null,
    rel_thresh: null, func: null, nan_as_zero: false, sshift: 0, eshift: 0,
  };
  const cases = [
    {
      fn: "scheduleModelFetch", kind: "model", client: "ml", url: "/api/signals", dest: "signals", label: "ML",
      tracks: [{ id: "a", kind: "model", modelAlias: "m", head: "h" }, { id: "b", kind: "model" }],
      first: signalReq,
    },
    {
      fn: "scheduleModel2dFetch", kind: "model2d", client: "ml2d", url: "/api/models/vplot2d", dest: "fragments",
      label: "ML 2D",
      tracks: [{ id: "a", kind: "model_2d", modelAlias: "m", editId: "e", diffMode: true }, { id: "b" }],
      first: { id: "a", model_alias: "m", feature: "cuts", min_len: 20, max_len: 300, bias_free: false,
               scale: "expected", edit_id: "e", diff_mode: true },
    },
    {
      fn: "scheduleHicFetch", kind: "hic", client: "hic", url: "/api/hic", dest: "hic", label: "Hi-C",
      tracks: [{ id: "a", kind: "model_hic", modelAlias: "m" }, { id: "b", kind: "hic", track: "t", maxDist: "500" }],
      first: { id: "a", kind: "model_hic", model_alias: "m", head: "contact_maps:mean", edit_id: null,
               diff_mode: false },
      second: { id: "b", kind: "misha_2d", track: "t", binsize: "auto", func: "auto", norm: "none", max_dist: 500 },
    },
  ];

  for (const c of cases) {
    const pending = () => Object.keys(state[`${c.kind}Pending`]).sort();
    const go = (tracks, delay) => ctx[c.fn](tracks, "chr1", 10, 110, 800, delay);
    calls.length = 0;
    state.tracks = [...c.tracks];

    go(c.tracks, 0);
    assert.equal(calls.length, 1);
    assert.equal(calls[0].url, c.url);
    assert.equal(calls[0].opts.method, "POST");
    assert.equal(calls[0].opts.headers["X-View-Client"], `vc:${c.client}`);
    assert.equal(calls[0].opts.headers["X-View-Seq"], "1");
    const body = JSON.parse(calls[0].opts.body);
    assert.deepEqual([body.chrom, body.start, body.end, body.width_px], ["chr1", 10, 110, 800]);
    assert.deepEqual(body.tracks[0], c.first);
    if (c.second) assert.deepEqual(body.tracks[1], c.second);
    assert.deepEqual(pending(), ["a", "b"]);

    // A newer request aborts the older one, whose late response is ignored.
    go(c.tracks, 0);
    assert.equal(calls[0].opts.signal.aborted, true);
    assert.equal(calls[1].opts.headers["X-View-Seq"], "2");
    calls[0].resolve({ tracks: [{ id: "a", stale: true }] });
    await sleep(0);
    assert.equal(state.data[c.dest].a, undefined);

    // Success: a track removed mid-flight gets no data.
    state.tracks = [c.tracks[0]];
    calls[1].resolve({ tracks: [{ id: "a", v: 1 }, { id: "b", v: 2 }], model_stats: "S" });
    await sleep(0);
    assert.equal(state.data[c.dest].a.v, 1);
    assert.equal(state.data[c.dest].b, undefined);
    assert.deepEqual(pending(), []);
    assert.equal(stats.at(-1), "S");
    assert.ok(status.at(-1).startsWith(`chr1:10-110 (100bp) \u2022 ${c.label} 2 tracks in `), status.at(-1));

    // Failure.
    state.tracks = [...c.tracks];
    go(c.tracks, 0);
    calls[2].reject(new Error("boom"));
    await sleep(0);
    assert.equal(state.data[c.dest].a.error, "boom");
    assert.equal(state.data[c.dest].b.error, "boom");
    assert.deepEqual(pending(), []);
    assert.equal(status.at(-1), `${c.label} query error: boom`);

    // Superseded-on-server responses stay silent.
    const before = status.length;
    delete state.data[c.dest].a;
    go(c.tracks, 0);
    calls[3].reject(Object.assign(new Error("stale"), { name: "StaleError" }));
    await sleep(0);
    assert.equal(status.length, before);
    assert.equal(state.data[c.dest].a, undefined);

    // Debounced request: tracks gone before the timer fires means no request.
    go(c.tracks, 10);
    assert.equal(calls.length, 4);
    state.tracks = [];
    await sleep(40);
    assert.equal(calls.length, 4);
    assert.deepEqual(pending(), []);

    // An empty list cancels a waiting request.
    state.tracks = [...c.tracks];
    go(c.tracks, 10);
    go([], 10);
    await sleep(40);
    assert.equal(calls.length, 4);
    assert.deepEqual(pending(), []);
  }
""")


def test_resize_refetches_only_after_a_meaningful_width_change():
    _run_node(r"""
  let width = 1000, fetches = 0;
  const state = makeState({ fetchedWidthPx: 1000, sessionReady: true });
  const ctx = load({
    state, setTimeout, clearTimeout,
    getCanvasWidth: () => width,
    scheduleFetch: () => { fetches++; state.fetchedWidthPx = width; },
  }, ["scheduleResizeRefetch"]);

  width = 1010;
  ctx.scheduleResizeRefetch();
  await sleep(350);
  assert.equal(fetches, 0);

  // Small steps accumulate against the fetched width, and a burst fetches once.
  for (const w of [1020, 1030, 1040]) { width = w; ctx.scheduleResizeRefetch(); }
  await sleep(350);
  assert.equal(fetches, 1);

  state.sessionReady = false;
  width = 400;
  ctx.scheduleResizeRefetch();
  await sleep(350);
  assert.equal(fetches, 1);

  assert.match(appSrc, /addEventListener\("resize", \(\) => \{\s*redrawAll\(\);\s*scheduleResizeRefetch\(\);/);
""")


def test_motif_hit_tooltip_sequence_orientation():
    _run_node(r"""
  const ctx = load({}, ["hitSequenceForDisplay"]);
  const oriented = ctx.hitSequenceForDisplay({ strand: -1, seq: "AACG", match_seq: "CGTT" });
  assert.equal(oriented.seq, "CGTT");
  assert.match(oriented.label, /motif/);
  const fallback = ctx.hitSequenceForDisplay({ strand: -1, seq: "AACG" });
  assert.equal(fallback.seq, "AACG");
  assert.match(fallback.label, /\+ strand/);
  assert.match(appSrc, /escapeHtml\(shown\.seq\)/);
""")


def test_minimum_span_matches_server():
    _run_node(r"""
  const ctx = load({ state: { chromSizes: { chr1: 1000 } } }, ["clampRegion"]);
  const span = (s, e) => { const r = ctx.clampRegion("chr1", s, e); return [r.start, r.end]; };
  assert.deepEqual(span(100, 110), [100, 110]);
  assert.deepEqual(span(100, 104), [97, 107]);
  assert.deepEqual(span(0, 2), [0, 10]);
  assert.deepEqual(span(998, 1000), [990, 1000]);
""")


def test_fallback_disarms_saves_armed_before_the_failure():
    _run_node(r"""
  const state = makeState();
  const writes = [];
  const urlWrites = [];
  const ctx = sessionCtx(state, {
    localStorage: { setItem: (k, v) => writes.push(v) },
    sessionStorageKey: () => "k",
    serializeSession: () => ({ tracks: state.tracks }),
    loadDefaultStarterTracks: () => { state.tracks = []; },
  });
  // The real renderTrackList arms the autosave first and can throw afterwards.
  let renders = 0;
  ctx.renderTrackList = () => {
    ctx.scheduleAutoSave();
    if (++renders === 1) {
      state.urlSyncTimer = setTimeout(() => urlWrites.push("sync"), 250);
      state.urlHashTimer = setTimeout(() => urlWrites.push("hash"), 250);
      throw new TypeError("late failure");
    }
  };
  load(ctx, [...SESSION_FNS, "scheduleAutoSave", "cancelPendingSaves", "applySessionOrStarters"]);
  assert.equal(await ctx.applySessionOrStarters({ tracks: [] }, {}), false);
  await sleep(350);
  assert.deepEqual(writes, [], "a save armed before the failure must not fire");
  assert.deepEqual(urlWrites, []);
""")


def test_untrusted_scale_mode_and_chrom_are_neutralised():
    _run_node(r"""
  const state = makeState({ trackMap: { d: { type: "dense" } }, track2dMap: { h: {} } });
  const ctx = load(sessionCtx(state), [...SESSION_FNS, "resolveChromName"]);
  await ctx.applySession({ tracks: [
    { kind: "track", track: "d", scaleMode: 5 }, { kind: "hic", track: "h", scaleMode: {} },
  ] });
  assert.deepEqual(plain(state.tracks.map((t) => t.scaleMode)), ["auto", "p98"]);
  assert.equal(ctx.resolveChromName(JSON.parse('{"toString":1}')), null);
  assert.equal(ctx.resolveChromName("chr1"), "chr1");
""")


def test_apply_session_preserves_vtrack_params_heights_and_shared_scale():
    _run_node(r"""
  const state = makeState({
    trackMap: { d: { type: "dense" }, s: { type: "sparse" } },
    track2dMap: { h: {} },
    pssmMap: { P1: { id: "P1", name: "Motif" } },
  });
  state.meta.has_genes = true;
  state.meta.intervals = ["iv1"];
  const calls = [];
  const ctx = load(sessionCtx(state, {
    apiJson: async (url, opts) => {
      calls.push({ url, body: opts?.body ? JSON.parse(opts.body) : null });
      if (url === "/api/vtracks") return { vtracks: [{ name: "vt_q", src: "d", func: "quantile", params: 0.9 }] };
      return {};
    },
  }), SESSION_FNS);
  await ctx.applySession({
    vtracks: [{ name: "vt_q", src: "d", func: "quantile", params: 0.9 }],
    trackGroups: [{ id: "g1", label: "Synced", sharedScale: true }],
    tracks: [
      { kind: "interval", intervalName: "iv1" },
      { kind: "genes" },
      { kind: "track", track: "d", groupId: "g1" },
      { kind: "track", track: "s", groupId: "g1", scaleMode: "fixed", yMin: 0, yMax: 5 },
      { kind: "expr", expr: "d+1", groupId: "g1" },
      { kind: "pwm", pssmId: "P1", groupId: "g1" },
      { kind: "model", modelAlias: "m", head: "h", groupId: "g1" },
      { kind: "pssm_hits", pssmId: "P1" },
      { kind: "heatmap", tracks: ["d"] },
      { kind: "fragments", fragAlias: "f" },
      { kind: "model_2d", modelAlias: "m" },
      { kind: "hic", track: "h" },
      { kind: "model_hic", modelAlias: "m", head: "c" },
    ],
  });
  const vtCall = calls.find((c) => c.url === "/api/vtracks");
  assert.ok(vtCall, "vtrack creation must be posted");
  assert.equal(vtCall.body.params, 0.9);
  const heights = state.tracks.map((t) => t.height);
  assert.deepEqual(heights, [54, 78, 86, 86, 92, 80, 86, 52, 156, 156, 156, 170, 170]);
  const newGid = Object.keys(state.trackGroups)[0];
  assert.equal(state.tracks[2].scaleMode, `group:${newGid}`);
  assert.equal(state.tracks[3].scaleMode, "fixed");
  assert.equal(state.tracks[4].scaleMode, `group:${newGid}`);
  assert.equal(state.tracks[5].scaleMode, `group:${newGid}`);
  assert.equal(state.tracks[6].scaleMode, `group:${newGid}`);
""")


def test_model_2d_feature_dropdown_uses_model_alias():
    src = APP_JS.read_text(encoding="utf-8")
    frag_start = src.index('} else if (t.kind === "fragments") {')
    m2d_start = src.index('} else if (t.kind === "model_2d") {')
    hic_start = src.index('} else if (t.kind === "hic") {')
    frag_block = src[frag_start:m2d_start]
    m2d_block = src[m2d_start:hic_start]
    assert "t.fragAlias" in frag_block
    assert "t.modelAlias" in m2d_block
    assert "t.fragAlias" not in m2d_block


def test_copy_clipboard_fallback_reports_failure():
    _run_node(r"""
  const statuses = [];
  let mode = "false";
  const ctx = load({
    navigator: { clipboard: { writeText: async () => { throw new Error("denied"); } } },
    document: {
      body: { appendChild: () => {}, removeChild: () => {} },
      createElement: () => ({ value: "", select: () => {} }),
      execCommand: () => {
        if (mode === "throw") throw new Error("blocked");
        return mode === "true";
      },
    },
    setStatus: (m) => statuses.push(m),
  }, ["copyTextToClipboard"]);
  await ctx.copyTextToClipboard("abc", "Copied!");
  mode = "throw";
  await ctx.copyTextToClipboard("abc", "Copied!");
  mode = "true";
  await ctx.copyTextToClipboard("abc", "Copied!");
  assert.deepEqual(statuses, ["Could not copy to clipboard", "Could not copy to clipboard", "Copied!"]);
""")
