"""Behavioural tests for the frontend review fixes and full static JS module wiring."""

import json
import re
import shutil
import subprocess
from pathlib import Path

import pytest

STATIC_DIR = Path(__file__).resolve().parent.parent / "misha_browser" / "static"
INDEX_HTML = STATIC_DIR / "index.html"
APP_JS = STATIC_DIR / "app.js"

PREAMBLE = r"""
const fs = require("fs");
const path = require("path");
const vm = require("vm");
const assert = require("assert");

const staticDir = process.argv[1];
const appSrc = fs.readFileSync(path.join(staticDir, "app.js"), "utf8");
const MishaUtils = require(path.join(staticDir, "utils.js"));
const MishaFetch = require(path.join(staticDir, "fetch.js"));
const MishaSessions = require(path.join(staticDir, "sessions.js"));
const MishaGroups = require(path.join(staticDir, "groups.js"));

globalThis.window = {
  location: { href: "http://127.0.0.1/", hash: "", pathname: "/", search: "" },
};
globalThis.history = { replaceState() {} };
globalThis.localStorage = { getItem: () => null, setItem() {}, removeItem() {} };
globalThis.console = Object.assign({}, console, { warn: () => {} });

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

function loadAppFns(ctx, names) {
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
    saveTimer: null, urlSyncTimer: null, urlHashTimer: null, urlSyncSeq: 0, dbSwitchGen: 0,
    urlStateToken: "", sessionReady: false, suppressAutoSaveUntilEdit: false,
    hicHoverAnchors: null, history: [], historyIdx: -1, theme: "dark",
    colorIdx: 0, nextId: 1,
  }, extra);
}

function sessionCtx(state, extra = {}) {
  let id = 0;
  const log = { status: [], api: [] };
  if (extra.localStorage) {
    globalThis.localStorage = extra.localStorage;
    delete extra.localStorage;
  }
  const ctx = Object.assign({
    state,
    el: {},
    VIEW_CLIENT_ID: "test",
    log,
    MAX_HEATMAP_TRACKS: MishaUtils.MAX_HEATMAP_TRACKS,
    genId: (p) => `${p}_${++id}`,
    nextColor: () => "#38bdf8",
    safeNum: MishaUtils.safeNum,
    safeColor: MishaUtils.safeColor,
    safeDecodeURIComponent: MishaUtils.safeDecodeURIComponent,
    bytesToBase64Url: MishaUtils.bytesToBase64Url,
    base64UrlToBytes: MishaUtils.base64UrlToBytes,
    localStorage: globalThis.localStorage,
    isSessionEntry: MishaUtils.isSessionEntry,
    sessionEntries: MishaUtils.sessionEntries,
    applySignalDisplayDefaults: MishaUtils.applySignalDisplayDefaults,
    applyHicDisplayDefaults: MishaUtils.applyHicDisplayDefaults,
    toEditPayloadOp: MishaUtils.toEditPayloadOp,
    normalizeTrackGroupContiguity: () => MishaGroups.normalizeTrackGroupContiguity(state),
    closeTrackPopover: () => {},
    syncModelIndexes: () => {},
    collectActiveModelVtracks: () => [],
    renderSidebar: () => {},
    renderTrackList: () => {},
    syncTopbar: () => {},
    scheduleFetch: () => {},
    fetchCytobands: () => {},
    resolveChromName: (c) => (c === "chr1" ? "chr1" : null),
    setStatus: (m) => log.status.push(m),
    apiJson: async (url) => { log.api.push(url); return {}; },
    R: { formatCoord: String, formatBp: String },
    getCanvasWidth: () => 800,
    isTrackInCollapsedGroup: () => false,
    isModelSignalTrack: () => false,
    updateTrackBadges: () => {},
    redrawAll: () => {},
    clearTimeout, setTimeout, AbortController, encodeURIComponent,
  }, extra);
  loadAppFns(ctx, ["clampRegion"]);
  const fetchMod = MishaFetch.create(ctx);
  ctx.cancelKindFetch = fetchMod.cancelKindFetch;
  ctx.cancelViewportFetches = fetchMod.cancelViewportFetches;
  const sessMod = MishaSessions.create(ctx);
  Object.assign(ctx, sessMod);
  ctx.sess = sessMod;
  return ctx;
}
"""


def _run_node(body: str) -> None:
    node = shutil.which("node")
    if not node:
        pytest.skip("node not installed")
    script = (
        PREAMBLE
        + "\n(async () => {\n"
        + body
        + "\nconsole.log('FIX_FRONTEND_OK');\n})()"
        + ".catch((err) => { console.error(err); process.exit(1); });\n"
    )
    res = subprocess.run([node, "-e", script, str(STATIC_DIR)], capture_output=True, text=True, timeout=30)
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
  const ctx = sessionCtx(state);
  assert.equal(await ctx.applySession({ tracks: [] }), true);
  await sleep(30);
  assert.deepEqual(fired, []);
  for (const [name, c] of Object.entries(ctrls)) assert.equal(c.signal.aborted, true, name);
  for (const k of ["modelPending", "model2dPending", "hicPending"]) assert.deepEqual(plain(state[k]), {}, k);
  assert.equal(state.hicHoverAnchors, null);
  assert.equal(state.hicViewSeq, 7, "sequence counters must not be reset");
  ctx.cancelPendingSaves();
""")


def test_malformed_session_entries_are_skipped():
    _run_node(r"""
  const state = makeState({ trackMap: { t1: { type: "dense", bin_size: 20 } } });
  state.meta.has_genes = true;
  const ctx = sessionCtx(state);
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
  ctx.cancelPendingSaves();
""")


def test_restored_track_display_defaults():
    _run_node(r"""
  const state = makeState({
    trackMap: { d: { type: "dense" }, s: { type: "sparse" } },
    track2dMap: { h: {} },
  });
  const ctx = sessionCtx(state);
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
  ctx.cancelPendingSaves();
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
    localStorage: { getItem: () => null, setItem: (k, v) => writes.push(v), removeItem: () => {} },
    syncSidebarActiveStates: () => {},
    addSignalTrack: (name) => state.tracks.push({ id: ctx.genId("tr"), kind: "track", track: name }),
  });
  // The real autosave path runs from both renderTrackList and scheduleFetch.
  ctx.renderTrackList = () => ctx.scheduleAutoSave();
  ctx.scheduleFetch = () => ctx.scheduleAutoSave();
  const markCtx = loadAppFns({ state }, ["markUserEdited"]);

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
  markCtx.markUserEdited();
  ctx.scheduleAutoSave();
  await sleep(350);
  assert.equal(writes.length, 1);
  ctx.cancelPendingSaves();
""")


def test_starter_tracks_notice_when_no_track_is_typed():
    _run_node(r"""
  const added = [];
  const state = makeState();
  const sess = MishaSessions.create({
    state,
    el: {},
    genId: (p) => p,
    addSignalTrack: (n) => added.push(n),
  });

  state.meta = { has_genes: true, tracks: [{ name: "a", type: "unknown" }] };
  sess.loadDefaultStarterTracks();
  assert.deepEqual(added, []);
  assert.deepEqual(plain(state.tracks.map((t) => t.kind)), ["genes"]);
  assert.match(state.statusNotice, /add tracks from/);

  state.statusNotice = "";
  state.meta = { tracks: [{ name: "a", type: "unknown" }, { name: "b", type: "sparse" }] };
  sess.loadDefaultStarterTracks();
  assert.deepEqual(added, ["b"]);
  assert.equal(state.statusNotice, "");

  state.meta = { tracks: [] };
  sess.loadDefaultStarterTracks();
  assert.equal(state.statusNotice, "");
""")


def test_fetch_status_shows_notice_once_and_records_width():
    _run_node(r"""
  const state = makeState({ statusNotice: "hello notice" });
  const status = [];
  const fetchMod = MishaFetch.create({
    state,
    el: {},
    VIEW_CLIENT_ID: "c",
    R: { formatCoord: String, formatBp: String },
    getCanvasWidth: () => 777,
    isTrackInCollapsedGroup: () => false,
    isModelSignalTrack: () => false,
    updateTrackBadges: () => {},
    redrawAll: () => {},
    setStatus: (m) => status.push(m),
  });
  await fetchMod.fetchViewportData(true);
  assert.equal(state.fetchedWidthPx, 777);
  assert.match(status.at(-1), /hello notice$/);
  await fetchMod.fetchViewportData(true);
  assert.doesNotMatch(status.at(-1), /hello notice/);
""")


def test_viewport_schedulers():
    _run_node(r"""
  const calls = [];
  const status = [];
  const metaEl = { textContent: "" };
  const origFetch = globalThis.fetch;
  const origDoc = globalThis.document;
  globalThis.fetch = (url, opts) => new Promise((resolve, reject) => {
    calls.push({
      url,
      opts,
      resolveJson: (body, statusCode = 200) => resolve({
        ok: statusCode >= 200 && statusCode < 300,
        status: statusCode,
        json: async () => body,
      }),
      reject,
    });
  });
  globalThis.document = { getElementById: (id) => (id === "ml_stats_m" ? metaEl : null) };
  try {
    const state = makeState();
    state.meta.models = [{ alias: "m", n_forward_passes: 0, n_windows_scored: 0, n_emb_cache_hits: 0 }];
    const fetchMod = MishaFetch.create({
      state,
      el: {},
      VIEW_CLIENT_ID: "vc",
      R: { formatCoord: String, formatBp: (n) => `${n}bp` },
      formatModelStatsText: MishaUtils.formatModelStatsText,
      updateTrackBadges: () => {},
      redrawAll: () => {},
      setStatus: (m) => status.push(m),
    });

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
      const go = (tracks, delay) => fetchMod[c.fn](tracks, "chr1", 10, 110, 800, delay);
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
      calls[0].resolveJson({ tracks: [{ id: "a", stale: true }] });
      await sleep(0);
      assert.equal(state.data[c.dest].a, undefined);

      // Success: a track removed mid-flight gets no data; model_stats updates state and DOM.
      state.tracks = [c.tracks[0]];
      calls[1].resolveJson({
        tracks: [{ id: "a", v: 1 }, { id: "b", v: 2 }],
        model_stats: { m: { n_forward_passes: 2, n_windows_scored: 5, n_emb_cache_hits: 1 } },
      });
      await sleep(0);
      assert.equal(state.data[c.dest].a.v, 1);
      assert.equal(state.data[c.dest].b, undefined);
      assert.deepEqual(pending(), []);
      assert.equal(state.meta.models[0].n_forward_passes, 2);
      assert.equal(state.meta.models[0].n_windows_scored, 5);
      assert.equal(state.meta.models[0].n_emb_cache_hits, 1);
      assert.equal(metaEl.textContent, "2 fwd / 5 win (1 emb-hit)");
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

      // Superseded-on-server (HTTP 409 -> StaleError) responses stay silent.
      const before = status.length;
      delete state.data[c.dest].a;
      go(c.tracks, 0);
      calls[3].resolveJson({}, 409);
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
  } finally {
    globalThis.fetch = origFetch;
    globalThis.document = origDoc;
  }
""")


def test_resize_refetches_only_after_a_meaningful_width_change():
    _run_node(r"""
  let width = 1000, fetches = 0;
  const state = makeState({ fetchedWidthPx: 1000, sessionReady: true });
  const fetchMod = MishaFetch.create({
    state,
    el: {},
    VIEW_CLIENT_ID: "resize",
    R: { formatCoord: String, formatBp: String },
    getCanvasWidth: () => width,
    scheduleAutoSave: () => { fetches++; },
    isTrackInCollapsedGroup: () => false,
    isModelSignalTrack: () => false,
    updateTrackBadges: () => {},
    redrawAll: () => {},
    setStatus: () => {},
  });

  width = 1010;
  fetchMod.scheduleResizeRefetch();
  await sleep(350);
  assert.equal(fetches, 0);

  // Small steps accumulate against the fetched width, and a burst fetches once.
  for (const w of [1020, 1030, 1040]) { width = w; fetchMod.scheduleResizeRefetch(); }
  await sleep(350);
  assert.equal(fetches, 1);
  assert.equal(state.fetchedWidthPx, 1040);

  state.sessionReady = false;
  width = 400;
  fetchMod.scheduleResizeRefetch();
  await sleep(350);
  assert.equal(fetches, 1);

  assert.match(appSrc, /addEventListener\("resize", \(\) => \{\s*redrawAll\(\);\s*scheduleResizeRefetch\(\);/);
""")


def test_motif_hit_tooltip_sequence_orientation():
    _run_node(r"""
  const ctx = loadAppFns({}, ["hitSequenceForDisplay"]);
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
  const ctx = loadAppFns({ state: { chromSizes: { chr1: 1000 } } }, ["clampRegion"]);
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
    localStorage: { getItem: () => null, setItem: (k, v) => writes.push(v), removeItem: () => {} },
  });
  // The real renderTrackList arms the autosave first and can throw afterwards.
  let renders = 0;
  ctx.renderTrackList = () => {
    ctx.scheduleAutoSave();
    if (++renders === 1) {
      if (state.urlSyncTimer) clearTimeout(state.urlSyncTimer);
      state.urlSyncTimer = setTimeout(() => urlWrites.push("sync"), 250);
      state.urlHashTimer = setTimeout(() => urlWrites.push("hash"), 250);
      throw new TypeError("late failure");
    }
  };
  assert.equal(await ctx.applySessionOrStarters({ tracks: [] }, {}), false);
  await sleep(350);
  assert.deepEqual(writes, [], "a save armed before the failure must not fire");
  assert.deepEqual(urlWrites, []);
  ctx.cancelPendingSaves();
""")


def test_untrusted_scale_mode_and_chrom_are_neutralised():
    _run_node(r"""
  const state = makeState({ trackMap: { d: { type: "dense" } }, track2dMap: { h: {} } });
  const resolver = loadAppFns({ state }, ["resolveChromName"]);
  const ctx = sessionCtx(state, { resolveChromName: resolver.resolveChromName });
  await ctx.applySession({ tracks: [
    { kind: "track", track: "d", scaleMode: 5 }, { kind: "hic", track: "h", scaleMode: {} },
  ] });
  assert.deepEqual(plain(state.tracks.map((t) => t.scaleMode)), ["auto", "p98"]);
  assert.equal(resolver.resolveChromName(JSON.parse('{"toString":1}')), null);
  assert.equal(resolver.resolveChromName("chr1"), "chr1");
  ctx.cancelPendingSaves();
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
  const ctx = sessionCtx(state, {
    apiJson: async (url, opts) => {
      calls.push({ url, body: opts?.body ? JSON.parse(opts.body) : null });
      if (url === "/api/vtracks") return { vtracks: [{ name: "vt_q", src: "d", func: "quantile", params: 0.9 }] };
      return {};
    },
  });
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
  ctx.cancelPendingSaves();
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
  const ctx = loadAppFns({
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


def test_all_static_modules_load_and_wire_cleanly_in_order():
    html = INDEX_HTML.read_text(encoding="utf-8")
    script_names = re.findall(r'<script\s+src="/static/([^"?]+\.js)(?:\?[^"]*)?"\s*></script>', html)
    assert len(script_names) == len(set(script_names)), f"Duplicate script tags in index.html: {script_names}"
    disk_js = sorted(p.name for p in STATIC_DIR.glob("*.js"))
    assert sorted(script_names) == disk_js, f"index.html scripts {sorted(script_names)} != static dir {disk_js}"
    assert script_names[0] == "renderer.js"
    assert script_names[-2] == "moodspy.js"
    assert script_names[-1] == "app.js"

    node = shutil.which("node")
    if not node:
        pytest.skip("node not installed")

    for name in script_names:
        chk = subprocess.run([node, "--check", str(STATIC_DIR / name)], capture_output=True, text=True, check=False)
        assert chk.returncode == 0, f"node --check failed on {name}:\n{chk.stderr}"

    smoke_js = r"""
const fs = require("fs");
const path = require("path");
const vm = require("vm");
const assert = require("assert");
const { performance } = require("perf_hooks");

const staticDir = process.argv[1];
const scriptNames = JSON.parse(process.argv[2]);

const errors = [];
const consoleErrors = [];
const fetchUrls = [];
const activeTimers = new Set();
const elements = new Map();
const storage = new Map();

function makeCanvasCtx() {
  return {
    font: "", fillStyle: "", strokeStyle: "", lineWidth: 1, globalAlpha: 1,
    textAlign: "", textBaseline: "", imageSmoothingEnabled: true,
    save() {}, restore() {}, beginPath() {}, closePath() {}, rect() {}, roundRect() {}, clip() {},
    moveTo() {}, lineTo() {}, quadraticCurveTo() {}, bezierCurveTo() {}, arc() {},
    stroke() {}, fill() {}, fillRect() {}, strokeRect() {}, clearRect() {},
    fillText() {}, strokeText() {}, setTransform() {}, setLineDash() {},
    translate() {}, scale() {}, rotate() {},
    measureText(s) { return { width: String(s).length * 6 }; },
    createLinearGradient() { return { addColorStop() {} }; },
    createImageData(w, h) { return { width: w, height: h, data: new Uint8ClampedArray(w * h * 4) }; },
    putImageData() {}, drawImage() {},
  };
}

function makeEl(id = "", tagName = "DIV") {
  const classes = new Set();
  const attrs = new Map();
  let parentEl = null;
  const el = {
    id,
    tagName,
    value: "",
    textContent: "",
    innerHTML: "",
    title: "",
    disabled: false,
    checked: false,
    width: 800,
    height: 80,
    scrollTop: 0,
    offsetWidth: 120,
    offsetHeight: 40,
    children: [],
    options: [],
    dataset: {},
    style: { setProperty() {}, removeProperty() {}, getPropertyValue() { return ""; } },
    classList: {
      add(...xs) { for (const x of xs) classes.add(x); },
      remove(...xs) { for (const x of xs) classes.delete(x); },
      contains(x) { return classes.has(x); },
      toggle(x, force) {
        const next = force !== undefined ? Boolean(force) : !classes.has(x);
        if (next) classes.add(x); else classes.delete(x);
        return next;
      },
    },
    setAttribute(k, v) { attrs.set(k, String(v)); },
    getAttribute(k) { return attrs.has(k) ? attrs.get(k) : null; },
    removeAttribute(k) { attrs.delete(k); },
    hasAttribute(k) { return attrs.has(k); },
    addEventListener() {},
    removeEventListener() {},
    dispatchEvent() { return true; },
    focus() {},
    blur() {},
    select() {},
    click() {},
    remove() {},
    appendChild(child) {
      el.children.push(child);
      if (child && child.id) elements.set(child.id, child);
      return child;
    },
    removeChild(child) { return child; },
    insertBefore(child) { return child; },
    replaceChildren() { el.children = []; },
    contains() { return false; },
    closest() { return null; },
    matches() { return false; },
    querySelector() { return makeEl("", "DIV"); },
    querySelectorAll() { return []; },
    get parentElement() {
      if (!parentEl) parentEl = makeEl("", "DIV");
      return parentEl;
    },
    getBoundingClientRect() { return { left: 0, top: 0, right: 800, bottom: 80, width: 800, height: 80 }; },
    getContext() { return makeCanvasCtx(); },
  };
  return el;
}

const getEl = (id) => {
  if (!elements.has(id)) elements.set(id, makeEl(id));
  return elements.get(id);
};

class StubURL extends URL {}
StubURL.createObjectURL = () => "blob:stub";
StubURL.revokeObjectURL = () => {};

const trackedSetTimeout = (fn, ms, ...args) => {
  const handle = setTimeout(() => {
    activeTimers.delete(handle);
    fn(...args);
  }, ms);
  activeTimers.add(handle);
  return handle;
};
const trackedClearTimeout = (handle) => {
  activeTimers.delete(handle);
  clearTimeout(handle);
};

const minimalMeta = {
  genome: "test_genome",
  db_path: "/tmp/test_db",
  chromosomes: [{ chrom: "chr1", size: 100000 }],
  tracks: [],
  tracks_2d: [],
  intervals: [],
  pssms: [],
  moodspy: {
    available: true,
    version: "test",
    allow_runtime_load: true,
    motifs_root: null,
    max_span: 200000,
    max_hits: 5000,
    default_p_cutoff: 5e-5,
    min_p_cutoff: 1e-10,
    max_p_cutoff: 0.1,
    supported_formats: ["auto", "jaspar", "pfm", "meme", "homer", "hocomoco", "transfac"],
  },
  motif_collections: [],
  vtracks: [],
  models: [],
  model_vtracks: [],
  seq_edits: [],
  fragments: [],
  has_genes: false,
  has_cytoband: false,
};

const sandbox = {
  location: { href: "http://127.0.0.1:8765/", hash: "", pathname: "/", search: "" },
  devicePixelRatio: 1,
  innerWidth: 1280,
  innerHeight: 800,
  document: {
    documentElement: makeEl("html", "HTML"),
    body: makeEl("body", "BODY"),
    getElementById: getEl,
    querySelector: () => makeEl("", "DIV"),
    querySelectorAll: () => [],
    createElement: (tag) => makeEl("", String(tag).toUpperCase()),
    createDocumentFragment: () => makeEl("", "#FRAGMENT"),
    addEventListener() {},
    removeEventListener() {},
  },
  localStorage: {
    getItem: (k) => (storage.has(k) ? storage.get(k) : null),
    setItem: (k, v) => { storage.set(k, String(v)); },
    removeItem: (k) => { storage.delete(k); },
    clear: () => { storage.clear(); },
  },
  history: {
    replaceState(_state, _title, url) {
      if (typeof url === "string") {
        const idx = url.indexOf("#");
        sandbox.location.hash = idx >= 0 ? url.slice(idx) : "";
        sandbox.location.href = `http://127.0.0.1:8765/${sandbox.location.hash}`;
      }
    },
  },
  navigator: { clipboard: { writeText: async () => {} } },
  fetch: async (url) => {
    const s = String(url);
    fetchUrls.push(s);
    if (s === "/api/meta") {
      return { ok: true, status: 200, json: async () => minimalMeta };
    }
    if (s.startsWith("/api/cytobands")) {
      return { ok: true, status: 200, json: async () => ({ size: 100000, bands: [] }) };
    }
    return { ok: true, status: 200, json: async () => ({ tracks: [], genes: [], items: [] }) };
  },
  performance,
  URL: StubURL,
  URLSearchParams,
  AbortController,
  TextEncoder,
  TextDecoder,
  CompressionStream,
  DecompressionStream,
  Blob,
  Intl,
  btoa,
  atob,
  requestAnimationFrame: (fn) => trackedSetTimeout(fn, 0),
  cancelAnimationFrame: trackedClearTimeout,
  setTimeout: trackedSetTimeout,
  clearTimeout: trackedClearTimeout,
  addEventListener() {},
  removeEventListener() {},
  console: {
    log: () => {},
    warn: () => {},
    error: (...args) => consoleErrors.push(args.map(String).join(" ")),
  },
};
sandbox.window = sandbox;
vm.createContext(sandbox);

const onUncaught = (err) => errors.push(`uncaughtException: ${err && err.stack || err}`);
const onUnhandled = (err) => errors.push(`unhandledRejection: ${err && err.stack || err}`);
process.on("uncaughtException", onUncaught);
process.on("unhandledRejection", onUnhandled);

const FACTORY_NAMES = [
  "MishaFetch",
  "MishaGroups",
  "MishaPopover",
  "MishaRegion",
  "MishaCodegen",
  "MishaSessions",
  "MishaSidebar",
  "MishaModals",
  "MishaModelsUi",
  "MishaDbModal",
  "MishaMoodspy",
];
const ALL_NAMESPACES = ["MishaRenderer", "MishaUtils", ...FACTORY_NAMES];

let capturedCtx = null;
const createCalls = [];
const factoryExports = {};

(async () => {
  try {
    for (const name of scriptNames) {
      if (name === "app.js") {
        // Verify every namespace exists and has zero undefined exports before app.js runs.
        for (const nsName of ALL_NAMESPACES) {
          const ns = sandbox[nsName];
          assert.ok(ns && typeof ns === "object", `Missing namespace window.${nsName}`);
          const keys = Object.getOwnPropertyNames(ns);
          assert.ok(keys.length > 0, `Empty namespace window.${nsName}`);
          for (const k of keys) {
            assert.notStrictEqual(ns[k], undefined, `Undefined export window.${nsName}.${k}`);
          }
        }
        // Wrap each factory create(ctx) to capture the shared ctx and assert no undefined exports.
        for (const nsName of FACTORY_NAMES) {
          const origCreate = sandbox[nsName].create;
          assert.strictEqual(typeof origCreate, "function", `window.${nsName}.create must be a function`);
          sandbox[nsName].create = (ctxArg) => {
            if (capturedCtx === null) capturedCtx = ctxArg;
            else assert.strictEqual(ctxArg, capturedCtx, `${nsName}.create received a different ctx object`);
            const mod = origCreate(ctxArg);
            assert.ok(mod && typeof mod === "object", `${nsName}.create must return an object`);
            const keys = Object.getOwnPropertyNames(mod);
            assert.ok(keys.length > 0, `${nsName}.create returned no exports`);
            for (const k of keys) {
              assert.notStrictEqual(mod[k], undefined, `Undefined export from ${nsName}.create(): ${k}`);
            }
            createCalls.push(nsName);
            factoryExports[nsName] = keys;
            return mod;
          };
        }
      }
      const src = fs.readFileSync(path.join(staticDir, name), "utf8");
      vm.runInContext(src, sandbox, { filename: name });
    }

    // Wait for init() async fetches (/api/meta, /api/cytobands) and microtasks to settle.
    for (let i = 0; i < 20; i++) {
      await new Promise((r) => setTimeout(r, 10));
      const statusTxt = elements.get("status-left")?.textContent || "";
      if (fetchUrls.includes("/api/meta") && fetchUrls.some((u) => u.startsWith("/api/cytobands")) && /chr1:0-50,000/.test(statusTxt)) {
        break;
      }
    }

    assert.deepEqual(createCalls.slice().sort(), FACTORY_NAMES.slice().sort(), "All 11 factory modules must be created");
    assert.ok(capturedCtx && typeof capturedCtx === "object", "Shared ctx object was not captured");
    assert.ok(fetchUrls.includes("/api/meta"), "init() must fetch /api/meta");
    assert.ok(fetchUrls.some((u) => u.startsWith("/api/cytobands?chrom=chr1")), "init() must fetch cytobands");
    assert.equal(elements.get("genome-badge")?.textContent, "test_genome");
    const statusTxt = elements.get("status-left")?.textContent || "";
    assert.doesNotMatch(statusTxt, /^Failed to initialize:/i, `init() failed: ${statusTxt}`);
    assert.match(statusTxt, /chr1:0-50,000/, `Expected initial viewport status, got: ${statusTxt}`);

    // Verify every ctx.<prop> referenced across all 12 non-renderer, non-app modules exists on ctx.
    const moduleFiles = scriptNames.filter((n) => n !== "renderer.js" && n !== "app.js");
    assert.equal(moduleFiles.length, 12, `Expected 12 modules referencing ctx, got ${moduleFiles.length}: ${moduleFiles}`);
    const referencedProps = new Set();
    for (const file of moduleFiles) {
      const src = fs.readFileSync(path.join(staticDir, file), "utf8");
      for (const m of src.matchAll(/\bctx\.([A-Za-z_][A-Za-z0-9_]*)/g)) {
        referencedProps.add(m[1]);
      }
    }
    assert.ok(referencedProps.size > 0, "Expected to find ctx.* references across modules");
    const missingProps = [];
    for (const prop of [...referencedProps].sort()) {
      if (!Object.prototype.hasOwnProperty.call(capturedCtx, prop) || capturedCtx[prop] === undefined) {
        missingProps.push(prop);
      }
    }
    assert.deepEqual(missingProps, [], `Missing or undefined ctx properties: ${missingProps.join(", ")}`);

    assert.deepEqual(consoleErrors, [], `console.error called: ${consoleErrors.join(" | ")}`);
    assert.deepEqual(errors, [], `Uncaught errors: ${errors.join(" | ")}`);
    console.log("MODULE_WIRING_OK");
  } finally {
    for (const handle of [...activeTimers]) trackedClearTimeout(handle);
    process.off("uncaughtException", onUncaught);
    process.off("unhandledRejection", onUnhandled);
  }
})().catch((err) => {
  for (const handle of [...activeTimers]) trackedClearTimeout(handle);
  console.error(err);
  process.exit(1);
});
"""
    res = subprocess.run(
        [node, "-e", smoke_js, str(STATIC_DIR), json.dumps(script_names)],
        capture_output=True,
        text=True,
        check=False,
        timeout=30,
    )
    assert res.returncode == 0, f"Module wiring smoke test failed:\nSTDOUT:\n{res.stdout}\nSTDERR:\n{res.stderr}"
    assert "MODULE_WIRING_OK" in res.stdout
