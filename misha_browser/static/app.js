/* Main controller for Misha Genome Browser */

(function () {
  "use strict";

  const R = window.MishaRenderer;

  // Identifies this page to the server so it can skip superseded viewport requests.
  const VIEW_CLIENT_ID = Math.random().toString(36).slice(2) + Date.now().toString(36);
  let VIEW_SEQ = 0;

  const PALETTE = [
    "#38bdf8",
    "#a855f7",
    "#22c55e",
    "#f97316",
    "#ec4899",
    "#14b8a6",
    "#eab308",
    "#6366f1",
    "#fb7185",
    "#84cc16",
  ];

  const BIN_OPTIONS = [
    { value: "auto", label: "Auto" },
    { value: "native", label: "Native" },
    { value: "1", label: "1 bp" },
    { value: "5", label: "5 bp" },
    { value: "10", label: "10 bp" },
    { value: "20", label: "20 bp" },
    { value: "50", label: "50 bp" },
    { value: "100", label: "100 bp" },
    { value: "250", label: "250 bp" },
    { value: "500", label: "500 bp" },
    { value: "1000", label: "1 kb" },
    { value: "5000", label: "5 kb" },
    { value: "10000", label: "10 kb" },
    { value: "__custom__", label: "Custom..." },
  ];

  const FUNC_OPTIONS = ["sum", "max", "avg", "min", "stdev", "lse"];
  const HM_SWATCH_GRADIENTS = {
    viridis: "linear-gradient(90deg, #440154, #21918c, #fde725)",
    magma: "linear-gradient(90deg, #000004, #b73779, #fcfdbf)",
    inferno: "linear-gradient(90deg, #000004, #bc3754, #fcffa4)",
    whiteRed: "linear-gradient(90deg, #f8fafc, #fed976, #800026)",
    blues: "linear-gradient(90deg, #f7fbff, #3182bd, #08306b)",
    rdbu: "linear-gradient(90deg, #2166ac, #f7f7f7, #b2182b)",
  };
  const SIDEBAR_LEAF_CHUNK = 200;
  const SIDEBAR_FILTER_CAP = 1000;
  const SELECT_TRACK_CAP = 300;
  const MAX_HEATMAP_TRACKS = 200;

  const state = {
    meta: null,
    chromSizes: {},
    trackMap: {},
    fullTrackTree: null,
    chrom: "chr1",
    start: 0,
    end: 100000,
    history: [],
    historyIdx: -1,
    tracks: [], // { id, kind: 'track'|'expr'|'pwm'|'heatmap'|'pssm_hits'|'genes'|'interval', ... }
    pssmMap: {},
    data: {
      cytobands: null,
      sequence: null,
      signals: {}, // id -> response (also stores heatmap responses)
      pssmHits: {}, // id -> response
      genes: null,
      intervals: {}, // name -> response
    },
    hitBoxes: {}, // trackId -> hitBoxes[]
    hoverX: null,
    hoverY: null,
    hoverTrackId: null,
    selection: null, // { x0, x1 }
    theme: localStorage.getItem("mb_theme") || "dark",
    bookmarks: [],
    colorIdx: 0,
    nextId: 1,
    activePopoverTrackId: null,
    abortCtrl: null,
    fetchTimer: null,
    isLoading: false,
    sessionReady: false,
    saveTimer: null,
    urlStateToken: "",
    urlSyncTimer: null,
    sidebarSearchTimer: null,
    hmEditTrackId: null,
    hmSelectedTracks: [],
    peaks: [],
    peakIdx: -1,
  };

  /* DOM refs */
  const el = {
    sidebar: document.getElementById("sidebar"),
    btnToggleSidebar: document.getElementById("btn-toggle-sidebar"),
    btnReloadDb: document.getElementById("btn-reload-db"),
    genomeBadge: document.getElementById("genome-badge"),
    chromSelect: document.getElementById("chrom-select"),
    locusInput: document.getElementById("locus-input"),
    btnGo: document.getElementById("btn-go"),
    searchDropdown: document.getElementById("search-dropdown"),
    btnBack: document.getElementById("btn-back"),
    btnForward: document.getElementById("btn-forward"),
    btnZoomOut: document.getElementById("btn-zoom-out"),
    btnZoomIn: document.getElementById("btn-zoom-in"),
    btnWholeChrom: document.getElementById("btn-whole-chrom"),
    spanReadout: document.getElementById("span-readout"),
    peakNavPill: document.getElementById("peak-nav-pill"),
    peakNavLabel: document.getElementById("peak-nav-label"),
    btnPeakPrev: document.getElementById("btn-peak-prev"),
    btnPeakNext: document.getElementById("btn-peak-next"),
    btnBookmarkStar: document.getElementById("btn-bookmark-star"),
    btnBookmarksMenu: document.getElementById("btn-bookmarks-menu"),
    bookmarksPopover: document.getElementById("bookmarks-popover"),
    btnSessionsMenu: document.getElementById("btn-sessions-menu"),
    sessionsPopover: document.getElementById("sessions-popover"),
    sessionImportInput: document.getElementById("session-import-input"),
    yamlImportInput: document.getElementById("yaml-import-input"),
    btnShareLink: document.getElementById("btn-share-link"),
    btnOpenPssm: document.getElementById("btn-open-pssm"),
    btnOpenExpr: document.getElementById("btn-open-expr"),
    btnCopyMenu: document.getElementById("btn-copy-menu"),
    copyPopover: document.getElementById("copy-popover"),
    btnTheme: document.getElementById("btn-theme"),
    sidebarSearch: document.getElementById("sidebar-search"),
    trackTree: document.getElementById("track-tree"),
    intervalList: document.getElementById("interval-list"),
    pssmList: document.getElementById("pssm-list"),
    vtrackList: document.getElementById("vtrack-list"),
    peakList: document.getElementById("peak-list"),
    countTracks: document.getElementById("count-tracks"),
    countIntervals: document.getElementById("count-intervals"),
    countPssms: document.getElementById("count-pssms"),
    countVtracks: document.getElementById("count-vtracks"),
    countPeaks: document.getElementById("count-peaks"),
    dbPathLabel: document.getElementById("db-path-label"),
    ideogramChromLabel: document.getElementById("ideogram-chrom-label"),
    cursorPosReadout: document.getElementById("cursor-pos-readout"),
    rowSequence: document.getElementById("row-sequence"),
    seqStatusLabel: document.getElementById("seq-status-label"),
    canvasIdeogram: document.getElementById("canvas-ideogram"),
    canvasRuler: document.getElementById("canvas-ruler"),
    canvasSequence: document.getElementById("canvas-sequence"),
    tracksContainer: document.getElementById("tracks-container"),
    statusLeft: document.getElementById("status-left"),
    trackPopover: document.getElementById("track-popover"),
    tooltip: document.getElementById("tooltip"),
    exprModal: document.getElementById("expr-modal"),
    btnCloseModal: document.getElementById("btn-close-modal"),
    btnNewHeatmapSidebar: document.getElementById("btn-new-heatmap-sidebar"),
    btnNewVtrackSidebar: document.getElementById("btn-new-vtrack-sidebar"),
    btnNewPssmSidebar: document.getElementById("btn-new-pssm-sidebar"),
    canvasPssmLogo: document.getElementById("canvas-pssm-logo"),
  };

  /* Natural numeric string sort (mc_2 before mc_10) */
  const naturalCollator = new Intl.Collator(undefined, { numeric: true, sensitivity: "base" });
  function naturalTrackCompare(a, b) {
    return naturalCollator.compare(a, b);
  }

  /* Utilities */
  function nextColor() {
    const c = PALETTE[state.colorIdx % PALETTE.length];
    state.colorIdx++;
    return c;
  }

  function genId(prefix) {
    return `${prefix}_${state.nextId++}`;
  }

  function setStatus(msg) {
    el.statusLeft.textContent = msg;
  }

  async function apiJson(url, opts = {}) {
    const res = await fetch(url, opts);
    if (res.status === 409) {
      // The server skipped this viewport request because a newer one arrived.
      const stale = new Error("Superseded by a newer request");
      stale.name = "StaleError";
      throw stale;
    }
    if (!res.ok) {
      let detail = `HTTP ${res.status}`;
      try {
        const j = await res.json();
        if (j.detail) detail = j.detail;
      } catch (_) {}
      throw new Error(detail);
    }
    return res.json();
  }

  function clampRegion(chrom, start, end) {
    const size = state.chromSizes[chrom] || 1000000;
    let s = Math.round(start);
    let e = Math.round(end);
    if (e - s < 20) {
      const mid = Math.floor((s + e) / 2);
      s = mid - 10;
      e = mid + 10;
    }
    if (s < 0) {
      e = Math.min(size, e - s);
      s = 0;
    }
    if (e > size) {
      s = Math.max(0, s - (e - size));
      e = size;
    }
    s = Math.max(0, s);
    e = Math.max(s + 1, Math.min(size, e));
    return { chrom, start: s, end: e };
  }

  function getCanvasWidth() {
    const rect = el.canvasRuler.getBoundingClientRect();
    return Math.max(300, Math.floor(rect.width));
  }

  function formatBinShort(b) {
    if (b === "auto") return "auto";
    if (b === "native") return "native";
    const n = Number(b);
    if (Number.isNaN(n)) return String(b);
    if (n >= 1000 && n % 1000 === 0) return `${n / 1000}kb`;
    return `${n}bp`;
  }

  /* Theme */
  function applyTheme(t) {
    state.theme = t;
    document.documentElement.setAttribute("data-theme", t);
    localStorage.setItem("mb_theme", t);
    redrawAll();
  }

  /* Bookmarks */
  function loadBookmarks() {
    try {
      const raw = localStorage.getItem("mb_bookmarks_" + (state.meta?.genome || "default"));
      state.bookmarks = raw ? JSON.parse(raw) : [];
    } catch (_) {
      state.bookmarks = [];
    }
    updateBookmarkStar();
  }

  function saveBookmarks() {
    try {
      localStorage.setItem(
        "mb_bookmarks_" + (state.meta?.genome || "default"),
        JSON.stringify(state.bookmarks)
      );
    } catch (_) {}
    updateBookmarkStar();
  }

  function currentLocusKey() {
    return `${state.chrom}:${state.start}-${state.end}`;
  }

  function updateBookmarkStar() {
    const key = currentLocusKey();
    const exists = state.bookmarks.some((b) => `${b.chrom}:${b.start}-${b.end}` === key);
    el.btnBookmarkStar.classList.toggle("starred", exists);
    el.btnBookmarkStar.innerHTML = exists ? "&#9733;" : "&#9734;";
  }

  function renderBookmarksPopover() {
    const pop = el.bookmarksPopover;
    if (state.bookmarks.length === 0) {
      pop.innerHTML = `<div class="popover-title">Bookmarks</div><div style="color:var(--text-muted);font-size:12px;padding:6px 0;">No bookmarks yet. Click &#9734; to save the current locus.</div>`;
      return;
    }
    let html = `<div class="popover-title"><span>Bookmarks (${state.bookmarks.length})</span><button class="tiny-btn" id="btn-export-bm" title="Copy JSON">&#128203;</button></div>`;
    state.bookmarks.forEach((b, idx) => {
      html += `
        <div class="bookmark-row" data-bidx="${idx}">
          <div style="min-width:0;flex:1;">
            <div class="bookmark-name">${escapeHtml(b.name)}</div>
            <div class="bookmark-locus">${escapeHtml(b.chrom)}:${R.formatCoord(b.start)}-${R.formatCoord(b.end)}</div>
          </div>
          <button class="tiny-btn close" data-del-bm="${idx}" title="Delete">&times;</button>
        </div>`;
    });
    pop.innerHTML = html;

    pop.querySelectorAll(".bookmark-row").forEach((row) => {
      row.addEventListener("click", (e) => {
        if (e.target.closest("[data-del-bm]")) return;
        const idx = Number(row.dataset.bidx);
        const bm = state.bookmarks[idx];
        if (bm) {
          pop.classList.add("hidden");
          navigateTo(bm.chrom, bm.start, bm.end);
        }
      });
    });
    pop.querySelectorAll("[data-del-bm]").forEach((btn) => {
      btn.addEventListener("click", (e) => {
        e.stopPropagation();
        state.bookmarks.splice(Number(btn.dataset.delBm), 1);
        saveBookmarks();
        renderBookmarksPopover();
      });
    });
    const exp = pop.querySelector("#btn-export-bm");
    if (exp) {
      exp.addEventListener("click", () => {
        navigator.clipboard?.writeText(JSON.stringify(state.bookmarks, null, 2));
        setStatus("Copied bookmarks JSON to clipboard");
      });
    }
  }

  function escapeHtml(s) {
    return String(s)
      .replace(/&/g, "&amp;")
      .replace(/</g, "&lt;")
      .replace(/>/g, "&gt;")
      .replace(/"/g, "&quot;")
      .replace(/'/g, "&#39;");
  }

  /* Only allow plain colour values into style attributes (session files are untrusted). */
  function safeColor(c) {
    const s = String(c || "");
    return /^(#[0-9a-fA-F]{3,8}|rgba?\([\d\s.,%]+\)|hsla?\([\d\s.,%deg]+\)|[a-zA-Z]{3,20})$/.test(s) ? s : "#888888";
  }

  function safeNum(v, fallback = 0) {
    const n = Number(v);
    return Number.isFinite(n) ? n : fallback;
  }

  /* Navigation & History */
  function navigateTo(chrom, start, end, { pushHistory = true, immediate = true } = {}) {
    const c = clampRegion(chrom, start, end);
    const chromChanged = c.chrom !== state.chrom || !state.data.cytobands;
    state.chrom = c.chrom;
    state.start = c.start;
    state.end = c.end;

    if (pushHistory) {
      const top = state.history[state.historyIdx];
      if (!top || top.chrom !== c.chrom || top.start !== c.start || top.end !== c.end) {
        state.history = state.history.slice(0, state.historyIdx + 1);
        state.history.push({ ...c });
        if (state.history.length > 80) state.history.shift();
        state.historyIdx = state.history.length - 1;
      }
    }

    syncTopbar();
    if (chromChanged) {
      fetchCytobands(c.chrom);
    }
    redrawAll();
    scheduleFetch(immediate ? 0 : 75);
  }

  function syncTopbar() {
    el.chromSelect.value = state.chrom;
    el.locusInput.value = `${state.chrom}:${R.formatCoord(state.start)}-${R.formatCoord(state.end)}`;
    el.spanReadout.textContent = R.formatBp(state.end - state.start);
    el.ideogramChromLabel.textContent = state.chrom;
    el.btnBack.disabled = state.historyIdx <= 0;
    el.btnForward.disabled = state.historyIdx >= state.history.length - 1;

    const span = state.end - state.start;
    const showSeq = span <= 400;
    el.rowSequence.classList.toggle("collapsed", !showSeq);
    el.seqStatusLabel.textContent = showSeq ? `${span} bp` : "Zoom \u2264 400 bp";

    // Sync URL hash without adding browser history noise (preserving cached view token)
    writeUrlHash();
    updateBookmarkStar();
  }

  function writeUrlHash() {
    const base = `#${state.chrom}:${state.start}-${state.end}`;
    const full = state.urlStateToken ? `${base}&v=${state.urlStateToken}` : base;
    if (window.location.hash !== full) {
      history.replaceState(null, "", full);
    }
  }

  function bytesToBase64Url(bytes) {
    let bin = "";
    const chunk = 0x8000;
    for (let i = 0; i < bytes.length; i += chunk) {
      bin += String.fromCharCode.apply(null, bytes.subarray(i, i + chunk));
    }
    return btoa(bin).replace(/\+/g, "-").replace(/\//g, "_").replace(/=+$/, "");
  }

  function base64UrlToBytes(str) {
    const b64 = str.replace(/-/g, "+").replace(/_/g, "/") + "===".slice((str.length + 3) % 4);
    const bin = atob(b64);
    const out = new Uint8Array(bin.length);
    for (let i = 0; i < bin.length; i++) out[i] = bin.charCodeAt(i);
    return out;
  }

  function compactTrackForUrl(t) {
    const o = { kind: t.kind };
    if (t.kind === "track") {
      o.track = t.track;
      if (t.label && t.label !== t.track) o.label = t.label;
      if (t.binsize !== undefined && t.binsize !== "auto") o.binsize = t.binsize;
      if (t.func) o.func = t.func;
      if (t.style) o.style = t.style;
      if (t.color) o.color = t.color;
      if (t.height && t.height !== 86) o.height = t.height;
    } else if (t.kind === "expr") {
      o.expr = t.expr;
      if (t.label && t.label !== t.expr) o.label = t.label;
      if (t.binsize !== undefined && t.binsize !== "auto") o.binsize = t.binsize;
      if (t.style && t.style !== "area") o.style = t.style;
      if (t.color) o.color = t.color;
      if (t.height && t.height !== 92) o.height = t.height;
    } else if (t.kind === "heatmap") {
      o.tracks = t.tracks || [];
      if (t.label) o.label = t.label;
      if (t.binsize !== undefined && t.binsize !== "auto") o.binsize = t.binsize;
      if (t.func && t.func !== "auto") o.func = t.func;
      if (t.colormap) o.colormap = t.colormap;
      if (t.transform && t.transform !== "none") o.transform = t.transform;
      if (t.scaleMode && t.scaleMode !== "p98") o.scaleMode = t.scaleMode;
      if (t.scaleMode === "fixed") {
        o.yMin = t.yMin;
        o.yMax = t.yMax;
      }
      if (t.showLabels === false) o.showLabels = false;
      if (t.nanAsZero) o.nanAsZero = true;
      if (t.sshift) o.sshift = t.sshift;
      if (t.eshift) o.eshift = t.eshift;
      if (t.height) o.height = t.height;
      return o;
    } else if (t.kind === "genes") {
      if (t.collapseIsoforms === false) o.collapseIsoforms = false;
      if (t.height && t.height !== 78) o.height = t.height;
      return o;
    } else if (t.kind === "interval") {
      o.intervalName = t.intervalName;
      if (t.color) o.color = t.color;
      if (t.height && t.height !== 54) o.height = t.height;
      return o;
    } else if (t.kind === "pwm" || t.kind === "pssm_hits") {
      o.pssmId = t.pssmId;
      if (t.label) o.label = t.label;
      if (t.func) o.func = t.func;
      if (t.strandMode) o.strandMode = t.strandMode;
      if (t.prior != null) o.prior = t.prior;
      if (t.relThresh != null) o.relThresh = t.relThresh;
      if (t.binsize !== undefined && t.binsize !== "auto") o.binsize = t.binsize;
      if (t.style) o.style = t.style;
      if (t.color) o.color = t.color;
      if (t.height) o.height = t.height;
    }
    if (t.scaleMode && t.scaleMode !== "auto") {
      o.scaleMode = t.scaleMode;
      if (t.scaleMode === "fixed") {
        o.yMin = t.yMin;
        o.yMax = t.yMax;
      }
    }
    if (t.logScale) o.logScale = true;
    if (t.smoothWindow > 1) o.smoothWindow = t.smoothWindow;
    if (t.zscore) o.zscore = true;
    if (t.nanAsZero) o.nanAsZero = true;
    if (t.sshift) o.sshift = t.sshift;
    if (t.eshift) o.eshift = t.eshift;
    if (Array.isArray(t.hlines) && t.hlines.length > 0) o.hlines = t.hlines;
    return o;
  }

  async function encodeShareState() {
    if (state.tracks.length === 0 && (state.meta?.vtracks || []).length === 0) return "";
    const payload = { v: 2, tracks: state.tracks.map(compactTrackForUrl) };
    const vts = state.meta?.vtracks || [];
    if (vts.length > 0) payload.vtracks = vts;
    const usedPssmIds = new Set(
      state.tracks.filter((t) => t.kind === "pwm" || t.kind === "pssm_hits").map((t) => t.pssmId)
    );
    const customPssms = (state.meta?.pssms || [])
      .filter((p) => p.source === "custom" && usedPssmIds.has(p.id))
      .map((p) => ({ id: p.id, name: p.name, prior: p.prior, matrix: p.matrix }));
    if (customPssms.length > 0) payload.customPssms = customPssms;

    const jsonBytes = new TextEncoder().encode(JSON.stringify(payload));
    if (typeof CompressionStream === "function") {
      try {
        const cs = new CompressionStream("deflate-raw");
        const readPromise = new Response(cs.readable).arrayBuffer();
        const writer = cs.writable.getWriter();
        await writer.write(jsonBytes);
        await writer.close();
        const compressed = new Uint8Array(await readPromise);
        if (compressed.length < jsonBytes.length) {
          return "z." + bytesToBase64Url(compressed);
        }
      } catch (_) {}
    }
    return "j." + bytesToBase64Url(jsonBytes);
  }

  async function decodeShareState(token) {
    if (!token || typeof token !== "string") return null;
    try {
      let jsonStr = "";
      if (token.startsWith("z.") && typeof DecompressionStream === "function") {
        const bytes = base64UrlToBytes(token.slice(2));
        const ds = new DecompressionStream("deflate-raw");
        const readPromise = new Response(ds.readable).arrayBuffer();
        const writer = ds.writable.getWriter();
        await writer.write(bytes);
        await writer.close();
        const decompressed = new Uint8Array(await readPromise);
        jsonStr = new TextDecoder().decode(decompressed);
      } else if (token.startsWith("j.")) {
        jsonStr = new TextDecoder().decode(base64UrlToBytes(token.slice(2)));
      } else {
        jsonStr = new TextDecoder().decode(base64UrlToBytes(token));
      }
      const parsed = JSON.parse(jsonStr);
      if (parsed && Array.isArray(parsed.tracks)) return parsed;
    } catch (_) {}
    return null;
  }

  async function syncUrlStateNow() {
    if (!state.sessionReady) return;
    const tok = await encodeShareState();
    // Guard against absurdly huge URLs (> 32 KB)
    state.urlStateToken = tok.length <= 32000 ? tok : "";
    writeUrlHash();
  }

  function scheduleUrlStateSync() {
    if (!state.sessionReady) return;
    if (state.urlSyncTimer) clearTimeout(state.urlSyncTimer);
    state.urlSyncTimer = setTimeout(() => {
      syncUrlStateNow();
    }, 200);
  }

  let shareFlashTimer = null;
  async function copyShareableLink() {
    try {
      await syncUrlStateNow();
      await copyTextToClipboard(
        window.location.href,
        `Copied shareable link (${state.tracks.length} track${state.tracks.length === 1 ? "" : "s"})`
      );
      if (el.btnShareLink) {
        el.btnShareLink.textContent = "Copied \u2713";
        if (shareFlashTimer) clearTimeout(shareFlashTimer);
        shareFlashTimer = setTimeout(() => {
          el.btnShareLink.textContent = "Share";
        }, 1600);
      }
    } catch (err) {
      setStatus(`Share link error: ${err.message}`);
    }
  }

  function zoomBy(factor, anchorFrac = 0.5) {
    const span = state.end - state.start;
    const anchor = state.start + span * anchorFrac;
    const newSpan = Math.max(20, Math.min(state.chromSizes[state.chrom] || 1e9, span * factor));
    const ns = anchor - newSpan * anchorFrac;
    const ne = ns + newSpan;
    navigateTo(state.chrom, ns, ne, { pushHistory: false, immediate: false });
  }

  /* Data Fetching */
  async function fetchCytobands(chrom) {
    try {
      state.data.cytobands = await apiJson(`/api/cytobands?chrom=${encodeURIComponent(chrom)}`);
      R.drawIdeogram(el.canvasIdeogram, state.data.cytobands, state.start, state.end, state.theme);
    } catch (_) {}
  }

  function scheduleFetch(delayMs = 0) {
    scheduleAutoSave();
    if (state.fetchTimer) clearTimeout(state.fetchTimer);
    if (delayMs <= 0) {
      fetchViewportData();
    } else {
      state.fetchTimer = setTimeout(fetchViewportData, delayMs);
    }
  }

  async function fetchViewportData() {
    if (state.abortCtrl) state.abortCtrl.abort();
    const ctrl = new AbortController();
    state.abortCtrl = ctrl;
    const sig = ctrl.signal;
    // Aborting only cancels the request in the browser; these headers let the server
    // skip superseded viewport requests that are still queued behind slower ones.
    VIEW_SEQ += 1;
    const viewHeaders = { "X-View-Client": VIEW_CLIENT_ID, "X-View-Seq": String(VIEW_SEQ) };

    const chrom = state.chrom;
    const start = state.start;
    const end = state.end;
    const span = end - start;
    const widthPx = getCanvasWidth();

    const t0 = performance.now();
    state.isLoading = true;
    setStatus(`Querying ${chrom}:${R.formatCoord(start)}-${R.formatCoord(end)}...`);

    const signalTracks = state.tracks.filter(
      (t) => t.kind === "track" || t.kind === "expr" || t.kind === "pwm" || t.kind === "heatmap"
    );
    const pssmHitTracks = state.tracks.filter((t) => t.kind === "pssm_hits");
    const geneTrack = state.tracks.find((t) => t.kind === "genes");
    const intervalTracks = state.tracks.filter((t) => t.kind === "interval");

    const promises = [];

    // 1. Batched signal & heatmap tracks (unified gextract on backend!)
    if (signalTracks.length > 0) {
      const payload = {
        chrom,
        start,
        end,
        width_px: widthPx,
        tracks: signalTracks.map((t) => ({
          id: t.id,
          kind: t.kind,
          track: t.track || null,
          tracks: t.kind === "heatmap" ? (t.tracks || []) : null,
          expr: t.expr || null,
          pssm_id: t.pssmId || null,
          strand_mode: t.strandMode || "bidirect",
          prior: t.prior ?? null,
          rel_thresh: t.relThresh ?? null,
          binsize: t.binsize,
          func: t.func && t.func !== "auto" ? t.func : null,
          nan_as_zero: !!t.nanAsZero,
          sshift: Number(t.sshift || 0),
          eshift: Number(t.eshift || 0),
        })),
      };
      promises.push(
        apiJson("/api/signals", {
          method: "POST",
          headers: { "Content-Type": "application/json", ...viewHeaders },
          body: JSON.stringify(payload),
          signal: sig,
        }).then((res) => {
          const trackById = Object.fromEntries(signalTracks.map((t) => [t.id, t]));
          for (const tr of res.tracks || []) {
            state.data.signals[tr.id] = tr;
            // Lazily enrich trackMap metadata on large (>500 track) DBs
            const cfg = trackById[tr.id];
            if (cfg && cfg.kind === "track" && tr.track_type && state.trackMap[cfg.track]?.type === "unknown") {
              state.trackMap[cfg.track].type = tr.track_type;
              state.trackMap[cfg.track].bin_size = tr.native_bin_size ?? null;
              cfg.trackType = tr.track_type;
              cfg.nativeBin = tr.native_bin_size ?? null;
            }
          }
        })
      );
    }

    // 2. Reference DNA sequence when zoomed in
    if (span <= 400) {
      promises.push(
        apiJson(
          `/api/sequence?chrom=${encodeURIComponent(chrom)}&start=${start}&end=${end}`,
          { signal: sig, headers: viewHeaders }
        ).then((res) => {
          state.data.sequence = res;
        })
      );
    } else {
      state.data.sequence = null;
    }

    // 3. Composite Gene Models
    if (geneTrack) {
      const collapse = geneTrack.collapseIsoforms !== false;
      promises.push(
        apiJson(
          `/api/genes?chrom=${encodeURIComponent(chrom)}&start=${start}&end=${end}&collapse=${collapse}`,
          { signal: sig }
        ).then((res) => {
          state.data.genes = res;
        })
      );
    }

    // 4. Interval Sets
    for (const ivt of intervalTracks) {
      promises.push(
        apiJson(
          `/api/intervals?name=${encodeURIComponent(ivt.intervalName)}&chrom=${encodeURIComponent(chrom)}&start=${start}&end=${end}`,
          { signal: sig }
        ).then((res) => {
          state.data.intervals[ivt.intervalName] = res;
        })
      );
    }

    // 5. PSSM Oriented Motif Hit Tracks
    for (const pt of pssmHitTracks) {
      const qs = new URLSearchParams({
        pssm_id: pt.pssmId,
        chrom,
        start: String(start),
        end: String(end),
        rel_thresh: String(pt.relThresh ?? 0.85),
        strand_mode: pt.strandMode || "both",
      });
      if (pt.prior != null) qs.set("prior", String(pt.prior));
      promises.push(
        apiJson(`/api/pssm/hits?${qs.toString()}`, { signal: sig, headers: viewHeaders })
          .then((res) => {
            state.data.pssmHits[pt.id] = res;
          })
          .catch((err) => {
            if (err.name === "AbortError" || err.name === "StaleError") throw err;
            state.data.pssmHits[pt.id] = { error: err.message };
          })
      );
    }

    try {
      await Promise.all(promises);
      if (sig.aborted) return;
      state.isLoading = false;
      const ms = Math.round(performance.now() - t0);
      setStatus(
        `${chrom}:${R.formatCoord(start)}-${R.formatCoord(end)} (${R.formatBp(span)}) \u2022 ${state.tracks.length} tracks \u2022 ${ms} ms`
      );
      updateTrackBadges();
      redrawAll();
    } catch (err) {
      if (err.name === "AbortError" || err.name === "StaleError") return;
      state.isLoading = false;
      setStatus(`Error: ${err.message}`);
    }
  }

  /* Y-Scale computation (including IGV Group Autoscale!) */
  function computeAllYBounds() {
    const perTrack = {};
    const groupBounds = {};

    for (const t of state.tracks) {
      if (t.kind !== "track" && t.kind !== "expr" && t.kind !== "pwm") continue;
      const td = state.data.signals[t.id];
      const local = R.computeSignalBounds(t, td);
      perTrack[t.id] = local;
      if (t.scaleMode && t.scaleMode.startsWith("group:")) {
        const g = t.scaleMode;
        if (!groupBounds[g]) {
          groupBounds[g] = { min: local.min, max: local.max };
        } else {
          groupBounds[g].min = Math.min(groupBounds[g].min, local.min);
          groupBounds[g].max = Math.max(groupBounds[g].max, local.max);
        }
      }
    }

    const finalBounds = {};
    for (const t of state.tracks) {
      if (t.kind !== "track" && t.kind !== "expr" && t.kind !== "pwm") continue;
      if (t.scaleMode === "fixed") {
        const lo = Number.isFinite(Number(t.yMin)) ? Number(t.yMin) : 0;
        const hi = Number.isFinite(Number(t.yMax)) ? Number(t.yMax) : 10;
        finalBounds[t.id] = { min: lo, max: hi > lo ? hi : lo + 1 };
      } else if (t.scaleMode && t.scaleMode.startsWith("group:") && groupBounds[t.scaleMode]) {
        finalBounds[t.id] = groupBounds[t.scaleMode];
      } else {
        finalBounds[t.id] = perTrack[t.id] || { min: 0, max: 1 };
      }
    }
    return finalBounds;
  }

  /* Redraw All Canvases */
  function redrawAll() {
    R.drawIdeogram(el.canvasIdeogram, state.data.cytobands, state.start, state.end, state.theme);
    R.drawRuler(el.canvasRuler, state.start, state.end, state.theme, state.hoverX, state.selection);
    R.drawSequence(
      el.canvasSequence,
      state.start,
      state.end,
      state.data.sequence,
      state.theme,
      state.hoverX,
      state.selection
    );

    const yBoundsMap = computeAllYBounds();

    for (const t of state.tracks) {
      const canvas = document.getElementById(`canvas_${t.id}`);
      if (!canvas) continue;
      if (t.kind === "track" || t.kind === "expr" || t.kind === "pwm") {
        const td = state.data.signals[t.id];
        R.drawSignalTrack(
          canvas,
          state.start,
          state.end,
          t,
          td,
          yBoundsMap[t.id],
          state.theme,
          state.hoverX,
          state.selection
        );
      } else if (t.kind === "heatmap") {
        R.drawHeatmapTrack(
          canvas,
          state.start,
          state.end,
          t,
          state.data.signals[t.id],
          state.theme,
          state.hoverX,
          state.hoverTrackId === t.id ? state.hoverY : null,
          state.selection
        );
      } else if (t.kind === "pssm_hits") {
        state.hitBoxes[t.id] = R.drawPssmHitsTrack(
          canvas,
          state.start,
          state.end,
          state.data.pssmHits[t.id],
          t,
          state.theme,
          state.hoverX,
          state.selection
        );
      } else if (t.kind === "genes") {
        state.hitBoxes[t.id] = R.drawGeneTrack(
          canvas,
          state.start,
          state.end,
          state.data.genes,
          state.theme,
          state.hoverX,
          state.selection
        );
      } else if (t.kind === "interval") {
        state.hitBoxes[t.id] = R.drawIntervalTrack(
          canvas,
          state.start,
          state.end,
          state.data.intervals[t.intervalName],
          t,
          state.theme,
          state.hoverX,
          state.selection
        );
      }
    }
  }

  /* Track Management */
  function addSignalTrack(trackName, opts = {}) {
    const info = state.trackMap[trackName] || { type: "unknown", bin_size: null, description: "" };
    const isSparse = info.type === "sparse";
    const track = {
      id: genId("sig"),
      kind: "track",
      track: trackName,
      label: opts.label || trackName,
      description: info.description || "",
      trackType: info.type,
      nativeBin: info.bin_size,
      // Default sparse 1bp tracks to "native" (or auto) + "sum" (A18)
      binsize: opts.binsize ?? (isSparse ? "1" : "auto"),
      func: opts.func || (isSparse ? "sum" : "avg"),
      style: opts.style || (isSparse ? "bar" : "area"),
      color: opts.color || nextColor(),
      height: opts.height || 86,
      scaleMode: opts.scaleMode || "auto",
      yMin: opts.yMin ?? 0,
      yMax: opts.yMax ?? 10,
      logScale: !!opts.logScale,
      smoothWindow: opts.smoothWindow || 0,
      zscore: !!opts.zscore,
      hlines: Array.isArray(opts.hlines) ? opts.hlines : [],
      nanAsZero: !!opts.nanAsZero,
      sshift: opts.sshift || 0,
      eshift: opts.eshift || 0,
    };
    if (typeof opts.insertAt === "number" && opts.insertAt >= 0 && opts.insertAt <= state.tracks.length) {
      state.tracks.splice(opts.insertAt, 0, track);
    } else {
      state.tracks.push(track);
    }
    renderTrackList();
    syncSidebarActiveStates();
    scheduleFetch(0);
    return track;
  }

  function addHeatmapTrack(trackNames, opts = {}) {
    const seen = new Set();
    const clean = [];
    for (const raw of trackNames || []) {
      const n = String(raw || "").trim();
      if (!n || seen.has(n)) continue;
      seen.add(n);
      clean.push(n);
      if (clean.length >= MAX_HEATMAP_TRACKS) break;
    }
    if (clean.length === 0) return null;
    const defaultH = Math.max(88, Math.min(340, Math.round(clean.length * 6.5) + 12));
    const track = {
      id: genId("hm"),
      kind: "heatmap",
      tracks: clean,
      label: opts.label || `Heatmap (${clean.length} tracks)`,
      description: `${clean.length} tracks stacked as heatmap`,
      binsize: opts.binsize ?? "auto",
      func: opts.func || "auto",
      colormap: opts.colormap || (state.theme === "light" ? "whiteRed" : "viridis"),
      transform: opts.transform || "none",
      scaleMode: opts.scaleMode || "p98",
      yMin: opts.yMin ?? 0,
      yMax: opts.yMax ?? 10,
      showLabels: opts.showLabels ?? clean.length <= 24,
      nanAsZero: !!opts.nanAsZero,
      sshift: opts.sshift || 0,
      eshift: opts.eshift || 0,
      height: opts.height || defaultH,
      color: "#38bdf8",
    };
    state.tracks.push(track);
    renderTrackList();
    scheduleFetch(0);
    return track;
  }

  function addExpressionTrack({ label, expr, binsize = "auto", style = "area", color, nanAsZero = false }) {
    const track = {
      id: genId("expr"),
      kind: "expr",
      expr,
      label: label || expr,
      description: `Live expression: ${expr}`,
      binsize,
      func: "expr",
      style,
      color: color || nextColor(),
      height: 92,
      scaleMode: "auto",
      yMin: 0,
      yMax: 10,
      logScale: false,
      smoothWindow: 0,
      zscore: false,
      hlines: [],
      nanAsZero,
      sshift: 0,
      eshift: 0,
    };
    state.tracks.push(track);
    renderTrackList();
    scheduleFetch(0);
    return track;
  }

  function addGeneTrack() {
    if (state.tracks.some((t) => t.kind === "genes")) return;
    state.tracks.unshift({
      id: genId("genes"),
      kind: "genes",
      label: "Gene Models (RefSeq)",
      height: 78,
      collapseIsoforms: true,
      color: "#60a5fa",
    });
    renderTrackList();
    syncSidebarActiveStates();
    scheduleFetch(0);
  }

  function addIntervalTrack(intervalName) {
    if (state.tracks.some((t) => t.kind === "interval" && t.intervalName === intervalName)) return;
    state.tracks.push({
      id: genId("iv"),
      kind: "interval",
      intervalName,
      label: intervalName,
      height: 54,
      color: nextColor(),
    });
    renderTrackList();
    syncSidebarActiveStates();
    scheduleFetch(0);
  }

  function addPssmHitsTrack(pssmId, opts = {}) {
    const p = state.pssmMap[pssmId];
    if (!p) return null;
    const track = {
      id: genId("phit"),
      kind: "pssm_hits",
      pssmId,
      label: opts.label || `${p.name} hits`,
      description: `Motif ${p.consensus} (${p.length} bp, prior=${opts.prior ?? p.prior})`,
      relThresh: opts.relThresh ?? 0.85,
      prior: opts.prior ?? p.prior,
      strandMode: opts.strandMode || "both",
      height: opts.height || 52,
      color: opts.color || "#0ea5e9",
    };
    state.tracks.push(track);
    renderTrackList();
    scheduleFetch(0);
    return track;
  }

  function addPssmScoreTrack(pssmId, opts = {}) {
    const p = state.pssmMap[pssmId];
    if (!p) return null;
    const track = {
      id: genId("pwm"),
      kind: "pwm",
      pssmId,
      label: opts.label || `${p.name} score`,
      description: `PWM score for ${p.consensus} (${p.length} bp)`,
      binsize: opts.binsize ?? "auto",
      func: opts.func || "pwm.max",
      strandMode: opts.strandMode || "bidirect",
      prior: opts.prior ?? p.prior,
      relThresh: opts.relThresh ?? 0.85,
      style: opts.style || "area",
      color: opts.color || nextColor(),
      height: opts.height || 78,
      scaleMode: "auto",
      yMin: -10,
      yMax: 1,
      logScale: false,
      nanAsZero: false,
      sshift: 0,
      eshift: 0,
    };
    state.tracks.push(track);
    renderTrackList();
    scheduleFetch(0);
    return track;
  }

  function toggleSignalTrack(trackName) {
    const existing = state.tracks.find((t) => t.kind === "track" && t.track === trackName);
    if (existing) {
      removeTrack(existing.id);
    } else {
      addSignalTrack(trackName);
    }
  }

  function toggleIntervalTrack(intervalName) {
    if (intervalName === "__genes__") {
      const ex = state.tracks.find((t) => t.kind === "genes");
      if (ex) removeTrack(ex.id);
      else addGeneTrack();
      return;
    }
    const existing = state.tracks.find((t) => t.kind === "interval" && t.intervalName === intervalName);
    if (existing) removeTrack(existing.id);
    else addIntervalTrack(intervalName);
  }

  function removeTrack(id) {
    state.tracks = state.tracks.filter((t) => t.id !== id);
    delete state.data.signals[id];
    delete state.data.pssmHits[id];
    delete state.hitBoxes[id];
    if (state.activePopoverTrackId === id) closeTrackPopover();
    renderTrackList();
    syncSidebarActiveStates();
    redrawAll();
  }

  function moveTrack(id, delta) {
    const idx = state.tracks.findIndex((t) => t.id === id);
    const target = idx + delta;
    if (idx < 0 || target < 0 || target >= state.tracks.length) return;
    const [item] = state.tracks.splice(idx, 1);
    state.tracks.splice(target, 0, item);
    renderTrackList();
    redrawAll();
  }

  /* Render Track Rows DOM */
  function renderTrackList() {
    scheduleAutoSave();
    const container = el.tracksContainer;
    if (state.tracks.length === 0) {
      container.innerHTML = `
        <div class="empty-tracks">
          <h3>No tracks loaded</h3>
          <p>Select tracks or interval sets from the left explorer, or click <strong>+ Expr / VTrack</strong> to plot a live misha formula.</p>
        </div>`;
      return;
    }

    container.innerHTML = "";
    for (const t of state.tracks) {
      const row = document.createElement("div");
      row.className = "track-row";
      row.dataset.tid = t.id;
      const maxH = t.kind === "heatmap" ? 640 : 420;
      row.style.height = `${Math.max(36, Math.min(maxH, safeNum(t.height, 80)))}px`;

      const gutter = document.createElement("div");
      gutter.className = "track-gutter";

      // Row 1: color dot (or colormap swatch) + title + actions
      const head = document.createElement("div");
      head.className = "track-head-row";
      const titleTip = t.description ? `${t.label}\n${t.description}` : t.label;
      const hasSettings =
        t.kind === "track" || t.kind === "expr" || t.kind === "pwm" || t.kind === "heatmap";
      const swatchHtml =
        t.kind === "heatmap"
          ? `<span class="hm-swatch" style="background:${HM_SWATCH_GRADIENTS[t.colormap] || HM_SWATCH_GRADIENTS.viridis}" title="Colormap: ${escapeHtml(t.colormap || "viridis")}"></span>`
          : `<span class="color-dot" style="background:${safeColor(t.color)}" title="Click to change color"></span>`;
      head.innerHTML = `
        ${swatchHtml}
        <span class="track-title" title="${escapeHtml(titleTip)}">${escapeHtml(t.label)}</span>
        <div class="track-actions">
          <button class="tiny-btn" data-act="up" title="Move up">&#8593;</button>
          <button class="tiny-btn" data-act="down" title="Move down">&#8595;</button>
          ${hasSettings ? '<button class="tiny-btn" data-act="settings" title="Track settings">&#9881;</button>' : ""}
          <button class="tiny-btn close" data-act="remove" title="Remove track">&times;</button>
        </div>`;
      gutter.appendChild(head);

      // Color picker via dot click (non-heatmap tracks)
      const colorDot = head.querySelector(".color-dot");
      if (colorDot) {
        colorDot.addEventListener("click", () => {
          const inp = document.createElement("input");
          inp.type = "color";
          inp.value = t.color;
          inp.addEventListener("input", () => {
            t.color = inp.value;
            colorDot.style.background = t.color;
            redrawAll();
            scheduleAutoSave();
          });
          inp.click();
        });
      }

      head.querySelector('[data-act="up"]').addEventListener("click", () => moveTrack(t.id, -1));
      head.querySelector('[data-act="down"]').addEventListener("click", () => moveTrack(t.id, 1));
      head.querySelector('[data-act="remove"]').addEventListener("click", () => removeTrack(t.id));
      const setBtn = head.querySelector('[data-act="settings"]');
      if (setBtn) {
        setBtn.addEventListener("click", (e) => {
          e.stopPropagation();
          openTrackPopover(t.id, setBtn);
        });
      }

      // Row 2: Track-specific controls
      const ctrlRow = document.createElement("div");
      ctrlRow.className = "track-controls-row";

      if (t.kind === "track" || t.kind === "expr" || t.kind === "pwm") {
        // Bin size dropdown
        const binSel = document.createElement("select");
        binSel.className = "mini-select";
        binSel.title = "Bin size / iterator resolution";
        const curBinStr = String(t.binsize);
        let foundPreset = false;
        for (const opt of BIN_OPTIONS) {
          if (opt.value === "native" && t.kind !== "track") continue;
          const o = document.createElement("option");
          o.value = opt.value;
          o.textContent = opt.label;
          if (opt.value === curBinStr) {
            o.selected = true;
            foundPreset = true;
          }
          binSel.appendChild(o);
        }
        if (!foundPreset) {
          const customOpt = document.createElement("option");
          customOpt.value = curBinStr;
          customOpt.textContent = formatBinShort(curBinStr);
          customOpt.selected = true;
          binSel.insertBefore(customOpt, binSel.lastElementChild);
        }
        binSel.addEventListener("change", () => {
          if (binSel.value === "__custom__") {
            const val = prompt("Enter bin size in base pairs (integer >= 1):", "20");
            const num = parseInt(val, 10);
            if (num >= 1) {
              t.binsize = num;
              renderTrackList();
              scheduleFetch(0);
            } else {
              binSel.value = String(t.binsize);
            }
            return;
          }
          t.binsize = binSel.value === "auto" || binSel.value === "native" ? binSel.value : parseInt(binSel.value, 10);
          scheduleFetch(0);
        });
        ctrlRow.appendChild(binSel);

        // Func dropdown for DB tracks or PWM score tracks
        if (t.kind === "track") {
          const fnSel = document.createElement("select");
          fnSel.className = "mini-select";
          fnSel.title = "Virtual track aggregation function";
          for (const fn of FUNC_OPTIONS) {
            const o = document.createElement("option");
            o.value = fn;
            o.textContent = fn;
            if (fn === t.func) o.selected = true;
            fnSel.appendChild(o);
          }
          fnSel.addEventListener("change", () => {
            t.func = fnSel.value;
            scheduleFetch(0);
          });
          ctrlRow.appendChild(fnSel);
        } else if (t.kind === "pwm") {
          const fnSel = document.createElement("select");
          fnSel.className = "mini-select";
          fnSel.title = "PWM scoring function";
          for (const [val, lbl] of [["pwm.max", "pwm.max"], ["pwm", "pwm (LSE)"], ["pwm.count", "pwm.count"]]) {
            const o = document.createElement("option");
            o.value = val;
            o.textContent = lbl;
            if (val === t.func) o.selected = true;
            fnSel.appendChild(o);
          }
          fnSel.addEventListener("change", () => {
            t.func = fnSel.value;
            scheduleFetch(0);
          });
          ctrlRow.appendChild(fnSel);

          const stSel = document.createElement("select");
          stSel.className = "mini-select";
          stSel.title = "Strand mode";
          for (const [val, lbl] of [["bidirect", "\u00b1LSE"], ["fwd", "+"], ["rev", "-"]]) {
            const o = document.createElement("option");
            o.value = val;
            o.textContent = lbl;
            if (val === t.strandMode) o.selected = true;
            stSel.appendChild(o);
          }
          stSel.addEventListener("change", () => {
            t.strandMode = stSel.value;
            scheduleFetch(0);
          });
          ctrlRow.appendChild(stSel);
        } else {
          const tag = document.createElement("span");
          tag.className = "mini-badge group-badge";
          tag.textContent = "expr";
          tag.title = t.expr;
          tag.addEventListener("click", (e) => {
            e.stopPropagation();
            openTrackPopover(t.id, tag);
          });
          ctrlRow.appendChild(tag);
        }

        // Effective bin / status badge
        const effBadge = document.createElement("span");
        effBadge.className = "mini-badge";
        effBadge.id = `badge_eff_${t.id}`;
        effBadge.textContent = "--";
        effBadge.addEventListener("click", (e) => {
          e.stopPropagation();
          openTrackPopover(t.id, effBadge);
        });
        ctrlRow.appendChild(effBadge);

        // Scale mode pill if grouped or fixed
        if (t.scaleMode !== "auto") {
          const sc = document.createElement("span");
          sc.className = "mini-badge group-badge";
          sc.textContent = t.scaleMode === "fixed" ? "fixed" : t.scaleMode.replace("group:", "grp ");
          sc.title = "Click to adjust Y-scale";
          sc.addEventListener("click", (e) => {
            e.stopPropagation();
            openTrackPopover(t.id, sc);
          });
          ctrlRow.appendChild(sc);
        }
      } else if (t.kind === "heatmap") {
        // Bin size dropdown
        const binSel = document.createElement("select");
        binSel.className = "mini-select";
        binSel.title = "Heatmap bin size";
        const curBinStr = String(t.binsize ?? "auto");
        let foundPreset = false;
        for (const opt of BIN_OPTIONS) {
          if (opt.value === "native") continue;
          const o = document.createElement("option");
          o.value = opt.value;
          o.textContent = opt.label;
          if (opt.value === curBinStr) {
            o.selected = true;
            foundPreset = true;
          }
          binSel.appendChild(o);
        }
        if (!foundPreset) {
          const customOpt = document.createElement("option");
          customOpt.value = curBinStr;
          customOpt.textContent = formatBinShort(curBinStr);
          customOpt.selected = true;
          binSel.insertBefore(customOpt, binSel.lastElementChild);
        }
        binSel.addEventListener("change", () => {
          if (binSel.value === "__custom__") {
            const val = prompt("Enter bin size in base pairs (integer >= 1):", "100");
            const num = parseInt(val, 10);
            if (num >= 1) {
              t.binsize = num;
              renderTrackList();
              scheduleFetch(0);
            } else {
              binSel.value = String(t.binsize);
            }
            return;
          }
          t.binsize = binSel.value === "auto" ? "auto" : parseInt(binSel.value, 10);
          scheduleFetch(0);
        });
        ctrlRow.appendChild(binSel);

        const fnSel = document.createElement("select");
        fnSel.className = "mini-select";
        fnSel.title = "Aggregation function across heatmap rows";
        for (const fn of ["auto", "sum", "avg", "max", "min"]) {
          const o = document.createElement("option");
          o.value = fn;
          o.textContent = fn;
          if (fn === (t.func || "auto")) o.selected = true;
          fnSel.appendChild(o);
        }
        fnSel.addEventListener("change", () => {
          t.func = fnSel.value;
          scheduleFetch(0);
        });
        ctrlRow.appendChild(fnSel);

        const rowPill = document.createElement("span");
        rowPill.className = "mini-badge group-badge";
        rowPill.textContent = `${(t.tracks || []).length} rows`;
        rowPill.title = "Click to edit tracks in this heatmap";
        rowPill.addEventListener("click", (e) => {
          e.stopPropagation();
          openHeatmapModal(t.id);
        });
        ctrlRow.appendChild(rowPill);

        const effBadge = document.createElement("span");
        effBadge.className = "mini-badge";
        effBadge.id = `badge_eff_${t.id}`;
        effBadge.textContent = "--";
        effBadge.addEventListener("click", (e) => {
          e.stopPropagation();
          openTrackPopover(t.id, effBadge);
        });
        ctrlRow.appendChild(effBadge);
      } else if (t.kind === "pssm_hits") {
        // Live relative threshold slider right in the track gutter
        const pct = Math.round((t.relThresh ?? 0.85) * 100);
        const rng = document.createElement("input");
        rng.type = "range";
        rng.className = "mini-range";
        rng.min = "55";
        rng.max = "100";
        rng.step = "1";
        rng.value = String(pct);
        rng.title = `Match threshold (${pct}% of consensus)`;

        const pctLbl = document.createElement("span");
        pctLbl.className = "mini-badge";
        pctLbl.textContent = `${pct}%`;

        rng.addEventListener("input", () => {
          const v = parseInt(rng.value, 10);
          t.relThresh = v / 100;
          pctLbl.textContent = `${v}%`;
          scheduleFetch(90);
        });
        ctrlRow.appendChild(rng);
        ctrlRow.appendChild(pctLbl);

        const stSel = document.createElement("select");
        stSel.className = "mini-select";
        stSel.title = "Strands to scan";
        for (const [val, lbl] of [["both", "\u00b1"], ["fwd", "+"], ["rev", "-"]]) {
          const o = document.createElement("option");
          o.value = val;
          o.textContent = lbl;
          if (val === t.strandMode) o.selected = true;
          stSel.appendChild(o);
        }
        stSel.addEventListener("change", () => {
          t.strandMode = stSel.value;
          scheduleFetch(0);
        });
        ctrlRow.appendChild(stSel);

        const cnt = document.createElement("span");
        cnt.className = "mini-badge";
        cnt.id = `badge_eff_${t.id}`;
        cnt.textContent = "--";
        ctrlRow.appendChild(cnt);
      } else if (t.kind === "genes") {
        const isoBtn = document.createElement("button");
        isoBtn.className = "mini-badge";
        isoBtn.textContent = t.collapseIsoforms ? "Collapsed" : "All Isoforms";
        isoBtn.title = "Toggle isoform collapsing";
        isoBtn.addEventListener("click", () => {
          t.collapseIsoforms = !t.collapseIsoforms;
          isoBtn.textContent = t.collapseIsoforms ? "Collapsed" : "All Isoforms";
          scheduleFetch(0);
        });
        ctrlRow.appendChild(isoBtn);

        const cnt = document.createElement("span");
        cnt.className = "mini-badge";
        cnt.id = `badge_eff_${t.id}`;
        cnt.textContent = "--";
        ctrlRow.appendChild(cnt);
      } else if (t.kind === "interval") {
        const cnt = document.createElement("span");
        cnt.className = "mini-badge";
        cnt.id = `badge_eff_${t.id}`;
        cnt.textContent = "--";
        ctrlRow.appendChild(cnt);
      }

      gutter.appendChild(ctrlRow);
      row.appendChild(gutter);

      // Canvas wrapper
      const wrap = document.createElement("div");
      wrap.className = "track-canvas-wrap";
      wrap.dataset.tid = t.id;
      const canvas = document.createElement("canvas");
      canvas.id = `canvas_${t.id}`;
      canvas.className = "browser-canvas";
      wrap.appendChild(canvas);
      row.appendChild(wrap);

      // Height resize handle
      const handle = document.createElement("div");
      handle.className = "resize-handle";
      handle.addEventListener("mousedown", (e) => {
        e.preventDefault();
        const startY = e.clientY;
        const startH = t.height;
        const onMove = (ev) => {
          const maxH = t.kind === "heatmap" ? 640 : 420;
          t.height = Math.max(36, Math.min(maxH, startH + (ev.clientY - startY)));
          row.style.height = `${t.height}px`;
          redrawAll();
        };
        const onUp = () => {
          window.removeEventListener("mousemove", onMove);
          window.removeEventListener("mouseup", onUp);
          scheduleAutoSave();
        };
        window.addEventListener("mousemove", onMove);
        window.addEventListener("mouseup", onUp);
      });
      row.appendChild(handle);

      attachCanvasInteractions(wrap, t.id);
      container.appendChild(row);
    }

    updateTrackBadges();
  }

  function updateTrackBadges() {
    for (const t of state.tracks) {
      const badge = document.getElementById(`badge_eff_${t.id}`);
      if (!badge) continue;
      badge.classList.remove("clamped", "err-badge");

      if (t.kind === "track" || t.kind === "expr" || t.kind === "pwm" || t.kind === "heatmap") {
        const td = state.data.signals[t.id];
        if (!td) {
          badge.textContent = "...";
        } else if (td.error) {
          badge.textContent = "error";
          badge.title = td.error;
          badge.classList.add("err-badge");
        } else if (td.mode === "heatmap") {
          const errN = Object.keys(td.row_errors || {}).length;
          badge.textContent = td.clamped
            ? `${formatBinShort(td.requested_binsize)}\u2192${formatBinShort(td.effective_binsize)}`
            : formatBinShort(td.effective_binsize);
          if (td.clamped) badge.classList.add("clamped");
          badge.title =
            `${td.count} rows @ ${td.effective_binsize} bp (${td.func})` +
            (errN ? ` \u2022 ${errN} track(s) skipped` : "");
        } else if (td.mode === "sparse_native") {
          badge.textContent = `native (${td.count})`;
          badge.title = `Exact sparse points (${td.count} points in view)`;
        } else if (td.clamped) {
          badge.textContent = `${formatBinShort(td.requested_binsize)}\u2192${formatBinShort(td.effective_binsize)}`;
          badge.title = `Requested ${formatBinShort(td.requested_binsize)}, auto-clamped to ${formatBinShort(td.effective_binsize)} for performance. Zoom in to inspect at ${formatBinShort(td.requested_binsize)}.`;
          badge.classList.add("clamped");
        } else {
          badge.textContent = formatBinShort(td.effective_binsize);
          badge.title = `Effective bin size: ${td.effective_binsize} bp (${td.count} non-NaN bins)`;
        }
      } else if (t.kind === "pssm_hits") {
        const hd = state.data.pssmHits[t.id];
        if (!hd) badge.textContent = "...";
        else if (hd.error) {
          badge.textContent = "error";
          badge.title = hd.error;
          badge.classList.add("err-badge");
        } else if (hd.mode === "density") {
          badge.textContent = `dens (${hd.total.toLocaleString()})`;
          badge.title = `Threshold score >= ${hd.abs_thresh}`;
        } else {
          badge.textContent = `${hd.total} hits`;
          badge.title = `Threshold score >= ${hd.abs_thresh} (max ${hd.max_score})`;
        }
      } else if (t.kind === "genes") {
        const gd = state.data.genes;
        badge.textContent = gd ? `${gd.total} genes` : "--";
      } else if (t.kind === "interval") {
        const idata = state.data.intervals[t.intervalName];
        if (!idata) badge.textContent = "--";
        else if (idata.mode === "density") badge.textContent = `density (${idata.total.toLocaleString()})`;
        else badge.textContent = `${idata.total} items`;
      }
    }
  }

  /* Track Settings Popover */
  function closeTrackPopover() {
    el.trackPopover.classList.add("hidden");
    state.activePopoverTrackId = null;
  }

  function openTrackPopover(trackId, anchorEl) {
    const t = state.tracks.find((x) => x.id === trackId);
    if (!t) return;
    if (state.activePopoverTrackId === trackId && !el.trackPopover.classList.contains("hidden")) {
      closeTrackPopover();
      return;
    }
    state.activePopoverTrackId = trackId;
    const pop = el.trackPopover;

    if (t.kind === "heatmap") {
      pop.innerHTML = `
        <div class="popover-title">
          <span>${escapeHtml(t.label)}</span>
          <button class="tiny-btn" id="pop-close">&times;</button>
        </div>
        <div class="popover-grid">
          <div class="popover-field">
            <label>Colormap</label>
            <select id="pop-hm-cmap">
              <option value="viridis" ${t.colormap === "viridis" ? "selected" : ""}>Viridis</option>
              <option value="magma" ${t.colormap === "magma" ? "selected" : ""}>Magma</option>
              <option value="inferno" ${t.colormap === "inferno" ? "selected" : ""}>Inferno</option>
              <option value="whiteRed" ${t.colormap === "whiteRed" ? "selected" : ""}>White–Red</option>
              <option value="blues" ${t.colormap === "blues" ? "selected" : ""}>Blues</option>
              <option value="rdbu" ${t.colormap === "rdbu" ? "selected" : ""}>RdBu (diverging)</option>
            </select>
          </div>
          <div class="popover-field">
            <label>Transform</label>
            <select id="pop-hm-xform">
              <option value="none" ${(t.transform || "none") === "none" ? "selected" : ""}>Raw</option>
              <option value="log2" ${t.transform === "log2" ? "selected" : ""}>log2(|x| + 1)</option>
              <option value="zscore" ${t.transform === "zscore" ? "selected" : ""}>Row z-score</option>
            </select>
          </div>
        </div>
        <div class="popover-field" style="margin-bottom:8px;">
          <label>Color Scale</label>
          <select id="pop-hm-scale">
            <option value="p98" ${(t.scaleMode || "p98") === "p98" ? "selected" : ""}>Auto (0–98th %ile)</option>
            <option value="auto" ${t.scaleMode === "auto" ? "selected" : ""}>Auto (min–max)</option>
            <option value="row" ${t.scaleMode === "row" ? "selected" : ""}>Per-row min–max</option>
            <option value="fixed" ${t.scaleMode === "fixed" ? "selected" : ""}>Fixed Min/Max</option>
          </select>
        </div>
        <div id="pop-fixed-row" class="popover-grid ${t.scaleMode === "fixed" ? "" : "hidden"}">
          <div class="popover-field">
            <label>Min</label>
            <input id="pop-ymin" type="number" step="any" value="${safeNum(t.yMin, 0)}" />
          </div>
          <div class="popover-field">
            <label>Max</label>
            <input id="pop-ymax" type="number" step="any" value="${safeNum(t.yMax, 10)}" />
          </div>
        </div>
        <div class="popover-grid">
          <div class="popover-field">
            <label>sshift (bp)</label>
            <input id="pop-sshift" type="number" step="100" value="${safeNum(t.sshift, 0)}" />
          </div>
          <div class="popover-field">
            <label>eshift (bp)</label>
            <input id="pop-eshift" type="number" step="100" value="${safeNum(t.eshift, 0)}" />
          </div>
        </div>
        <label class="check-row"><input id="pop-hm-labels" type="checkbox" ${t.showLabels !== false ? "checked" : ""}/> <span>Show row labels (when legible)</span></label>
        <label class="check-row"><input id="pop-nan0" type="checkbox" ${t.nanAsZero ? "checked" : ""}/> <span>NaN &rarr; 0 inside misha expression</span></label>
        <div style="margin-top:6px;padding-top:6px;border-top:1px solid var(--border-subtle);">
          <button id="pop-hm-edit" class="btn btn-accent btn-sm" style="width:100%" type="button">Edit Heatmap Tracks (${(t.tracks || []).length})...</button>
        </div>`;

      const rect = anchorEl.getBoundingClientRect();
      pop.classList.remove("hidden");
      const popRect = pop.getBoundingClientRect();
      pop.style.top = `${Math.min(window.innerHeight - popRect.height - 12, rect.bottom + 6)}px`;
      pop.style.left = `${Math.min(window.innerWidth - popRect.width - 12, Math.max(8, rect.left))}px`;

      pop.querySelector("#pop-close").addEventListener("click", closeTrackPopover);
      pop.querySelector("#pop-hm-cmap").addEventListener("change", (e) => {
        t.colormap = e.target.value;
        renderTrackList();
        redrawAll();
      });
      pop.querySelector("#pop-hm-xform").addEventListener("change", (e) => {
        t.transform = e.target.value;
        redrawAll();
        scheduleAutoSave();
      });
      pop.querySelector("#pop-hm-scale").addEventListener("change", (e) => {
        t.scaleMode = e.target.value;
        pop.querySelector("#pop-fixed-row").classList.toggle("hidden", t.scaleMode !== "fixed");
        redrawAll();
        scheduleAutoSave();
      });
      pop.querySelector("#pop-ymin").addEventListener("change", (e) => {
        t.yMin = parseFloat(e.target.value);
        redrawAll();
        scheduleAutoSave();
      });
      pop.querySelector("#pop-ymax").addEventListener("change", (e) => {
        t.yMax = parseFloat(e.target.value);
        redrawAll();
        scheduleAutoSave();
      });
      pop.querySelector("#pop-hm-labels").addEventListener("change", (e) => {
        t.showLabels = e.target.checked;
        redrawAll();
        scheduleAutoSave();
      });
      pop.querySelector("#pop-nan0").addEventListener("change", (e) => {
        t.nanAsZero = e.target.checked;
        scheduleFetch(0);
      });
      const ss = pop.querySelector("#pop-sshift");
      const es = pop.querySelector("#pop-eshift");
      const onShift = () => {
        t.sshift = parseInt(ss.value, 10) || 0;
        t.eshift = parseInt(es.value, 10) || 0;
        scheduleFetch(0);
      };
      ss.addEventListener("change", onShift);
      es.addEventListener("change", onShift);
      pop.querySelector("#pop-hm-edit").addEventListener("click", () => {
        closeTrackPopover();
        openHeatmapModal(t.id);
      });
      return;
    }

    const fixedHlinesStr = (t.hlines || [])
      .filter((h) => h && h.y !== undefined && h.y !== null)
      .map((h) => String(h.y))
      .join(", ");

    pop.innerHTML = `
      <div class="popover-title">
        <span>${escapeHtml(t.label)}</span>
        <button class="tiny-btn" id="pop-close">&times;</button>
      </div>
      <div class="popover-grid">
        <div class="popover-field">
          <label>Render Style</label>
          <select id="pop-style">
            <option value="bar" ${t.style === "bar" ? "selected" : ""}>Bar</option>
            <option value="area" ${t.style === "area" ? "selected" : ""}>Area</option>
            <option value="line" ${t.style === "line" ? "selected" : ""}>Line</option>
            <option value="points" ${t.style === "points" ? "selected" : ""}>Points</option>
          </select>
        </div>
        <div class="popover-field">
          <label>Y-Axis Scale</label>
          <select id="pop-scale">
            <option value="auto" ${t.scaleMode === "auto" ? "selected" : ""}>Auto (track)</option>
            <option value="group:A" ${t.scaleMode === "group:A" ? "selected" : ""}>Group Autoscale A</option>
            <option value="group:B" ${t.scaleMode === "group:B" ? "selected" : ""}>Group Autoscale B</option>
            <option value="group:C" ${t.scaleMode === "group:C" ? "selected" : ""}>Group Autoscale C</option>
            <option value="fixed" ${t.scaleMode === "fixed" ? "selected" : ""}>Fixed Min/Max</option>
          </select>
        </div>
      </div>
      <div id="pop-fixed-row" class="popover-grid ${t.scaleMode === "fixed" ? "" : "hidden"}">
        <div class="popover-field">
          <label>Y Min</label>
          <input id="pop-ymin" type="number" step="any" value="${safeNum(t.yMin, 0)}" />
        </div>
        <div class="popover-field">
          <label>Y Max</label>
          <input id="pop-ymax" type="number" step="any" value="${safeNum(t.yMax, 10)}" />
        </div>
      </div>
      ${
        t.kind === "track" || t.kind === "expr"
          ? `<div style="margin-bottom:8px;">
              <button id="pop-q99" class="btn btn-ghost btn-sm" style="width:100%" type="button">Set Fixed Y-Max = 99th %ile (${escapeHtml(state.chrom)})</button>
            </div>`
          : ""
      }
      <div class="popover-grid">
        <div class="popover-field">
          <label>Smooth (bins, 0=off)</label>
          <input id="pop-smooth" type="number" min="0" max="500" step="1" value="${safeNum(t.smoothWindow, 0)}" />
        </div>
        <div class="popover-field">
          <label>Ref line(s) y</label>
          <input id="pop-hlines" type="text" placeholder="e.g. 0.5 or 2, 6" value="${escapeHtml(fixedHlinesStr)}" />
        </div>
      </div>
      ${
        t.kind === "track"
          ? `<div class="popover-grid">
              <div class="popover-field">
                <label>sshift (bp)</label>
                <input id="pop-sshift" type="number" step="100" value="${safeNum(t.sshift, 0)}" />
              </div>
              <div class="popover-field">
                <label>eshift (bp)</label>
                <input id="pop-eshift" type="number" step="100" value="${safeNum(t.eshift, 0)}" />
              </div>
            </div>`
          : t.kind === "expr"
          ? `<div class="popover-field" style="margin-bottom:8px;">
              <label>Formula (Python/NumPy)</label>
              <textarea id="pop-expr" rows="2" style="width:100%;font-family:var(--font-mono);font-size:11px;">${escapeHtml(t.expr || "")}</textarea>
            </div>`
          : `<div class="popover-grid">
              <div class="popover-field">
                <label>Prior</label>
                <input id="pop-prior" type="number" step="0.005" min="0.0001" max="0.4" value="${safeNum(t.prior, 0.01)}" />
              </div>
              <div class="popover-field">
                <label>Count Thresh (%)</label>
                <input id="pop-relthresh" type="number" step="1" min="50" max="100" value="${Math.round(safeNum(t.relThresh, 0.85) * 100)}" />
              </div>
            </div>`
      }
      <label class="check-row"><input id="pop-log" type="checkbox" ${t.logScale ? "checked" : ""}/> <span>Display log2(|x| + 1)</span></label>
      <label class="check-row"><input id="pop-zscore" type="checkbox" ${t.zscore ? "checked" : ""}/> <span>Z-score normalize (viewport)</span></label>
      <label class="check-row"><input id="pop-nan0" type="checkbox" ${t.nanAsZero ? "checked" : ""}/> <span>NaN &rarr; 0 inside misha expression</span></label>
      ${
        t.kind === "track"
          ? `<div style="margin-top:6px;padding-top:6px;border-top:1px solid var(--border-subtle);">
              <button id="pop-derive-vt" class="btn btn-accent btn-sm" style="width:100%" type="button">+ Derive Virtual Track from this track</button>
            </div>`
          : ""
      }
    `;

    const rect = anchorEl.getBoundingClientRect();
    pop.classList.remove("hidden");
    const popRect = pop.getBoundingClientRect();
    const top = Math.min(window.innerHeight - popRect.height - 12, rect.bottom + 6);
    const left = Math.min(window.innerWidth - popRect.width - 12, Math.max(8, rect.left));
    pop.style.top = `${top}px`;
    pop.style.left = `${left}px`;

    pop.querySelector("#pop-close").addEventListener("click", closeTrackPopover);
    pop.querySelector("#pop-style").addEventListener("change", (e) => {
      t.style = e.target.value;
      redrawAll();
      scheduleAutoSave();
    });
    pop.querySelector("#pop-scale").addEventListener("change", (e) => {
      t.scaleMode = e.target.value;
      pop.querySelector("#pop-fixed-row").classList.toggle("hidden", t.scaleMode !== "fixed");
      renderTrackList();
      redrawAll();
    });
    pop.querySelector("#pop-ymin").addEventListener("change", (e) => {
      t.yMin = parseFloat(e.target.value);
      redrawAll();
      scheduleAutoSave();
    });
    pop.querySelector("#pop-ymax").addEventListener("change", (e) => {
      t.yMax = parseFloat(e.target.value);
      redrawAll();
      scheduleAutoSave();
    });
    pop.querySelector("#pop-smooth").addEventListener("change", (e) => {
      t.smoothWindow = Math.max(0, Math.min(500, parseInt(e.target.value, 10) || 0));
      redrawAll();
      scheduleAutoSave();
    });
    pop.querySelector("#pop-hlines").addEventListener("change", (e) => {
      const statLines = (t.hlines || []).filter((h) => h && h.stat);
      const parsedY = String(e.target.value || "")
        .split(/[,\s]+/)
        .map((s) => s.trim())
        .filter(Boolean)
        .map(Number)
        .filter(Number.isFinite)
        .map((y) => ({ y, color: "#94a3b8", linetype: "dashed" }));
      t.hlines = [...parsedY, ...statLines];
      redrawAll();
      scheduleAutoSave();
    });
    pop.querySelector("#pop-log").addEventListener("change", (e) => {
      t.logScale = e.target.checked;
      redrawAll();
      scheduleAutoSave();
    });
    pop.querySelector("#pop-zscore").addEventListener("change", (e) => {
      t.zscore = e.target.checked;
      redrawAll();
      scheduleAutoSave();
    });
    pop.querySelector("#pop-nan0").addEventListener("change", (e) => {
      t.nanAsZero = e.target.checked;
      scheduleFetch(0);
    });

    const ss = pop.querySelector("#pop-sshift");
    const es = pop.querySelector("#pop-eshift");
    if (ss && es) {
      const onShift = () => {
        t.sshift = parseInt(ss.value, 10) || 0;
        t.eshift = parseInt(es.value, 10) || 0;
        scheduleFetch(0);
      };
      ss.addEventListener("change", onShift);
      es.addEventListener("change", onShift);
    }

    const deriveBtn = pop.querySelector("#pop-derive-vt");
    if (deriveBtn) {
      deriveBtn.addEventListener("click", () => {
        closeTrackPopover();
        openVTrackBuilder({
          mode: "signal",
          src: t.track,
          func: t.func || (t.trackType === "sparse" ? "sum" : "avg"),
          sshift: t.sshift || -500,
          eshift: t.eshift || 500,
        });
      });
    }

    const exprBox = pop.querySelector("#pop-expr");
    if (exprBox) {
      exprBox.addEventListener("change", () => {
        t.expr = exprBox.value.trim();
        scheduleFetch(0);
      });
    }

    const priorInp = pop.querySelector("#pop-prior");
    const rtInp = pop.querySelector("#pop-relthresh");
    if (priorInp && rtInp) {
      priorInp.addEventListener("change", () => {
        const v = parseFloat(priorInp.value);
        if (v > 0 && v < 0.5) {
          t.prior = v;
          scheduleFetch(0);
        }
      });
      rtInp.addEventListener("change", () => {
        const v = parseFloat(rtInp.value);
        if (v >= 0 && v <= 100) {
          t.relThresh = v / 100;
          scheduleFetch(0);
        }
      });
    }

    const q99Btn = pop.querySelector("#pop-q99");
    if (q99Btn) q99Btn.addEventListener("click", async () => {
      const btn = q99Btn;
      btn.textContent = "Computing 99th %ile...";
      try {
        const expr = t.kind === "track" ? t.track : t.expr;
        const res = await apiJson("/api/quantile", {
          method: "POST",
          headers: { "Content-Type": "application/json" },
          body: JSON.stringify({
            expr,
            percentile: 0.99,
            chrom: state.chrom,
            nan_as_zero: t.nanAsZero,
          }),
        });
        if (res.value !== null && Number.isFinite(res.value)) {
          t.scaleMode = "fixed";
          t.yMin = 0;
          t.yMax = Number(res.value.toPrecision(4));
          pop.querySelector("#pop-scale").value = "fixed";
          pop.querySelector("#pop-fixed-row").classList.remove("hidden");
          pop.querySelector("#pop-ymin").value = t.yMin;
          pop.querySelector("#pop-ymax").value = t.yMax;
          renderTrackList();
          redrawAll();
        }
        btn.textContent = `99th %ile = ${R.formatVal(res.value)}`;
      } catch (err) {
        btn.textContent = `Error: ${err.message}`;
      }
    });
  }

  /* Canvas Interactions (Pan, Wheel Zoom, Shift+Drag Box Zoom, Hover Tooltip, Double-Click) */
  function attachCanvasInteractions(wrap, trackId) {
    let dragMode = null; // 'pan' | 'select'
    let dragStartX = 0;
    let panStartCoord = 0;
    let panEndCoord = 0;

    wrap.addEventListener("mousedown", (e) => {
      if (e.button !== 0) return;
      if (e.altKey && trackId) {
        const t = state.tracks.find((tr) => tr.id === trackId);
        if (t && t.kind === "heatmap") {
          const rect = wrap.getBoundingClientRect();
          const x = e.clientX - rect.left;
          const y = e.clientY - rect.top;
          const coord = Math.floor(state.start + (x / Math.max(1, rect.width)) * (state.end - state.start));
          const hit = R.hitTestHeatmap(state.data.signals[t.id], coord, y, rect.height);
          if (hit && hit.trackName) {
            e.preventDefault();
            const idx = state.tracks.findIndex((tr) => tr.id === t.id);
            if (state.trackMap[hit.trackName]) {
              addSignalTrack(hit.trackName, { label: hit.rowName, insertAt: idx + 1 });
            } else {
              addExpressionTrack({ label: hit.rowName, expr: hit.trackName });
            }
            setStatus(`Opened "${hit.rowName}" as wiggle track`);
            return;
          }
        }
      }
      closeTrackPopover();
      const rect = wrap.getBoundingClientRect();
      dragStartX = e.clientX - rect.left;
      panStartCoord = state.start;
      panEndCoord = state.end;
      dragMode = e.shiftKey ? "select" : "pan";
      wrap.classList.add(dragMode === "select" ? "selecting" : "dragging");

      if (dragMode === "select") {
        state.selection = { x0: dragStartX, x1: dragStartX };
      }

      const onMove = (ev) => {
        const x = ev.clientX - rect.left;
        const w = Math.max(1, rect.width);
        if (dragMode === "pan") {
          const dx = x - dragStartX;
          const span = panEndCoord - panStartCoord;
          const shiftBp = Math.round((-dx / w) * span);
          const c = clampRegion(state.chrom, panStartCoord + shiftBp, panEndCoord + shiftBp);
          state.start = c.start;
          state.end = c.end;
          syncTopbar();
          redrawAll();
        } else if (dragMode === "select") {
          state.selection = { x0: dragStartX, x1: Math.max(0, Math.min(w, x)) };
          redrawAll();
        }
      };

      const onUp = () => {
        window.removeEventListener("mousemove", onMove);
        window.removeEventListener("mouseup", onUp);
        wrap.classList.remove("dragging", "selecting");
        if (dragMode === "pan") {
          if (state.start !== panStartCoord || state.end !== panEndCoord) {
            navigateTo(state.chrom, state.start, state.end, { pushHistory: true, immediate: true });
          }
        } else if (dragMode === "select" && state.selection) {
          const w = Math.max(1, rect.width);
          const sx0 = Math.min(state.selection.x0, state.selection.x1);
          const sx1 = Math.max(state.selection.x0, state.selection.x1);
          state.selection = null;
          if (sx1 - sx0 > 6) {
            const span = state.end - state.start;
            const ns = state.start + (sx0 / w) * span;
            const ne = state.start + (sx1 / w) * span;
            navigateTo(state.chrom, ns, ne, { pushHistory: true, immediate: true });
          } else {
            redrawAll();
          }
        }
        dragMode = null;
      };

      window.addEventListener("mousemove", onMove);
      window.addEventListener("mouseup", onUp);
    });

    wrap.addEventListener(
      "wheel",
      (e) => {
        e.preventDefault();
        const rect = wrap.getBoundingClientRect();
        const frac = Math.max(0, Math.min(1, (e.clientX - rect.left) / Math.max(1, rect.width)));
        if (Math.abs(e.deltaX) > Math.abs(e.deltaY) && Math.abs(e.deltaX) > 2) {
          // Horizontal trackpad scroll → pan
          const span = state.end - state.start;
          const shift = Math.round((e.deltaX / Math.max(1, rect.width)) * span);
          navigateTo(state.chrom, state.start + shift, state.end + shift, {
            pushHistory: false,
            immediate: false,
          });
        } else {
          const factor = e.deltaY > 0 ? 1.28 : 1 / 1.28;
          zoomBy(factor, frac);
        }
      },
      { passive: false }
    );

    wrap.addEventListener("mousemove", (e) => {
      if (dragMode) {
        hideTooltip();
        return;
      }
      const rect = wrap.getBoundingClientRect();
      const x = e.clientX - rect.left;
      const y = e.clientY - rect.top;
      const w = Math.max(1, rect.width);
      state.hoverX = x;
      state.hoverY = y;
      state.hoverTrackId = trackId;
      const coord = Math.floor(state.start + (x / w) * (state.end - state.start));
      el.cursorPosReadout.textContent = `${state.chrom}:${R.formatCoord(coord)}`;
      redrawAll();
      updateHoverTooltip(trackId, x, y, coord, e.clientX, e.clientY, rect.height);
    });

    wrap.addEventListener("mouseleave", () => {
      state.hoverX = null;
      state.hoverY = null;
      state.hoverTrackId = null;
      el.cursorPosReadout.textContent = "--";
      hideTooltip();
      redrawAll();
    });

    wrap.addEventListener("dblclick", (e) => {
      const rect = wrap.getBoundingClientRect();
      const x = e.clientX - rect.left;
      const y = e.clientY - rect.top;
      const w = Math.max(1, rect.width);
      // If double-clicked on a gene, zoom to fit that gene
      if (trackId && state.hitBoxes[trackId]) {
        const hit = state.hitBoxes[trackId].find(
          (b) => x >= b.x0 && x <= b.x1 && y >= b.y0 && y <= b.y1
        );
        if (hit && hit.gene) {
          const pad = Math.max(1000, Math.floor((hit.gene.end - hit.gene.start) / 5));
          navigateTo(state.chrom, hit.gene.start - pad, hit.gene.end + pad);
          return;
        }
      }
      zoomBy(0.5, x / w);
    });
  }

  function hideTooltip() {
    el.tooltip.classList.add("hidden");
  }

  function showTooltip(html, clientX, clientY) {
    const tip = el.tooltip;
    tip.innerHTML = html;
    tip.classList.remove("hidden");
    const r = tip.getBoundingClientRect();
    let left = clientX + 14;
    let top = clientY + 14;
    if (left + r.width > window.innerWidth - 8) left = clientX - r.width - 14;
    if (top + r.height > window.innerHeight - 8) top = clientY - r.height - 14;
    tip.style.left = `${Math.max(8, left)}px`;
    tip.style.top = `${Math.max(8, top)}px`;
  }

  function updateHoverTooltip(trackId, x, y, coord, clientX, clientY, canvasH = 80) {
    if (!trackId) {
      hideTooltip();
      return;
    }
    const t = state.tracks.find((tr) => tr.id === trackId);
    if (!t) {
      hideTooltip();
      return;
    }

    if (t.kind === "heatmap") {
      const hit = R.hitTestHeatmap(state.data.signals[t.id], coord, y, canvasH);
      if (!hit) {
        hideTooltip();
        return;
      }
      const html = `
        <div class="tooltip-title">${escapeHtml(hit.rowName)} <span style="font-weight:400;color:#94a3b8;">(${hit.rowIndex + 1}/${hit.nRows})</span></div>
        ${hit.trackName && hit.trackName !== hit.rowName ? `<div style="font-family:var(--font-mono);font-size:10px;color:#94a3b8;margin-bottom:2px;word-break:break-all;">${escapeHtml(hit.trackName)}</div>` : ""}
        <div class="tooltip-kv"><span class="tooltip-k">Bin</span><span>${R.formatCoord(hit.start)}-${R.formatCoord(hit.end)} (${hit.end - hit.start} bp)</span></div>
        <div class="tooltip-kv"><span class="tooltip-k">Value</span><span>${R.formatVal(hit.value)}</span></div>
        <div style="color:#94a3b8;font-size:10px;margin-top:3px;">Alt+Click row to open as wiggle track</div>`;
      showTooltip(html, clientX, clientY);
    } else if (t.kind === "track" || t.kind === "expr" || t.kind === "pwm") {
      const hit = R.hitTestSignal(state.data.signals[t.id], coord);
      if (!hit) {
        hideTooltip();
        return;
      }
      const html = `
        <div class="tooltip-title">${escapeHtml(t.label)}</div>
        <div class="tooltip-kv"><span class="tooltip-k">Bin</span><span>${R.formatCoord(hit.start)}-${R.formatCoord(hit.end)} (${hit.end - hit.start} bp)</span></div>
        <div class="tooltip-kv"><span class="tooltip-k">Value</span><span>${R.formatVal(hit.value)}</span></div>`;
      showTooltip(html, clientX, clientY);
    } else if (t.kind === "pssm_hits") {
      const boxes = state.hitBoxes[t.id] || [];
      const box = boxes.find((b) => x >= b.x0 && x <= b.x1 && y >= b.y0 && y <= b.y1);
      if (!box || !box.hit) {
        hideTooltip();
        return;
      }
      const h = box.hit;
      const html = `
        <div class="tooltip-title">${escapeHtml(t.label)} (${h.strand > 0 ? "+" : "-"} strand)</div>
        <div class="tooltip-kv"><span class="tooltip-k">Sequence</span><span style="color:#38bdf8;font-weight:700;">${escapeHtml(h.seq)}</span></div>
        <div class="tooltip-kv"><span class="tooltip-k">Coords</span><span>${R.formatCoord(h.start)}-${R.formatCoord(h.end)} (${h.end - h.start} bp)</span></div>
        <div class="tooltip-kv"><span class="tooltip-k">Log-likelihood</span><span>${h.score}</span></div>
        <div class="tooltip-kv"><span class="tooltip-k">Match</span><span>${Math.round(h.rel_score * 100)}% of consensus</span></div>`;
      showTooltip(html, clientX, clientY);
    } else if (t.kind === "genes") {
      const boxes = state.hitBoxes[t.id] || [];
      const hit = boxes.find((b) => x >= b.x0 && x <= b.x1 && y >= b.y0 && y <= b.y1);
      if (!hit) {
        hideTooltip();
        return;
      }
      const g = hit.gene;
      const html = `
        <div class="tooltip-title">${escapeHtml(g.geneName)} (${g.strand > 0 ? "+" : g.strand < 0 ? "-" : "."})</div>
        <div class="tooltip-kv"><span class="tooltip-k">Transcript</span><span>${escapeHtml(g.name)}</span></div>
        <div class="tooltip-kv"><span class="tooltip-k">Span</span><span>${R.formatCoord(g.start)}-${R.formatCoord(g.end)} (${R.formatBp(g.end - g.start)})</span></div>
        <div class="tooltip-kv"><span class="tooltip-k">Exons</span><span>${g.exons.length}</span></div>
        <div style="color:#94a3b8;font-size:10px;margin-top:3px;">Double-click to zoom to gene</div>`;
      showTooltip(html, clientX, clientY);
    } else if (t.kind === "interval") {
      const boxes = state.hitBoxes[t.id] || [];
      const hit = boxes.find((b) => x >= b.x0 && x <= b.x1 && y >= b.y0 && y <= b.y1);
      if (!hit) {
        hideTooltip();
        return;
      }
      const it = hit.item;
      let rows = `<div class="tooltip-title">${escapeHtml(t.intervalName)}</div>`;
      rows += `<div class="tooltip-kv"><span class="tooltip-k">Coords</span><span>${R.formatCoord(it.start)}-${R.formatCoord(it.end)} (${R.formatBp(it.end - it.start)})</span></div>`;
      for (const [k, v] of Object.entries(it)) {
        if (k === "start" || k === "end") continue;
        rows += `<div class="tooltip-kv"><span class="tooltip-k">${escapeHtml(k)}</span><span>${escapeHtml(v)}</span></div>`;
      }
      showTooltip(rows, clientX, clientY);
    }
  }

  /* Ideogram click/drag navigation */
  function setupIdeogramInteraction() {
    const canvas = el.canvasIdeogram;
    let dragging = false;

    const jumpFromEvent = (e) => {
      if (!state.data.cytobands || !state.data.cytobands.size) return;
      const rect = canvas.getBoundingClientRect();
      const padX = 8;
      const barW = Math.max(10, rect.width - padX * 2);
      const frac = Math.max(0, Math.min(1, (e.clientX - rect.left - padX) / barW));
      const center = Math.round(frac * state.data.cytobands.size);
      const half = Math.floor((state.end - state.start) / 2);
      navigateTo(state.chrom, center - half, center + half, { pushHistory: false, immediate: false });
    };

    canvas.addEventListener("mousedown", (e) => {
      dragging = true;
      jumpFromEvent(e);
      const onMove = (ev) => dragging && jumpFromEvent(ev);
      const onUp = () => {
        dragging = false;
        window.removeEventListener("mousemove", onMove);
        window.removeEventListener("mouseup", onUp);
        navigateTo(state.chrom, state.start, state.end, { pushHistory: true, immediate: true });
      };
      window.addEventListener("mousemove", onMove);
      window.addEventListener("mouseup", onUp);
    });
  }

  /* Sidebar: Hierarchical Namespace Tree for Misha Tracks (Lazy-Rendered for 160k+ tracks) */
  function buildTrackTree(tracks) {
    const root = { name: "", children: {}, leaves: [], total: 0 };
    for (const t of tracks) {
      const parts = t.name.split(".");
      let node = root;
      for (let i = 0; i < parts.length - 1; i++) {
        const p = parts[i];
        if (!node.children[p]) node.children[p] = { name: p, children: {}, leaves: [], total: 0 };
        node = node.children[p];
      }
      node.leaves.push({ shortName: parts[parts.length - 1], ...t });
    }
    const computeTotals = (node) => {
      let n = node.leaves.length;
      for (const c of Object.values(node.children)) n += computeTotals(c);
      node.total = n;
      return n;
    };
    computeTotals(root);
    return root;
  }

  function collectNodeLeaves(node, out = []) {
    for (const l of node.leaves) out.push(l);
    for (const c of Object.values(node.children)) collectNodeLeaves(c, out);
    return out;
  }

  function renderSidebar() {
    const filter = (el.sidebarSearch.value || "").trim().toLowerCase();
    const allTracks = state.meta.tracks || [];
    const isLargeDb = allTracks.length > 500;

    let tree;
    let totalMatched = allTracks.length;
    let truncatedFilter = false;

    if (!filter) {
      if (!state.fullTrackTree) {
        state.fullTrackTree = buildTrackTree(allTracks);
      }
      tree = state.fullTrackTree;
    } else {
      const matched = [];
      totalMatched = 0;
      for (let i = 0; i < allTracks.length; i++) {
        const t = allTracks[i];
        if (
          t.name.toLowerCase().includes(filter) ||
          (t.description || "").toLowerCase().includes(filter)
        ) {
          totalMatched++;
          if (matched.length < SIDEBAR_FILTER_CAP) {
            matched.push(t);
          } else {
            truncatedFilter = true;
          }
        }
      }
      tree = buildTrackTree(matched);
    }

    el.countTracks.textContent = totalMatched.toLocaleString();
    el.trackTree.innerHTML = "";

    if (truncatedFilter) {
      const note = document.createElement("div");
      note.className = "tree-limit-note";
      note.textContent = `Showing first ${SIDEBAR_FILTER_CAP.toLocaleString()} of ${totalMatched.toLocaleString()} matches — type more to narrow.`;
      el.trackTree.appendChild(note);
    }

    const activeSet = new Set(state.tracks.filter((t) => t.kind === "track").map((t) => t.track));

    const makeLeafEl = (leaf) => {
      const item = document.createElement("div");
      item.className = "tree-leaf" + (activeSet.has(leaf.name) ? " active" : "");
      item.dataset.track = leaf.name;
      const tip = leaf.description ? `${leaf.name}\n${leaf.description}` : leaf.name;
      item.title = tip;
      const pillCls = leaf.type === "sparse" ? "pill-sparse" : "pill-dense";
      const pillTxt =
        leaf.type === "sparse"
          ? "sparse"
          : leaf.bin_size
          ? `${leaf.bin_size}bp`
          : leaf.type === "unknown"
          ? "track"
          : leaf.type;
      item.innerHTML = `
        <span class="leaf-name">${escapeHtml(leaf.shortName)}</span>
        <span class="type-pill ${pillCls}">${escapeHtml(pillTxt)}</span>`;
      item.addEventListener("click", () => toggleSignalTrack(leaf.name));
      return item;
    };

    const renderNode = (node, container, depth = 0, pathPrefix = "") => {
      const folderKeys = Object.keys(node.children).sort(naturalTrackCompare);
      for (const fk of folderKeys) {
        const child = node.children[fk];
        const total = child.total;
        const folderPath = pathPrefix ? `${pathPrefix}.${fk}` : fk;
        const wrap = document.createElement("div");

        const head = document.createElement("div");
        head.className = "tree-folder-head";
        const defaultExpanded = !!filter || (!isLargeDb && (depth < 1 || total <= 8));
        const showAddAll = total <= 8;
        const showAddHm = total >= 2 && total <= MAX_HEATMAP_TRACKS;
        head.innerHTML = `
          <div class="tree-folder-left">
            <span class="tree-caret">${defaultExpanded ? "&#9662;" : "&#9656;"}</span>
            <span>${escapeHtml(fk)}</span>
            <span class="tree-folder-count">${total.toLocaleString()}</span>
          </div>
          <div class="tree-folder-actions">
            ${showAddHm ? '<button class="tree-folder-add" data-fact="hm" title="Add folder as one compact heatmap row">+ hm</button>' : ""}
            ${showAddAll ? '<button class="tree-folder-add" data-fact="all" title="Add all tracks in folder">+ all</button>' : ""}
          </div>`;

        const kids = document.createElement("div");
        kids.className = "tree-children" + (defaultExpanded ? "" : " collapsed");
        let childrenRendered = false;

        const ensureChildrenRendered = () => {
          if (childrenRendered) return;
          childrenRendered = true;
          renderNode(child, kids, depth + 1, folderPath);
        };

        head.addEventListener("click", (e) => {
          const actBtn = e.target.closest(".tree-folder-add");
          if (actBtn) {
            e.stopPropagation();
            const leaves = collectNodeLeaves(child);
            leaves.sort((a, b) => naturalTrackCompare(a.name, b.name));
            if (actBtn.dataset.fact === "hm") {
              addHeatmapTrack(
                leaves.map((lv) => lv.name),
                { label: `${folderPath} (${leaves.length})` }
              );
              setStatus(`Added heatmap "${folderPath}" (${leaves.length} tracks)`);
            } else {
              for (const lv of leaves) {
                if (!state.tracks.some((t) => t.kind === "track" && t.track === lv.name)) {
                  addSignalTrack(lv.name);
                }
              }
            }
            return;
          }
          const willExpand = kids.classList.contains("collapsed");
          if (willExpand) ensureChildrenRendered();
          const collapsed = kids.classList.toggle("collapsed");
          head.querySelector(".tree-caret").innerHTML = collapsed ? "&#9656;" : "&#9662;";
        });

        if (defaultExpanded) {
          ensureChildrenRendered();
        }
        wrap.appendChild(head);
        wrap.appendChild(kids);
        container.appendChild(wrap);
      }

      // Render direct leaves in chunks so even flat 5,000-track folders stay snappy
      if (node.leaves.length > 0) {
        const sortedLeaves = [...node.leaves].sort((a, b) => naturalTrackCompare(a.shortName, b.shortName));
        let rendered = 0;
        const appendChunk = () => {
          const frag = document.createDocumentFragment();
          const endIdx = Math.min(sortedLeaves.length, rendered + SIDEBAR_LEAF_CHUNK);
          for (let i = rendered; i < endIdx; i++) {
            frag.appendChild(makeLeafEl(sortedLeaves[i]));
          }
          rendered = endIdx;
          container.appendChild(frag);
          if (rendered < sortedLeaves.length) {
            const moreBtn = document.createElement("button");
            moreBtn.type = "button";
            moreBtn.className = "tree-more-btn";
            const rem = sortedLeaves.length - rendered;
            moreBtn.textContent = `Show ${Math.min(SIDEBAR_LEAF_CHUNK, rem)} more (${rem.toLocaleString()} remaining)...`;
            moreBtn.addEventListener("click", () => {
              moreBtn.remove();
              appendChunk();
            });
            container.appendChild(moreBtn);
          }
        };
        appendChunk();
      }
    };

    renderNode(tree, el.trackTree, 0, "");

    // Intervals panel
    const ivs = state.meta.intervals || [];
    const filteredIvs = filter ? ivs.filter((n) => n.toLowerCase().includes(filter)) : ivs;
    el.countIntervals.textContent = filteredIvs.length + (state.meta.has_genes ? 1 : 0);
    el.intervalList.innerHTML = "";

    if (state.meta.has_genes && (!filter || "gene models refseq".includes(filter))) {
      const gActive = state.tracks.some((t) => t.kind === "genes");
      const row = document.createElement("div");
      row.className = "iv-item" + (gActive ? " active" : "");
      row.dataset.iv = "__genes__";
      row.innerHTML = `<span class="leaf-name">Gene Models (RefSeq)</span><span class="type-pill pill-gene">genes</span>`;
      row.addEventListener("click", () => toggleIntervalTrack("__genes__"));
      el.intervalList.appendChild(row);
    }

    const activeIvs = new Set(state.tracks.filter((t) => t.kind === "interval").map((t) => t.intervalName));
    for (const ivName of filteredIvs) {
      const row = document.createElement("div");
      row.className = "iv-item" + (activeIvs.has(ivName) ? " active" : "");
      row.dataset.iv = ivName;
      row.innerHTML = `<span class="leaf-name">${escapeHtml(ivName)}</span><span class="type-pill pill-iv">set</span>`;
      row.addEventListener("click", () => toggleIntervalTrack(ivName));
      el.intervalList.appendChild(row);
    }

    renderPssmSidebar();
    renderVTrackSidebar();
    populateScreenTracks();
  }

  function renderPssmSidebar() {
    scheduleAutoSave();
    const filter = (el.sidebarSearch.value || "").trim().toLowerCase();
    const all = state.meta?.pssms || [];
    const items = filter
      ? all.filter(
          (p) =>
            p.name.toLowerCase().includes(filter) ||
            p.consensus.toLowerCase().includes(filter)
        )
      : all;
    el.countPssms.textContent = items.length;
    el.pssmList.innerHTML = "";

    for (const p of items) {
      const card = document.createElement("div");
      card.className = "pssm-item";
      card.innerHTML = `
        <div class="pssm-item-top">
          <span class="pssm-item-name" title="${escapeHtml(p.name)}">${escapeHtml(p.name)}</span>
          <span class="type-pill pill-dense">${p.length}bp</span>
        </div>
        <div class="pssm-item-top">
          <span class="pssm-item-cons">${escapeHtml(p.consensus)}</span>
          <div class="pssm-item-actions">
            <button class="pssm-mini-btn" data-act="hits" title="Add oriented motif hits track">+ Hits</button>
            <button class="pssm-mini-btn" data-act="score" title="Add continuous PWM score track">+ Score</button>
            ${p.source === "custom" ? '<button class="tiny-btn close" data-act="del" title="Delete motif">&times;</button>' : ""}
          </div>
        </div>`;
      card.querySelector('[data-act="hits"]').addEventListener("click", () => addPssmHitsTrack(p.id));
      card.querySelector('[data-act="score"]').addEventListener("click", () => addPssmScoreTrack(p.id));
      const delBtn = card.querySelector('[data-act="del"]');
      if (delBtn) {
        delBtn.addEventListener("click", async () => {
          try {
            const res = await apiJson(`/api/pssms/${encodeURIComponent(p.id)}`, { method: "DELETE" });
            state.meta.pssms = res.pssms;
            state.pssmMap = Object.fromEntries(res.pssms.map((x) => [x.id, x]));
            renderPssmSidebar();
          } catch (err) {
            setStatus(`Error: ${err.message}`);
          }
        });
      }
      el.pssmList.appendChild(card);
    }
  }

  /* Quick client-side IUPAC/matrix preview for the live sequence logo */
  const CLIENT_IUPAC = {
    A: [0.97, 0.01, 0.01, 0.01],
    C: [0.01, 0.97, 0.01, 0.01],
    G: [0.01, 0.01, 0.97, 0.01],
    T: [0.01, 0.01, 0.01, 0.97],
    U: [0.01, 0.01, 0.01, 0.97],
    R: [0.49, 0.01, 0.49, 0.01],
    Y: [0.01, 0.49, 0.01, 0.49],
    S: [0.01, 0.49, 0.49, 0.01],
    W: [0.49, 0.01, 0.01, 0.49],
    K: [0.01, 0.01, 0.49, 0.49],
    M: [0.49, 0.49, 0.01, 0.01],
    B: [0.01, 0.33, 0.33, 0.33],
    D: [0.33, 0.01, 0.33, 0.33],
    H: [0.33, 0.33, 0.01, 0.33],
    V: [0.33, 0.33, 0.33, 0.01],
    N: [0.25, 0.25, 0.25, 0.25],
  };

  function updatePssmLogoPreview() {
    if (!el.canvasPssmLogo) return;
    const fmt = document.getElementById("pssm-fmt").value;
    const text = (document.getElementById("pssm-content").value || "").trim();
    let mat = null;
    if (fmt === "iupac") {
      const cleaned = text.replace(/\s+/g, "").toUpperCase();
      if (cleaned.length >= 3 && [...cleaned].every((ch) => CLIENT_IUPAC[ch])) {
        mat = [...cleaned].map((ch) => CLIENT_IUPAC[ch]);
      }
    } else {
      const rows = [];
      for (const ln of text.split(/\r?\n/)) {
        const s = ln.trim();
        if (!s || s.startsWith(">") || s.startsWith("#") || /[A-Za-z]/.test(s)) continue;
        const nums = s.split(/[\s,;]+/).map(Number).filter((v) => Number.isFinite(v));
        if (nums.length === 4 || nums.length === 5) {
          const r = nums.length === 5 ? nums.slice(1) : nums;
          const sum = r[0] + r[1] + r[2] + r[3];
          if (sum > 0) rows.push(r.map((v) => v / sum));
        }
      }
      if (rows.length >= 3) mat = rows;
    }
    R.drawSequenceLogo(el.canvasPssmLogo, mat, state.theme);
  }

  function renderVTrackSidebar() {
    scheduleAutoSave();
    populateScreenTracks();
    const vts = state.meta?.vtracks || [];
    el.countVtracks.textContent = vts.length;
    el.vtrackList.innerHTML = "";
    if (vts.length === 0) {
      el.vtrackList.innerHTML = `<div style="color:var(--text-dim);font-size:11.5px;padding:8px 4px;">No session virtual tracks yet. Create one to compute flanking windows, distances, or custom aggregations in C++.</div>`;
      return;
    }
    for (const vt of vts) {
      const row = document.createElement("div");
      row.className = "vt-item";
      const shiftStr = vt.sshift || vt.eshift ? ` [${vt.sshift}, ${vt.eshift}]` : "";
      const targetStr = vt.kmer ? `"${vt.kmer}"` : vt.src || "seq";
      row.title = `func=${vt.func}, src=${targetStr}${shiftStr}`;
      row.innerHTML = `
        <div style="min-width:0;flex:1;">
          <div class="leaf-name" style="color:var(--text);font-family:var(--font-mono);">${escapeHtml(vt.name)}</div>
          <div style="font-size:10.5px;color:var(--text-dim);overflow:hidden;text-overflow:ellipsis;">${escapeHtml(vt.func)}(${escapeHtml(targetStr)})${shiftStr}</div>
        </div>
        <button class="tiny-btn" data-edit="${escapeHtml(vt.name)}" title="Edit virtual track">&#9998;</button>
        <button class="tiny-btn" data-plot="${escapeHtml(vt.name)}" title="Plot virtual track">+</button>
        <button class="tiny-btn close" data-del="${escapeHtml(vt.name)}" title="Delete virtual track">&times;</button>`;
      row.querySelector("[data-edit]").addEventListener("click", () => {
        const mode = vt.func.startsWith("kmer.")
          ? "kmer"
          : vt.func.startsWith("distance")
          ? "distance"
          : vt.func === "coverage" || vt.func === "exists"
          ? "interval"
          : "signal";
        openVTrackBuilder({
          mode,
          name: vt.name,
          src: vt.src,
          func: vt.func,
          sshift: vt.sshift || 0,
          eshift: vt.eshift || 0,
          kmer: vt.kmer || "CG",
          strand: vt.strand ?? 0,
          isEdit: true,
        });
      });
      row.querySelector("[data-plot]").addEventListener("click", () => {
        addExpressionTrack({ label: `${vt.name} (vtrack)`, expr: vt.name });
      });
      row.querySelector("[data-del]").addEventListener("click", async () => {
        try {
          const res = await apiJson(`/api/vtracks/${encodeURIComponent(vt.name)}`, { method: "DELETE" });
          state.meta.vtracks = res.vtracks;
          renderVTrackSidebar();
        } catch (err) {
          setStatus(`Error: ${err.message}`);
        }
      });
      el.vtrackList.appendChild(row);
    }
  }

  function syncSidebarActiveStates() {
    const activeTrackNames = new Set(state.tracks.filter((t) => t.kind === "track").map((t) => t.track));
    el.trackTree.querySelectorAll(".tree-leaf").forEach((node) => {
      node.classList.toggle("active", activeTrackNames.has(node.dataset.track));
    });
    const activeIvNames = new Set(state.tracks.filter((t) => t.kind === "interval").map((t) => t.intervalName));
    if (state.tracks.some((t) => t.kind === "genes")) activeIvNames.add("__genes__");
    el.intervalList.querySelectorAll(".iv-item").forEach((node) => {
      node.classList.toggle("active", activeIvNames.has(node.dataset.iv));
    });
  }

  /* Live Search (Gene + Locus Autocomplete) */
  let searchTimer = null;
  let searchItems = [];
  let searchActiveIdx = -1;

  function hideSearchDropdown() {
    el.searchDropdown.classList.add("hidden");
    searchItems = [];
    searchActiveIdx = -1;
  }

  async function runSearch(q, jumpIfSingle = false) {
    q = q.trim();
    if (!q) {
      hideSearchDropdown();
      return;
    }
    try {
      const res = await apiJson(`/api/search?q=${encodeURIComponent(q)}&limit=15`);
      searchItems = res.results || [];
      if (jumpIfSingle && searchItems.length > 0) {
        const first = searchItems[0];
        hideSearchDropdown();
        navigateTo(first.chrom, first.start, first.end);
        return;
      }
      if (searchItems.length === 0) {
        el.searchDropdown.innerHTML = `<div class="search-item"><span class="search-item-meta">No matching gene or locus</span></div>`;
        el.searchDropdown.classList.remove("hidden");
        return;
      }
      searchActiveIdx = 0;
      renderSearchDropdown();
    } catch (_) {}
  }

  function renderSearchDropdown() {
    el.searchDropdown.innerHTML = searchItems
      .map(
        (it, i) => `
        <div class="search-item ${i === searchActiveIdx ? "active" : ""}" data-sidx="${i}">
          <span class="search-item-label">${escapeHtml(it.label)}</span>
          <span class="search-item-meta">${escapeHtml(it.chrom)}:${R.formatCoord(it.start)}-${R.formatCoord(it.end)}</span>
        </div>`
      )
      .join("");
    el.searchDropdown.classList.remove("hidden");
    el.searchDropdown.querySelectorAll(".search-item").forEach((node) => {
      node.addEventListener("mousedown", (e) => {
        e.preventDefault();
        const it = searchItems[Number(node.dataset.sidx)];
        if (it) {
          hideSearchDropdown();
          navigateTo(it.chrom, it.start, it.end);
        }
      });
    });
  }

  /* Live Expression & Virtual Track Modal */
  /* Virtual Track Builder State & Helpers */
  const VT_MODES = {
    signal: {
      srcLabel: "Source Track",
      searchPlaceholder: "Filter DB tracks...",
      showWindow: true,
      funcs: [
        { val: "sum", label: "sum \u2014 total counts (best for ChEC / ATAC)" },
        { val: "avg", label: "avg \u2014 mean continuous signal" },
        { val: "max", label: "max \u2014 peak value in window" },
        { val: "min", label: "min \u2014 minimum value in window" },
        { val: "stdev", label: "stdev \u2014 standard deviation" },
        { val: "lse", label: "lse \u2014 log-sum-exp (for PWM tracks)" },
      ],
    },
    distance: {
      srcLabel: "Target Interval Set",
      searchPlaceholder: "Filter interval sets (e.g. tss, cres, cgi)...",
      showWindow: false,
      funcs: [
        { val: "distance", label: "distance \u2014 signed center-to-edge" },
        { val: "distance.edge", label: "distance.edge \u2014 edge-to-edge (0 if overlap)" },
        { val: "distance.center", label: "distance.center \u2014 offset inside interval" },
      ],
    },
    interval: {
      srcLabel: "Target Interval Set",
      searchPlaceholder: "Filter interval sets (e.g. cres, exons, rmsk)...",
      showWindow: true,
      funcs: [
        { val: "coverage", label: "coverage \u2014 fraction covered (0..1)" },
        { val: "exists", label: "exists \u2014 binary overlap indicator (0/1)" },
      ],
    },
    kmer: {
      srcLabel: "",
      searchPlaceholder: "",
      showWindow: true,
      funcs: [
        { val: "kmer.frac", label: "kmer.frac \u2014 fraction of positions matching k-mer" },
        { val: "kmer.count", label: "kmer.count \u2014 count of k-mer occurrences" },
      ],
    },
  };

  const vtBuilder = {
    mode: "signal",
    nameTouched: false,
  };

  function sanitizeIdent(raw) {
    let s = String(raw || "")
      .replace(/[^A-Za-z0-9_]+/g, "_")
      .replace(/^_+|_+$/g, "");
    if (!s) s = "vt";
    if (/^[0-9]/.test(s)) s = "v_" + s;
    return s;
  }

  function autoSuggestVtName() {
    if (vtBuilder.nameTouched) return;
    const func = document.getElementById("vt-func").value || "avg";
    const src = document.getElementById("vt-src").value || "";
    const ss = parseInt(document.getElementById("vt-sshift").value, 10) || 0;
    const es = parseInt(document.getElementById("vt-eshift").value, 10) || 0;
    const winTag = ss === 0 && es === 0 ? "" : ss === -es ? `_${Math.abs(es)}bp` : `_${Math.abs(ss)}_${Math.abs(es)}`;

    let base = "";
    if (vtBuilder.mode === "kmer") {
      const km = (document.getElementById("vt-kmer").value || "CG").trim().toUpperCase().replace(/[^ACGT]/g, "") || "kmer";
      const prefix = func === "kmer.count" ? "cnt" : "frac";
      base = `${prefix}_${km}${winTag}`;
    } else if (vtBuilder.mode === "distance") {
      const shortSrc = src.split(".").pop() || "feat";
      const pfx = func === "distance.edge" ? "dedge" : func === "distance.center" ? "dctr" : "dist";
      base = `${pfx}_${shortSrc}`;
    } else if (vtBuilder.mode === "interval") {
      const shortSrc = src.split(".").pop() || "iv";
      const pfx = func === "exists" ? "in" : "cov";
      base = `${pfx}_${shortSrc}${winTag}`;
    } else {
      const shortSrc = src.split(".").pop() || "track";
      base = `${shortSrc}_${func}${winTag}`;
    }
    document.getElementById("vt-name").value = sanitizeIdent(base);
  }

  function updateVtCodePreview() {
    const name = document.getElementById("vt-name").value.trim() || "my_vtrack";
    const func = document.getElementById("vt-func").value || "avg";
    const src = document.getElementById("vt-src").value;
    const ss = parseInt(document.getElementById("vt-sshift").value, 10) || 0;
    const es = parseInt(document.getElementById("vt-eshift").value, 10) || 0;
    const parts = [`"${name}"`];

    if (vtBuilder.mode === "kmer") {
      const km = (document.getElementById("vt-kmer").value || "CG").trim().toUpperCase();
      const st = parseInt(document.getElementById("vt-strand").value, 10) || 0;
      parts.push("src=None");
      parts.push(`func="${func}"`);
      parts.push(`kmer="${km}"`);
      if (st !== 0) parts.push(`strand=${st}`);
    } else {
      parts.push(`src="${src || "..."}"`);
      parts.push(`func="${func}"`);
    }
    if (vtBuilder.mode !== "distance" && (ss !== 0 || es !== 0)) {
      parts.push(`sshift=${ss}`);
      parts.push(`eshift=${es}`);
    }
    const prev = document.getElementById("vt-code-preview");
    if (prev) prev.textContent = `pm.gvtrack_create(${parts.join(", ")})`;

    // Sync active state on window chips
    document.querySelectorAll(".vt-win-chip").forEach((chip) => {
      const w = parseInt(chip.dataset.w, 10);
      chip.classList.toggle("active", ss === -w && es === w);
    });
  }

  function renderVtSourceList() {
    const listEl = document.getElementById("vt-src-list");
    const filter = (document.getElementById("vt-src-search").value || "").trim().toLowerCase();
    const curVal = document.getElementById("vt-src").value;
    listEl.innerHTML = "";

    const makeItem = (name, pillText, pillCls) => {
      const div = document.createElement("div");
      div.className = "vt-src-item" + (name === curVal ? " selected" : "");
      div.innerHTML = `<span class="leaf-name" title="${escapeHtml(name)}">${escapeHtml(name)}</span>${pillText ? `<span class="type-pill ${pillCls}">${escapeHtml(pillText)}</span>` : ""}`;
      div.addEventListener("click", () => {
        selectVtSource(name);
      });
      return div;
    };

    if (vtBuilder.mode === "signal") {
      const plotted = state.tracks.filter((t) => t.kind === "track").map((t) => t.track);
      const plottedSet = new Set(plotted);
      const allTracks = state.meta?.tracks || [];
      const match = (t) => !filter || t.name.toLowerCase().includes(filter) || (t.description || "").toLowerCase().includes(filter);

      const plottedMatched = allTracks.filter((t) => plottedSet.has(t.name) && match(t));
      const otherMatched = allTracks.filter((t) => !plottedSet.has(t.name) && match(t));

      if (plottedMatched.length) {
        const hdr = document.createElement("div");
        hdr.className = "vt-src-group";
        hdr.textContent = "Currently Plotted";
        listEl.appendChild(hdr);
        for (const t of plottedMatched) {
          listEl.appendChild(makeItem(t.name, t.type === "sparse" ? "sparse" : t.bin_size ? `${t.bin_size}bp` : t.type, t.type === "sparse" ? "pill-sparse" : "pill-dense"));
        }
      }
      if (otherMatched.length) {
        const hdr = document.createElement("div");
        hdr.className = "vt-src-group";
        hdr.textContent = plottedMatched.length ? "All DB Tracks" : "DB Tracks";
        listEl.appendChild(hdr);
        for (const t of otherMatched.slice(0, 120)) {
          listEl.appendChild(makeItem(t.name, t.type === "sparse" ? "sparse" : t.bin_size ? `${t.bin_size}bp` : t.type, t.type === "sparse" ? "pill-sparse" : "pill-dense"));
        }
      }
    } else if (vtBuilder.mode === "distance" || vtBuilder.mode === "interval") {
      const ivs = state.meta?.intervals || [];
      const preferred = ["tss", "cres", "cgi", "exons", "utr5", "utr3", "mm10_mask"];
      const matched = ivs.filter((n) => !filter || n.toLowerCase().includes(filter));
      const top = matched.filter((n) => preferred.includes(n));
      const rest = matched.filter((n) => !preferred.includes(n));
      if (top.length) {
        const hdr = document.createElement("div");
        hdr.className = "vt-src-group";
        hdr.textContent = "Common Annotations";
        listEl.appendChild(hdr);
        for (const n of top) listEl.appendChild(makeItem(n, "set", "pill-iv"));
      }
      if (rest.length) {
        const hdr = document.createElement("div");
        hdr.className = "vt-src-group";
        hdr.textContent = top.length ? "More Interval Sets" : "Interval Sets";
        listEl.appendChild(hdr);
        for (const n of rest) listEl.appendChild(makeItem(n, "set", "pill-iv"));
      }
    }

    if (listEl.children.length === 0) {
      listEl.innerHTML = `<div style="padding:8px;color:var(--text-dim);font-size:11px;">No matching sources</div>`;
    }
  }

  function selectVtSource(name) {
    document.getElementById("vt-src").value = name || "";
    const pill = document.getElementById("vt-src-selected-pill");
    pill.textContent = name || "None selected";
    pill.title = name || "";
    // Smart default aggregator for signal tracks (A18: sum for sparse, avg for dense)
    if (vtBuilder.mode === "signal" && name && state.trackMap[name]) {
      const info = state.trackMap[name];
      const fnSel = document.getElementById("vt-func");
      if (info.type === "sparse" && fnSel.value === "avg") fnSel.value = "sum";
    }
    renderVtSourceList();
    autoSuggestVtName();
    updateVtCodePreview();
  }

  function setVtMode(mode, preset = {}) {
    vtBuilder.mode = VT_MODES[mode] ? mode : "signal";
    const cfg = VT_MODES[vtBuilder.mode];

    document.querySelectorAll(".vt-mode-btn").forEach((b) => {
      b.classList.toggle("active", b.dataset.vmode === vtBuilder.mode);
    });

    document.getElementById("vt-src-section").classList.toggle("hidden", vtBuilder.mode === "kmer");
    document.getElementById("vt-kmer-section").classList.toggle("hidden", vtBuilder.mode !== "kmer");
    document.getElementById("vt-window-section").classList.toggle("hidden", !cfg.showWindow);
    document.getElementById("vt-src-label").textContent = cfg.srcLabel;
    const searchEl = document.getElementById("vt-src-search");
    searchEl.placeholder = cfg.searchPlaceholder;
    searchEl.value = "";

    // Populate filtered functions for this mode
    const fnSel = document.getElementById("vt-func");
    fnSel.innerHTML = cfg.funcs
      .map((f) => `<option value="${f.val}">${escapeHtml(f.label)}</option>`)
      .join("");
    if (preset.func && cfg.funcs.some((f) => f.val === preset.func)) {
      fnSel.value = preset.func;
    }

    if (vtBuilder.mode === "kmer") {
      document.getElementById("vt-kmer").value = preset.kmer || "CG";
      document.getElementById("vt-strand").value = String(preset.strand ?? 1);
      const w = preset.sshift != null || preset.eshift != null ? null : 250;
      document.getElementById("vt-sshift").value = w !== null ? -w : preset.sshift || 0;
      document.getElementById("vt-eshift").value = w !== null ? w : preset.eshift || 0;
      document.getElementById("vt-src").value = "";
    } else if (vtBuilder.mode === "distance") {
      const ivs = state.meta?.intervals || [];
      const defaultIv = preset.src || (ivs.includes("tss") ? "tss" : ivs[0] || "");
      document.getElementById("vt-sshift").value = 0;
      document.getElementById("vt-eshift").value = 0;
      selectVtSource(defaultIv);
    } else if (vtBuilder.mode === "interval") {
      const ivs = state.meta?.intervals || [];
      const defaultIv = preset.src || (ivs.includes("cres") ? "cres" : ivs[0] || "");
      document.getElementById("vt-sshift").value = preset.sshift ?? 0;
      document.getElementById("vt-eshift").value = preset.eshift ?? 0;
      selectVtSource(defaultIv);
    } else {
      const plotted = state.tracks.find((t) => t.kind === "track")?.track;
      const defaultTr = preset.src || plotted || state.meta?.tracks?.[0]?.name || "";
      document.getElementById("vt-sshift").value = preset.sshift ?? -500;
      document.getElementById("vt-eshift").value = preset.eshift ?? 500;
      selectVtSource(defaultTr);
    }

    if (preset.name) {
      vtBuilder.nameTouched = true;
      document.getElementById("vt-name").value = preset.name;
    } else {
      vtBuilder.nameTouched = false;
      autoSuggestVtName();
    }
    document.getElementById("btn-save-vt").textContent = preset.isEdit
      ? "Update Virtual Track"
      : "Create Virtual Track";
    updateVtCodePreview();
  }

  function openVTrackBuilder(preset = {}) {
    populateModalSelectors();
    document.getElementById("expr-error").classList.add("hidden");
    document.getElementById("vt-error").classList.add("hidden");
    document.getElementById("pssm-error").classList.add("hidden");
    switchModalTab("vtrack");
    el.exprModal.classList.remove("hidden");
    setVtMode(preset.mode || "signal", preset);
  }

  function openModal(tab = "expr") {
    populateModalSelectors();
    document.getElementById("expr-error").classList.add("hidden");
    document.getElementById("vt-error").classList.add("hidden");
    document.getElementById("pssm-error").classList.add("hidden");
    document.getElementById("hm-error").classList.add("hidden");
    switchModalTab(tab);
    el.exprModal.classList.remove("hidden");
    if (tab === "vtrack") setVtMode("signal");
    if (tab === "pssm") setTimeout(updatePssmLogoPreview, 20);
    if (tab === "heatmap") renderHeatmapPicker();
  }

  /* Multi-Track Heatmap Modal Builder */
  function getHeatmapCandidateNames() {
    const vts = (state.meta?.vtracks || []).map((v) => v.name);
    const dbs = (state.meta?.tracks || []).map((t) => t.name);
    return [...vts, ...dbs];
  }

  function matchHeatmapFilter(names, rawQuery) {
    const q = (rawQuery || "").trim();
    if (!q) return names;
    if (q.startsWith("/") && q.length > 2 && q.lastIndexOf("/") > 0) {
      const lastSlash = q.lastIndexOf("/");
      const pat = q.slice(1, lastSlash);
      const flags = q.slice(lastSlash + 1) || "i";
      try {
        const re = new RegExp(pat, flags);
        return names.filter((n) => re.test(n));
      } catch (_) {}
    }
    const ql = q.toLowerCase();
    return names.filter((n) => n.toLowerCase().includes(ql));
  }

  function renderHeatmapPicker() {
    const filterVal = document.getElementById("hm-filter").value || "";
    const allNames = getHeatmapCandidateNames();
    const matched = matchHeatmapFilter(allNames, filterVal);
    const selSet = new Set(state.hmSelectedTracks);

    document.getElementById("hm-match-count").textContent = `${matched.length.toLocaleString()} matching`;
    document.getElementById("hm-selected-count").textContent = String(state.hmSelectedTracks.length);

    const availEl = document.getElementById("hm-avail-list");
    availEl.innerHTML = "";
    const fragA = document.createDocumentFragment();
    let shown = 0;
    for (let i = 0; i < matched.length && shown < 200; i++) {
      const name = matched[i];
      if (selSet.has(name)) continue;
      const row = document.createElement("div");
      row.className = "hm-row-item";
      row.title = name;
      row.innerHTML = `<span class="leaf-name">${escapeHtml(name)}</span><span style="color:var(--accent);">+</span>`;
      row.addEventListener("click", () => {
        if (state.hmSelectedTracks.length >= MAX_HEATMAP_TRACKS) return;
        state.hmSelectedTracks.push(name);
        renderHeatmapPicker();
      });
      fragA.appendChild(row);
      shown++;
    }
    if (shown === 0) {
      const empty = document.createElement("div");
      empty.style.cssText = "padding:8px;color:var(--text-dim);font-size:11px;";
      empty.textContent = matched.length ? "All matching tracks are selected" : "No matching tracks";
      fragA.appendChild(empty);
    }
    availEl.appendChild(fragA);

    const selEl = document.getElementById("hm-selected-list");
    selEl.innerHTML = "";
    const fragS = document.createDocumentFragment();
    state.hmSelectedTracks.forEach((name, idx) => {
      const row = document.createElement("div");
      row.className = "hm-row-item selected";
      row.title = name;
      row.innerHTML = `
        <span class="leaf-name">${idx + 1}. ${escapeHtml(name)}</span>
        <span style="display:flex;gap:2px;flex-shrink:0;">
          <button type="button" class="tiny-btn" data-hmup="${idx}" title="Move up">&#8593;</button>
          <button type="button" class="tiny-btn" data-hmdn="${idx}" title="Move down">&#8595;</button>
          <button type="button" class="tiny-btn close" data-hmrm="${idx}" title="Remove">&times;</button>
        </span>`;
      row.querySelector("[data-hmup]").addEventListener("click", (e) => {
        e.stopPropagation();
        if (idx > 0) {
          [state.hmSelectedTracks[idx - 1], state.hmSelectedTracks[idx]] = [
            state.hmSelectedTracks[idx],
            state.hmSelectedTracks[idx - 1],
          ];
          renderHeatmapPicker();
        }
      });
      row.querySelector("[data-hmdn]").addEventListener("click", (e) => {
        e.stopPropagation();
        if (idx < state.hmSelectedTracks.length - 1) {
          [state.hmSelectedTracks[idx + 1], state.hmSelectedTracks[idx]] = [
            state.hmSelectedTracks[idx],
            state.hmSelectedTracks[idx + 1],
          ];
          renderHeatmapPicker();
        }
      });
      row.querySelector("[data-hmrm]").addEventListener("click", (e) => {
        e.stopPropagation();
        state.hmSelectedTracks.splice(idx, 1);
        renderHeatmapPicker();
      });
      fragS.appendChild(row);
    });
    if (state.hmSelectedTracks.length === 0) {
      const empty = document.createElement("div");
      empty.style.cssText = "padding:8px;color:var(--text-dim);font-size:11px;";
      empty.textContent = "Click tracks on the left or use 'Add matched' above.";
      fragS.appendChild(empty);
    }
    selEl.appendChild(fragS);
  }

  function openHeatmapModal(editTrackId = null) {
    state.hmEditTrackId = editTrackId;
    const existing = editTrackId ? state.tracks.find((t) => t.id === editTrackId) : null;
    if (existing && existing.kind === "heatmap") {
      state.hmSelectedTracks = [...(existing.tracks || [])];
      document.getElementById("hm-label").value = existing.label || "";
      document.getElementById("hm-colormap").value = existing.colormap || "viridis";
      document.getElementById("hm-transform").value = existing.transform || "none";
      document.getElementById("hm-scale").value = existing.scaleMode === "fixed" ? "p98" : (existing.scaleMode || "p98");
      document.getElementById("hm-binsize").value = String(existing.binsize ?? "auto");
      document.getElementById("hm-func").value = existing.func || "auto";
      document.getElementById("btn-save-hm").textContent = "Update Heatmap Track";
    } else {
      state.hmSelectedTracks = [];
      document.getElementById("hm-label").value = "";
      document.getElementById("hm-colormap").value = state.theme === "light" ? "whiteRed" : "viridis";
      document.getElementById("hm-transform").value = "none";
      document.getElementById("hm-scale").value = "p98";
      document.getElementById("hm-binsize").value = "auto";
      document.getElementById("hm-func").value = "auto";
      document.getElementById("btn-save-hm").textContent = "Add Heatmap Track";
    }
    document.getElementById("hm-filter").value = "";
    openModal("heatmap");
  }

  function closeModal() {
    el.exprModal.classList.add("hidden");
  }

  function switchModalTab(tab) {
    el.exprModal.querySelectorAll(".mtab").forEach((b) => b.classList.toggle("active", b.dataset.mtab === tab));
    el.exprModal.querySelectorAll(".modal-body").forEach((p) => p.classList.toggle("active", p.id === `mpanel-${tab}`));
  }

  function populateModalSelectors() {
    const tracks = state.meta?.tracks || [];
    const vts = state.meta?.vtracks || [];
    const plotted = state.tracks.filter((t) => t.kind === "track").map((t) => t.track);
    const plottedSet = new Set(plotted);

    const insertSel = document.getElementById("expr-insert-select");
    insertSel.innerHTML = "";
    if (plotted.length) {
      const ogP = document.createElement("optgroup");
      ogP.label = "Currently Plotted";
      for (const name of plotted) {
        const o = document.createElement("option");
        o.value = name;
        o.textContent = name;
        ogP.appendChild(o);
      }
      insertSel.appendChild(ogP);
    }
    if (vts.length) {
      const og = document.createElement("optgroup");
      og.label = "Virtual Tracks";
      for (const vt of vts) {
        const o = document.createElement("option");
        o.value = vt.name;
        o.textContent = `${vt.name} (vtrack)`;
        og.appendChild(o);
      }
      insertSel.appendChild(og);
    }
    const ogT = document.createElement("optgroup");
    ogT.label = tracks.length > SELECT_TRACK_CAP ? `DB Tracks (first ${SELECT_TRACK_CAP} of ${tracks.length.toLocaleString()})` : "DB Tracks";
    let added = 0;
    for (const t of tracks) {
      if (plottedSet.has(t.name)) continue;
      if (added >= SELECT_TRACK_CAP) break;
      const o = document.createElement("option");
      o.value = t.name;
      o.textContent = t.name;
      ogT.appendChild(o);
      added++;
    }
    if (tracks.length > SELECT_TRACK_CAP) {
      const note = document.createElement("option");
      note.disabled = true;
      note.textContent = `\u2026 ${(tracks.length - added).toLocaleString()} more (type track name directly)`;
      ogT.appendChild(note);
    }
    insertSel.appendChild(ogT);
  }

  /* Export PNG Snapshot */
  function exportPng() {
    const dpr = 2;
    const gutterW = 240;
    const plotW = getCanvasWidth();
    const totalW = gutterW + plotW;
    const pal = R.getThemePalette(state.theme);

    const rows = [
      { label: `${state.chrom} Ideogram`, h: 30, canvas: el.canvasIdeogram },
      { label: `${state.chrom}:${R.formatCoord(state.start)}-${R.formatCoord(state.end)}`, h: 28, canvas: el.canvasRuler },
    ];
    if (state.end - state.start <= 400) {
      rows.push({ label: "Reference DNA", h: 28, canvas: el.canvasSequence });
    }
    for (const t of state.tracks) {
      const c = document.getElementById(`canvas_${t.id}`);
      if (c) rows.push({ label: t.label, color: t.color, h: t.height, canvas: c });
    }

    const totalH = rows.reduce((a, r) => a + r.h, 0);
    const out = document.createElement("canvas");
    out.width = totalW * dpr;
    out.height = totalH * dpr;
    const ctx = out.getContext("2d");
    ctx.scale(dpr, dpr);
    ctx.fillStyle = pal.bg;
    ctx.fillRect(0, 0, totalW, totalH);

    let y = 0;
    ctx.font = "600 11.5px -apple-system, BlinkMacSystemFont, sans-serif";
    ctx.textBaseline = "middle";
    for (const r of rows) {
      ctx.fillStyle = pal.bgHeader;
      ctx.fillRect(0, y, gutterW, r.h);
      if (r.color) {
        ctx.fillStyle = r.color;
        ctx.fillRect(8, y + r.h / 2 - 5, 8, 10);
      }
      ctx.fillStyle = pal.text;
      const lbl = r.label.length > 30 ? r.label.slice(0, 29) + "\u2026" : r.label;
      ctx.fillText(lbl, r.color ? 22 : 10, y + r.h / 2);

      ctx.drawImage(r.canvas, 0, 0, r.canvas.width, r.canvas.height, gutterW, y, plotW, r.h);

      ctx.strokeStyle = pal.grid;
      ctx.beginPath();
      ctx.moveTo(0, y + r.h - 0.5);
      ctx.lineTo(totalW, y + r.h - 0.5);
      ctx.stroke();
      y += r.h;
    }

    const link = document.createElement("a");
    link.download = `misha_${state.chrom}_${state.start}_${state.end}.png`;
    link.href = out.toDataURL("image/png");
    link.click();
    setStatus(`Exported ${link.download}`);
  }

  /* ------------------------------------------------------------------
   * Sessions: Auto-save, Named Presets, Export / Import JSON
   * ------------------------------------------------------------------ */
  function sessionStorageKey() {
    return "mb_autosave_" + (state.meta?.db_path || state.meta?.genome || "default");
  }

  function presetsStorageKey() {
    return "mb_presets_" + (state.meta?.genome || "default");
  }

  function serializeSession() {
    return {
      version: 1,
      genome: state.meta?.genome || "",
      db_path: state.meta?.db_path || "",
      locus: { chrom: state.chrom, start: state.start, end: state.end },
      tracks: state.tracks.map((t) => ({ ...t })),
      vtracks: (state.meta?.vtracks || []).map((v) => ({ ...v })),
      customPssms: (state.meta?.pssms || [])
        .filter((p) => p.source === "custom")
        .map((p) => ({ id: p.id, name: p.name, prior: p.prior, matrix: p.matrix })),
    };
  }

  function scheduleAutoSave() {
    if (!state.sessionReady) return;
    if (state.saveTimer) clearTimeout(state.saveTimer);
    state.saveTimer = setTimeout(() => {
      try {
        localStorage.setItem(sessionStorageKey(), JSON.stringify(serializeSession()));
      } catch (_) {}
    }, 250);
    scheduleUrlStateSync();
  }

  function loadPresets() {
    try {
      const raw = localStorage.getItem(presetsStorageKey());
      return raw ? JSON.parse(raw) : [];
    } catch (_) {
      return [];
    }
  }

  function savePresets(presets) {
    try {
      localStorage.setItem(presetsStorageKey(), JSON.stringify(presets));
    } catch (_) {}
  }

  async function applySession(sess, { restoreLocus = true } = {}) {
    if (!sess || !Array.isArray(sess.tracks)) return false;
    state.sessionReady = false;

    // 1. Restore custom PSSMs on backend if missing
    const pssmIdRemap = {};
    for (const cp of sess.customPssms || []) {
      // Reuse only a custom motif with this id; a builtin/DB motif sharing the id is a
      // different matrix, so re-import (the backend then assigns a non-clashing id).
      if (state.pssmMap[cp.id]?.source === "custom") {
        pssmIdRemap[cp.id] = cp.id;
        continue;
      }
      if (!Array.isArray(cp.matrix) || cp.matrix.length < 3) continue;
      try {
        const text = "A\tC\tG\tT\n" + cp.matrix.map((r) => r.join("\t")).join("\n");
        const res = await apiJson("/api/pssms", {
          method: "POST",
          headers: { "Content-Type": "application/json" },
          body: JSON.stringify({ fmt: "matrix", content: text, name: cp.name, prior: cp.prior ?? 0.01 }),
        });
        state.meta.pssms = res.pssms;
        state.pssmMap = Object.fromEntries(res.pssms.map((p) => [p.id, p]));
        if (res.created?.[0]) pssmIdRemap[cp.id] = res.created[0].id;
      } catch (_) {}
    }

    // 2. Restore session virtual tracks on backend
    for (const vt of sess.vtracks || []) {
      try {
        const res = await apiJson("/api/vtracks", {
          method: "POST",
          headers: { "Content-Type": "application/json" },
          body: JSON.stringify({
            name: vt.name,
            src: vt.src ?? null,
            func: vt.func,
            sshift: vt.sshift || 0,
            eshift: vt.eshift || 0,
            kmer: vt.kmer ?? null,
            strand: vt.strand ?? null,
          }),
        });
        state.meta.vtracks = res.vtracks;
      } catch (_) {}
    }

    // 3. Restore tracks that are valid in the current DB
    const ivSet = new Set(state.meta?.intervals || []);
    const vtSet = new Set((state.meta?.vtracks || []).map((v) => v.name));
    const restored = [];
    for (const t of sess.tracks) {
      const copy = { ...t, id: genId(t.kind || "tr") };
      if (copy.kind === "track") {
        if (!state.trackMap[copy.track]) continue;
        const info = state.trackMap[copy.track];
        copy.label = copy.label || copy.track;
        copy.trackType = info.type;
        copy.nativeBin = info.bin_size ?? null;
        copy.binsize = copy.binsize ?? (info.type === "sparse" ? "1" : "auto");
        copy.func = copy.func || (info.type === "sparse" ? "sum" : "avg");
        copy.style = copy.style || (info.type === "sparse" ? "bar" : "area");
        copy.scaleMode = copy.scaleMode || "auto";
        copy.smoothWindow = Math.max(0, Math.min(500, Math.trunc(safeNum(copy.smoothWindow, 0))));
        copy.zscore = !!copy.zscore;
        copy.hlines = Array.isArray(copy.hlines) ? copy.hlines : [];
      } else if (copy.kind === "expr") {
        copy.label = copy.label || copy.expr;
        copy.binsize = copy.binsize ?? "auto";
        copy.func = "expr";
        copy.style = copy.style || "area";
        copy.scaleMode = copy.scaleMode || "auto";
        copy.smoothWindow = Math.max(0, Math.min(500, Math.trunc(safeNum(copy.smoothWindow, 0))));
        copy.zscore = !!copy.zscore;
        copy.hlines = Array.isArray(copy.hlines) ? copy.hlines : [];
      } else if (copy.kind === "heatmap") {
        const list = (Array.isArray(copy.tracks) ? copy.tracks : [])
          .map((n) => String(n || "").trim())
          .filter((n) => n && (state.trackMap[n] || vtSet.has(n)))
          .slice(0, MAX_HEATMAP_TRACKS);
        if (list.length === 0) continue;
        copy.tracks = list;
        copy.label = copy.label || `Heatmap (${list.length} tracks)`;
        copy.binsize = copy.binsize ?? "auto";
        copy.func = copy.func || "auto";
        copy.colormap = copy.colormap || (state.theme === "light" ? "whiteRed" : "viridis");
        copy.transform = copy.transform || "none";
        copy.scaleMode = copy.scaleMode || "p98";
        copy.showLabels = copy.showLabels ?? list.length <= 24;
      } else if (copy.kind === "interval") {
        if (!ivSet.has(copy.intervalName)) continue;
        copy.label = copy.label || copy.intervalName;
      } else if (copy.kind === "genes") {
        if (!state.meta?.has_genes) continue;
        copy.label = copy.label || "Gene Models";
      } else if (copy.kind === "pssm_hits" || copy.kind === "pwm") {
        const mapped = pssmIdRemap[copy.pssmId] || copy.pssmId;
        if (!state.pssmMap[mapped]) continue;
        copy.pssmId = mapped;
        const p = state.pssmMap[mapped];
        copy.label = copy.label || (copy.kind === "pwm" ? `${p.name} score` : `${p.name} hits`);
        if (copy.kind === "pwm") {
          copy.binsize = copy.binsize ?? "auto";
          copy.func = copy.func || "pwm.max";
          copy.style = copy.style || "area";
          copy.scaleMode = copy.scaleMode || "auto";
          copy.smoothWindow = Math.max(0, Math.min(500, Math.trunc(safeNum(copy.smoothWindow, 0))));
          copy.zscore = !!copy.zscore;
          copy.hlines = Array.isArray(copy.hlines) ? copy.hlines : [];
        }
      } else {
        continue;
      }
      // Coerce untrusted session fields cleanly
      copy.color = safeColor(copy.color || nextColor());
      const maxH = copy.kind === "heatmap" ? 640 : 420;
      copy.height = Math.max(36, Math.min(maxH, safeNum(copy.height, copy.kind === "heatmap" ? 160 : 80)));
      if (copy.yMin !== undefined) copy.yMin = safeNum(copy.yMin, 0);
      if (copy.yMax !== undefined) copy.yMax = safeNum(copy.yMax, 10);
      if (copy.sshift !== undefined) copy.sshift = Math.trunc(safeNum(copy.sshift, 0));
      if (copy.eshift !== undefined) copy.eshift = Math.trunc(safeNum(copy.eshift, 0));
      if (copy.prior !== undefined) copy.prior = safeNum(copy.prior, 0.01);
      if (copy.relThresh !== undefined) copy.relThresh = Math.max(0, Math.min(1, safeNum(copy.relThresh, 0.85)));
      restored.push(copy);
    }

    state.tracks = restored;
    state.data.signals = {};
    state.data.pssmHits = {};
    state.hitBoxes = {};

    if (restoreLocus && sess.locus && resolveChromName(sess.locus.chrom)) {
      const ch = resolveChromName(sess.locus.chrom);
      const c = clampRegion(ch, sess.locus.start, sess.locus.end);
      state.chrom = c.chrom;
      state.start = c.start;
      state.end = c.end;
      state.history = [{ ...c }];
      state.historyIdx = 0;
      fetchCytobands(c.chrom);
    }

    state.sessionReady = true;
    renderSidebar();
    renderTrackList();
    syncTopbar();
    scheduleUrlStateSync();
    scheduleFetch(0);
    return true;
  }

  function loadDefaultStarterTracks() {
    const meta = state.meta;
    state.tracks = [];
    if (meta.has_genes) {
      state.tracks.push({
        id: genId("genes"),
        kind: "genes",
        label: "Gene Models (RefSeq)",
        height: 82,
        collapseIsoforms: true,
        color: "#60a5fa",
      });
    }
    if ((meta.intervals || []).includes("cres")) {
      state.tracks.push({
        id: genId("iv"),
        kind: "interval",
        intervalName: "cres",
        label: "cres",
        height: 48,
        color: "#14b8a6",
      });
    }
    const denseSample = (meta.tracks || []).find((t) => t.type === "dense");
    const sparseSample = (meta.tracks || []).find((t) => t.type === "sparse");
    if (denseSample) addSignalTrack(denseSample.name, { binsize: "auto" });
    if (sparseSample) addSignalTrack(sparseSample.name, { binsize: "1" });
  }

  function renderSessionsPopover() {
    const pop = el.sessionsPopover;
    const presets = loadPresets();
    let html = `
      <div class="popover-title"><span>Sessions &amp; Configs</span><span class="gutter-sub">auto-saved</span></div>
      <button type="button" class="menu-item" id="sess-save-preset">+ Save current setup as preset...</button>
      <button type="button" class="menu-item" id="sess-import-yaml">Import misha.browser YAML...</button>
      <button type="button" class="menu-item" id="sess-export-yaml">Export misha.browser YAML</button>
      <div class="menu-sep"></div>
      <button type="button" class="menu-item" id="sess-export-json">Export session JSON</button>
      <button type="button" class="menu-item" id="sess-import-json">Import session JSON...</button>
      <button type="button" class="menu-item" id="sess-reset" style="color:var(--danger);">Reset to default tracks</button>`;

    if (presets.length > 0) {
      html += `<div class="menu-sep"></div><div class="vt-src-group">Saved Presets</div>`;
      presets.forEach((p, idx) => {
        html += `
          <div class="bookmark-row" data-pidx="${idx}">
            <div style="min-width:0;flex:1;">
              <div class="bookmark-name">${escapeHtml(p.name)}</div>
              <div class="bookmark-locus">${(p.session.tracks || []).length} tracks \u2022 ${(p.session.vtracks || []).length} vtracks</div>
            </div>
            <button class="tiny-btn close" data-del-preset="${idx}" title="Delete preset">&times;</button>
          </div>`;
      });
    }
    pop.innerHTML = html;

    pop.querySelector("#sess-save-preset").addEventListener("click", () => {
      const name = prompt("Preset name (e.g. HAND1 1bp + Motifs):");
      if (!name || !name.trim()) return;
      const list = loadPresets().filter((p) => p.name !== name.trim());
      list.unshift({ name: name.trim(), savedAt: Date.now(), session: serializeSession() });
      savePresets(list);
      renderSessionsPopover();
      setStatus(`Saved preset "${name.trim()}"`);
    });

    pop.querySelector("#sess-import-yaml").addEventListener("click", () => {
      pop.classList.add("hidden");
      el.yamlImportInput.value = "";
      el.yamlImportInput.click();
    });

    pop.querySelector("#sess-export-yaml").addEventListener("click", () => {
      pop.classList.add("hidden");
      exportMishaBrowserYaml({ copyOnly: false });
    });

    pop.querySelector("#sess-export-json").addEventListener("click", () => {
      pop.classList.add("hidden");
      const blob = new Blob([JSON.stringify(serializeSession(), null, 2)], { type: "application/json" });
      const link = document.createElement("a");
      link.download = `misha_session_${state.meta?.genome || "db"}.json`;
      link.href = URL.createObjectURL(blob);
      link.click();
      URL.revokeObjectURL(link.href);
      setStatus(`Exported ${link.download}`);
    });

    pop.querySelector("#sess-import-json").addEventListener("click", () => {
      pop.classList.add("hidden");
      el.sessionImportInput.value = "";
      el.sessionImportInput.click();
    });

    pop.querySelector("#sess-reset").addEventListener("click", () => {
      pop.classList.add("hidden");
      try {
        localStorage.removeItem(sessionStorageKey());
      } catch (_) {}
      loadDefaultStarterTracks();
      renderSidebar();
      renderTrackList();
      scheduleFetch(0);
      setStatus("Reset to default starter tracks");
    });

    pop.querySelectorAll(".bookmark-row[data-pidx]").forEach((row) => {
      row.addEventListener("click", async (e) => {
        if (e.target.closest("[data-del-preset]")) return;
        const p = presets[Number(row.dataset.pidx)];
        if (!p) return;
        pop.classList.add("hidden");
        await applySession(p.session, { restoreLocus: false });
        setStatus(`Loaded preset "${p.name}"`);
      });
    });

    pop.querySelectorAll("[data-del-preset]").forEach((btn) => {
      btn.addEventListener("click", (e) => {
        e.stopPropagation();
        const list = loadPresets();
        list.splice(Number(btn.dataset.delPreset), 1);
        savePresets(list);
        renderSessionsPopover();
      });
    });
  }

  /* ------------------------------------------------------------------
   * Peak / gscreen Navigator
   * ------------------------------------------------------------------ */
  function populateScreenTracks() {
    const sel = document.getElementById("scr-track-select");
    if (!sel) return;
    const prev = sel.value;
    const plotted = state.tracks.filter((t) => t.kind === "track").map((t) => t.track);
    const plottedSet = new Set(plotted);
    const vts = (state.meta?.vtracks || []).map((v) => v.name);
    const allTracks = state.meta?.tracks || [];
    const others = [];
    for (let i = 0; i < allTracks.length && others.length < SELECT_TRACK_CAP; i++) {
      const n = allTracks[i].name;
      if (!plottedSet.has(n)) others.push(n);
    }

    sel.innerHTML = "";
    const addGroup = (label, names, truncatedCount = 0) => {
      if (!names.length) return;
      const og = document.createElement("optgroup");
      og.label = label;
      for (const n of names) {
        const o = document.createElement("option");
        o.value = n;
        o.textContent = n;
        og.appendChild(o);
      }
      if (truncatedCount > 0) {
        const o = document.createElement("option");
        o.disabled = true;
        o.textContent = `\u2026 ${truncatedCount.toLocaleString()} more tracks (plot or type directly)`;
        og.appendChild(o);
      }
      sel.appendChild(og);
    };
    addGroup("Currently Plotted", plotted);
    addGroup("Virtual Tracks", vts);
    const remaining = Math.max(0, allTracks.length - plotted.length - others.length);
    addGroup(
      remaining > 0 ? `DB Tracks (first ${SELECT_TRACK_CAP})` : "DB Tracks",
      others,
      remaining
    );
    if (prev && [...sel.options].some((o) => o.value === prev)) sel.value = prev;
  }

  function setPeakQueue(regions, metaText = "") {
    state.peaks = regions;
    state.peakIdx = regions.length > 0 ? 0 : -1;
    el.countPeaks.textContent = regions.length;
    document.getElementById("peak-queue-meta").textContent =
      metaText || (regions.length ? `${regions.length} regions` : "No regions loaded");
    renderPeakList();
    updatePeakNavPill();
    if (regions.length > 0) jumpToPeak(0);
  }

  function updatePeakNavPill() {
    if (state.peaks.length === 0) {
      el.peakNavPill.classList.add("hidden");
      return;
    }
    el.peakNavPill.classList.remove("hidden");
    el.peakNavLabel.textContent = `${state.peakIdx + 1} / ${state.peaks.length}`;
  }

  function renderPeakList() {
    el.peakList.innerHTML = "";
    if (state.peaks.length === 0) return;
    state.peaks.forEach((r, idx) => {
      const item = document.createElement("div");
      item.className = "peak-item" + (idx === state.peakIdx ? " active" : "");
      item.dataset.pidx = idx;
      const w = r.end - r.start;
      const meta = [
        r.name || null,
        r.score != null ? `max=${R.formatVal(r.score)}` : null,
        R.formatBp(w),
      ]
        .filter(Boolean)
        .join(" \u2022 ");
      item.innerHTML = `
        <div style="min-width:0;flex:1;">
          <div class="peak-item-coord">${idx + 1}. ${escapeHtml(r.chrom)}:${R.formatCoord(r.start)}-${R.formatCoord(r.end)}</div>
          <div class="peak-item-meta">${escapeHtml(meta)}</div>
        </div>`;
      item.addEventListener("click", () => jumpToPeak(idx));
      el.peakList.appendChild(item);
    });
  }

  function jumpToPeak(idx) {
    if (idx < 0 || idx >= state.peaks.length) return;
    state.peakIdx = idx;
    const r = state.peaks[idx];
    const pad = parseInt(document.getElementById("peak-pad").value, 10) || 2000;
    navigateTo(r.chrom, r.start - pad, r.end + pad);
    updatePeakNavPill();
    el.peakList.querySelectorAll(".peak-item").forEach((node) => {
      const isAct = Number(node.dataset.pidx) === idx;
      node.classList.toggle("active", isAct);
      if (isAct) node.scrollIntoView({ block: "nearest" });
    });
  }

  function stepPeak(delta) {
    if (state.peaks.length === 0) return;
    const next = (state.peakIdx + delta + state.peaks.length) % state.peaks.length;
    jumpToPeak(next);
  }

  function parseBedOrLociText(text) {
    const regions = [];
    for (const rawLine of text.split(/\r?\n/)) {
      const line = rawLine.trim();
      if (!line || line.startsWith("#") || line.startsWith("track ") || line.startsWith("browser ")) continue;
      // Try chr:start-end format first
      const m = line.match(/^([A-Za-z0-9_.-]+):([\d,]+)[-–]([\d,]+)(?:\s+(.+))?$/);
      let chrom, s, e, name = null, score = null;
      if (m) {
        chrom = m[1];
        s = parseInt(m[2].replace(/,/g, ""), 10);
        e = parseInt(m[3].replace(/,/g, ""), 10);
        if (m[4]) name = m[4].trim();
      } else {
        const toks = line.split(/[\t,\s]+/);
        if (toks.length < 3) continue;
        chrom = toks[0];
        s = parseInt(toks[1].replace(/,/g, ""), 10);
        e = parseInt(toks[2].replace(/,/g, ""), 10);
        if (toks[3] && Number.isNaN(Number(toks[3]))) name = toks[3];
        const scTok = toks[4] ?? (toks[3] && !Number.isNaN(Number(toks[3])) ? toks[3] : null);
        if (scTok !== null && Number.isFinite(Number(scTok))) score = Number(scTok);
      }
      if (!Number.isFinite(s) || !Number.isFinite(e)) continue;
      chrom = resolveChromName(chrom);
      if (!chrom) continue;
      if (e < s) [s, e] = [e, s];
      if (e === s) e = s + 1;
      regions.push({ chrom, start: s, end: e, name, score });
    }
    return regions;
  }

  /* ------------------------------------------------------------------
   * Copy FASTA & Copy pymisha Python Snippet
   * ------------------------------------------------------------------ */
  async function copyTextToClipboard(text, okMsg) {
    try {
      await navigator.clipboard.writeText(text);
      setStatus(okMsg);
    } catch (_) {
      const ta = document.createElement("textarea");
      ta.value = text;
      document.body.appendChild(ta);
      ta.select();
      document.execCommand("copy");
      document.body.removeChild(ta);
      setStatus(okMsg);
    }
  }

  async function copyFasta() {
    const span = state.end - state.start;
    if (span > 50000) {
      setStatus("Zoom in to \u2264 50 kb to copy DNA FASTA");
      return;
    }
    setStatus("Extracting DNA FASTA...");
    try {
      const res = await apiJson(
        `/api/sequence?chrom=${encodeURIComponent(state.chrom)}&start=${state.start}&end=${state.end}`
      );
      if (!res.sequence) {
        setStatus("No sequence returned for this window");
        return;
      }
      const wrapped = res.sequence.match(/.{1,80}/g)?.join("\n") || res.sequence;
      const fasta = `>${state.meta?.genome || "genome"}|${res.chrom}:${res.start}-${res.end}\n${wrapped}\n`;
      await copyTextToClipboard(fasta, `Copied ${res.sequence.length} bp FASTA to clipboard`);
    } catch (err) {
      setStatus(`FASTA error: ${err.message}`);
    }
  }

  async function exportMishaBrowserYaml({ copyOnly = false } = {}) {
    setStatus("Generating misha.browser YAML...");
    try {
      const res = await apiJson("/api/config/export-yaml", {
        method: "POST",
        headers: { "Content-Type": "application/json" },
        body: JSON.stringify({ session: serializeSession() }),
      });
      if (copyOnly) {
        await copyTextToClipboard(res.yaml, "Copied misha.browser YAML config to clipboard");
      } else {
        const blob = new Blob([res.yaml], { type: "text/yaml;charset=utf-8" });
        const link = document.createElement("a");
        link.download = res.filename || `misha_browser_${state.meta?.genome || "view"}.yaml`;
        link.href = URL.createObjectURL(blob);
        link.click();
        URL.revokeObjectURL(link.href);
        setStatus(`Exported ${link.download}`);
      }
    } catch (err) {
      setStatus(`YAML export error: ${err.message}`);
    }
  }

  async function importMishaBrowserYamlText(yamlText, sourceLabel = "YAML") {
    setStatus(`Importing ${sourceLabel}...`);
    try {
      const res = await apiJson("/api/config/import-yaml", {
        method: "POST",
        headers: { "Content-Type": "application/json" },
        body: JSON.stringify({ yaml: yamlText }),
      });
      const sess = res.session;
      await applySession(sess, { restoreLocus: !!sess?.locus });
      const warns = res.warnings || [];
      const nTr = state.tracks.length;
      if (warns.length > 0) {
        console.warn("misha.browser YAML import warnings:", warns);
        setStatus(`Imported ${nTr} track(s) from ${sourceLabel} (${warns.length} note${warns.length === 1 ? "" : "s"}: ${warns[0]})`);
      } else {
        setStatus(`Imported ${nTr} track(s) from ${sourceLabel}`);
      }
    } catch (err) {
      setStatus(`YAML import failed: ${err.message}`);
    }
  }

  function buildPymishaSnippet() {
    const lines = [
      "import numpy as np",
      "import pymisha as pm",
      "",
      `pm.gsetroot(${JSON.stringify(state.meta?.db_path || "db")})`,
      `vp = pm.gintervals(${JSON.stringify(state.chrom)}, ${state.start}, ${state.end})`,
      "",
    ];

    // Emit any session virtual tracks
    for (const vt of state.meta?.vtracks || []) {
      const args = [JSON.stringify(vt.name)];
      if (vt.kmer) {
        args.push("src=None", `func=${JSON.stringify(vt.func)}`, `kmer=${JSON.stringify(vt.kmer)}`);
        if (vt.strand != null && vt.strand !== 0) args.push(`strand=${vt.strand}`);
      } else {
        args.push(`src=${JSON.stringify(vt.src)}`, `func=${JSON.stringify(vt.func)}`);
      }
      if (vt.sshift) args.push(`sshift=${vt.sshift}`);
      if (vt.eshift) args.push(`eshift=${vt.eshift}`);
      lines.push(`pm.gvtrack_create(${args.join(", ")})`);
    }
    if ((state.meta?.vtracks || []).length) lines.push("");

    // Emit unified gextract grouped by effective bin size (Rule 2 / A10)
    const sigTracks = state.tracks.filter((t) => t.kind === "track" || t.kind === "expr" || t.kind === "heatmap");
    const groups = new Map();
    let vtIdx = 0;
    for (const t of sigTracks) {
      const td = state.data.signals[t.id];
      const effBin = td?.effective_binsize || (typeof t.binsize === "number" ? t.binsize : 20);
      if (t.kind === "heatmap") {
        if (!groups.has(effBin)) groups.set(effBin, []);
        for (const rname of t.tracks || []) {
          const col = sanitizeIdent(rname.split(".").pop() || `hm_${vtIdx++}`);
          let expr = rname;
          if (t.sshift || t.eshift || (t.func && t.func !== "auto" && t.func !== "avg")) {
            const vname = `vt_${col}_${vtIdx++}`;
            const vargs = [JSON.stringify(vname), `src=${JSON.stringify(rname)}`, `func=${JSON.stringify(t.func === "auto" ? "avg" : t.func)}`];
            if (t.sshift) vargs.push(`sshift=${t.sshift}`);
            if (t.eshift) vargs.push(`eshift=${t.eshift}`);
            lines.push(`pm.gvtrack_create(${vargs.join(", ")})`);
            expr = vname;
          }
          if (t.nanAsZero) expr = `np.nan_to_num((${expr}), nan=0.0)`;
          groups.get(effBin).push({ expr, col });
        }
        continue;
      }
      let expr = t.kind === "expr" ? t.expr : t.track;
      const col = sanitizeIdent(t.label.split(".").pop() || `t_${vtIdx}`);
      if (t.kind === "track" && (t.sshift || t.eshift || (t.func && t.func !== "avg"))) {
        const vname = `vt_${col}_${vtIdx++}`;
        const vargs = [JSON.stringify(vname), `src=${JSON.stringify(t.track)}`, `func=${JSON.stringify(t.func)}`];
        if (t.sshift) vargs.push(`sshift=${t.sshift}`);
        if (t.eshift) vargs.push(`eshift=${t.eshift}`);
        lines.push(`pm.gvtrack_create(${vargs.join(", ")})`);
        expr = vname;
      }
      if (t.nanAsZero) expr = `np.nan_to_num((${expr}), nan=0.0)`;
      if (!groups.has(effBin)) groups.set(effBin, []);
      groups.get(effBin).push({ expr, col });
    }

    let gIdx = 0;
    for (const [bin, items] of groups.entries()) {
      const varName = groups.size === 1 ? "df" : `df_${bin}bp`;
      const exprs = items.map((x) => JSON.stringify(x.expr)).join(", ");
      const cols = items.map((x) => JSON.stringify(x.col)).join(", ");
      lines.push(`${varName} = pm.gextract([${exprs}], intervals=vp, iterator=${bin}, colnames=[${cols}])`);
      gIdx++;
    }

    if (state.end - state.start <= 5000) {
      lines.push("", "seq = pm.gseq_extract(vp)[0]");
    }
    return lines.join("\n") + "\n";
  }

  /* Bind Global Events */
  function bindEvents() {
    el.btnToggleSidebar.addEventListener("click", () => {
      el.sidebar.classList.toggle("collapsed");
      setTimeout(redrawAll, 160);
    });

    el.btnReloadDb.addEventListener("click", async () => {
      setStatus("Reloading Misha DB...");
      try {
        state.meta = await apiJson("/api/reload", { method: "POST" });
        state.trackMap = Object.fromEntries((state.meta.tracks || []).map((t) => [t.name, t]));
        state.pssmMap = Object.fromEntries((state.meta.pssms || []).map((p) => [p.id, p]));
        state.fullTrackTree = null;
        renderSidebar();
        scheduleFetch(0);
        setStatus("Reloaded Misha DB catalog");
      } catch (err) {
        setStatus(`Reload failed: ${err.message}`);
      }
    });

    el.chromSelect.addEventListener("change", () => {
      const ch = el.chromSelect.value;
      const span = Math.min(state.end - state.start, state.chromSizes[ch] || 100000);
      const mid = Math.min(Math.floor((state.chromSizes[ch] || 100000) / 4), 3600000);
      navigateTo(ch, Math.max(0, mid), Math.min(state.chromSizes[ch], mid + span));
    });

    el.btnBack.addEventListener("click", () => {
      if (state.historyIdx > 0) {
        state.historyIdx--;
        const h = state.history[state.historyIdx];
        navigateTo(h.chrom, h.start, h.end, { pushHistory: false, immediate: true });
      }
    });

    el.btnForward.addEventListener("click", () => {
      if (state.historyIdx < state.history.length - 1) {
        state.historyIdx++;
        const h = state.history[state.historyIdx];
        navigateTo(h.chrom, h.start, h.end, { pushHistory: false, immediate: true });
      }
    });

    el.btnZoomOut.addEventListener("click", () => {
      const span = state.end - state.start;
      const mid = Math.floor((state.start + state.end) / 2);
      navigateTo(state.chrom, mid - span, mid + span);
    });

    el.btnZoomIn.addEventListener("click", () => {
      const span = state.end - state.start;
      const mid = Math.floor((state.start + state.end) / 2);
      const half = Math.max(10, Math.floor(span / 4));
      navigateTo(state.chrom, mid - half, mid + half);
    });

    el.btnWholeChrom.addEventListener("click", () => {
      navigateTo(state.chrom, 0, state.chromSizes[state.chrom] || 1000000);
    });

    // Locus / Gene search
    el.locusInput.addEventListener("input", () => {
      clearTimeout(searchTimer);
      const val = el.locusInput.value;
      searchTimer = setTimeout(() => runSearch(val, false), 140);
    });

    el.locusInput.addEventListener("keydown", (e) => {
      if (e.key === "ArrowDown" && searchItems.length > 0) {
        e.preventDefault();
        searchActiveIdx = (searchActiveIdx + 1) % searchItems.length;
        renderSearchDropdown();
      } else if (e.key === "ArrowUp" && searchItems.length > 0) {
        e.preventDefault();
        searchActiveIdx = (searchActiveIdx - 1 + searchItems.length) % searchItems.length;
        renderSearchDropdown();
      } else if (e.key === "Enter") {
        e.preventDefault();
        if (searchItems.length > 0 && searchActiveIdx >= 0) {
          const it = searchItems[searchActiveIdx];
          hideSearchDropdown();
          navigateTo(it.chrom, it.start, it.end);
        } else {
          runSearch(el.locusInput.value, true);
        }
      } else if (e.key === "Escape") {
        hideSearchDropdown();
      }
    });

    el.locusInput.addEventListener("blur", () => {
      setTimeout(hideSearchDropdown, 150);
    });

    el.btnGo.addEventListener("click", () => runSearch(el.locusInput.value, true));

    // Bookmarks
    el.btnBookmarkStar.addEventListener("click", () => {
      const key = currentLocusKey();
      const idx = state.bookmarks.findIndex((b) => `${b.chrom}:${b.start}-${b.end}` === key);
      if (idx >= 0) {
        state.bookmarks.splice(idx, 1);
        saveBookmarks();
        setStatus("Removed bookmark");
      } else {
        const name = prompt("Bookmark name:", key);
        if (!name) return;
        state.bookmarks.unshift({ name: name.trim(), chrom: state.chrom, start: state.start, end: state.end });
        saveBookmarks();
        setStatus(`Saved bookmark "${name.trim()}"`);
      }
      if (!el.bookmarksPopover.classList.contains("hidden")) renderBookmarksPopover();
    });

    el.btnBookmarksMenu.addEventListener("click", (e) => {
      e.stopPropagation();
      renderBookmarksPopover();
      el.bookmarksPopover.classList.toggle("hidden");
    });

    // Theme, Sessions & Export/Copy Menus
    el.btnTheme.addEventListener("click", () => applyTheme(state.theme === "dark" ? "light" : "dark"));

    el.btnSessionsMenu.addEventListener("click", (e) => {
      e.stopPropagation();
      el.copyPopover.classList.add("hidden");
      el.bookmarksPopover.classList.add("hidden");
      renderSessionsPopover();
      el.sessionsPopover.classList.toggle("hidden");
    });

    el.sessionImportInput.addEventListener("change", (e) => {
      const file = e.target.files?.[0];
      if (!file) return;
      const reader = new FileReader();
      reader.onload = async () => {
        try {
          const obj = JSON.parse(String(reader.result || "{}"));
          await applySession(obj, { restoreLocus: true });
          setStatus(`Imported session from ${file.name}`);
        } catch (err) {
          setStatus(`Invalid session JSON: ${err.message}`);
        }
      };
      reader.readAsText(file);
    });

    el.yamlImportInput.addEventListener("change", (e) => {
      const file = e.target.files?.[0];
      if (!file) return;
      const reader = new FileReader();
      reader.onload = async () => {
        await importMishaBrowserYamlText(String(reader.result || ""), file.name);
      };
      reader.readAsText(file);
    });

    el.btnShareLink.addEventListener("click", () => copyShareableLink());

    el.btnCopyMenu.addEventListener("click", (e) => {
      e.stopPropagation();
      el.sessionsPopover.classList.add("hidden");
      el.bookmarksPopover.classList.add("hidden");
      el.copyPopover.classList.toggle("hidden");
    });

    document.getElementById("act-copy-link").addEventListener("click", () => {
      el.copyPopover.classList.add("hidden");
      copyShareableLink();
    });
    document.getElementById("act-copy-locus").addEventListener("click", () => {
      el.copyPopover.classList.add("hidden");
      copyTextToClipboard(
        `${state.chrom}:${R.formatCoord(state.start)}-${R.formatCoord(state.end)}`,
        "Copied locus coordinates"
      );
    });
    document.getElementById("act-copy-fasta").addEventListener("click", () => {
      el.copyPopover.classList.add("hidden");
      copyFasta();
    });
    document.getElementById("act-copy-code").addEventListener("click", () => {
      el.copyPopover.classList.add("hidden");
      copyTextToClipboard(buildPymishaSnippet(), "Copied pymisha Python snippet to clipboard");
    });
    document.getElementById("act-export-yaml").addEventListener("click", () => {
      el.copyPopover.classList.add("hidden");
      exportMishaBrowserYaml({ copyOnly: false });
    });
    document.getElementById("act-copy-yaml").addEventListener("click", () => {
      el.copyPopover.classList.add("hidden");
      exportMishaBrowserYaml({ copyOnly: true });
    });
    document.getElementById("act-export-png").addEventListener("click", () => {
      el.copyPopover.classList.add("hidden");
      exportPng();
    });

    // Peak / gscreen Navigator events
    el.btnPeakPrev.addEventListener("click", () => stepPeak(-1));
    el.btnPeakNext.addEventListener("click", () => stepPeak(1));
    document.getElementById("btn-clear-peaks").addEventListener("click", () => {
      const errEl = document.getElementById("peak-error");
      errEl.classList.add("hidden");
      errEl.classList.remove("is-note");
      setPeakQueue([], "No regions loaded");
    });

    document.querySelectorAll(".psub").forEach((btn) => {
      btn.addEventListener("click", () => {
        document.querySelectorAll(".psub").forEach((b) => b.classList.toggle("active", b === btn));
        document.querySelectorAll(".peak-subpanel").forEach((p) => {
          p.classList.toggle("active", p.id === `ppanel-${btn.dataset.psub}`);
        });
      });
    });

    document.getElementById("btn-scr-fill").addEventListener("click", async () => {
      const tr = document.getElementById("scr-track-select").value;
      const pct = parseFloat(document.getElementById("scr-pct").value) || 0.999;
      const scope = document.getElementById("scr-scope").value;
      const errEl = document.getElementById("peak-error");
      errEl.classList.add("hidden");
      if (!tr) return;
      setStatus(`Computing ${pct * 100}% quantile for ${tr}...`);
      try {
        const res = await apiJson("/api/quantile", {
          method: "POST",
          headers: { "Content-Type": "application/json" },
          body: JSON.stringify({
            expr: tr,
            percentile: pct,
            chrom: scope === "chrom" ? state.chrom : null,
          }),
        });
        if (res.value == null) throw new Error("Quantile returned NaN (no covered positions)");
        document.getElementById("scr-expr").value = `${tr} > ${Number(res.value.toPrecision(4))}`;
        setStatus(`Threshold filled: ${tr} > ${R.formatVal(res.value)}`);
      } catch (err) {
        errEl.textContent = err.message;
        errEl.classList.remove("hidden");
      }
    });

    document.getElementById("btn-run-screen").addEventListener("click", async () => {
      const expr = document.getElementById("scr-expr").value.trim();
      const scope = document.getElementById("scr-scope").value;
      const iterator = parseInt(document.getElementById("scr-iter").value, 10) || 20;
      const rankTrack = document.getElementById("scr-track-select").value || null;
      const errEl = document.getElementById("peak-error");
      errEl.classList.add("hidden");
      errEl.classList.remove("is-note");
      if (!expr) {
        errEl.textContent = "Enter a gscreen expression (or click Fill above).";
        errEl.classList.remove("hidden");
        return;
      }
      setStatus(`Running gscreen: ${expr}...`);
      try {
        const res = await apiJson("/api/screen", {
          method: "POST",
          headers: { "Content-Type": "application/json" },
          body: JSON.stringify({
            expr,
            chrom: scope === "chrom" ? state.chrom : null,
            iterator,
            max_regions: 500,
            rank_track: rankTrack,
          }),
        });
        const shown = res.ranked ? `Top ${res.regions.length}` : `First ${res.regions.length}`;
        const label = res.truncated
          ? `${shown} of ${res.total.toLocaleString()} hits`
          : `${res.total} hits`;
        setPeakQueue(res.regions, label);
        if (res.rank_note) {
          errEl.textContent = res.rank_note;
          errEl.classList.add("is-note");
          errEl.classList.remove("hidden");
        }
        setStatus(`gscreen found ${res.total} regions${res.rank_note ? " (see note)" : ""}`);
      } catch (err) {
        errEl.textContent = err.message;
        errEl.classList.remove("is-note");
        errEl.classList.remove("hidden");
      }
    });

    document.getElementById("bed-file-input").addEventListener("change", (e) => {
      const file = e.target.files?.[0];
      if (!file) return;
      const reader = new FileReader();
      reader.onload = () => {
        document.getElementById("bed-paste-input").value = String(reader.result || "");
        document.getElementById("btn-load-bed").click();
      };
      reader.readAsText(file);
    });

    document.getElementById("btn-load-bed").addEventListener("click", () => {
      const text = document.getElementById("bed-paste-input").value;
      const errEl = document.getElementById("peak-error");
      errEl.classList.add("hidden");
      const regions = parseBedOrLociText(text);
      if (regions.length === 0) {
        errEl.textContent = "No valid genomic regions parsed. Use chr:start-end or tab-separated BED.";
        errEl.classList.remove("hidden");
        return;
      }
      setPeakQueue(regions, `${regions.length} loaded regions`);
      setStatus(`Loaded ${regions.length} regions into peak queue`);
    });

    // Sidebar tabs & debounced search (keeps 160k-track DBs responsive while typing)
    document.querySelectorAll(".stab").forEach((btn) => {
      btn.addEventListener("click", () => {
        document.querySelectorAll(".stab").forEach((b) => b.classList.toggle("active", b === btn));
        document.querySelectorAll(".sidebar-panel").forEach((p) => {
          p.classList.toggle("active", p.id === `panel-${btn.dataset.tab}`);
        });
      });
    });
    el.sidebarSearch.addEventListener("input", () => {
      if (state.sidebarSearchTimer) clearTimeout(state.sidebarSearchTimer);
      state.sidebarSearchTimer = setTimeout(renderSidebar, 160);
    });

    // Modal controls
    el.btnOpenPssm.addEventListener("click", () => openModal("pssm"));
    el.btnOpenExpr.addEventListener("click", () => openModal("expr"));
    el.btnNewHeatmapSidebar.addEventListener("click", () => openHeatmapModal(null));
    el.btnNewVtrackSidebar.addEventListener("click", () => openModal("vtrack"));
    el.btnNewPssmSidebar.addEventListener("click", () => openModal("pssm"));
    el.btnCloseModal.addEventListener("click", closeModal);
    document.getElementById("btn-cancel-expr").addEventListener("click", closeModal);
    document.getElementById("btn-cancel-vt").addEventListener("click", closeModal);
    document.getElementById("btn-cancel-pssm").addEventListener("click", closeModal);
    document.getElementById("btn-cancel-hm").addEventListener("click", closeModal);
    el.exprModal.querySelectorAll(".mtab").forEach((b) => {
      b.addEventListener("click", () => {
        switchModalTab(b.dataset.mtab);
        if (b.dataset.mtab === "vtrack") setVtMode(vtBuilder.mode);
        if (b.dataset.mtab === "pssm") setTimeout(updatePssmLogoPreview, 20);
        if (b.dataset.mtab === "heatmap") renderHeatmapPicker();
      });
    });

    // Heatmap modal events
    let hmFilterTimer = null;
    document.getElementById("hm-filter").addEventListener("input", () => {
      if (hmFilterTimer) clearTimeout(hmFilterTimer);
      hmFilterTimer = setTimeout(renderHeatmapPicker, 120);
    });
    document.getElementById("btn-hm-add-matched").addEventListener("click", () => {
      const q = document.getElementById("hm-filter").value || "";
      const matched = matchHeatmapFilter(getHeatmapCandidateNames(), q).sort(naturalTrackCompare);
      const selSet = new Set(state.hmSelectedTracks);
      for (const n of matched) {
        if (state.hmSelectedTracks.length >= MAX_HEATMAP_TRACKS) break;
        if (!selSet.has(n)) {
          selSet.add(n);
          state.hmSelectedTracks.push(n);
        }
      }
      renderHeatmapPicker();
    });
    document.getElementById("btn-hm-clear").addEventListener("click", () => {
      state.hmSelectedTracks = [];
      renderHeatmapPicker();
    });
    document.getElementById("btn-save-hm").addEventListener("click", () => {
      const errEl = document.getElementById("hm-error");
      errEl.classList.add("hidden");
      if (state.hmSelectedTracks.length === 0) {
        errEl.textContent = "Select at least one track for the heatmap.";
        errEl.classList.remove("hidden");
        return;
      }
      const label =
        document.getElementById("hm-label").value.trim() ||
        `Heatmap (${state.hmSelectedTracks.length} tracks)`;
      const colormap = document.getElementById("hm-colormap").value;
      const transform = document.getElementById("hm-transform").value;
      const scaleMode = document.getElementById("hm-scale").value;
      const bsVal = document.getElementById("hm-binsize").value;
      const binsize = bsVal === "auto" ? "auto" : parseInt(bsVal, 10);
      const func = document.getElementById("hm-func").value;

      const existing = state.hmEditTrackId
        ? state.tracks.find((t) => t.id === state.hmEditTrackId && t.kind === "heatmap")
        : null;
      if (existing) {
        existing.tracks = [...state.hmSelectedTracks];
        existing.label = label;
        existing.description = `${existing.tracks.length} tracks stacked as heatmap`;
        existing.colormap = colormap;
        existing.transform = transform;
        existing.scaleMode = scaleMode;
        existing.binsize = binsize;
        existing.func = func;
        renderTrackList();
        scheduleFetch(0);
        setStatus(`Updated heatmap "${label}" (${existing.tracks.length} tracks)`);
      } else {
        addHeatmapTrack(state.hmSelectedTracks, {
          label,
          colormap,
          transform,
          scaleMode,
          binsize,
          func,
        });
        setStatus(`Added heatmap "${label}" (${state.hmSelectedTracks.length} tracks)`);
      }
      state.hmEditTrackId = null;
      closeModal();
    });

    // Redesigned Virtual Track Builder events
    document.querySelectorAll(".vt-mode-btn").forEach((b) => {
      b.addEventListener("click", () => setVtMode(b.dataset.vmode));
    });
    document.getElementById("vt-src-search").addEventListener("input", renderVtSourceList);
    document.getElementById("vt-func").addEventListener("change", () => {
      autoSuggestVtName();
      updateVtCodePreview();
    });
    document.getElementById("vt-name").addEventListener("input", () => {
      vtBuilder.nameTouched = document.getElementById("vt-name").value.trim().length > 0;
      updateVtCodePreview();
    });
    document.getElementById("vt-sshift").addEventListener("input", () => {
      autoSuggestVtName();
      updateVtCodePreview();
    });
    document.getElementById("vt-eshift").addEventListener("input", () => {
      autoSuggestVtName();
      updateVtCodePreview();
    });
    document.getElementById("vt-kmer").addEventListener("input", () => {
      autoSuggestVtName();
      updateVtCodePreview();
    });
    document.getElementById("vt-strand").addEventListener("change", updateVtCodePreview);
    document.querySelectorAll(".vt-win-chip").forEach((chip) => {
      chip.addEventListener("click", () => {
        const w = parseInt(chip.dataset.w, 10) || 0;
        document.getElementById("vt-sshift").value = -w;
        document.getElementById("vt-eshift").value = w;
        autoSuggestVtName();
        updateVtCodePreview();
      });
    });
    document.querySelectorAll(".vt-kmer-chip").forEach((chip) => {
      chip.addEventListener("click", () => {
        document.getElementById("vt-kmer").value = chip.dataset.kmer;
        document.getElementById("vt-strand").value = chip.dataset.strand;
        autoSuggestVtName();
        updateVtCodePreview();
      });
    });

    // PSSM modal live logo & file upload
    document.getElementById("pssm-content").addEventListener("input", updatePssmLogoPreview);
    document.getElementById("pssm-fmt").addEventListener("change", updatePssmLogoPreview);
    document.getElementById("pssm-thresh").addEventListener("input", (e) => {
      document.getElementById("pssm-thresh-label").textContent = `${e.target.value}%`;
    });
    document.getElementById("pssm-file-input").addEventListener("change", (e) => {
      const file = e.target.files?.[0];
      if (!file) return;
      const reader = new FileReader();
      reader.onload = () => {
        document.getElementById("pssm-content").value = String(reader.result || "");
        const ext = file.name.split(".").pop().toLowerCase();
        const fmtMap = { jaspar: "jaspar", pfm: "jaspar", meme: "meme", motif: "homer", homer: "homer", tsv: "matrix", csv: "matrix" };
        document.getElementById("pssm-fmt").value = fmtMap[ext] || "auto";
        if (!document.getElementById("pssm-name").value.trim()) {
          document.getElementById("pssm-name").value = file.name.replace(/\.[^.]+$/, "");
        }
        updatePssmLogoPreview();
      };
      reader.readAsText(file);
    });

    document.getElementById("btn-save-pssm").addEventListener("click", async () => {
      const fmt = document.getElementById("pssm-fmt").value;
      const content = document.getElementById("pssm-content").value.trim();
      const name = document.getElementById("pssm-name").value.trim() || null;
      const prior = parseFloat(document.getElementById("pssm-prior").value) || 0.01;
      const relThresh = (parseInt(document.getElementById("pssm-thresh").value, 10) || 85) / 100;
      const viewMode = document.getElementById("pssm-view-mode").value;
      const errEl = document.getElementById("pssm-error");
      errEl.classList.add("hidden");

      try {
        const res = await apiJson("/api/pssms", {
          method: "POST",
          headers: { "Content-Type": "application/json" },
          body: JSON.stringify({ fmt, content, name, prior }),
        });
        state.meta.pssms = res.pssms;
        state.pssmMap = Object.fromEntries(res.pssms.map((x) => [x.id, x]));
        renderPssmSidebar();
        for (const m of (res.created || []).slice(0, 4)) {
          if (viewMode === "hits" || viewMode === "both") {
            addPssmHitsTrack(m.id, { relThresh, prior });
          }
          if (viewMode === "score" || viewMode === "both") {
            addPssmScoreTrack(m.id, { relThresh, prior });
          }
        }
        closeModal();
        setStatus(`Added ${res.created.length} PSSM motif(s)`);
      } catch (err) {
        errEl.textContent = err.message;
        errEl.classList.remove("hidden");
      }
    });

    document.getElementById("btn-expr-insert").addEventListener("click", () => {
      const sel = document.getElementById("expr-insert-select");
      const ta = document.getElementById("expr-formula");
      const pos = ta.selectionStart ?? ta.value.length;
      const ins = sel.value;
      ta.value = ta.value.slice(0, pos) + ins + ta.value.slice(ta.selectionEnd ?? pos);
      ta.focus();
      ta.selectionStart = ta.selectionEnd = pos + ins.length;
    });

    document.querySelectorAll("#mpanel-expr .chip").forEach((chip) => {
      chip.addEventListener("click", () => {
        const activeTracks = state.tracks.filter((t) => t.kind === "track").map((t) => t.track);
        const allNames = (state.meta?.tracks || []).map((t) => t.name);
        const t1 = activeTracks[0] || allNames[0] || "track1";
        const t2 = activeTracks[1] || allNames[1] || "track2";
        const ta = document.getElementById("expr-formula");
        const lbl = document.getElementById("expr-label");
        const tpl = chip.dataset.tpl;
        if (tpl === "log2") {
          ta.value = `np.log2(${t1} + 1)`;
          lbl.value = `log2(${t1.split(".").pop()} + 1)`;
        } else if (tpl === "lfc") {
          ta.value = `np.log2(${t1} + 1) - np.log2(${t2} + 1)`;
          lbl.value = `LFC ${t1.split(".").pop()} vs ${t2.split(".").pop()}`;
        } else if (tpl === "diff") {
          ta.value = `${t1} - ${t2}`;
          lbl.value = `${t1.split(".").pop()} - ${t2.split(".").pop()}`;
        } else if (tpl === "mean") {
          ta.value = `np.where(np.isnan(${t1}), ${t2}, np.where(np.isnan(${t2}), ${t1}, (${t1} + ${t2}) / 2))`;
          lbl.value = `Mean(${t1.split(".").pop()}, ${t2.split(".").pop()})`;
        } else if (tpl === "fill0") {
          ta.value = `np.where(np.isnan(${t1}), 0, ${t1})`;
          lbl.value = `${t1.split(".").pop()} (NaN=0)`;
        }
      });
    });

    document.getElementById("btn-save-expr").addEventListener("click", () => {
      const expr = document.getElementById("expr-formula").value.trim();
      const label = document.getElementById("expr-label").value.trim() || expr;
      const errEl = document.getElementById("expr-error");
      if (!expr) {
        errEl.textContent = "Please enter an expression.";
        errEl.classList.remove("hidden");
        return;
      }
      const bsVal = document.getElementById("expr-binsize").value;
      addExpressionTrack({
        label,
        expr,
        binsize: bsVal === "auto" ? "auto" : parseInt(bsVal, 10),
        style: document.getElementById("expr-style").value,
        color: document.getElementById("expr-color").value,
        nanAsZero: document.getElementById("expr-nan-zero").checked,
      });
      closeModal();
    });

    document.getElementById("btn-save-vt").addEventListener("click", async () => {
      const name = document.getElementById("vt-name").value.trim();
      const src = vtBuilder.mode === "kmer" ? null : document.getElementById("vt-src").value;
      const func = document.getElementById("vt-func").value;
      const sshift = vtBuilder.mode === "distance" ? 0 : parseInt(document.getElementById("vt-sshift").value, 10) || 0;
      const eshift = vtBuilder.mode === "distance" ? 0 : parseInt(document.getElementById("vt-eshift").value, 10) || 0;
      const kmer = vtBuilder.mode === "kmer" ? document.getElementById("vt-kmer").value.trim() : null;
      const strand = vtBuilder.mode === "kmer" ? parseInt(document.getElementById("vt-strand").value, 10) : null;
      const alsoPlot = document.getElementById("vt-also-plot").checked;
      const errEl = document.getElementById("vt-error");
      errEl.classList.add("hidden");

      try {
        const res = await apiJson("/api/vtracks", {
          method: "POST",
          headers: { "Content-Type": "application/json" },
          body: JSON.stringify({ name, src, func, sshift, eshift, kmer, strand }),
        });
        state.meta.vtracks = res.vtracks;
        renderVTrackSidebar();
        const existingPlot = state.tracks.find((t) => t.kind === "expr" && t.expr === name);
        if (existingPlot) {
          scheduleFetch(0);
        } else if (alsoPlot) {
          addExpressionTrack({ label: `${name} (${func})`, expr: name });
        }
        closeModal();
        setStatus(`Saved virtual track "${name}"`);
      } catch (err) {
        errEl.textContent = err.message;
        errEl.classList.remove("hidden");
      }
    });

    // Global dismiss popovers & keyboard shortcuts
    document.addEventListener("click", (e) => {
      if (!el.trackPopover.contains(e.target)) closeTrackPopover();
      if (!el.bookmarksPopover.contains(e.target) && e.target !== el.btnBookmarksMenu) {
        el.bookmarksPopover.classList.add("hidden");
      }
      if (!el.sessionsPopover.contains(e.target) && e.target !== el.btnSessionsMenu) {
        el.sessionsPopover.classList.add("hidden");
      }
      if (!el.copyPopover.contains(e.target) && e.target !== el.btnCopyMenu) {
        el.copyPopover.classList.add("hidden");
      }
    });

    document.addEventListener("keydown", (e) => {
      const tag = document.activeElement?.tagName;
      if (tag === "INPUT" || tag === "TEXTAREA" || tag === "SELECT") return;
      if (e.key === "/") {
        e.preventDefault();
        el.locusInput.focus();
        el.locusInput.select();
      } else if (e.key === "+" || e.key === "=") {
        el.btnZoomIn.click();
      } else if (e.key === "-") {
        el.btnZoomOut.click();
      } else if (e.key === "ArrowLeft") {
        const shift = Math.max(1, Math.floor((state.end - state.start) * 0.25));
        navigateTo(state.chrom, state.start - shift, state.end - shift);
      } else if (e.key === "ArrowRight") {
        const shift = Math.max(1, Math.floor((state.end - state.start) * 0.25));
        navigateTo(state.chrom, state.start + shift, state.end + shift);
      } else if (e.key === "[") {
        stepPeak(-1);
      } else if (e.key === "]") {
        stepPeak(1);
      } else if (e.key.toLowerCase() === "b") {
        el.btnToggleSidebar.click();
      }
    });

    window.addEventListener("resize", () => redrawAll());

    window.addEventListener("hashchange", async () => {
      if (!state.meta) return;
      const parsed = await parseHashState();
      if (parsed.session) {
        if (parsed.locus) parsed.session.locus = parsed.locus;
        await applySession(parsed.session, { restoreLocus: !!parsed.locus });
      } else if (parsed.locus) {
        navigateTo(parsed.locus.chrom, parsed.locus.start, parsed.locus.end, { pushHistory: true, immediate: true });
      }
    });

    // Ruler & Sequence interactions
    attachCanvasInteractions(el.canvasRuler.parentElement, null);
    attachCanvasInteractions(el.canvasSequence.parentElement, null);
    setupIdeogramInteraction();
  }

  function resolveChromName(chrom) {
    if (!chrom) return null;
    if (state.chromSizes[chrom]) return chrom;
    const altAdd = `chr${chrom}`;
    if (state.chromSizes[altAdd]) return altAdd;
    if (/^chr/i.test(chrom)) {
      const stripped = chrom.slice(3);
      if (state.chromSizes[stripped]) return stripped;
    }
    const low = String(chrom).toLowerCase();
    for (const k of Object.keys(state.chromSizes)) {
      if (k.toLowerCase() === low) return k;
    }
    return null;
  }

  /* Parse #chr1:1000-2000, #chr1:1000-2000&v=..., or #chr1:1000-2000&tracks=a,b */
  async function parseHashState() {
    const raw = window.location.hash.replace(/^#/, "").trim();
    if (!raw) return { locus: null, session: null };

    const parts = raw.split("&");
    let locus = null;
    const params = {};
    for (let i = 0; i < parts.length; i++) {
      const part = parts[i];
      const eq = part.indexOf("=");
      if (eq === -1) {
        if (i === 0) params.loc = decodeURIComponent(part);
      } else {
        const k = decodeURIComponent(part.slice(0, eq));
        const v = decodeURIComponent(part.slice(eq + 1));
        params[k] = v;
      }
    }

    if (params.loc) {
      const m = params.loc.match(/^([^:]+):([\d,]+)-([\d,]+)$/);
      if (m) {
        const chrom = resolveChromName(m[1]);
        if (chrom) {
          locus = {
            chrom,
            start: parseInt(m[2].replace(/,/g, ""), 10),
            end: parseInt(m[3].replace(/,/g, ""), 10),
          };
        }
      }
    }

    let session = null;
    if (params.v) {
      session = await decodeShareState(params.v);
    } else if (params.tracks) {
      const names = params.tracks
        .split(",")
        .map((s) => s.trim())
        .filter(Boolean);
      const tracks = [];
      if (state.meta?.has_genes && params.genes !== "0") {
        tracks.push({ kind: "genes", label: "Gene Models", height: 78, collapseIsoforms: true, color: "#60a5fa" });
      }
      for (const n of names) {
        if (state.trackMap[n]) {
          tracks.push({ kind: "track", track: n });
        } else if ((state.meta?.intervals || []).includes(n)) {
          tracks.push({ kind: "interval", intervalName: n });
        }
      }
      if (tracks.length > 0) {
        session = { version: 1, tracks, vtracks: [], customPssms: [] };
      }
    }

    return { locus, session };
  }

  /* Bootstrap */
  async function init() {
    applyTheme(state.theme);
    bindEvents();
    setStatus("Connecting to Misha DB...");

    try {
      const meta = await apiJson("/api/meta");
      state.meta = meta;
      state.chromSizes = Object.fromEntries(meta.chromosomes.map((c) => [c.chrom, c.size]));
      state.trackMap = Object.fromEntries((meta.tracks || []).map((t) => [t.name, t]));
      state.pssmMap = Object.fromEntries((meta.pssms || []).map((p) => [p.id, p]));
      state.fullTrackTree = null;

      el.genomeBadge.textContent = meta.genome;
      el.dbPathLabel.textContent = meta.db_path;
      el.dbPathLabel.title = meta.db_path;

      el.chromSelect.innerHTML = meta.chromosomes
        .map((c) => `<option value="${escapeHtml(c.chrom)}">${escapeHtml(c.chrom)} (${R.formatBp(c.size)})</option>`)
        .join("");

      loadBookmarks();

      // Precedence: Shareable URL state > CLI --config YAML > localStorage autosave > defaults
      const hashState = await parseHashState();
      const cliSession = meta.initial_session || null;
      let savedSession = null;
      try {
        const raw = localStorage.getItem(sessionStorageKey());
        if (raw) savedSession = JSON.parse(raw);
      } catch (_) {}

      const chosenSession = hashState.session || cliSession || (savedSession && Array.isArray(savedSession.tracks) && savedSession.tracks.length > 0 ? savedSession : null);

      const sessionLocus = chosenSession?.locus && resolveChromName(chosenSession.locus.chrom)
        ? {
            chrom: resolveChromName(chosenSession.locus.chrom),
            start: chosenSession.locus.start,
            end: chosenSession.locus.end,
          }
        : null;

      const initial = hashState.locus || sessionLocus || meta.default_locus || {
        chrom: meta.chromosomes[0].chrom,
        start: 0,
        end: Math.min(50000, meta.chromosomes[0].size),
      };
      const clampedInit = clampRegion(initial.chrom, initial.start, initial.end);
      state.chrom = clampedInit.chrom;
      state.start = clampedInit.start;
      state.end = clampedInit.end;
      state.history = [{ ...clampedInit }];
      state.historyIdx = 0;

      if (chosenSession) {
        await applySession(chosenSession, { restoreLocus: false });
        fetchCytobands(state.chrom);
        if (cliSession && !hashState.session && (meta.initial_warnings || []).length > 0) {
          console.warn("CLI YAML config warnings:", meta.initial_warnings);
        }
      } else {
        loadDefaultStarterTracks();
        state.sessionReady = true;
        renderSidebar();
        renderTrackList();
        syncTopbar();
        scheduleUrlStateSync();
        fetchCytobands(state.chrom);
        scheduleFetch(0);
      }
    } catch (err) {
      setStatus(`Failed to initialize: ${err.message}`);
    }
  }

  init();
})();
