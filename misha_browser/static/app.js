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
  const MODEL_FUNC_OPTIONS = ["avg", "max", "min", "sum", "stddev", "lse"];
  const HIC_BIN_OPTIONS = [
    { value: "auto", label: "Auto" },
    { value: "500", label: "500 bp" },
    { value: "1000", label: "1 kb" },
    { value: "2000", label: "2 kb" },
    { value: "5000", label: "5 kb" },
    { value: "10000", label: "10 kb" },
    { value: "20000", label: "20 kb" },
    { value: "50000", label: "50 kb" },
    { value: "100000", label: "100 kb" },
    { value: "250000", label: "250 kb" },
    { value: "500000", label: "500 kb" },
    { value: "__custom__", label: "Custom..." },
  ];
  const HIC_FUNC_OPTIONS = ["auto", "avg", "weighted.sum", "sum", "area", "max", "min"];
  const HM_SWATCH_GRADIENTS = {
    viridis: "linear-gradient(90deg, #440154, #21918c, #fde725)",
    magma: "linear-gradient(90deg, #000004, #b73779, #fcfdbf)",
    inferno: "linear-gradient(90deg, #000004, #bc3754, #fcffa4)",
    whiteRed: "linear-gradient(90deg, #f8fafc, #fed976, #800026)",
    blues: "linear-gradient(90deg, #f7fbff, #3182bd, #08306b)",
    rdbu: "linear-gradient(90deg, #2166ac, #f7f7f7, #b2182b)",
    fall: "linear-gradient(90deg, #fff4cc, #fdae61, #d73027, #4a0714)",
    bwr: "linear-gradient(90deg, #185abd, #f5f7fa, #b91c1c)",
  };
  const SIDEBAR_LEAF_CHUNK = 200;
  const SIDEBAR_FILTER_CAP = 1000;
  const SELECT_TRACK_CAP = 300;
  const MAX_HEATMAP_TRACKS = 200;
  const MAX_GROUP_TRACKS = 60;

  const state = {
    meta: null,
    chromSizes: {},
    trackMap: {},
    track2dMap: {},
    fullTrackTree: null,
    chrom: "chr1",
    start: 0,
    end: 100000,
    history: [],
    historyIdx: -1,
    tracks: [], // { id, kind: 'track'|'expr'|'pwm'|'heatmap'|'model'|'pssm_hits'|'genes'|'interval', groupId?, ... }
    trackGroups: {}, // groupId -> { id, label, color, collapsed, sharedScale }
    pssmMap: {},
    modelMap: {},
    modelVtrackSet: new Set(),
    fragMap: {},
    showEditBands: true,
    modelExpanded: {},
    modelHeadFilter: {},
    modelModalityFilter: {},
    modelHeadLimit: {},
    modelPending: {},
    model2dPending: {},
    hicPending: {},
    modelAbortCtrl: null,
    modelFetchTimer: null,
    modelViewSeq: 0,
    model2dAbortCtrl: null,
    model2dFetchTimer: null,
    model2dViewSeq: 0,
    hicAbortCtrl: null,
    hicFetchTimer: null,
    hicViewSeq: 0,
    fetchedWidthPx: 0, // canvas width the last viewport fetch was binned for
    resizeTimer: null,
    statusNotice: "", // appended once to the next completed viewport fetch status
    mlDiscoveredRuns: [],
    data: {
      cytobands: null,
      sequence: null,
      signals: {}, // id -> response (also stores heatmap responses)
      fragments: {}, // id -> 2D FragmentStore response
      hic: {}, // id -> 2D contact map response (Misha 2D or AlphaGenome)
      pssmHits: {}, // id -> response
      genes: null,
      intervals: {}, // name -> response
    },
    hitBoxes: {}, // trackId -> hitBoxes[]
    hoverX: null,
    hoverY: null,
    hoverTrackId: null,
    hicHoverAnchors: null, // { bp1, bp2 } when hovering a Hi-C triangle pixel
    selection: null, // { x0, x1 }: a drag in progress, in canvas pixels
    region: null, // { chrom, start, end }: the selected region (0-based, half-open)
    regionArmed: false, // the next drag on the tracks selects a region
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
    urlHashTimer: null,
    urlSyncSeq: 0,
    dbSwitchGen: 0,
    suppressAutoSaveUntilEdit: false,
    cytoAbortCtrl: null,
    hoverRafId: null,
    searchAbortCtrl: null,
    searchSeq: 0,
    sidebarSearchTimer: null,
    hmEditTrackId: null,
    hmSelectedTracks: [],
    grpEditId: null,
    grpSelectedTracks: [],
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
    btnOpenModel: document.getElementById("btn-open-model"),
    btnOpenFrags: document.getElementById("btn-open-frags"),
    btnOpenPssm: document.getElementById("btn-open-pssm"),
    btnOpenExpr: document.getElementById("btn-open-expr"),
    btnCopyMenu: document.getElementById("btn-copy-menu"),
    copyPopover: document.getElementById("copy-popover"),
    btnRegion: document.getElementById("btn-region"),
    regionPopover: document.getElementById("region-popover"),
    regionInput: document.getElementById("region-input"),
    regionSize: document.getElementById("region-size"),
    btnTheme: document.getElementById("btn-theme"),
    btnAddMenu: document.getElementById("btn-add-menu"),
    addPopover: document.getElementById("add-popover"),
    btnHelp: document.getElementById("btn-help"),
    helpModal: document.getElementById("help-modal"),
    sidebarTitle: document.getElementById("sidebar-title"),
    sidebarSearch: document.getElementById("sidebar-search"),
    trackTree: document.getElementById("track-tree"),
    intervalList: document.getElementById("interval-list"),
    pssmList: document.getElementById("pssm-list"),
    vtrackList: document.getElementById("vtrack-list"),
    modelList: document.getElementById("model-list"),
    editList: document.getElementById("edit-list"),
    mlStatusBar: document.getElementById("ml-status-bar"),
    modelCompareBar: document.getElementById("model-compare-bar"),
    peakList: document.getElementById("peak-list"),
    countTracks: document.getElementById("count-tracks"),
    countIntervals: document.getElementById("count-intervals"),
    countPssms: document.getElementById("count-pssms"),
    countVtracks: document.getElementById("count-vtracks"),
    countModels: document.getElementById("count-models"),
    countEdits: document.getElementById("count-edits"),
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
    modelModal: document.getElementById("model-modal"),
    btnCloseModelModal: document.getElementById("btn-close-model-modal"),
    btnLoadModelSidebar: document.getElementById("btn-load-model-sidebar"),
    btnNewEditSidebar: document.getElementById("btn-new-edit-sidebar"),
    btnToggleEditBands: document.getElementById("btn-toggle-edit-bands"),
    btnClearAllEdits: document.getElementById("btn-clear-all-edits"),
    btnClearModelCache: document.getElementById("btn-clear-model-cache"),
    btnNewGroupSidebar: document.getElementById("btn-new-group-sidebar"),
    btnNewHeatmapSidebar: document.getElementById("btn-new-heatmap-sidebar"),
    btnLoadFragsSidebar: document.getElementById("btn-load-frags-sidebar"),
    fragStoresSection: document.getElementById("frag-stores-section"),
    fragStoreList: document.getElementById("frag-store-list"),
    countFrags: document.getElementById("count-frags"),
    hicTracksSection: document.getElementById("hic-tracks-section"),
    hicTrackList: document.getElementById("hic-track-list"),
    countHicTracks: document.getElementById("count-hic-tracks"),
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
        if (j.detail != null) {
          if (typeof j.detail === "string") {
            detail = j.detail;
          } else if (Array.isArray(j.detail)) {
            detail = j.detail
              .map((item) => {
                if (typeof item === "string") return item;
                if (item && typeof item === "object") {
                  const loc = Array.isArray(item.loc) ? item.loc.slice(1).join(".") : "";
                  const msg = item.msg || JSON.stringify(item);
                  return loc ? `${loc}: ${msg}` : msg;
                }
                return String(item);
              })
              .join("; ");
          } else {
            detail = JSON.stringify(j.detail);
          }
        }
      } catch (_) {}
      throw new Error(detail);
    }
    return res.json();
  }

  function clampRegion(chrom, start, end) {
    const size = state.chromSizes[chrom] || 1000000;
    // Number() throws on objects such as {"toString":null}, so they are not passed to it.
    const num = (v) => (v !== null && typeof v === "object" ? NaN : Number(v));
    const ns = num(start);
    const ne = num(end);
    if (!Number.isFinite(ns) || !Number.isFinite(ne)) {
      return { chrom, start: 0, end: Math.max(1, Math.min(50000, size)) };
    }
    let s = Math.round(ns);
    let e = Math.round(ne);
    if (s > e) [s, e] = [e, s];
    // Same 10 bp minimum as the server's clamp_region.
    if (e - s < 10) {
      const mid = Math.floor((s + e) / 2);
      s = mid - 5;
      e = mid + 5;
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

  /* ------------------------------------------------------------------
   * Region selector: a sub-region of the view, kept in genomic coordinates
   * (0-based, half-open) so it survives panning and zooming. It is the
   * target for "zoom here", copy coordinates / sequence / code, and
   * in-silico edits.
   * ------------------------------------------------------------------ */

  // A dragged pixel span on a canvas `widthPx` wide showing [viewStart, viewEnd), as whole bases (at least one).
  function regionFromPixels(x0, x1, widthPx, viewStart, viewEnd, chromSize) {
    const w = Math.max(1, widthPx);
    const span = viewEnd - viewStart;
    const size = Number.isFinite(chromSize) && chromSize > 0 ? chromSize : viewEnd;
    const at = (x) => Math.round(viewStart + (Math.max(0, Math.min(w, x)) / w) * span);
    const start = Math.max(0, Math.min(size - 1, at(Math.min(x0, x1))));
    const end = Math.max(start + 1, Math.min(size, at(Math.max(x0, x1))));
    return { start, end };
  }

  // The part of `region` that shows in the view, in canvas pixels (null when none of it does).
  // A region narrower than `minPx` is widened about its centre so it stays visible when zoomed out.
  function regionToPixels(region, chrom, viewStart, viewEnd, widthPx, minPx = 3) {
    if (!region || region.chrom !== chrom || region.end <= viewStart || region.start >= viewEnd) return null;
    const span = Math.max(1, viewEnd - viewStart);
    let x0 = ((Math.max(region.start, viewStart) - viewStart) / span) * widthPx;
    let x1 = ((Math.min(region.end, viewEnd) - viewStart) / span) * widthPx;
    if (x1 - x0 < minPx) {
      const mid = (x0 + x1) / 2;
      x0 = mid - minPx / 2;
      x1 = mid + minPx / 2;
    }
    return { x0, x1 };
  }

  // "chr1:1,000-2,000", "1000-2000" or "1000 2000" (then on `defaultChrom`) as a region; null if it is not one.
  function parseRegionText(text, defaultChrom, chromSizes) {
    const m = /^\s*(?:([^\s:]+)\s*:)?\s*([\d,]+)\s*(?:-|\.\.|\s)\s*([\d,]+)\s*$/.exec(String(text ?? ""));
    if (!m) return null;
    const rawChrom = m[1] || defaultChrom;
    let chrom = rawChrom;
    if (chromSizes && rawChrom && !Object.prototype.hasOwnProperty.call(chromSizes, chrom)) {
      const addChr = `chr${rawChrom}`;
      const stripChr = /^chr/i.test(rawChrom) ? rawChrom.slice(3) : null;
      if (Object.prototype.hasOwnProperty.call(chromSizes, addChr)) {
        chrom = addChr;
      } else if (stripChr && Object.prototype.hasOwnProperty.call(chromSizes, stripChr)) {
        chrom = stripChr;
      } else {
        const low = String(rawChrom).toLowerCase();
        const lowAdd = `chr${low}`;
        const lowStrip = low.startsWith("chr") ? low.slice(3) : null;
        const keys = Object.keys(chromSizes);
        const found =
          keys.find((k) => k.toLowerCase() === low) ||
          keys.find((k) => {
            const kl = k.toLowerCase();
            return kl === lowAdd || (lowStrip !== null && kl === lowStrip);
          });
        if (found) chrom = found;
      }
    }
    const size = chromSizes && Object.prototype.hasOwnProperty.call(chromSizes, chrom) ? chromSizes[chrom] : 0;
    const start = parseInt(m[2].replace(/,/g, ""), 10);
    const end = parseInt(m[3].replace(/,/g, ""), 10);
    if (!size || !Number.isFinite(start) || !Number.isFinite(end) || start >= end || end > size) return null;
    return { chrom, start, end };
  }

  function formatRegion(region) {
    return `${region.chrom}:${region.start}-${region.end}`;
  }

  // What the canvases draw: a drag in progress, else the selected region where it crosses the view.
  function currentSelectionPx() {
    return state.selection || regionToPixels(state.region, state.chrom, state.start, state.end, getCanvasWidth());
  }

  function syncRegionUi() {
    const r = state.region;
    el.btnRegion.classList.toggle("active", !!r);
    el.btnRegion.classList.toggle("armed", state.regionArmed);
    document.body.classList.toggle("region-armed", state.regionArmed);
    el.btnRegion.textContent = r ? `Region \u00b7 ${R.formatBp(r.end - r.start)}` : state.regionArmed ? "Drag to select\u2026" : "Region";
    if (r) {
      el.regionInput.value = formatRegion(r);
      el.regionInput.classList.remove("invalid");
      el.regionSize.textContent = `${(r.end - r.start).toLocaleString()} bp`;
    } else {
      el.regionPopover.classList.add("hidden");
    }
  }

  let regionMenuShownAt = 0;
  // Open the region menu beside `anchor` ({ x, y } in viewport pixels), or under the Region button.
  function showRegionMenu(anchor = null) {
    if (!state.region) return;
    syncRegionUi();
    closeTopMenus(el.regionPopover);
    closeTrackPopover();
    const pop = el.regionPopover;
    pop.classList.remove("hidden");
    const btn = el.btnRegion.getBoundingClientRect();
    const x = anchor ? anchor.x + 12 : btn.left;
    const y = anchor ? anchor.y + 14 : btn.bottom + 5;
    pop.style.left = `${Math.max(8, Math.min(window.innerWidth - pop.offsetWidth - 8, x))}px`;
    pop.style.top = `${Math.max(8, Math.min(window.innerHeight - pop.offsetHeight - 8, y))}px`;
    regionMenuShownAt = performance.now();
  }

  function setRegion(region, { openMenu = false, anchor = null } = {}) {
    state.region = region ? { chrom: region.chrom, start: region.start, end: region.end } : null;
    state.regionArmed = false;
    syncRegionUi();
    redrawAll();
    if (state.region && openMenu) showRegionMenu(anchor);
  }

  // Arm or disarm "the next drag on the tracks selects a region".
  function armRegionSelect(on) {
    state.regionArmed = !!on;
    if (on) {
      closeTopMenus();
      setStatus("Drag across the ruler or any track to select a region (Esc cancels)");
    }
    syncRegionUi();
  }

  function zoomToRegion() {
    const r = state.region;
    if (!r) return;
    setRegion(null);
    navigateTo(r.chrom, r.start, r.end, { pushHistory: true, immediate: true });
  }

  // Run a code builder as if the selected region were the viewport. `signalData` is the server's answer
  // for the region (it carries the bin sizes the browser would use there); view-wide data that does not
  // apply to the region is set aside while the builder runs.
  function buildCodeForRegion(build, region, signalData) {
    const saved = { chrom: state.chrom, start: state.start, end: state.end, region: state.region, data: state.data };
    state.chrom = region.chrom;
    state.start = region.start;
    state.end = region.end;
    state.region = null;
    const sameWindow = region.chrom === saved.chrom && region.start >= saved.start && region.end <= saved.end;
    const intervals = {};
    for (const [name, iv] of Object.entries(saved.data.intervals || {})) {
      if (Array.isArray(iv?.items)) {
        intervals[name] = Object.assign({}, iv, {
          items: sameWindow ? iv.items.filter((it) => it.end > region.start && it.start < region.end) : [],
        });
      } else {
        intervals[name] = iv;
      }
    }
    state.data = Object.assign({}, saved.data, { signals: signalData || {}, fragments: {}, pssmHits: {}, hic: {}, intervals });
    try {
      return build();
    } finally {
      state.chrom = saved.chrom;
      state.start = saved.start;
      state.end = saved.end;
      state.region = saved.region;
      state.data = saved.data;
    }
  }

  // The bin size the server would use over `span` bp for a track that runs a model, worked out here
  // (as engine_signals.py plans it) so that copying code never starts a model run.
  function modelTrackRegionBin(t, span, widthPx) {
    const int = (v) => (v === "" || v === null || v === undefined ? NaN : Math.trunc(Number(v)));
    const w = Math.max(300, widthPx);
    const fixed = int(t.binsize);
    if (t.kind === "heatmap") {
      const auto = Math.max(1, Math.ceil(span / Math.max(160, Math.min(1200, Math.trunc(w)))));
      return Math.max(fixed >= 1 ? fixed : auto, Math.ceil(span / 2000));
    }
    const auto = Math.max(1, Math.ceil(span / Math.max(200, Math.min(2400, Math.trunc(w * 1.25)))));
    const nativeOf = (alias) => Math.max(1, int(state.modelMap[alias]?.bin_size) || 1);
    let native = 1;
    if (t.kind === "model") {
      native = nativeOf(t.modelAlias);
    } else {
      const toks = String(t.expr || "").match(/[A-Za-z_][A-Za-z0-9_.]*/g) || [];
      const bins = (state.meta?.model_vtracks || []).filter((mv) => toks.includes(mv.name)).map((mv) => nativeOf(mv.model_alias));
      if (bins.length > 0) native = Math.min(...bins);
    }
    const bin = t.binsize === "native" ? native : fixed >= 1 ? fixed : Math.max(native, auto);
    return Math.max(bin, Math.ceil(span / 25000));
  }

  let regionQuerySeq = 0;
  // The region's 1D signals as a zoom to it would fetch them, without touching the view. Only the bin
  // sizes matter to the code builders, so tracks that would run a model are worked out here instead.
  async function fetchRegionSignals(region) {
    const tracks = state.tracks.filter(
      (t) => !isTrackInCollapsedGroup(t) && ["track", "expr", "heatmap", "model", "pwm"].includes(t.kind)
    );
    const widthPx = getCanvasWidth();
    const span = Math.max(10, region.end - region.start); // the server's minimum window
    const out = {};
    for (const t of tracks.filter(isModelSignalTrack)) {
      const prev = state.data.signals?.[t.id];
      const stub = { id: t.id, effective_binsize: modelTrackRegionBin(t, span, widthPx) };
      if (Array.isArray(prev?.row_names)) stub.row_names = prev.row_names;
      if (
        (Array.isArray(prev?.values) && prev.values.some((v) => typeof v === "number" && v < 0)) ||
        (typeof prev?.min === "number" && prev.min < 0)
      ) {
        stub.values = [-1];
      }
      out[t.id] = stub;
    }
    const direct = tracks.filter((t) => !isModelSignalTrack(t));
    if (direct.length === 0) return out;
    regionQuerySeq += 1;
    const res = await apiJson("/api/signals", {
      method: "POST",
      headers: {
        "Content-Type": "application/json",
        // Its own client id: this query must not supersede, or be superseded by, the view's own queries.
        "X-View-Client": `${VIEW_CLIENT_ID}:region`,
        "X-View-Seq": String(regionQuerySeq),
      },
      body: JSON.stringify({
        chrom: region.chrom,
        start: region.start,
        end: region.end,
        width_px: widthPx,
        tracks: direct.map(buildSignalTrackReq),
      }),
    });
    for (const tr of res.tracks || []) out[tr.id] = tr;
    return out;
  }

  async function copyRegionCode(build, what) {
    const region = state.region;
    if (!region) return;
    el.regionPopover.classList.add("hidden");
    setStatus(`Preparing ${what} for ${formatRegion(region)}\u2026`);
    let signalData = null;
    try {
      signalData = await fetchRegionSignals(region);
    } catch (err) {
      console.warn("Region signal query failed; using each track's configured bin size", err);
    }
    let code;
    try {
      code = buildCodeForRegion(build, region, signalData);
    } catch (err) {
      console.error(err);
      setStatus(`Could not build the code: ${err.message}`);
      return;
    }
    const note = signalData ? "" : " (bin sizes are the tracks' configured ones: the server query failed)";
    await copyTextToClipboard(code, `Copied ${what} for ${formatRegion(region)}${note}`);
  }

  /* Top-bar dropdown menus: only one is open at a time */
  function closeTopMenus(except = null) {
    for (const pop of [el.bookmarksPopover, el.sessionsPopover, el.copyPopover, el.addPopover, el.regionPopover]) {
      if (pop && pop !== except) pop.classList.add("hidden");
    }
  }

  /* Theme */
  function applyTheme(t) {
    state.theme = t;
    document.documentElement.setAttribute("data-theme", t);
    localStorage.setItem("mb_theme", t);
    redrawAll();
  }

  /* Bookmarks */
  function bookmarksStorageKey() {
    return "mb_bookmarks_" + (state.meta?.db_path || state.meta?.genome || "default");
  }

  function loadBookmarks() {
    try {
      const raw = localStorage.getItem(bookmarksStorageKey());
      state.bookmarks = raw ? JSON.parse(raw) : [];
    } catch (_) {
      state.bookmarks = [];
    }
    updateBookmarkStar();
  }

  function saveBookmarks() {
    try {
      localStorage.setItem(bookmarksStorageKey(), JSON.stringify(state.bookmarks));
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
        copyTextToClipboard(
          JSON.stringify(state.bookmarks, null, 2),
          "Copied bookmarks JSON to clipboard"
        );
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

    syncTopbar({ syncHash: immediate });
    if (chromChanged) {
      fetchCytobands(c.chrom);
    }
    redrawAll();
    scheduleFetch(immediate ? 0 : 75);
  }

  function syncTopbar({ syncHash = true } = {}) {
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
    if (syncHash) {
      writeUrlHash();
    } else {
      scheduleWriteUrlHash(150);
    }
    updateBookmarkStar();
  }

  function scheduleWriteUrlHash(delayMs = 150) {
    if (state.urlHashTimer) clearTimeout(state.urlHashTimer);
    state.urlHashTimer = setTimeout(() => {
      state.urlHashTimer = null;
      writeUrlHash();
    }, delayMs);
  }

  function writeUrlHash() {
    if (state.urlHashTimer) {
      clearTimeout(state.urlHashTimer);
      state.urlHashTimer = null;
    }
    const base = `#${state.chrom}:${state.start}-${state.end}`;
    const full = state.urlStateToken ? `${base}&v=${state.urlStateToken}` : base;
    if (window.location.hash !== full) {
      try {
        history.replaceState(null, "", full);
      } catch (_) {}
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
    if (t.groupId && state.trackGroups[t.groupId]) o.groupId = t.groupId;
    if (t.kind === "track") {
      o.track = t.track;
      if (t.label && t.label !== t.track) o.label = t.label;
      if (t.binsize !== undefined) o.binsize = t.binsize;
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
      if (t.label && t.label !== t.intervalName) o.label = t.label;
      if (t.color) o.color = t.color;
      if (t.colorBy && t.colorBy !== "auto") o.colorBy = t.colorBy;
      if (t.height && t.height !== 54) o.height = t.height;
      return o;
    } else if (t.kind === "fragments") {
      o.fragAlias = t.fragAlias;
      if (t.feature && t.feature !== "cuts") o.feature = t.feature;
      if (t.minLen != null && t.minLen !== 20) o.minLen = t.minLen;
      if (t.maxLen != null && t.maxLen !== 300) o.maxLen = t.maxLen;
      if (t.renderMode && t.renderMode !== "auto") o.renderMode = t.renderMode;
      if (t.dotSize != null && t.dotSize !== 2.2) o.dotSize = t.dotSize;
      if (t.dotAlpha != null && t.dotAlpha !== 0.48) o.dotAlpha = t.dotAlpha;
      if (t.label) o.label = t.label;
      if (t.height && t.height !== 156) o.height = t.height;
      return o;
    } else if (t.kind === "model_2d") {
      o.modelAlias = t.modelAlias;
      if (t.feature && t.feature !== "cuts") o.feature = t.feature;
      if (t.minLen != null && t.minLen !== 20) o.minLen = t.minLen;
      if (t.maxLen != null && t.maxLen !== 300) o.maxLen = t.maxLen;
      if (t.biasFree) o.biasFree = true;
      if (t.scale && t.scale !== "expected") o.scale = t.scale;
      if (t.contrast != null && t.contrast !== 1.0) o.contrast = t.contrast;
      if (t.editId) o.editId = t.editId;
      if (t.diffMode) o.diffMode = true;
      if (t.label) o.label = t.label;
      if (t.height && t.height !== 156) o.height = t.height;
      return o;
    } else if (t.kind === "hic") {
      o.track = t.track;
      if (t.label && t.label !== t.track) o.label = t.label;
      if (t.binsize !== undefined && t.binsize !== "auto") o.binsize = t.binsize;
      if (t.func && t.func !== "auto") o.func = t.func;
      if (t.norm && t.norm !== "none") o.norm = t.norm;
      const defaultHicCmap = t.norm === "oe" ? "bwr" : "fall";
      if (t.colormap && t.colormap !== defaultHicCmap) o.colormap = t.colormap;
      if (t.displayMode && t.displayMode !== "triangle") o.displayMode = t.displayMode;
      if (t.arcTopK != null && t.arcTopK !== 80) o.arcTopK = t.arcTopK;
      if (t.arcRank && t.arcRank !== "enriched") o.arcRank = t.arcRank;
      if (t.orientation && t.orientation !== "upright") o.orientation = t.orientation;
      if (t.maxDist && t.maxDist !== "auto") o.maxDist = t.maxDist;
      if (t.transform && t.transform !== "none") o.transform = t.transform;
      if (t.scaleMode && t.scaleMode !== "p98") {
        o.scaleMode = t.scaleMode;
        if (t.scaleMode === "fixed") {
          o.yMin = t.yMin;
          o.yMax = t.yMax;
        }
      }
      if (t.contrast != null && t.contrast !== 1.0) o.contrast = t.contrast;
      if (t.height && t.height !== 170) o.height = t.height;
      return o;
    } else if (t.kind === "model_hic") {
      o.modelAlias = t.modelAlias;
      o.head = t.head;
      if (t.editId) o.editId = t.editId;
      if (t.diffMode) o.diffMode = true;
      if (t.label) o.label = t.label;
      if (t.colormap) o.colormap = t.colormap;
      if (t.displayMode && t.displayMode !== "triangle") o.displayMode = t.displayMode;
      if (t.arcTopK != null && t.arcTopK !== 80) o.arcTopK = t.arcTopK;
      if (t.arcRank && t.arcRank !== "enriched") o.arcRank = t.arcRank;
      if (t.orientation && t.orientation !== "upright") o.orientation = t.orientation;
      if (t.maxDist && t.maxDist !== "auto") o.maxDist = t.maxDist;
      if (t.transform && t.transform !== "none") o.transform = t.transform;
      if (t.scaleMode && t.scaleMode !== "p98") {
        o.scaleMode = t.scaleMode;
        if (t.scaleMode === "fixed") {
          o.yMin = t.yMin;
          o.yMax = t.yMax;
        }
      }
      if (t.contrast != null && t.contrast !== 1.0) o.contrast = t.contrast;
      if (t.height && t.height !== 170) o.height = t.height;
      return o;
    } else if (t.kind === "model") {
      o.modelAlias = t.modelAlias;
      o.head = t.head;
      if (t.editId) o.editId = t.editId;
      if (t.vtrackName) o.vtrackName = t.vtrackName;
      if (t.label) o.label = t.label;
      if (t.binsize !== undefined && t.binsize !== "auto") o.binsize = t.binsize;
      if (t.func && t.func !== "avg") o.func = t.func;
      if (t.stride != null) o.stride = t.stride;
      if (t.style && t.style !== "area") o.style = t.style;
      if (t.color) o.color = t.color;
      if (t.height && t.height !== 86) o.height = t.height;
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

  const MAX_DECOMPRESSED_BYTES = 4 * 1024 * 1024;

  async function encodeShareState() {
    if (state.tracks.length === 0 && (state.meta?.vtracks || []).length === 0) return "";
    const payload = { v: 2, genome: state.meta?.genome || "", tracks: state.tracks.map(compactTrackForUrl) };
    const grpList = Object.values(state.trackGroups || {});
    if (grpList.length > 0) {
      payload.trackGroups = grpList.map((g) => ({
        id: g.id,
        label: g.label,
        color: g.color,
        collapsed: !!g.collapsed,
        sharedScale: !!g.sharedScale,
      }));
    }
    const vts = state.meta?.vtracks || [];
    if (vts.length > 0) payload.vtracks = vts;
    const seqEdits = state.meta?.seq_edits || [];
    if (seqEdits.length > 0) payload.seqEdits = seqEdits;
    const mvts = collectActiveModelVtracks();
    if (mvts.length > 0) payload.modelVtracks = mvts;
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
        const writer = cs.writable.getWriter();
        const reader = cs.readable.getReader();
        const readChunks = async () => {
          const chunks = [];
          let total = 0;
          try {
            while (true) {
              const { value, done } = await reader.read();
              if (done) break;
              if (value) {
                chunks.push(value);
                total += value.byteLength;
              }
            }
          } catch (err) {
            await writer.abort(err).catch(() => {});
            throw err;
          }
          const out = new Uint8Array(total);
          let off = 0;
          for (const c of chunks) {
            out.set(c, off);
            off += c.byteLength;
          }
          return out;
        };
        const writeAll = () =>
          writer
            .write(jsonBytes)
            .then(() => writer.close())
            .catch(async (err) => {
              await reader.cancel(err).catch(() => {});
              throw err;
            });
        const [, compressed] = await Promise.all([writeAll(), readChunks()]);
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
      if (token.startsWith("z.")) {
        if (typeof DecompressionStream !== "function") return null;
        const bytes = base64UrlToBytes(token.slice(2));
        const ds = new DecompressionStream("deflate-raw");
        const writer = ds.writable.getWriter();
        const reader = ds.readable.getReader();
        let overflow = false;
        const readChunks = async () => {
          const chunks = [];
          let total = 0;
          try {
            while (true) {
              const { value, done } = await reader.read();
              if (done) break;
              if (value) {
                total += value.byteLength;
                if (total > MAX_DECOMPRESSED_BYTES) {
                  overflow = true;
                  await reader.cancel("Decompressed share state exceeded 4 MB limit").catch(() => {});
                  await writer.abort("Decompressed share state exceeded 4 MB limit").catch(() => {});
                  return null;
                }
                chunks.push(value);
              }
            }
          } catch (err) {
            await writer.abort(err).catch(() => {});
            if (overflow) return null;
            throw err;
          }
          const out = new Uint8Array(total);
          let off = 0;
          for (const c of chunks) {
            out.set(c, off);
            off += c.byteLength;
          }
          return out;
        };
        const writeAll = () =>
          writer
            .write(bytes)
            .then(() => writer.close())
            .catch(async (err) => {
              await reader.cancel(err).catch(() => {});
              if (overflow) return null;
              throw err;
            });
        const [, decompressed] = await Promise.all([writeAll(), readChunks()]);
        if (overflow || !decompressed) return null;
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
    if (!state.sessionReady) return { ok: false, stale: true };
    const seq = ++state.urlSyncSeq;
    const switchGen = state.dbSwitchGen;
    const tok = await encodeShareState();
    if (seq !== state.urlSyncSeq || switchGen !== state.dbSwitchGen || !state.sessionReady) {
      return { ok: false, stale: true };
    }
    // Guard against absurdly huge URLs (> 32 KB)
    if (tok.length > 32000) {
      state.urlStateToken = "";
      writeUrlHash();
      return { ok: true, truncated: true, byteLen: tok.length };
    }
    state.urlStateToken = tok;
    writeUrlHash();
    return { ok: true, truncated: false, byteLen: tok.length };
  }

  function scheduleUrlStateSync() {
    if (!state.sessionReady || state.suppressAutoSaveUntilEdit) return;
    if (state.urlSyncTimer) clearTimeout(state.urlSyncTimer);
    state.urlSyncTimer = setTimeout(() => {
      syncUrlStateNow();
    }, 200);
  }

  let shareFlashTimer = null;
  async function copyShareableLink() {
    try {
      const res = await syncUrlStateNow();
      if (res?.stale) return;
      if (res?.truncated) {
        await copyTextToClipboard(
          window.location.href,
          "View too large for share URL (>32 KB) \u2014 copied locus only; use Sessions \u2192 Export JSON instead."
        );
        if (el.btnShareLink) {
          el.btnShareLink.textContent = "Locus only";
          if (shareFlashTimer) clearTimeout(shareFlashTimer);
          shareFlashTimer = setTimeout(() => {
            el.btnShareLink.textContent = "Share";
          }, 2200);
        }
        return;
      }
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
    const newSpan = Math.max(10, Math.min(state.chromSizes[state.chrom] || 1e9, span * factor));
    const ns = anchor - newSpan * anchorFrac;
    const ne = ns + newSpan;
    navigateTo(state.chrom, ns, ne, { pushHistory: false, immediate: false });
  }

  /* Data Fetching */
  async function fetchCytobands(chrom) {
    if (state.cytoAbortCtrl) state.cytoAbortCtrl.abort();
    const ctrl = new AbortController();
    state.cytoAbortCtrl = ctrl;
    try {
      const data = await apiJson(`/api/cytobands?chrom=${encodeURIComponent(chrom)}`, {
        signal: ctrl.signal,
      });
      if (ctrl.signal.aborted || chrom !== state.chrom) return;
      state.data.cytobands = data;
      R.drawIdeogram(el.canvasIdeogram, state.data.cytobands, state.start, state.end, state.theme);
    } catch (err) {
      if (err.name === "AbortError" || err.name === "StaleError") return;
    }
  }

  /* ML Model & 2D Fragment helpers */
  function syncModelIndexes() {
    const models = state.meta?.models || [];
    state.modelMap = Object.fromEntries(models.map((m) => [m.alias, m]));
    const mvts = state.meta?.model_vtracks || [];
    state.modelVtrackSet = new Set(mvts.map((v) => v.name));
    const frags = state.meta?.fragments || [];
    state.fragMap = Object.fromEntries(frags.map((f) => [f.alias, f]));
  }

  function getActiveEditRanges() {
    if (!state.showEditBands) return null;
    const edits = state.meta?.seq_edits || [];
    if (edits.length === 0) return null;
    const out = [];
    for (const ed of edits) {
      for (const op of ed.ops || []) {
        if (op.chrom === state.chrom) {
          out.push({
            editId: ed.id,
            name: ed.name,
            op: op.op,
            start: op.start,
            end: Math.max(op.start + 1, op.end),
          });
        }
      }
    }
    return out.length > 0 ? out : null;
  }

  function isModelSignalTrack(t) {
    if (t.kind === "model") return true;
    if (state.modelVtrackSet.size === 0) return false;
    if (t.kind === "expr" && t.expr) {
      const toks = String(t.expr).match(/[A-Za-z_][A-Za-z0-9_.]*/g) || [];
      return toks.some((tok) => state.modelVtrackSet.has(tok));
    }
    if (t.kind === "heatmap" && Array.isArray(t.tracks)) {
      return t.tracks.some((name) => state.modelVtrackSet.has(name));
    }
    return false;
  }

  function collectActiveModelVtracks() {
    const allMvts = state.meta?.model_vtracks || [];
    if (allMvts.length === 0) return [];
    const byName = Object.fromEntries(allMvts.map((v) => [v.name, v]));
    const used = new Map();
    const addVt = (name) => {
      if (name && byName[name] && !used.has(name)) used.set(name, { ...byName[name] });
    };
    for (const t of state.tracks) {
      if (t.kind === "model") {
        addVt(t.vtrackName);
      } else if (t.kind === "expr" && t.expr) {
        for (const tok of String(t.expr).match(/[A-Za-z_][A-Za-z0-9_.]*/g) || []) addVt(tok);
      } else if (t.kind === "heatmap" && Array.isArray(t.tracks)) {
        for (const rname of t.tracks) addVt(rname);
      }
    }
    return [...used.values()];
  }

  // Forget everything cached for a track that no longer exists.
  function dropTrackData(id) {
    delete state.data.signals[id];
    delete state.data.fragments[id];
    if (state.data.hic) delete state.data.hic[id];
    delete state.data.pssmHits[id];
    delete state.modelPending[id];
    delete state.model2dPending[id];
    if (state.hicPending) delete state.hicPending[id];
    delete state.hitBoxes[id];
  }

  function pruneTracksReferencingVtracks(removedVtNames, extraMatchFn = null) {
    const vtSet = new Set(removedVtNames || []);
    const removedIds = [];
    let mutated = false;
    state.tracks = state.tracks.filter((t) => {
      if (extraMatchFn && extraMatchFn(t)) {
        removedIds.push(t.id);
        mutated = true;
        return false;
      }
      if (vtSet.size > 0 && t.kind === "expr") {
        const toks = String(t.expr || "").match(/[A-Za-z_][A-Za-z0-9_.]*/g) || [];
        if (toks.some((tok) => vtSet.has(tok))) {
          removedIds.push(t.id);
          mutated = true;
          return false;
        }
      }
      if (vtSet.size > 0 && t.kind === "heatmap" && Array.isArray(t.tracks)) {
        const nextRows = t.tracks.filter((r) => !vtSet.has(r));
        if (nextRows.length !== t.tracks.length) {
          mutated = true;
          if (nextRows.length === 0) {
            removedIds.push(t.id);
            return false;
          }
          t.tracks = nextRows;
          delete state.data.signals[t.id];
        }
      }
      return true;
    });
    for (const tid of removedIds) {
      if (state.activePopoverTrackId === tid) closeTrackPopover();
      dropTrackData(tid);
    }
    if (mutated) {
      normalizeTrackGroupContiguity();
      if (!state.tracks.some((t) => !isTrackInCollapsedGroup(t) && isModelSignalTrack(t))) cancelKindFetch("model");
      if (!state.tracks.some((t) => !isTrackInCollapsedGroup(t) && t.kind === "model_2d")) cancelKindFetch("model2d");
      if (!state.tracks.some((t) => !isTrackInCollapsedGroup(t) && (t.kind === "hic" || t.kind === "model_hic"))) {
        cancelKindFetch("hic");
        state.hicHoverAnchors = null;
      }
    }
    return { removedIds, mutated };
  }

  function buildSignalTrackReq(t) {
    return {
      id: t.id,
      kind: t.kind,
      track: t.track || null,
      tracks: t.kind === "heatmap" ? (t.tracks || []) : null,
      expr: t.expr || null,
      pssm_id: t.pssmId || null,
      model_alias: t.kind === "model" ? (t.modelAlias || null) : null,
      head: t.kind === "model" ? (t.head || null) : null,
      edit_id: t.kind === "model" ? (t.editId || null) : null,
      vtrack_name: t.kind === "model" ? (t.vtrackName || null) : null,
      stride: t.kind === "model" && t.stride ? Number(t.stride) : null,
      strand_mode: t.strandMode || "bidirect",
      prior: t.prior ?? null,
      rel_thresh: t.relThresh ?? null,
      binsize: t.binsize,
      func: t.func && t.func !== "auto" ? t.func : null,
      nan_as_zero: !!t.nanAsZero,
      sshift: Number(t.sshift || 0),
      eshift: Number(t.eshift || 0),
    };
  }

  function formatModelStatsText(st) {
    const fwd = st.n_forward_passes || 0;
    const win = st.n_windows_scored || 0;
    const hits = st.n_emb_cache_hits || 0;
    return hits > 0 ? `${fwd} fwd / ${win} win (${hits} emb-hit)` : `${fwd} fwd / ${win} win`;
  }

  function applyModelStats(modelStats) {
    if (!modelStats || !state.meta?.models) return;
    for (const m of state.meta.models) {
      const st = modelStats[m.alias];
      if (!st) continue;
      m.n_forward_passes = st.n_forward_passes;
      m.n_windows_scored = st.n_windows_scored;
      m.n_emb_cache_hits = st.n_emb_cache_hits || 0;
      const metaEl = document.getElementById(`ml_stats_${m.alias}`);
      if (metaEl) {
        metaEl.textContent = formatModelStatsText(st);
      }
    }
  }

  function scheduleFetch(delayMs = 0) {
    scheduleAutoSave();
    if (state.fetchTimer) clearTimeout(state.fetchTimer);
    const immediate = delayMs <= 0;
    if (immediate) {
      fetchViewportData(true);
    } else {
      state.fetchTimer = setTimeout(() => fetchViewportData(false), delayMs);
    }
  }

  // Cancels one of the decoupled viewport fetches ("model", "model2d" or "hic"): its debounce
  // timer, in-flight request and pending markers. The *ViewSeq counter is deliberately kept,
  // because the server drops requests whose sequence number goes backwards.
  function cancelKindFetch(kind) {
    if (state[`${kind}FetchTimer`]) {
      clearTimeout(state[`${kind}FetchTimer`]);
      state[`${kind}FetchTimer`] = null;
    }
    if (state[`${kind}AbortCtrl`]) state[`${kind}AbortCtrl`].abort();
    state[`${kind}Pending`] = {};
  }

  // Cancels everything in flight for the current viewport (session restore, reset, DB switch).
  function cancelViewportFetches() {
    if (state.fetchTimer) {
      clearTimeout(state.fetchTimer);
      state.fetchTimer = null;
    }
    if (state.abortCtrl) state.abortCtrl.abort();
    cancelKindFetch("model");
    cancelKindFetch("model2d");
    cancelKindFetch("hic");
    state.statusNotice = "";
  }

  // Shared body of the model, model-2D and Hi-C fetches. They run apart from the batched
  // fetch so that slow inference never blocks panning.
  function scheduleKindFetch(spec, tracks, chrom, start, end, widthPx, delayMs) {
    const { kind, client, url, dataKey, label, toReq } = spec;
    const pendingKey = `${kind}Pending`;
    cancelKindFetch(kind);
    if (!tracks || tracks.length === 0) {
      updateTrackBadges();
      redrawAll();
      return;
    }
    for (const t of tracks) state[pendingKey][t.id] = true;
    updateTrackBadges();
    redrawAll();

    const run = async () => {
      const liveSet = new Set(state.tracks.map((t) => t.id));
      const liveTracks = tracks.filter((t) => liveSet.has(t.id));
      const liveIds = liveTracks.map((t) => t.id);
      if (liveTracks.length === 0) {
        state[pendingKey] = {};
        updateTrackBadges();
        redrawAll();
        return;
      }
      state[pendingKey] = {};
      for (const id of liveIds) state[pendingKey][id] = true;

      const ctrl = new AbortController();
      state[`${kind}AbortCtrl`] = ctrl;
      const sig = ctrl.signal;
      state[`${kind}ViewSeq`] += 1;
      const viewHeaders = {
        "X-View-Client": `${VIEW_CLIENT_ID}:${client}`,
        "X-View-Seq": String(state[`${kind}ViewSeq`]),
      };
      const t0 = performance.now();
      const payload = {
        chrom,
        start,
        end,
        width_px: widthPx,
        tracks: liveTracks.map(toReq),
      };
      try {
        const res = await apiJson(url, {
          method: "POST",
          headers: { "Content-Type": "application/json", ...viewHeaders },
          body: JSON.stringify(payload),
          signal: sig,
        });
        if (sig.aborted) return;
        const stillAlive = new Set(state.tracks.map((t) => t.id));
        for (const id of liveIds) delete state[pendingKey][id];
        for (const tr of res.tracks || []) {
          if (stillAlive.has(tr.id)) {
            state.data[dataKey][tr.id] = tr;
          }
        }
        applyModelStats(res.model_stats);
        const ms = Math.round(performance.now() - t0);
        setStatus(
          `${chrom}:${R.formatCoord(start)}-${R.formatCoord(end)} (${R.formatBp(end - start)}) \u2022 ${label} ${liveTracks.length} track${liveTracks.length === 1 ? "" : "s"} in ${ms} ms`
        );
        updateTrackBadges();
        redrawAll();
      } catch (err) {
        if (sig.aborted || err.name === "AbortError" || err.name === "StaleError") return;
        const stillAlive = new Set(state.tracks.map((t) => t.id));
        for (const id of liveIds) {
          delete state[pendingKey][id];
          if (stillAlive.has(id)) {
            state.data[dataKey][id] = { id, error: err.message };
          }
        }
        updateTrackBadges();
        redrawAll();
        setStatus(`${label} query error: ${err.message}`);
      }
    };

    if (delayMs <= 0) run();
    else state[`${kind}FetchTimer`] = setTimeout(run, delayMs);
  }

  function scheduleModelFetch(modelTracks, chrom, start, end, widthPx, delayMs) {
    const spec = { kind: "model", client: "ml", url: "/api/signals", dataKey: "signals", label: "ML", toReq: buildSignalTrackReq };
    scheduleKindFetch(spec, modelTracks, chrom, start, end, widthPx, delayMs);
  }

  function scheduleModel2dFetch(tracks2d, chrom, start, end, widthPx, delayMs) {
    const toReq = (t) => ({
      id: t.id,
      model_alias: t.modelAlias,
      feature: t.feature || "cuts",
      min_len: Number(t.minLen ?? 20),
      max_len: Number(t.maxLen ?? 300),
      bias_free: !!t.biasFree,
      scale: t.scale || "expected",
      edit_id: t.editId || null,
      diff_mode: !!t.diffMode && !!t.editId,
    });
    const spec = { kind: "model2d", client: "ml2d", url: "/api/models/vplot2d", dataKey: "fragments", label: "ML 2D", toReq };
    scheduleKindFetch(spec, tracks2d, chrom, start, end, widthPx, delayMs);
  }

  function scheduleHicFetch(hicTracks, chrom, start, end, widthPx, delayMs) {
    const toReq = (t) =>
      t.kind === "model_hic"
        ? {
            id: t.id,
            kind: "model_hic",
            model_alias: t.modelAlias,
            head: t.head || "contact_maps:mean",
            edit_id: t.editId || null,
            diff_mode: !!t.diffMode && !!t.editId,
          }
        : {
            id: t.id,
            kind: "misha_2d",
            track: t.track,
            binsize: t.binsize ?? "auto",
            func: t.func || "auto",
            norm: t.norm || "none",
            max_dist: t.maxDist && t.maxDist !== "auto" && t.maxDist !== "full" ? Number(t.maxDist) : null,
          };
    const spec = { kind: "hic", client: "hic", url: "/api/hic", dataKey: "hic", label: "Hi-C", toReq };
    scheduleKindFetch(spec, hicTracks, chrom, start, end, widthPx, delayMs);
  }

  async function fetchViewportData(immediate = true) {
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
    state.fetchedWidthPx = widthPx;

    const t0 = performance.now();
    state.isLoading = true;
    setStatus(`Querying ${chrom}:${R.formatCoord(start)}-${R.formatCoord(end)}...`);

    const visibleTracks = state.tracks.filter((t) => !isTrackInCollapsedGroup(t));
    const allSignalTracks = visibleTracks.filter(
      (t) => t.kind === "track" || t.kind === "expr" || t.kind === "pwm" || t.kind === "heatmap" || t.kind === "model"
    );
    const fastSignalTracks = allSignalTracks.filter((t) => !isModelSignalTrack(t));
    const modelSignalTracks = allSignalTracks.filter((t) => isModelSignalTrack(t));

    // Decouple live ML model inference from fast C++ disk track queries so panning stays smooth!
    scheduleModelFetch(modelSignalTracks, chrom, start, end, widthPx, immediate ? 0 : 180);
    const model2dTracks = visibleTracks.filter((t) => t.kind === "model_2d");
    scheduleModel2dFetch(model2dTracks, chrom, start, end, widthPx, immediate ? 0 : 200);
    const hicTracks = visibleTracks.filter((t) => t.kind === "hic" || t.kind === "model_hic");
    const hasModelHic = hicTracks.some((t) => t.kind === "model_hic");
    scheduleHicFetch(hicTracks, chrom, start, end, widthPx, hasModelHic ? (immediate ? 0 : 220) : 0);

    const pssmHitTracks = visibleTracks.filter((t) => t.kind === "pssm_hits");
    const fragTracks = visibleTracks.filter((t) => t.kind === "fragments");
    const geneTrack = visibleTracks.find((t) => t.kind === "genes");
    const intervalTracks = visibleTracks.filter((t) => t.kind === "interval");

    const promises = [];

    // 1. Batched fast signal & heatmap tracks (unified gextract on backend!)
    if (fastSignalTracks.length > 0) {
      const payload = {
        chrom,
        start,
        end,
        width_px: widthPx,
        tracks: fastSignalTracks.map(buildSignalTrackReq),
      };
      promises.push(
        apiJson("/api/signals", {
          method: "POST",
          headers: { "Content-Type": "application/json", ...viewHeaders },
          body: JSON.stringify(payload),
          signal: sig,
        })
          .then((res) => {
            if (sig.aborted) return;
            const stillAlive = new Set(state.tracks.map((t) => t.id));
            const trackById = Object.fromEntries(fastSignalTracks.map((t) => [t.id, t]));
            for (const tr of res.tracks || []) {
              if (!stillAlive.has(tr.id)) continue;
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
          .catch((err) => {
            if (sig.aborted || err.name === "AbortError" || err.name === "StaleError") throw err;
            const stillAlive = new Set(state.tracks.map((t) => t.id));
            for (const t of fastSignalTracks) {
              if (stillAlive.has(t.id)) {
                state.data.signals[t.id] = { id: t.id, error: err.message };
              }
            }
            updateTrackBadges();
            redrawAll();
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
          if (sig.aborted) return;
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
          { signal: sig, headers: viewHeaders }
        )
          .then((res) => {
            if (sig.aborted || !state.tracks.some((t) => t.kind === "genes")) return;
            state.data.genes = res;
          })
          .catch((err) => {
            if (sig.aborted || err.name === "AbortError" || err.name === "StaleError") throw err;
            if (!state.tracks.some((t) => t.kind === "genes")) return;
            state.data.genes = { genes: [], total: 0, error: err.message };
          })
      );
    }

    // 4. Interval Sets
    for (const ivt of intervalTracks) {
      promises.push(
        apiJson(
          `/api/intervals?name=${encodeURIComponent(ivt.intervalName)}&chrom=${encodeURIComponent(chrom)}&start=${start}&end=${end}`,
          { signal: sig, headers: viewHeaders }
        )
          .then((res) => {
            if (sig.aborted || !state.tracks.some((t) => t.kind === "interval" && t.intervalName === ivt.intervalName)) return;
            state.data.intervals[ivt.intervalName] = res;
          })
          .catch((err) => {
            if (sig.aborted || err.name === "AbortError" || err.name === "StaleError") throw err;
            if (!state.tracks.some((t) => t.kind === "interval" && t.intervalName === ivt.intervalName)) return;
            state.data.intervals[ivt.intervalName] = { items: [], total: 0, error: err.message };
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
            if (sig.aborted || !state.tracks.some((t) => t.id === pt.id)) return;
            state.data.pssmHits[pt.id] = res;
          })
          .catch((err) => {
            if (sig.aborted || err.name === "AbortError" || err.name === "StaleError") throw err;
            if (!state.tracks.some((t) => t.id === pt.id)) return;
            state.data.pssmHits[pt.id] = { error: err.message };
          })
      );
    }

    // 6. 2D Fragment Cut-End / V-Plot Tracks (pyvplot FragmentStore)
    if (fragTracks.length > 0) {
      const fPayload = {
        chrom,
        start,
        end,
        width_px: widthPx,
        tracks: fragTracks.map((ft) => ({
          id: ft.id,
          alias: ft.fragAlias,
          feature: ft.feature || "cuts",
          min_len: Number(ft.minLen ?? 20),
          max_len: Number(ft.maxLen ?? 300),
          render_mode: ft.renderMode || "auto",
        })),
      };
      promises.push(
        apiJson("/api/fragments/query", {
          method: "POST",
          headers: { "Content-Type": "application/json", ...viewHeaders },
          body: JSON.stringify(fPayload),
          signal: sig,
        })
          .then((res) => {
            if (sig.aborted) return;
            const stillAlive = new Set(state.tracks.map((t) => t.id));
            for (const ft of res.tracks || []) {
              if (stillAlive.has(ft.id)) {
                state.data.fragments[ft.id] = ft;
              }
            }
          })
          .catch((err) => {
            if (sig.aborted || err.name === "AbortError" || err.name === "StaleError") throw err;
            const stillAlive = new Set(state.tracks.map((t) => t.id));
            for (const ft of fragTracks) {
              if (stillAlive.has(ft.id)) {
                state.data.fragments[ft.id] = { id: ft.id, error: err.message };
              }
            }
          })
      );
    }

    try {
      await Promise.all(promises);
      if (sig.aborted) return;
      state.isLoading = false;
      const ms = Math.round(performance.now() - t0);
      const notice = state.statusNotice ? ` \u2022 ${state.statusNotice}` : "";
      state.statusNotice = "";
      setStatus(
        `${chrom}:${R.formatCoord(start)}-${R.formatCoord(end)} (${R.formatBp(span)}) \u2022 ${state.tracks.length} tracks \u2022 ${ms} ms${notice}`
      );
      updateTrackBadges();
      redrawAll();
    } catch (err) {
      if (sig.aborted || err.name === "AbortError" || err.name === "StaleError") return;
      state.isLoading = false;
      setStatus(`Error: ${err.message}`);
    }
  }

  /* Y-Scale computation (including IGV Group Autoscale!) */
  function computeAllYBounds() {
    const perTrack = {};
    const groupBounds = {};

    for (const t of state.tracks) {
      if (isTrackInCollapsedGroup(t)) continue;
      if (t.kind !== "track" && t.kind !== "expr" && t.kind !== "pwm" && t.kind !== "model") continue;
      const td = state.data.signals[t.id];
      const local = R.computeSignalBounds(t, td);
      perTrack[t.id] = local;
      if (t.scaleMode && t.scaleMode.startsWith("group:") && local && !local.empty) {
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
      if (isTrackInCollapsedGroup(t)) continue;
      if (t.kind !== "track" && t.kind !== "expr" && t.kind !== "pwm" && t.kind !== "model") continue;
      if (t.scaleMode === "fixed") {
        const hasLo = t.yMin !== "" && t.yMin !== null && t.yMin !== undefined && Number.isFinite(Number(t.yMin));
        const hasHi = t.yMax !== "" && t.yMax !== null && t.yMax !== undefined && Number.isFinite(Number(t.yMax));
        const lo = hasLo ? Number(t.yMin) : 0;
        const hi = hasHi ? Number(t.yMax) : 10;
        finalBounds[t.id] = { min: lo, max: hi > lo ? hi : lo + 1 };
      } else if (t.scaleMode && t.scaleMode.startsWith("group:")) {
        finalBounds[t.id] = groupBounds[t.scaleMode] || { min: 0, max: 1 };
      } else {
        finalBounds[t.id] = perTrack[t.id] || { min: 0, max: 1 };
      }
    }
    return finalBounds;
  }

  /* Redraw All Canvases */
  function redrawAll() {
    const editRanges = getActiveEditRanges();
    const sel = currentSelectionPx();
    R.drawIdeogram(el.canvasIdeogram, state.data.cytobands, state.start, state.end, state.theme);
    R.drawRuler(el.canvasRuler, state.start, state.end, state.theme, state.hoverX, sel, editRanges);
    R.drawSequence(
      el.canvasSequence,
      state.start,
      state.end,
      state.data.sequence,
      state.theme,
      state.hoverX,
      sel,
      editRanges
    );

    const yBoundsMap = computeAllYBounds();

    for (const t of state.tracks) {
      const canvas = document.getElementById(`canvas_${t.id}`);
      if (!canvas) continue;
      if (t.kind === "track" || t.kind === "expr" || t.kind === "pwm" || t.kind === "model") {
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
          sel,
          { editRanges, isPending: !!state.modelPending[t.id] }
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
          sel,
          { editRanges, isPending: !!state.modelPending[t.id] }
        );
      } else if (t.kind === "fragments" || t.kind === "model_2d") {
        R.drawFragmentsTrack(canvas, state.data.fragments[t.id], state.start, state.end, t, {
          theme: state.theme,
          hoverX: state.hoverX,
          hoverY: state.hoverTrackId === t.id ? state.hoverY : null,
          selection: sel,
          editRanges,
          isPending: !!state.model2dPending[t.id],
        });
      } else if (t.kind === "hic" || t.kind === "model_hic") {
        R.drawHicTrack(
          canvas,
          state.start,
          state.end,
          t,
          state.data.hic[t.id],
          state.theme,
          state.hoverX,
          state.hoverTrackId === t.id ? state.hoverY : null,
          sel,
          { editRanges, isPending: !!state.hicPending[t.id] }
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
          sel
        );
      } else if (t.kind === "genes") {
        state.hitBoxes[t.id] = R.drawGeneTrack(
          canvas,
          state.start,
          state.end,
          state.data.genes,
          state.theme,
          state.hoverX,
          sel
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
          sel
        );
      }
    }

    // Project twin anchor hairlines from hovered Hi-C contact pixel across ruler & all sibling tracks
    if (state.hicHoverAnchors) {
      R.drawAnchorGuides(el.canvasRuler, state.start, state.end, state.hicHoverAnchors, state.theme);
      if (state.end - state.start <= 400) {
        R.drawAnchorGuides(el.canvasSequence, state.start, state.end, state.hicHoverAnchors, state.theme);
      }
      for (const t of state.tracks) {
        if (t.id === state.hoverTrackId) continue;
        const canvas = document.getElementById(`canvas_${t.id}`);
        if (canvas) {
          R.drawAnchorGuides(canvas, state.start, state.end, state.hicHoverAnchors, state.theme);
        }
      }
    }
  }

  /* Track Management */
  function markUserEdited() {
    state.suppressAutoSaveUntilEdit = false;
  }

  function addSignalTrack(trackName, opts = {}) {
    if (!opts.skipMarkEdited) markUserEdited();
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
    if (opts.groupId && state.trackGroups[opts.groupId]) {
      track.groupId = opts.groupId;
    }
    if (typeof opts.insertAt === "number" && opts.insertAt >= 0 && opts.insertAt <= state.tracks.length) {
      state.tracks.splice(opts.insertAt, 0, track);
    } else {
      state.tracks.push(track);
    }
    if (!opts.deferFetch) {
      renderTrackList();
      syncSidebarActiveStates();
      scheduleFetch(0);
    }
    return track;
  }

  function addHeatmapTrack(trackNames, opts = {}) {
    markUserEdited();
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

  function addExpressionTrack({ label, expr, binsize = "auto", style = "area", color, nanAsZero = false, scaleMode = "auto", insertAt = null, deferFetch = false }) {
    markUserEdited();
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
      scaleMode,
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
    if (typeof insertAt === "number" && insertAt >= 0 && insertAt <= state.tracks.length) {
      state.tracks.splice(insertAt, 0, track);
    } else {
      state.tracks.push(track);
    }
    if (!deferFetch) {
      renderTrackList();
      scheduleFetch(0);
    }
    return track;
  }

  async function addModelTrack(modelAlias, head, opts = {}) {
    markUserEdited();
    const model = state.modelMap[modelAlias];
    let vtrackName = opts.vtrackName || null;
    if (model && !opts.skipRegister) {
      try {
        const res = await apiJson(`/api/models/${encodeURIComponent(modelAlias)}/vtracks`, {
          method: "POST",
          headers: { "Content-Type": "application/json" },
          body: JSON.stringify({
            head,
            func: opts.func || "avg",
            edit_id: opts.editId || null,
          }),
        });
        state.meta.models = res.models;
        state.meta.model_vtracks = res.model_vtracks;
        syncModelIndexes();
        vtrackName = res.created?.[0]?.name || vtrackName;
        renderModelsSidebar();
      } catch (err) {
        setStatus(`Model vtrack error: ${err.message}`);
        return null;
      }
      if (!state.modelMap[modelAlias]) return null;
    }
    const editRec = opts.editId
      ? (state.meta?.seq_edits || []).find((e) => e.id === opts.editId)
      : null;
    const headMeta = model?.heads?.find((h) => h.name === head);
    const niceHead = headMeta?.label && headMeta.label !== head ? headMeta.label : head;
    const defaultLabel = editRec
      ? `${modelAlias} · ${niceHead} [${editRec.name}]`
      : headMeta?.label && headMeta.label !== head
        ? `${modelAlias} · ${niceHead}`
        : `${modelAlias}:${head}`;
    const track = {
      id: genId("ml"),
      kind: "model",
      modelAlias,
      head,
      editId: opts.editId || null,
      vtrackName,
      label: opts.label || defaultLabel,
      description: `ML model ${modelAlias} (${head})${headMeta?.description ? " — " + headMeta.description : ""}${vtrackName ? ` [vtrack: ${vtrackName}]` : ""}`,
      binsize: opts.binsize ?? "auto",
      func: opts.func || "avg",
      style: opts.style || (headMeta?.scalar ? "line" : "area"),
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
    state.tracks.push(track);
    renderTrackList();
    if (!opts.deferFetch) scheduleFetch(0);
    return track;
  }

  function addFragmentsTrack(fragAlias, opts = {}) {
    markUserEdited();
    const st = state.fragMap[fragAlias];
    const feat = opts.feature || "cuts";
    const minLen = Number(opts.minLen ?? 20);
    const maxLen = Number(opts.maxLen ?? 300);
    const featTag = feat === "midpoint" ? "mid" : feat === "cuts_left" ? "left" : feat === "cuts_right" ? "right" : "cuts";
    const track = {
      id: genId("frg"),
      kind: "fragments",
      fragAlias,
      feature: feat,
      minLen,
      maxLen,
      renderMode: opts.renderMode || "auto",
      dotSize: Number(opts.dotSize ?? 2.2),
      dotAlpha: Number(opts.dotAlpha ?? 0.48),
      label: opts.label || `${fragAlias} (${featTag})`,
      description: `2D pyvplot FragmentStore (${fragAlias})${st ? ` — ${st.n_fragments.toLocaleString()} frags, ${st.assay}` : ""}`,
      height: opts.height || 156,
      color: "#d73027",
    };
    state.tracks.push(track);
    renderTrackList();
    if (!opts.deferFetch) scheduleFetch(0);
    return track;
  }

  function addModel2dTrack(modelAlias, opts = {}) {
    markUserEdited();
    const m = state.modelMap[modelAlias];
    const feat = opts.feature || "cuts";
    const minLen = Number(opts.minLen ?? 20);
    const maxLen = Number(opts.maxLen ?? 300);
    const editId = opts.editId || null;
    const diffMode = !!opts.diffMode && !!editId;
    const editRec = editId ? (state.meta?.seq_edits || []).find((e) => e.id === editId) : null;
    const defaultLabel = diffMode
      ? `\u0394 2D ${modelAlias} (${editRec?.name || editId} - WT)`
      : editRec
      ? `${modelAlias} 2D [${editRec.name}]`
      : `${modelAlias} (pred 2D)`;
    const track = {
      id: genId("m2d"),
      kind: "model_2d",
      modelAlias,
      feature: feat,
      minLen,
      maxLen,
      biasFree: !!opts.biasFree,
      scale: opts.scale || "expected",
      contrast: Number(opts.contrast ?? 1.0),
      editId,
      diffMode,
      label: opts.label || defaultLabel,
      description: `Predicted 2D V-plot from ${modelAlias}${m ? ` (${m.vplot_len_min ?? 40}\u2013${m.vplot_len_max ?? 296} bp)` : ""}`,
      height: opts.height || 156,
      color: "#a855f7",
    };
    state.tracks.push(track);
    renderTrackList();
    if (!opts.deferFetch) scheduleFetch(0);
    return track;
  }

  function addHicTrack(trackName, opts = {}) {
    markUserEdited();
    const info = state.track2dMap[trackName] || state.trackMap[trackName] || { type: "rectangles", description: "" };
    const norm = opts.norm || "none";
    const track = {
      id: genId("hic"),
      kind: "hic",
      track: trackName,
      label: opts.label || trackName,
      description: info.description || `Misha 2D contact track (${info.type || "2D"})`,
      trackType: info.type || "rectangles",
      binsize: opts.binsize ?? "auto",
      func: opts.func || "auto",
      norm,
      colormap: opts.colormap || (norm === "oe" ? "bwr" : "fall"),
      displayMode: opts.displayMode || "triangle",
      arcTopK: Number(opts.arcTopK ?? 80),
      arcRank: opts.arcRank || "enriched",
      orientation: opts.orientation || "upright",
      maxDist: opts.maxDist || "auto",
      transform: opts.transform || (info.type === "points" && norm !== "oe" ? "log1p" : "none"),
      scaleMode: opts.scaleMode || "p98",
      yMin: opts.yMin ?? 0,
      yMax: opts.yMax ?? 5,
      contrast: Number(opts.contrast ?? 1.0),
      height: opts.height || 170,
      color: opts.color || "#f97316",
    };
    if (opts.groupId && state.trackGroups[opts.groupId]) track.groupId = opts.groupId;
    state.tracks.push(track);
    renderTrackList();
    syncSidebarActiveStates();
    if (!opts.deferFetch) scheduleFetch(0);
    return track;
  }

  function addModelHicTrack(modelAlias, head, opts = {}) {
    markUserEdited();
    const m = state.modelMap[modelAlias];
    const effHead = head || m?.hic_heads?.[0]?.name || "contact_maps:mean";
    const hMeta = (m?.hic_heads || []).find((x) => x.name === effHead);
    const niceHead = hMeta?.label || effHead;
    const editId = opts.editId || null;
    const diffMode = !!opts.diffMode && !!editId;
    const editRec = editId ? (state.meta?.seq_edits || []).find((e) => e.id === editId) : null;
    const defaultLabel = diffMode
      ? `\u0394 Hi-C ${modelAlias} · ${niceHead} (${editRec?.name || editId} - WT)`
      : editRec
      ? `${modelAlias} · ${niceHead} [${editRec.name}]`
      : `${modelAlias} · ${niceHead}`;
    const track = {
      id: genId("mhic"),
      kind: "model_hic",
      modelAlias,
      head: effHead,
      editId,
      diffMode,
      label: opts.label || defaultLabel,
      description: `AlphaGenome predicted 2D contact map (${effHead}${hMeta?.description ? " — " + hMeta.description : ""})`,
      colormap: opts.colormap || (diffMode ? "bwr" : "fall"),
      displayMode: opts.displayMode || "triangle",
      arcTopK: Number(opts.arcTopK ?? 80),
      arcRank: opts.arcRank || "enriched",
      orientation: opts.orientation || "upright",
      maxDist: opts.maxDist || "auto",
      transform: opts.transform || "none",
      scaleMode: opts.scaleMode || "p98",
      yMin: opts.yMin ?? (diffMode ? -1 : 0),
      yMax: opts.yMax ?? (diffMode ? 1 : 3),
      contrast: Number(opts.contrast ?? 1.0),
      height: opts.height || 170,
      color: diffMode ? "#3b82f6" : "#a855f7",
    };
    if (opts.groupId && state.trackGroups[opts.groupId]) track.groupId = opts.groupId;
    state.tracks.push(track);
    renderTrackList();
    if (!opts.deferFetch) scheduleFetch(0);
    return track;
  }

  function toggleHicTrack(trackName) {
    const existing = state.tracks.find((t) => t.kind === "hic" && t.track === trackName);
    if (existing) removeTrack(existing.id);
    else addHicTrack(trackName);
  }

  function addGeneTrack() {
    if (state.tracks.some((t) => t.kind === "genes")) return;
    markUserEdited();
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
    markUserEdited();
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
    markUserEdited();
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
    markUserEdited();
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

  async function toggleSignalTrack(trackName) {
    const existing = state.tracks.find((t) => (t.kind === "track" || t.kind === "hic") && t.track === trackName);
    if (existing) {
      removeTrack(existing.id);
      return;
    }
    if (state.track2dMap[trackName]) {
      addHicTrack(trackName);
      return;
    }
    const cached = state.trackMap[trackName];
    if (cached && cached.type === "unknown") {
      try {
        const info = await apiJson(`/api/track/${encodeURIComponent(trackName)}`);
        if (info && info.dimensions === 2) {
          state.track2dMap[trackName] = info;
          addHicTrack(trackName);
          return;
        }
        if (info) {
          state.trackMap[trackName] = { ...cached, ...info };
        }
      } catch (_) {}
    }
    addSignalTrack(trackName);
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

  function isTrackInCollapsedGroup(t) {
    return Boolean(t && t.groupId && state.trackGroups[t.groupId]?.collapsed);
  }

  function isScalableSignalTrack(t) {
    return Boolean(t && (t.kind === "track" || t.kind === "expr" || t.kind === "pwm" || t.kind === "model"));
  }

  function normalizeTrackGroupContiguity() {
    // 1. Clear dangling groupIds and collect contiguous runs anchored at each group's first appearance.
    const groups = state.trackGroups || {};
    for (const t of state.tracks) {
      if (t.groupId && !groups[t.groupId]) {
        delete t.groupId;
      }
      if (
        typeof t.scaleMode === "string" &&
        t.scaleMode.startsWith("group:") &&
        !["group:A", "group:B", "group:C"].includes(t.scaleMode)
      ) {
        const sgid = t.scaleMode.slice(6);
        if (!groups[sgid] || t.groupId !== sgid) {
          t.scaleMode = "auto";
        }
      }
    }

    const byGroup = new Map();
    for (const t of state.tracks) {
      if (t.groupId) {
        if (!byGroup.has(t.groupId)) byGroup.set(t.groupId, []);
        byGroup.get(t.groupId).push(t);
      }
    }

    const emitted = new Set();
    const reordered = [];
    for (const t of state.tracks) {
      if (!t.groupId) {
        reordered.push(t);
      } else if (!emitted.has(t.groupId)) {
        emitted.add(t.groupId);
        reordered.push(...byGroup.get(t.groupId));
      }
    }
    state.tracks = reordered;

    // 2. Prune groups with zero remaining tracks.
    for (const gid of Object.keys(groups)) {
      if (!byGroup.has(gid) || byGroup.get(gid).length === 0) {
        delete groups[gid];
      }
    }
  }

  function getTopLevelTrackUnits() {
    const units = [];
    let i = 0;
    while (i < state.tracks.length) {
      const t = state.tracks[i];
      if (t.groupId && state.trackGroups[t.groupId]) {
        const gid = t.groupId;
        let j = i + 1;
        while (j < state.tracks.length && state.tracks[j].groupId === gid) j++;
        units.push({ type: "group", groupId: gid, startIdx: i, endIdx: j });
        i = j;
      } else {
        units.push({ type: "track", trackId: t.id, startIdx: i, endIdx: i + 1 });
        i += 1;
      }
    }
    return units;
  }

  function createTrackFromSourceName(name, opts = {}) {
    const cleanName = String(name || "").trim();
    if (!cleanName) return null;
    const mvt = (state.meta?.model_vtracks || []).find((v) => v.name === cleanName);
    if (mvt) {
      const model = state.modelMap[mvt.model_alias];
      const headMeta = model?.heads?.find((h) => h.name === mvt.head);
      const niceHead = headMeta?.label && headMeta.label !== mvt.head ? headMeta.label : mvt.head;
      const editRec = mvt.edit_id ? (state.meta?.seq_edits || []).find((e) => e.id === mvt.edit_id) : null;
      const lbl = editRec
        ? `${mvt.model_alias} · ${niceHead} [${editRec.name}]`
        : headMeta?.label && headMeta.label !== mvt.head
          ? `${mvt.model_alias} · ${niceHead}`
          : `${mvt.model_alias}:${mvt.head}`;
      const tr = {
        id: genId("ml"),
        kind: "model",
        modelAlias: mvt.model_alias,
        head: mvt.head,
        editId: mvt.edit_id || null,
        vtrackName: mvt.name,
        label: lbl,
        description: `ML model ${mvt.model_alias} (${mvt.head}) [vtrack: ${mvt.name}]`,
        binsize: opts.binsize ?? "auto",
        func: mvt.func || "avg",
        style: opts.style && opts.style !== "auto" ? opts.style : (headMeta?.scalar ? "line" : "area"),
        color: nextColor(),
        height: opts.height || 80,
        scaleMode: opts.scaleMode || "auto",
        yMin: 0,
        yMax: 10,
        logScale: false,
        smoothWindow: 0,
        zscore: false,
        hlines: [],
        nanAsZero: false,
        sshift: mvt.sshift || 0,
        eshift: mvt.eshift || 0,
      };
      if (opts.groupId) tr.groupId = opts.groupId;
      return tr;
    }
    if (state.trackMap[cleanName]) {
      const info = state.trackMap[cleanName];
      const isSparse = info.type === "sparse";
      const tr = {
        id: genId("sig"),
        kind: "track",
        track: cleanName,
        label: cleanName,
        description: info.description || "",
        trackType: info.type,
        nativeBin: info.bin_size,
        binsize: opts.binsize !== undefined && opts.binsize !== "auto" ? opts.binsize : (isSparse ? "1" : "auto"),
        func: isSparse ? "sum" : "avg",
        style: opts.style && opts.style !== "auto" ? opts.style : (isSparse ? "bar" : "area"),
        color: nextColor(),
        height: opts.height || 80,
        scaleMode: opts.scaleMode || "auto",
        yMin: 0,
        yMax: 10,
        logScale: false,
        smoothWindow: 0,
        zscore: false,
        hlines: [],
        nanAsZero: false,
        sshift: 0,
        eshift: 0,
      };
      if (opts.groupId) tr.groupId = opts.groupId;
      return tr;
    }
    const uvt = (state.meta?.vtracks || []).find((v) => v.name === cleanName);
    if (uvt) {
      const tr = {
        id: genId("expr"),
        kind: "expr",
        expr: cleanName,
        label: cleanName,
        description: `Virtual track: ${cleanName}`,
        binsize: opts.binsize ?? "auto",
        func: "expr",
        style: opts.style && opts.style !== "auto" ? opts.style : "area",
        color: nextColor(),
        height: opts.height || 80,
        scaleMode: opts.scaleMode || "auto",
        yMin: 0,
        yMax: 10,
        logScale: false,
        smoothWindow: 0,
        zscore: false,
        hlines: [],
        nanAsZero: false,
        sshift: 0,
        eshift: 0,
      };
      if (opts.groupId) tr.groupId = opts.groupId;
      return tr;
    }
    return null;
  }

  function addTrackGroup(trackNames, opts = {}) {
    markUserEdited();
    const seen = new Set();
    const clean = [];
    for (const raw of trackNames || []) {
      const n = String(raw || "").trim();
      if (!n || seen.has(n)) continue;
      seen.add(n);
      clean.push(n);
      if (clean.length >= MAX_GROUP_TRACKS) break;
    }
    if (clean.length === 0) return null;

    const gid = genId("grp");
    const sharedScale = !!opts.sharedScale;
    const grp = {
      id: gid,
      label: String(opts.label || `Group (${clean.length})`).trim() || `Group (${clean.length})`,
      color: safeColor(opts.color || nextColor()),
      collapsed: false,
      sharedScale,
    };
    state.trackGroups[gid] = grp;

    const created = [];
    for (const name of clean) {
      const tr = createTrackFromSourceName(name, {
        groupId: gid,
        binsize: opts.binsize,
        style: opts.style,
        height: opts.height || 80,
        scaleMode: sharedScale ? `group:${gid}` : "auto",
      });
      if (tr) created.push(tr);
    }
    if (created.length === 0) {
      delete state.trackGroups[gid];
      return null;
    }
    state.tracks.push(...created);
    normalizeTrackGroupContiguity();
    renderTrackList();
    syncSidebarActiveStates();
    scheduleFetch(0);
    return grp;
  }

  function updateTrackGroup(groupId, opts = {}) {
    const grp = state.trackGroups[groupId];
    if (!grp) return null;
    markUserEdited();
    if (opts.label !== undefined) {
      const lbl = String(opts.label || "").trim();
      if (lbl) grp.label = lbl;
    }
    if (opts.color) grp.color = safeColor(opts.color);
    const nextShared = opts.sharedScale !== undefined ? !!opts.sharedScale : grp.sharedScale;
    const sharedChanged = nextShared !== grp.sharedScale;
    grp.sharedScale = nextShared;

    if (Array.isArray(opts.selectedItems)) {
      const existingMembers = state.tracks.filter((t) => t.groupId === groupId);
      const byTrackId = new Map(existingMembers.map((t) => [t.id, t]));
      const bySourceKey = new Map();
      for (const m of existingMembers) {
        const key = m.kind === "track" ? m.track : m.kind === "model" ? m.vtrackName : m.kind === "expr" ? m.expr : null;
        if (key && !bySourceKey.has(key)) bySourceKey.set(key, m);
      }

      const keptIds = new Set();
      const nextMembers = [];
      for (const item of opts.selectedItems.slice(0, MAX_GROUP_TRACKS)) {
        let tr = null;
        if (item.trackId && byTrackId.has(item.trackId)) {
          tr = byTrackId.get(item.trackId);
        } else if (item.source && bySourceKey.has(item.source) && !keptIds.has(bySourceKey.get(item.source).id)) {
          tr = bySourceKey.get(item.source);
        } else if (item.source) {
          tr = createTrackFromSourceName(item.source, {
            groupId,
            binsize: opts.binsize,
            style: opts.style,
            height: opts.height || 80,
            scaleMode: grp.sharedScale ? `group:${groupId}` : "auto",
          });
        }
        if (tr && !keptIds.has(tr.id)) {
          tr.groupId = groupId;
          if (opts.applyDisplayToExisting) {
            if (opts.style && opts.style !== "auto" && isScalableSignalTrack(tr)) tr.style = opts.style;
            if (opts.binsize !== undefined && opts.binsize !== "auto" && isScalableSignalTrack(tr)) tr.binsize = opts.binsize;
            if (opts.height && isScalableSignalTrack(tr)) tr.height = opts.height;
          }
          if (grp.sharedScale && isScalableSignalTrack(tr)) {
            tr.scaleMode = `group:${groupId}`;
          } else if (sharedChanged && !grp.sharedScale && tr.scaleMode === `group:${groupId}`) {
            tr.scaleMode = "auto";
          }
          keptIds.add(tr.id);
          nextMembers.push(tr);
        }
      }

      // Clean up cached data for removed members.
      for (const old of existingMembers) {
        if (!keptIds.has(old.id)) {
          dropTrackData(old.id);
          if (state.activePopoverTrackId === old.id) closeTrackPopover();
        }
      }

      // Replace the group's contiguous slice in state.tracks in place.
      const firstIdx = state.tracks.findIndex((t) => t.groupId === groupId);
      const others = state.tracks.filter((t) => t.groupId !== groupId);
      const insertAt = firstIdx >= 0 ? Math.min(firstIdx, others.length) : others.length;
      others.splice(insertAt, 0, ...nextMembers);
      state.tracks = others;
    } else if (sharedChanged) {
      for (const t of state.tracks) {
        if (t.groupId !== groupId || !isScalableSignalTrack(t)) continue;
        if (grp.sharedScale) t.scaleMode = `group:${groupId}`;
        else if (t.scaleMode === `group:${groupId}`) t.scaleMode = "auto";
      }
    }

    normalizeTrackGroupContiguity();
    if (!state.tracks.some((t) => !isTrackInCollapsedGroup(t) && isModelSignalTrack(t))) cancelKindFetch("model");
    if (!state.tracks.some((t) => !isTrackInCollapsedGroup(t) && t.kind === "model_2d")) cancelKindFetch("model2d");
    if (!state.tracks.some((t) => !isTrackInCollapsedGroup(t) && (t.kind === "hic" || t.kind === "model_hic"))) {
      cancelKindFetch("hic");
      state.hicHoverAnchors = null;
    }
    renderTrackList();
    syncSidebarActiveStates();
    scheduleFetch(0);
    return grp;
  }

  function toggleGroupCollapse(groupId) {
    const grp = state.trackGroups[groupId];
    if (!grp) return;
    markUserEdited();
    grp.collapsed = !grp.collapsed;
    if (grp.collapsed) {
      if (!state.tracks.some((t) => !isTrackInCollapsedGroup(t) && isModelSignalTrack(t))) cancelKindFetch("model");
      if (!state.tracks.some((t) => !isTrackInCollapsedGroup(t) && t.kind === "model_2d")) cancelKindFetch("model2d");
      if (!state.tracks.some((t) => !isTrackInCollapsedGroup(t) && (t.kind === "hic" || t.kind === "model_hic"))) {
        cancelKindFetch("hic");
        state.hicHoverAnchors = null;
      }
    }
    closeTrackPopover();
    renderTrackList();
    redrawAll();
    if (!grp.collapsed) scheduleFetch(0);
  }

  function toggleGroupSharedScale(groupId) {
    const grp = state.trackGroups[groupId];
    if (!grp) return;
    markUserEdited();
    grp.sharedScale = !grp.sharedScale;
    for (const t of state.tracks) {
      if (t.groupId !== groupId || !isScalableSignalTrack(t)) continue;
      if (grp.sharedScale) t.scaleMode = `group:${groupId}`;
      else if (t.scaleMode === `group:${groupId}`) t.scaleMode = "auto";
    }
    renderTrackList();
    redrawAll();
  }

  function ungroupTrackGroup(groupId) {
    const grp = state.trackGroups[groupId];
    if (!grp) return;
    markUserEdited();
    const wasCollapsed = !!grp.collapsed;
    for (const t of state.tracks) {
      if (t.groupId === groupId) {
        delete t.groupId;
        if (t.scaleMode === `group:${groupId}`) t.scaleMode = "auto";
      }
    }
    delete state.trackGroups[groupId];
    renderTrackList();
    redrawAll();
    if (wasCollapsed) scheduleFetch(0);
    setStatus(`Ungrouped "${grp.label}"`);
  }

  function removeTrackGroup(groupId) {
    const grp = state.trackGroups[groupId];
    if (!grp) return;
    markUserEdited();
    const removedIds = new Set(state.tracks.filter((t) => t.groupId === groupId).map((t) => t.id));
    state.tracks = state.tracks.filter((t) => t.groupId !== groupId);
    delete state.trackGroups[groupId];
    for (const id of removedIds) {
      dropTrackData(id);
      if (state.activePopoverTrackId === id) closeTrackPopover();
    }
    if (!state.tracks.some((t) => !isTrackInCollapsedGroup(t) && isModelSignalTrack(t))) cancelKindFetch("model");
    if (!state.tracks.some((t) => !isTrackInCollapsedGroup(t) && t.kind === "model_2d")) cancelKindFetch("model2d");
    if (!state.tracks.some((t) => !isTrackInCollapsedGroup(t) && (t.kind === "hic" || t.kind === "model_hic"))) {
      cancelKindFetch("hic");
      state.hicHoverAnchors = null;
    }
    renderTrackList();
    syncSidebarActiveStates();
    redrawAll();
    setStatus(`Removed group "${grp.label}" (${removedIds.size} tracks)`);
  }

  function moveTrackGroup(groupId, delta) {
    normalizeTrackGroupContiguity();
    const units = getTopLevelTrackUnits();
    const uIdx = units.findIndex((u) => u.type === "group" && u.groupId === groupId);
    const targetUIdx = uIdx + delta;
    if (uIdx < 0 || targetUIdx < 0 || targetUIdx >= units.length) return;
    markUserEdited();
    const u = units[uIdx];
    const [movedUnit] = units.splice(uIdx, 1);
    units.splice(targetUIdx, 0, movedUnit);
    const nextTracks = [];
    for (const unit of units) {
      nextTracks.push(...state.tracks.slice(unit.startIdx, unit.endIdx));
    }
    state.tracks = nextTracks;
    renderTrackList();
    redrawAll();
  }

  function assignTrackToGroup(trackId, targetGroupId) {
    const idx = state.tracks.findIndex((t) => t.id === trackId);
    if (idx < 0) return;
    const t = state.tracks[idx];
    const oldGid = t.groupId || null;
    const newGid = targetGroupId && state.trackGroups[targetGroupId] ? targetGroupId : null;
    if (oldGid === newGid) return;
    markUserEdited();

    if (oldGid && t.scaleMode === `group:${oldGid}`) {
      t.scaleMode = "auto";
    }
    if (newGid) {
      t.groupId = newGid;
      const grp = state.trackGroups[newGid];
      if (grp.sharedScale && isScalableSignalTrack(t)) {
        t.scaleMode = `group:${newGid}`;
      }
      // Move track to the end of the target group so it joins contiguously there.
      const [item] = state.tracks.splice(idx, 1);
      let lastMember = -1;
      for (let i = 0; i < state.tracks.length; i++) {
        if (state.tracks[i].groupId === newGid) lastMember = i;
      }
      if (lastMember >= 0) state.tracks.splice(lastMember + 1, 0, item);
      else state.tracks.push(item);
    } else {
      delete t.groupId;
    }
    normalizeTrackGroupContiguity();
    renderTrackList();
    redrawAll();
  }

  function removeTrack(id) {
    markUserEdited();
    state.tracks = state.tracks.filter((t) => t.id !== id);
    dropTrackData(id);
    if (state.activePopoverTrackId === id) closeTrackPopover();
    normalizeTrackGroupContiguity();
    if (!state.tracks.some((t) => !isTrackInCollapsedGroup(t) && isModelSignalTrack(t))) cancelKindFetch("model");
    if (!state.tracks.some((t) => !isTrackInCollapsedGroup(t) && t.kind === "model_2d")) cancelKindFetch("model2d");
    if (!state.tracks.some((t) => !isTrackInCollapsedGroup(t) && (t.kind === "hic" || t.kind === "model_hic"))) {
      cancelKindFetch("hic");
      state.hicHoverAnchors = null;
    }
    renderTrackList();
    syncSidebarActiveStates();
    redrawAll();
  }

  function moveTrack(id, delta) {
    normalizeTrackGroupContiguity();
    const idx = state.tracks.findIndex((t) => t.id === id);
    if (idx < 0) return;
    const t = state.tracks[idx];
    const gid = t.groupId && state.trackGroups[t.groupId] ? t.groupId : null;

    if (gid) {
      let gStart = idx;
      while (gStart > 0 && state.tracks[gStart - 1].groupId === gid) gStart--;
      let gEnd = idx + 1;
      while (gEnd < state.tracks.length && state.tracks[gEnd].groupId === gid) gEnd++;
      const target = idx + delta;
      if (target >= gStart && target < gEnd) {
        // Reorder inside its own group.
        markUserEdited();
        const [item] = state.tracks.splice(idx, 1);
        state.tracks.splice(target, 0, item);
        renderTrackList();
        redrawAll();
        return;
      }
      // Stepping past the top or bottom boundary of its group detaches it cleanly right outside.
      markUserEdited();
      delete t.groupId;
      if (t.scaleMode === `group:${gid}`) t.scaleMode = "auto";
      const [item] = state.tracks.splice(idx, 1);
      const outPos = delta < 0 ? gStart : gEnd - 1;
      state.tracks.splice(outPos, 0, item);
      normalizeTrackGroupContiguity();
      renderTrackList();
      redrawAll();
      return;
    }

    // Loose track: jump over an entire adjacent group block so groups stay contiguous.
    const units = getTopLevelTrackUnits();
    const uIdx = units.findIndex((u) => u.type === "track" && u.trackId === id);
    const targetUIdx = uIdx + delta;
    if (uIdx < 0 || targetUIdx < 0 || targetUIdx >= units.length) return;
    markUserEdited();
    const [movedUnit] = units.splice(uIdx, 1);
    units.splice(targetUIdx, 0, movedUnit);
    const nextTracks = [];
    for (const unit of units) {
      nextTracks.push(...state.tracks.slice(unit.startIdx, unit.endIdx));
    }
    state.tracks = nextTracks;
    renderTrackList();
    redrawAll();
  }

  /* Drag an entire Track Group block by its header grip to reorder among top-level units. */
  function beginGroupDrag(e, groupId, blockEl) {
    if (e.button !== 0) return;
    e.preventDefault();
    normalizeTrackGroupContiguity();
    const container = el.tracksContainer;
    const units = getTopLevelTrackUnits();
    const unitEls = Array.from(container.querySelectorAll(":scope > .track-row, :scope > .track-group-block"));
    const fromUIdx = units.findIndex((u) => u.type === "group" && u.groupId === groupId);
    if (fromUIdx < 0 || units.length < 2 || unitEls.length !== units.length) return;

    closeTrackPopover();
    const marker = document.createElement("div");
    marker.className = "track-drop-marker";
    container.appendChild(marker);
    blockEl.classList.add("drag-source");
    document.body.classList.add("is-reordering");

    let insertUIdx = fromUIdx;
    let lastY = e.clientY;
    const place = () => {
      insertUIdx = unitEls.length;
      for (let i = 0; i < unitEls.length; i++) {
        const r = unitEls[i].getBoundingClientRect();
        if (lastY < r.top + r.height / 2) {
          insertUIdx = i;
          break;
        }
      }
      const cRect = container.getBoundingClientRect();
      const edge =
        insertUIdx < unitEls.length
          ? unitEls[insertUIdx].getBoundingClientRect().top
          : unitEls[unitEls.length - 1].getBoundingClientRect().bottom;
      marker.style.top = `${Math.max(0, edge - cRect.top + container.scrollTop - 1)}px`;
    };
    const onMove = (ev) => {
      lastY = ev.clientY;
      const cRect = container.getBoundingClientRect();
      if (lastY < cRect.top + 28) container.scrollTop -= 18;
      else if (lastY > cRect.bottom - 28) container.scrollTop += 18;
      place();
    };
    const finish = (commit) => {
      window.removeEventListener("mousemove", onMove);
      window.removeEventListener("mouseup", onUp);
      window.removeEventListener("keydown", onKey, true);
      window.removeEventListener("blur", onBlur);
      marker.remove();
      blockEl.classList.remove("drag-source");
      document.body.classList.remove("is-reordering");
      if (!commit) return;
      const curUnits = getTopLevelTrackUnits();
      const curFrom = curUnits.findIndex((u) => u.type === "group" && u.groupId === groupId);
      if (curFrom !== fromUIdx || curUnits.length !== units.length) return;
      const target = insertUIdx > fromUIdx ? insertUIdx - 1 : insertUIdx;
      if (target === fromUIdx) return;
      markUserEdited();
      const [moved] = curUnits.splice(fromUIdx, 1);
      curUnits.splice(target, 0, moved);
      const nextTracks = [];
      for (const u of curUnits) {
        nextTracks.push(...state.tracks.slice(u.startIdx, u.endIdx));
      }
      state.tracks = nextTracks;
      renderTrackList();
      redrawAll();
    };
    const onUp = () => finish(true);
    const onBlur = () => finish(false);
    const onKey = (ev) => {
      if (ev.key === "Escape") {
        ev.stopPropagation();
        finish(false);
      }
    };
    window.addEventListener("mousemove", onMove);
    window.addEventListener("mouseup", onUp);
    window.addEventListener("keydown", onKey, true);
    window.addEventListener("blur", onBlur);
    place();
  }

  /* Drag an individual track by its grip: reorder loosely, within a group, out of a group, or into another group. */
  function beginTrackDrag(e, trackId, row) {
    if (e.button !== 0) return;
    e.preventDefault();
    normalizeTrackGroupContiguity();
    const container = el.tracksContainer;
    const fromIdx = state.tracks.findIndex((t) => t.id === trackId);
    if (fromIdx < 0 || state.tracks.length < 1) return;

    const unitEls = Array.from(container.querySelectorAll(":scope > .track-row, :scope > .track-group-block"));
    const units = getTopLevelTrackUnits();
    if (unitEls.length !== units.length) return;

    closeTrackPopover();
    const marker = document.createElement("div");
    marker.className = "track-drop-marker";
    container.appendChild(marker);
    row.classList.add("drag-source");
    document.body.classList.add("is-reordering");

    let chosen = { trackIdx: fromIdx, groupId: state.tracks[fromIdx].groupId || null, blockEl: null };
    let highlightedBlock = null;
    let lastY = e.clientY;

    const clearHighlight = () => {
      if (highlightedBlock) {
        highlightedBlock.classList.remove("drop-into-group");
        highlightedBlock = null;
      }
    };

    const place = () => {
      const cRect = container.getBoundingClientRect();
      let picked = null;
      let edgeY = unitEls[unitEls.length - 1].getBoundingClientRect().bottom;

      for (let ui = 0; ui < units.length; ui++) {
        const u = units[ui];
        const elU = unitEls[ui];
        const r = elU.getBoundingClientRect();

        if (u.type === "track") {
          if (lastY < r.top + r.height / 2) {
            picked = { trackIdx: u.startIdx, groupId: null, blockEl: null };
            edgeY = r.top;
            break;
          }
          if (lastY <= r.bottom) {
            picked = { trackIdx: u.endIdx, groupId: null, blockEl: null };
            edgeY = r.bottom;
            break;
          }
        } else {
          // Group block: top strip of header inserts before group (ungrouped); header body inserts inside at top;
          // child rows reorder inside group; bottom margin of block inserts after group (ungrouped).
          const hdr = elU.querySelector(":scope > .track-group-header");
          const hRect = hdr ? hdr.getBoundingClientRect() : r;
          if (lastY < hRect.top + hRect.height * 0.35) {
            picked = { trackIdx: u.startIdx, groupId: null, blockEl: null };
            edgeY = r.top;
            break;
          }
          if (lastY <= hRect.bottom) {
            picked = { trackIdx: u.startIdx, groupId: u.groupId, blockEl: elU };
            edgeY = hRect.bottom;
            break;
          }
          const childRows = Array.from(elU.querySelectorAll(":scope > .track-group-body > .track-row"));
          let matchedChild = false;
          for (let ci = 0; ci < childRows.length; ci++) {
            const cr = childRows[ci].getBoundingClientRect();
            const isLast = ci === childRows.length - 1;
            if (lastY < cr.top + cr.height / 2) {
              picked = { trackIdx: u.startIdx + ci, groupId: u.groupId, blockEl: elU };
              edgeY = cr.top;
              matchedChild = true;
              break;
            }
            if (lastY <= cr.bottom) {
              if (isLast && lastY > cr.bottom - Math.min(16, cr.height * 0.28)) {
                picked = { trackIdx: u.endIdx, groupId: null, blockEl: null };
              } else {
                picked = { trackIdx: u.startIdx + ci + 1, groupId: u.groupId, blockEl: elU };
              }
              edgeY = cr.bottom;
              matchedChild = true;
              break;
            }
          }
          if (matchedChild) break;
          if (lastY <= r.bottom) {
            picked = { trackIdx: u.endIdx, groupId: null, blockEl: null };
            edgeY = r.bottom;
            break;
          }
        }
      }

      if (!picked) {
        picked = { trackIdx: state.tracks.length, groupId: null, blockEl: null };
        edgeY = unitEls[unitEls.length - 1].getBoundingClientRect().bottom;
      }

      chosen = picked;
      clearHighlight();
      if (chosen.blockEl) {
        highlightedBlock = chosen.blockEl;
        highlightedBlock.classList.add("drop-into-group");
      }
      marker.style.top = `${Math.max(0, edgeY - cRect.top + container.scrollTop - 1)}px`;
    };

    const onMove = (ev) => {
      lastY = ev.clientY;
      const cRect = container.getBoundingClientRect();
      if (lastY < cRect.top + 28) container.scrollTop -= 16;
      else if (lastY > cRect.bottom - 28) container.scrollTop += 16;
      place();
    };
    const finish = (commit) => {
      window.removeEventListener("mousemove", onMove);
      window.removeEventListener("mouseup", onUp);
      window.removeEventListener("keydown", onKey, true);
      window.removeEventListener("blur", onBlur);
      marker.remove();
      clearHighlight();
      row.classList.remove("drag-source");
      document.body.classList.remove("is-reordering");
      if (!commit) return;
      const cur = state.tracks.findIndex((t) => t.id === trackId);
      if (cur !== fromIdx) return;
      const item = state.tracks[cur];
      const oldGid = item.groupId || null;
      const newGid = chosen.groupId && state.trackGroups[chosen.groupId] ? chosen.groupId : null;
      const target = chosen.trackIdx > fromIdx ? chosen.trackIdx - 1 : chosen.trackIdx;
      if (target === fromIdx && oldGid === newGid) return;

      markUserEdited();
      state.tracks.splice(fromIdx, 1);
      state.tracks.splice(Math.max(0, Math.min(state.tracks.length, target)), 0, item);
      if (oldGid !== newGid) {
        if (oldGid && item.scaleMode === `group:${oldGid}`) item.scaleMode = "auto";
        if (newGid) {
          item.groupId = newGid;
          if (state.trackGroups[newGid]?.sharedScale && isScalableSignalTrack(item)) {
            item.scaleMode = `group:${newGid}`;
          }
        } else {
          delete item.groupId;
        }
      }
      normalizeTrackGroupContiguity();
      renderTrackList();
      redrawAll();
    };
    const onUp = () => finish(true);
    const onBlur = () => finish(false);
    const onKey = (ev) => {
      if (ev.key === "Escape") {
        ev.stopPropagation();
        finish(false);
      }
    };
    window.addEventListener("mousemove", onMove);
    window.addEventListener("mouseup", onUp);
    window.addEventListener("keydown", onKey, true);
    window.addEventListener("blur", onBlur);
    place();
  }

  let groupTitleClickTimer = null;

  /* Render Track Rows DOM */
  function renderTrackList() {
    if (groupTitleClickTimer) {
      clearTimeout(groupTitleClickTimer);
      groupTitleClickTimer = null;
    }
    scheduleAutoSave();
    const container = el.tracksContainer;
    if (state.tracks.length === 0) {
      container.innerHTML = `
        <div class="empty-tracks">
          <h3>No tracks loaded</h3>
          <p>Pick tracks or interval sets in the explorer on the left, or create one from the <strong>+ Add</strong> menu.</p>
          <div class="empty-actions">
            <button type="button" class="btn btn-accent btn-sm" data-empty-act="browse">Browse tracks</button>
            <button type="button" class="btn btn-ghost btn-sm" data-empty-act="expr">Live expression</button>
            <button type="button" class="btn btn-ghost btn-sm" data-empty-act="pssm">Motif scan</button>
            <button type="button" class="btn btn-ghost btn-sm" data-empty-act="defaults">Load starter tracks</button>
          </div>
        </div>`;
      container.querySelector('[data-empty-act="browse"]').addEventListener("click", () => {
        document.querySelector('.stab[data-tab="tracks"]')?.click();
        el.sidebarSearch.focus();
      });
      container.querySelector('[data-empty-act="expr"]').addEventListener("click", () => openModal("expr"));
      container.querySelector('[data-empty-act="pssm"]').addEventListener("click", () => openModal("pssm"));
      container.querySelector('[data-empty-act="defaults"]').addEventListener("click", () => {
        loadDefaultStarterTracks();
        renderTrackList();
        scheduleFetch(0);
      });
      return;
    }

    normalizeTrackGroupContiguity();
    container.innerHTML = "";

    const buildTrackRowElement = (t) => {
      const row = document.createElement("div");
      row.className = "track-row";
      row.dataset.tid = t.id;
      const maxH = t.kind === "heatmap" || t.kind === "fragments" || t.kind === "model_2d" || t.kind === "hic" || t.kind === "model_hic" ? 640 : 420;
      row.style.height = `${Math.max(36, Math.min(maxH, safeNum(t.height, 80)))}px`;

      const gutter = document.createElement("div");
      gutter.className = "track-gutter";

      // Row 1: color dot (or colormap swatch) + title + actions
      const head = document.createElement("div");
      head.className = "track-head-row";
      const titleTip = t.description ? `${t.label}\n${t.description}` : t.label;
      const hasSettings =
        t.kind === "track" || t.kind === "expr" || t.kind === "pwm" || t.kind === "heatmap" || t.kind === "model" || t.kind === "fragments" || t.kind === "model_2d" || t.kind === "hic" || t.kind === "model_hic";
      const swatchHtml =
        t.kind === "heatmap"
          ? `<span class="hm-swatch" style="background:${HM_SWATCH_GRADIENTS[t.colormap] || HM_SWATCH_GRADIENTS.viridis}" title="Colormap: ${escapeHtml(t.colormap || "viridis")}"></span>`
          : t.kind === "fragments"
          ? `<span class="hm-swatch" style="background:linear-gradient(90deg,#d73027 50%,#4575b4 50%)" title="2D FragmentStore (red=left, blue=right)"></span>`
          : t.kind === "model_2d"
          ? `<span class="hm-swatch" style="background:linear-gradient(90deg,#a855f7 0%,#d73027 50%,#4575b4 100%)" title="Predicted 2D V-plot (${escapeHtml(t.modelAlias || "")})"></span>`
          : t.kind === "hic" || t.kind === "model_hic"
          ? `<span class="hm-swatch" style="background:${HM_SWATCH_GRADIENTS[t.colormap || (t.diffMode || t.norm === "oe" ? "bwr" : "fall")] || HM_SWATCH_GRADIENTS.fall}" title="2D Contact Map (${escapeHtml(t.colormap || "fall")})"></span>`
          : `<span class="color-dot" style="background:${safeColor(t.color)}" title="Click to change color"></span>`;
      head.innerHTML = `
        <span class="track-grip" title="Drag to reorder" aria-hidden="true"><svg width="6" height="12" viewBox="0 0 6 12" fill="currentColor"><circle cx="1.2" cy="2" r="1.1"/><circle cx="4.8" cy="2" r="1.1"/><circle cx="1.2" cy="6" r="1.1"/><circle cx="4.8" cy="6" r="1.1"/><circle cx="1.2" cy="10" r="1.1"/><circle cx="4.8" cy="10" r="1.1"/></svg></span>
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

      head.querySelector(".track-grip").addEventListener("mousedown", (e) => beginTrackDrag(e, t.id, row));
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

      if (t.kind === "track" || t.kind === "expr" || t.kind === "pwm" || t.kind === "model") {
        // Bin size dropdown
        const binSel = document.createElement("select");
        binSel.className = "mini-select";
        binSel.title = "Bin size / iterator resolution";
        const curBinStr = String(t.binsize);
        let foundPreset = false;
        for (const opt of BIN_OPTIONS) {
          if (opt.value === "native" && t.kind !== "track" && t.kind !== "model") continue;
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
        } else if (t.kind === "model") {
          const fnSel = document.createElement("select");
          fnSel.className = "mini-select";
          fnSel.title = "Model bin aggregation function";
          for (const fn of MODEL_FUNC_OPTIONS) {
            const o = document.createElement("option");
            o.value = fn;
            o.textContent = fn;
            if (fn === (t.func || "avg")) o.selected = true;
            fnSel.appendChild(o);
          }
          fnSel.addEventListener("change", () => {
            t.func = fnSel.value;
            scheduleFetch(0);
          });
          ctrlRow.appendChild(fnSel);

          const mtag = document.createElement("span");
          mtag.className = t.editId ? "mini-badge ml-pending" : "mini-badge group-badge";
          mtag.textContent = t.editId ? "KO" : "ML";
          mtag.title = t.vtrackName ? `vtrack: ${t.vtrackName}` : `${t.modelAlias}:${t.head}`;
          mtag.addEventListener("click", (e) => {
            e.stopPropagation();
            openTrackPopover(t.id, mtag);
          });
          ctrlRow.appendChild(mtag);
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
          if (t.scaleMode === "fixed") {
            sc.textContent = "fixed";
            sc.title = "Fixed Y-scale — click to adjust";
          } else if (t.scaleMode.startsWith("group:") && state.trackGroups[t.scaleMode.slice(6)]) {
            const gObj = state.trackGroups[t.scaleMode.slice(6)];
            sc.textContent = "sync";
            sc.title = `Synced Y-axis with group "${gObj.label}" — click to adjust`;
          } else {
            sc.textContent = t.scaleMode.replace("group:", "grp ");
            sc.title = "Click to adjust Y-scale";
          }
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
      } else if (t.kind === "fragments") {
        const featSel = document.createElement("select");
        featSel.className = "mini-select";
        featSel.title = "Fragment feature to plot";
        for (const [val, lbl] of [
          ["cuts", "L/R cuts"],
          ["cuts_left", "Left only"],
          ["cuts_right", "Right only"],
          ["midpoint", "Midpoints"],
        ]) {
          const o = document.createElement("option");
          o.value = val;
          o.textContent = lbl;
          if (val === (t.feature || "cuts")) o.selected = true;
          featSel.appendChild(o);
        }
        featSel.addEventListener("change", () => {
          const oldTag = t.feature === "midpoint" ? "mid" : t.feature === "cuts_left" ? "left" : t.feature === "cuts_right" ? "right" : "cuts";
          const oldDef = `${t.fragAlias} (${oldTag})`;
          t.feature = featSel.value;
          const newTag = t.feature === "midpoint" ? "mid" : t.feature === "cuts_left" ? "left" : t.feature === "cuts_right" ? "right" : "cuts";
          if (!t.label || t.label === oldDef) {
            t.label = `${t.fragAlias} (${newTag})`;
          }
          markUserEdited();
          renderTrackList();
          scheduleFetch(0);
        });
        ctrlRow.appendChild(featSel);

        const modeSel = document.createElement("select");
        modeSel.className = "mini-select";
        modeSel.title = "Render mode (Auto switches to 2D density when zoomed far out)";
        for (const [val, lbl] of [
          ["auto", "Auto"],
          ["scatter", "Dots"],
          ["density", "Density"],
        ]) {
          const o = document.createElement("option");
          o.value = val;
          o.textContent = lbl;
          if (val === (t.renderMode || "auto")) o.selected = true;
          modeSel.appendChild(o);
        }
        modeSel.addEventListener("change", () => {
          t.renderMode = modeSel.value;
          scheduleFetch(0);
        });
        ctrlRow.appendChild(modeSel);

        const lenBadge = document.createElement("span");
        lenBadge.className = "mini-badge frag-badge";
        lenBadge.textContent = `${t.minLen ?? 20}\u2013${t.maxLen ?? 300}bp`;
        lenBadge.title = "Click to adjust fragment length range, dot size, and opacity";
        lenBadge.addEventListener("click", (e) => {
          e.stopPropagation();
          openTrackPopover(t.id, lenBadge);
        });
        ctrlRow.appendChild(lenBadge);

        const cnt = document.createElement("span");
        cnt.className = "mini-badge";
        cnt.id = `badge_eff_${t.id}`;
        cnt.textContent = "--";
        ctrlRow.appendChild(cnt);
      } else if (t.kind === "model_2d") {
        const featSel = document.createElement("select");
        featSel.className = "mini-select";
        featSel.title = "Predicted 2D fragment feature";
        for (const [val, lbl] of [
          ["cuts", "L/R cuts"],
          ["cuts_left", "Left only"],
          ["cuts_right", "Right only"],
          ["midpoint", "Midpoints"],
        ]) {
          const o = document.createElement("option");
          o.value = val;
          o.textContent = lbl;
          if (val === (t.feature || "cuts")) o.selected = true;
          featSel.appendChild(o);
        }
        featSel.addEventListener("change", () => {
          const oldTag = t.feature === "midpoint" ? "mid" : t.feature === "cuts_left" ? "left" : t.feature === "cuts_right" ? "right" : "cuts";
          const oldDef = `${t.modelAlias} (${oldTag})`;
          t.feature = featSel.value;
          const newTag = t.feature === "midpoint" ? "mid" : t.feature === "cuts_left" ? "left" : t.feature === "cuts_right" ? "right" : "cuts";
          if (!t.label || t.label === oldDef) {
            t.label = `${t.modelAlias} (${newTag})`;
          }
          markUserEdited();
          renderTrackList();
          scheduleFetch(0);
        });
        ctrlRow.appendChild(featSel);

        if (t.editId) {
          const diffBtn = document.createElement("button");
          diffBtn.type = "button";
          diffBtn.className = "tiny-btn";
          diffBtn.style.cssText = "width:auto;padding:0 5px;font-size:10px;";
          diffBtn.textContent = t.diffMode ? "\u0394" : "KO";
          diffBtn.title = "Toggle between Edited 2D prediction and signed Delta (Edited - WT)";
          diffBtn.addEventListener("click", () => {
            const editRec = t.editId ? (state.meta?.seq_edits || []).find((e) => e.id === t.editId) : null;
            const koDef = `${t.modelAlias} 2D [${editRec?.name || t.editId}]`;
            const diffDef = `\u0394 2D ${t.modelAlias} (${editRec?.name || t.editId} - WT)`;
            t.diffMode = !t.diffMode;
            if (!t.label || t.label === koDef || t.label === diffDef) {
              t.label = t.diffMode ? diffDef : koDef;
            }
            markUserEdited();
            renderTrackList();
            scheduleFetch(0);
          });
          ctrlRow.appendChild(diffBtn);
        } else {
          const biasBtn = document.createElement("button");
          biasBtn.type = "button";
          biasBtn.className = "tiny-btn";
          biasBtn.style.cssText = "width:auto;padding:0 5px;font-size:10px;";
          biasBtn.textContent = t.biasFree ? "no-bias" : "full";
          biasBtn.title = "Toggle MNase sequence bias (full in-vivo vs bias-free biophysical 2D V-plot)";
          biasBtn.addEventListener("click", () => {
            t.biasFree = !t.biasFree;
            renderTrackList();
            scheduleFetch(0);
          });
          ctrlRow.appendChild(biasBtn);
        }

        const lenBadge = document.createElement("span");
        lenBadge.className = "mini-badge frag-badge";
        lenBadge.textContent = `${t.minLen ?? 20}\u2013${t.maxLen ?? 300}bp`;
        lenBadge.title = "Click to adjust length range, scale, contrast, or bias-free mode";
        lenBadge.addEventListener("click", (e) => {
          e.stopPropagation();
          openTrackPopover(t.id, lenBadge);
        });
        ctrlRow.appendChild(lenBadge);

        const cnt = document.createElement("span");
        cnt.className = "mini-badge";
        cnt.id = `badge_eff_${t.id}`;
        cnt.textContent = "--";
        ctrlRow.appendChild(cnt);
      } else if (t.kind === "hic") {
        const binSel = document.createElement("select");
        binSel.className = "mini-select";
        binSel.title = "2D contact bin size";
        const curBinStr = String(t.binsize ?? "auto");
        let foundPreset = false;
        for (const opt of HIC_BIN_OPTIONS) {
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
            const val = prompt("Enter 2D bin size in base pairs (integer >= 100):", "5000");
            const num = parseInt(val, 10);
            if (num >= 1) {
              t.binsize = num;
              markUserEdited();
              renderTrackList();
              scheduleFetch(0);
            } else {
              binSel.value = String(t.binsize ?? "auto");
            }
            return;
          }
          t.binsize = binSel.value === "auto" ? "auto" : parseInt(binSel.value, 10);
          markUserEdited();
          scheduleFetch(0);
        });
        ctrlRow.appendChild(binSel);

        const fnSel = document.createElement("select");
        fnSel.className = "mini-select";
        fnSel.title = "2D bin aggregation function";
        for (const fn of HIC_FUNC_OPTIONS) {
          const o = document.createElement("option");
          o.value = fn;
          o.textContent = fn;
          if (fn === (t.func || "auto")) o.selected = true;
          fnSel.appendChild(o);
        }
        fnSel.addEventListener("change", () => {
          t.func = fnSel.value;
          markUserEdited();
          scheduleFetch(0);
        });
        ctrlRow.appendChild(fnSel);

        const oeBtn = document.createElement("button");
        oeBtn.type = "button";
        oeBtn.className = "tiny-btn";
        oeBtn.style.cssText = "width:auto;padding:0 5px;font-size:10px;";
        oeBtn.textContent = t.norm === "oe" ? "O/E" : "raw";
        oeBtn.title = "Toggle distance-normalized Observed/Expected (log2 O/E)";
        oeBtn.addEventListener("click", () => {
          t.norm = t.norm === "oe" ? "none" : "oe";
          if (t.norm === "oe" && (!t.colormap || t.colormap === "fall" || t.colormap === "whiteRed")) {
            t.colormap = "bwr";
          } else if (t.norm !== "oe" && t.colormap === "bwr") {
            t.colormap = "fall";
          }
          markUserEdited();
          renderTrackList();
          scheduleFetch(0);
        });
        ctrlRow.appendChild(oeBtn);

        const modeSel = document.createElement("select");
        modeSel.className = "mini-select";
        modeSel.title = "Contact display style: triangle heatmap, curved arcs, or both";
        for (const [val, lbl] of [
          ["triangle", "\u25b2 Tri"],
          ["arcs", "\u2312 Arcs"],
          ["both", "Tri+Arcs"],
        ]) {
          const o = document.createElement("option");
          o.value = val;
          o.textContent = lbl;
          if (val === (t.displayMode || "triangle")) o.selected = true;
          modeSel.appendChild(o);
        }
        modeSel.addEventListener("change", () => {
          t.displayMode = modeSel.value;
          markUserEdited();
          redrawAll();
          scheduleAutoSave();
        });
        ctrlRow.appendChild(modeSel);

        const oriBtn = document.createElement("button");
        oriBtn.type = "button";
        oriBtn.className = "tiny-btn";
        oriBtn.style.cssText = "width:auto;padding:0 4px;font-size:10px;";
        oriBtn.textContent = t.orientation === "inverted" ? "\u25bc" : "\u25b2";
        oriBtn.title = "Flip triangle / arcs upright vs inverted (mirror comparison)";
        oriBtn.addEventListener("click", () => {
          t.orientation = t.orientation === "inverted" ? "upright" : "inverted";
          markUserEdited();
          renderTrackList();
          redrawAll();
        });
        ctrlRow.appendChild(oriBtn);

        const cnt = document.createElement("span");
        cnt.className = "mini-badge";
        cnt.id = `badge_eff_${t.id}`;
        cnt.textContent = "--";
        cnt.addEventListener("click", (e) => {
          e.stopPropagation();
          openTrackPopover(t.id, cnt);
        });
        ctrlRow.appendChild(cnt);
      } else if (t.kind === "model_hic") {
        if (t.editId) {
          const diffBtn = document.createElement("button");
          diffBtn.type = "button";
          diffBtn.className = "tiny-btn";
          diffBtn.style.cssText = "width:auto;padding:0 5px;font-size:10px;";
          diffBtn.textContent = t.diffMode ? "\u0394" : "KO";
          diffBtn.title = "Toggle between Edited Hi-C prediction and signed Delta (Edited - WT)";
          diffBtn.addEventListener("click", () => {
            t.diffMode = !t.diffMode;
            t.colormap = t.diffMode ? "bwr" : "fall";
            markUserEdited();
            renderTrackList();
            scheduleFetch(0);
          });
          ctrlRow.appendChild(diffBtn);
        }

        const modeSel = document.createElement("select");
        modeSel.className = "mini-select";
        modeSel.title = "Contact display style: triangle heatmap, curved arcs, or both";
        for (const [val, lbl] of [
          ["triangle", "\u25b2 Tri"],
          ["arcs", "\u2312 Arcs"],
          ["both", "Tri+Arcs"],
        ]) {
          const o = document.createElement("option");
          o.value = val;
          o.textContent = lbl;
          if (val === (t.displayMode || "triangle")) o.selected = true;
          modeSel.appendChild(o);
        }
        modeSel.addEventListener("change", () => {
          t.displayMode = modeSel.value;
          markUserEdited();
          redrawAll();
          scheduleAutoSave();
        });
        ctrlRow.appendChild(modeSel);

        const oriBtn = document.createElement("button");
        oriBtn.type = "button";
        oriBtn.className = "tiny-btn";
        oriBtn.style.cssText = "width:auto;padding:0 4px;font-size:10px;";
        oriBtn.textContent = t.orientation === "inverted" ? "\u25bc" : "\u25b2";
        oriBtn.title = "Flip triangle / arcs upright vs inverted (mirror comparison)";
        oriBtn.addEventListener("click", () => {
          t.orientation = t.orientation === "inverted" ? "upright" : "inverted";
          markUserEdited();
          renderTrackList();
          redrawAll();
        });
        ctrlRow.appendChild(oriBtn);

        const mtag = document.createElement("span");
        mtag.className = t.editId ? "mini-badge ml-pending" : "mini-badge group-badge";
        mtag.textContent = t.diffMode ? "\u0394 Hi-C" : "AG Hi-C";
        mtag.title = `${t.modelAlias}:${t.head} — click to configure`;
        mtag.addEventListener("click", (e) => {
          e.stopPropagation();
          openTrackPopover(t.id, mtag);
        });
        ctrlRow.appendChild(mtag);

        const cnt = document.createElement("span");
        cnt.className = "mini-badge";
        cnt.id = `badge_eff_${t.id}`;
        cnt.textContent = "--";
        cnt.addEventListener("click", (e) => {
          e.stopPropagation();
          openTrackPopover(t.id, cnt);
        });
        ctrlRow.appendChild(cnt);
      } else if (t.kind === "interval") {
        const colSel = document.createElement("select");
        colSel.className = "mini-select";
        colSel.id = `ivcolor_${t.id}`;
        colSel.title = "Colour intervals by a column of the interval set";
        colSel.setAttribute("aria-label", "Colour intervals by");
        colSel.addEventListener("change", () => {
          t.colorBy = colSel.value;
          markUserEdited();
          redrawAll();
          scheduleAutoSave();
        });
        ctrlRow.appendChild(colSel);
        syncIntervalColorSelect(t, colSel);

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
          const maxH = t.kind === "heatmap" || t.kind === "fragments" || t.kind === "model_2d" || t.kind === "hic" || t.kind === "model_hic" ? 640 : 420;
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
      return row;
    };

    const units = getTopLevelTrackUnits();
    for (const u of units) {
      if (u.type === "track") {
        container.appendChild(buildTrackRowElement(state.tracks[u.startIdx]));
      } else {
        const grp = state.trackGroups[u.groupId];
        const members = state.tracks.slice(u.startIdx, u.endIdx);
        const block = document.createElement("div");
        block.className = "track-group-block" + (grp.collapsed ? " collapsed" : "");
        block.dataset.gid = grp.id;
        block.style.setProperty("--grp-color", safeColor(grp.color));

        const hdr = document.createElement("div");
        hdr.className = "track-group-header";
        hdr.dataset.gid = grp.id;
        hdr.innerHTML = `
          <span class="group-grip track-grip" title="Drag entire group to reorder" aria-hidden="true"><svg width="6" height="12" viewBox="0 0 6 12" fill="currentColor"><circle cx="1.2" cy="2" r="1.1"/><circle cx="4.8" cy="2" r="1.1"/><circle cx="1.2" cy="6" r="1.1"/><circle cx="4.8" cy="6" r="1.1"/><circle cx="1.2" cy="10" r="1.1"/><circle cx="4.8" cy="10" r="1.1"/></svg></span>
          <span class="color-dot group-color-dot" style="background:${safeColor(grp.color)}" title="Click to change group color"></span>
          <button type="button" class="tiny-btn group-toggle-btn" title="${grp.collapsed ? "Expand group" : "Collapse group"}">${grp.collapsed ? "&#9656;" : "&#9662;"}</button>
          <span class="track-group-title" title="${escapeHtml(grp.label)} — click to collapse/expand, double-click to edit">${escapeHtml(grp.label)}</span>
          <span class="track-group-count">${members.length} track${members.length === 1 ? "" : "s"}</span>
          <button type="button" class="group-scale-pill${grp.sharedScale ? " active" : ""}" title="Sync Y-axis autoscale across all tracks in this group">Sync Y</button>
          <div class="track-group-actions">
            <button type="button" class="tiny-btn" data-gact="edit" title="Edit group tracks &amp; settings">&#9998;</button>
            <button type="button" class="tiny-btn" data-gact="up" title="Move whole group up">&#8593;</button>
            <button type="button" class="tiny-btn" data-gact="down" title="Move whole group down">&#8595;</button>
            <button type="button" class="tiny-btn" data-gact="ungroup" title="Ungroup into loose tracks">&#8863;</button>
            <button type="button" class="tiny-btn close" data-gact="remove" title="Remove group and all its tracks">&times;</button>
          </div>`;

        hdr.querySelector(".group-grip").addEventListener("mousedown", (e) => beginGroupDrag(e, grp.id, block));
        hdr.addEventListener("mousedown", (e) => {
          if (e.target === hdr || e.target.classList.contains("track-group-count")) {
            beginGroupDrag(e, grp.id, block);
          }
        });
        const gDot = hdr.querySelector(".group-color-dot");
        gDot.addEventListener("click", (e) => {
          e.stopPropagation();
          const inp = document.createElement("input");
          inp.type = "color";
          inp.value = safeColor(grp.color);
          inp.addEventListener("input", () => {
            grp.color = inp.value;
            gDot.style.background = grp.color;
            block.style.setProperty("--grp-color", grp.color);
            scheduleAutoSave();
          });
          inp.click();
        });
        hdr.querySelector(".group-toggle-btn").addEventListener("click", () => {
          if (groupTitleClickTimer) {
            clearTimeout(groupTitleClickTimer);
            groupTitleClickTimer = null;
          }
          toggleGroupCollapse(grp.id);
        });
        const titleEl = hdr.querySelector(".track-group-title");
        titleEl.addEventListener("click", () => {
          if (groupTitleClickTimer) clearTimeout(groupTitleClickTimer);
          groupTitleClickTimer = setTimeout(() => {
            groupTitleClickTimer = null;
            toggleGroupCollapse(grp.id);
          }, 220);
        });
        titleEl.addEventListener("dblclick", (e) => {
          e.stopPropagation();
          if (groupTitleClickTimer) {
            clearTimeout(groupTitleClickTimer);
            groupTitleClickTimer = null;
          }
          openGroupModal(grp.id);
        });
        hdr.querySelector(".group-scale-pill").addEventListener("click", () => toggleGroupSharedScale(grp.id));
        hdr.querySelector('[data-gact="edit"]').addEventListener("click", () => openGroupModal(grp.id));
        hdr.querySelector('[data-gact="up"]').addEventListener("click", () => moveTrackGroup(grp.id, -1));
        hdr.querySelector('[data-gact="down"]').addEventListener("click", () => moveTrackGroup(grp.id, 1));
        hdr.querySelector('[data-gact="ungroup"]').addEventListener("click", () => ungroupTrackGroup(grp.id));
        hdr.querySelector('[data-gact="remove"]').addEventListener("click", () => removeTrackGroup(grp.id));
        block.appendChild(hdr);

        if (!grp.collapsed) {
          const body = document.createElement("div");
          body.className = "track-group-body";
          for (const mt of members) {
            body.appendChild(buildTrackRowElement(mt));
          }
          block.appendChild(body);
        }
        container.appendChild(block);
      }
    }

    updateTrackBadges();
  }

  /* Fill an interval track's "colour by" dropdown from the columns the server reports for the set. */
  function syncIntervalColorSelect(t, sel = document.getElementById(`ivcolor_${t.id}`)) {
    if (!sel) return;
    const idata = state.data.intervals[t.intervalName];
    const cols = ((idata && idata.columns) || []).filter((c) => c.kind === "cat" || c.kind === "num");
    const cur = t.colorBy || "auto";
    const auto = R.resolveIntervalColorBy(idata, { colorBy: "auto" });
    const opts = [
      ["auto", auto ? `Colour: auto (${auto.name})` : "Colour: auto"],
      ["none", "Single colour"],
      ...cols.map((c) => [c.name, `by ${c.name}`]),
    ];
    // Keep a saved choice selectable before the first response for this set arrives.
    if (!opts.some(([v]) => v === cur)) opts.push([cur, `by ${cur}`]);
    const sig = JSON.stringify(opts);
    if (sel.dataset.sig !== sig) {
      sel.dataset.sig = sig;
      sel.innerHTML = "";
      for (const [value, label] of opts) {
        const o = document.createElement("option");
        o.value = value;
        o.textContent = label;
        sel.appendChild(o);
      }
    }
    sel.value = cur;
  }

  function updateTrackBadges() {
    for (const t of state.tracks) {
      if (t.kind === "interval") syncIntervalColorSelect(t);
      const badge = document.getElementById(`badge_eff_${t.id}`);
      if (!badge) continue;
      badge.classList.remove("clamped", "err-badge", "ml-pending");

      if (t.kind === "track" || t.kind === "expr" || t.kind === "pwm" || t.kind === "heatmap" || t.kind === "model") {
        const td = state.data.signals[t.id];
        if (state.modelPending[t.id]) {
          badge.textContent = "ML\u2026";
          badge.title = "Running live ML model inference...";
          badge.classList.add("ml-pending");
        } else if (!td) {
          badge.textContent = "...";
        } else if (td.mode === "zoom_in" || td.zoom_required) {
          badge.textContent = "zoom in";
          badge.title = td.message || "Zoom in to run live ML model";
          badge.classList.add("clamped");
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
      } else if (t.kind === "fragments") {
        const fd = state.data.fragments[t.id];
        if (!fd) badge.textContent = "...";
        else if (fd.error) {
          badge.textContent = "error";
          badge.title = fd.error;
          badge.classList.add("err-badge");
        } else {
          const nf = fd.n_fragments || 0;
          const nfStr = nf >= 1000 ? `${(nf / 1000).toFixed(1)}k` : String(nf);
          badge.textContent = fd.mode === "density" ? `${nfStr} (2D)` : `${nfStr} frags`;
          badge.title = `${nf.toLocaleString()} fragments (${fd.min_len}\u2013${fd.max_len} bp)${fd.n_points ? ` \u2022 ${fd.n_points.toLocaleString()} unique dots` : ""}${fd.subsampled ? " (subsampled)" : ""}`;
        }
      } else if (t.kind === "model_2d") {
        const fd = state.data.fragments[t.id];
        if (state.model2dPending[t.id]) {
          badge.textContent = "ML\u2026";
          badge.title = "Running live 2D V-plot prediction...";
          badge.classList.add("ml-pending");
        } else if (!fd) {
          badge.textContent = "...";
        } else if (fd.mode === "zoom_in" || fd.zoom_required) {
          badge.textContent = "zoom in";
          badge.title = fd.message || "Zoom in to predict 2D V-plot";
          badge.classList.add("clamped");
        } else if (fd.error) {
          badge.textContent = "error";
          badge.title = fd.error;
          badge.classList.add("err-badge");
        } else if (fd.mode === "density_diff") {
          badge.textContent = "\u0394 2D";
          badge.title = `Signed 2D delta (${fd.scale}, max |delta|=${R.formatVal(fd.max_abs)})`;
          badge.classList.add("ml-pending");
        } else {
          badge.textContent = fd.bias_free ? "no-bias" : "pred 2D";
          badge.title = `Predicted 2D (${fd.scale}${fd.bias_free ? ", bias-free" : ""}, trained ${fd.model_len_min}\u2013${fd.model_len_max} bp, sum=${R.formatVal(fd.total_signal)})`;
        }
      } else if (t.kind === "hic") {
        const hd = state.data.hic[t.id];
        if (state.hicPending[t.id]) {
          badge.textContent = "2D\u2026";
          badge.title = "Querying Misha 2D contact track...";
        } else if (!hd) {
          badge.textContent = "...";
        } else if (hd.error) {
          badge.textContent = "error";
          badge.title = hd.error;
          badge.classList.add("err-badge");
        } else if (hd.clamped) {
          badge.textContent = `${formatBinShort(hd.requested_binsize)}\u2192${formatBinShort(hd.effective_binsize)}`;
          badge.title = `Clamped to ${formatBinShort(hd.effective_binsize)} (${hd.n_bins}\u00d7${hd.n_bins}, ${hd.count} cells)`;
          badge.classList.add("clamped");
        } else {
          badge.textContent = formatBinShort(hd.effective_binsize);
          badge.title = `2D bin ${formatBinShort(hd.effective_binsize)} (${hd.n_bins}\u00d7${hd.n_bins}, ${hd.func}${hd.norm === "oe" ? ", O/E" : ""}, ${hd.count} cells)`;
        }
      } else if (t.kind === "model_hic") {
        const hd = state.data.hic[t.id];
        if (state.hicPending[t.id]) {
          badge.textContent = "ML\u2026";
          badge.title = "Running AlphaGenome 2D contact map prediction...";
          badge.classList.add("ml-pending");
        } else if (!hd) {
          badge.textContent = "...";
        } else if (hd.error) {
          badge.textContent = "error";
          badge.title = hd.error;
          badge.classList.add("err-badge");
        } else {
          const winLbl = hd.window_span >= 1000000 ? `${(hd.window_span / 1000000).toFixed(1).replace(/\.0$/, "")}Mb` : `${Math.round((hd.window_span || 0) / 1000)}kb`;
          badge.textContent = `${formatBinShort(hd.effective_binsize)} \u00b7 ${winLbl}`;
          badge.title = `${hd.is_diff ? "\u0394 Hi-C (Edited - WT)" : "Predicted Hi-C"} @ ${formatBinShort(hd.effective_binsize)} over ${winLbl} window${hd.warning ? "\n" + hd.warning : ""}`;
          if (hd.is_diff) badge.classList.add("ml-pending");
        }
      } else if (t.kind === "genes") {
        const gd = state.data.genes;
        if (gd?.error) {
          badge.textContent = "error";
          badge.title = gd.error;
          badge.classList.add("err-badge");
        } else {
          badge.textContent = gd ? `${gd.total} genes` : "--";
        }
      } else if (t.kind === "interval") {
        const idata = state.data.intervals[t.intervalName];
        if (!idata) badge.textContent = "--";
        else if (idata.error) {
          badge.textContent = "error";
          badge.title = idata.error;
          badge.classList.add("err-badge");
        } else if (idata.mode === "density") badge.textContent = `density (${idata.total.toLocaleString()})`;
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

    if (t.kind === "hic" || t.kind === "model_hic") {
      const isModelHic = t.kind === "model_hic";
      const m = isModelHic ? state.modelMap[t.modelAlias] : null;
      const hicHeads = m?.hic_heads || [];
      const curCmap = t.colormap || (t.diffMode || t.norm === "oe" ? "bwr" : "fall");
      const maxDistChoices = [
        ["auto", "Auto (fit viewport / window)"],
        ["50000", "50 kb"],
        ["100000", "100 kb"],
        ["250000", "250 kb"],
        ["500000", "500 kb"],
        ["1000000", "1 Mb"],
        ["2000000", "2 Mb"],
        ["full", "Full viewport span"],
      ];
      const curMd = String(t.maxDist || "auto");
      pop.innerHTML = `
        <div class="popover-title">
          <span>${escapeHtml(t.label)}</span>
          <button class="tiny-btn" id="pop-close">&times;</button>
        </div>
        ${
          isModelHic && hicHeads.length > 0
            ? `<div class="popover-field" style="margin-bottom:8px;">
                <label>AlphaGenome Contact Map (${hicHeads.length})</label>
                <select id="pop-hic-head">
                  ${hicHeads
                    .map(
                      (h) =>
                        `<option value="${escapeHtml(h.name)}" ${h.name === t.head ? "selected" : ""}>${escapeHtml(h.label)}</option>`
                    )
                    .join("")}
                </select>
              </div>`
            : ""
        }
        <div class="popover-grid">
          <div class="popover-field">
            <label>Display Style</label>
            <select id="pop-hic-display">
              <option value="triangle" ${(t.displayMode || "triangle") === "triangle" ? "selected" : ""}>Triangle heatmap</option>
              <option value="arcs" ${t.displayMode === "arcs" ? "selected" : ""}>Curved arcs (loops)</option>
              <option value="both" ${t.displayMode === "both" ? "selected" : ""}>Triangle + Arcs overlay</option>
            </select>
          </div>
          <div class="popover-field">
            <label>Orientation</label>
            <select id="pop-hic-ori">
              <option value="upright" ${t.orientation !== "inverted" ? "selected" : ""}>Upright \u25b2</option>
              <option value="inverted" ${t.orientation === "inverted" ? "selected" : ""}>Inverted \u25bc (mirror)</option>
            </select>
          </div>
        </div>
        <div id="pop-hic-arc-opts" class="popover-grid ${(t.displayMode || "triangle") === "triangle" ? "hidden" : ""}">
          <div class="popover-field">
            <label>Top Arcs (max)</label>
            <input id="pop-hic-topk" type="number" min="10" max="500" step="10" value="${safeNum(t.arcTopK, 80)}" />
          </div>
          <div class="popover-field">
            <label>Arc Ranking</label>
            <select id="pop-hic-arcrank">
              <option value="enriched" ${(t.arcRank || "enriched") === "enriched" ? "selected" : ""}>Distance-enriched (loops)</option>
              <option value="raw" ${t.arcRank === "raw" ? "selected" : ""}>Raw contact score</option>
            </select>
          </div>
        </div>
        <div class="popover-grid">
          <div class="popover-field">
            <label>Colormap</label>
            <select id="pop-hic-cmap">
              <option value="fall" ${curCmap === "fall" ? "selected" : ""}>Fall (Hi-C)</option>
              <option value="whiteRed" ${curCmap === "whiteRed" ? "selected" : ""}>White–Red</option>
              <option value="viridis" ${curCmap === "viridis" ? "selected" : ""}>Viridis</option>
              <option value="inferno" ${curCmap === "inferno" ? "selected" : ""}>Inferno</option>
              <option value="magma" ${curCmap === "magma" ? "selected" : ""}>Magma</option>
              <option value="bwr" ${curCmap === "bwr" ? "selected" : ""}>Blue–White–Red (diff)</option>
              <option value="rdbu" ${curCmap === "rdbu" ? "selected" : ""}>RdBu (diverging)</option>
            </select>
          </div>
          <div class="popover-field">
            <label>Max Distance</label>
            <select id="pop-hic-md">
              ${maxDistChoices
                .map(([v, l]) => `<option value="${v}" ${curMd === v ? "selected" : ""}>${l}</option>`)
                .join("")}
            </select>
          </div>
        </div>
        <div class="popover-grid">
          <div class="popover-field">
            <label>Contrast Gain</label>
            <input id="pop-hic-contrast" type="number" min="0.25" max="4" step="0.25" value="${safeNum(t.contrast, 1.0)}" />
          </div>
          <div class="popover-field">
            <label>Value Transform</label>
            <select id="pop-hic-xform">
              <option value="none" ${(t.transform || "none") === "none" ? "selected" : ""}>Linear</option>
              <option value="log1p" ${t.transform === "log1p" ? "selected" : ""}>log1p (counts)</option>
            </select>
          </div>
        </div>
        <div class="popover-field" style="margin-bottom:8px;">
          <label>Color Scale</label>
          <select id="pop-hic-scale">
            <option value="p98" ${(t.scaleMode || "p98") === "p98" ? "selected" : ""}>Auto (98th %ile)</option>
            <option value="p95" ${t.scaleMode === "p95" ? "selected" : ""}>Auto (95th %ile)</option>
            <option value="minmax" ${t.scaleMode === "minmax" ? "selected" : ""}>Min–Max</option>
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
            <input id="pop-ymax" type="number" step="any" value="${safeNum(t.yMax, 5)}" />
          </div>
        </div>
        <div class="popover-field" style="margin-bottom:8px;">
          <label>Track Group</label>
          <select id="pop-group">
            <option value="" ${!t.groupId ? "selected" : ""}>None (ungrouped)</option>
            ${Object.values(state.trackGroups || {})
              .map(
                (g) =>
                  `<option value="${escapeHtml(g.id)}" ${t.groupId === g.id ? "selected" : ""}>${escapeHtml(g.label)}</option>`
              )
              .join("")}
            <option value="__new__">+ New group…</option>
          </select>
        </div>
        ${
          !isModelHic
            ? `<label class="check-row"><input id="pop-hic-oe" type="checkbox" ${t.norm === "oe" ? "checked" : ""}/> <span>Distance-normalized Observed / Expected (log2 O/E)</span></label>`
            : `<div style="margin-top:6px;padding-top:6px;border-top:1px solid var(--border-subtle);">
                <button id="pop-hic-perturb" class="btn btn-accent btn-sm" style="width:100%" type="button">+ Perturb / Compare \u0394 Hi-C on ${escapeHtml(t.modelAlias)}</button>
              </div>`
        }`;

      const rect = anchorEl.getBoundingClientRect();
      pop.classList.remove("hidden");
      const popRect = pop.getBoundingClientRect();
      pop.style.top = `${Math.max(8, Math.min(window.innerHeight - popRect.height - 12, rect.bottom + 6))}px`;
      pop.style.left = `${Math.min(window.innerWidth - popRect.width - 12, Math.max(8, rect.left))}px`;

      pop.querySelector("#pop-close").addEventListener("click", closeTrackPopover);
      const headSel = pop.querySelector("#pop-hic-head");
      if (headSel) {
        headSel.addEventListener("change", () => {
          const nextHead = headSel.value;
          const hm = hicHeads.find((x) => x.name === nextHead);
          const nice = hm?.label || nextHead;
          t.head = nextHead;
          const editRec = t.editId ? (state.meta?.seq_edits || []).find((e) => e.id === t.editId) : null;
          t.label = t.diffMode
            ? `\u0394 Hi-C ${t.modelAlias} · ${nice} (${editRec?.name || t.editId} - WT)`
            : editRec
            ? `${t.modelAlias} · ${nice} [${editRec.name}]`
            : `${t.modelAlias} · ${nice}`;
          markUserEdited();
          renderTrackList();
          scheduleFetch(0);
        });
      }
      pop.querySelector("#pop-hic-display").addEventListener("change", (e) => {
        t.displayMode = e.target.value;
        pop.querySelector("#pop-hic-arc-opts")?.classList.toggle("hidden", t.displayMode === "triangle");
        markUserEdited();
        renderTrackList();
        redrawAll();
      });
      pop.querySelector("#pop-hic-topk").addEventListener("change", (e) => {
        const v = parseInt(e.target.value, 10);
        t.arcTopK = Math.max(10, Math.min(500, Number.isFinite(v) ? v : 80));
        e.target.value = String(t.arcTopK);
        markUserEdited();
        redrawAll();
        scheduleAutoSave();
      });
      pop.querySelector("#pop-hic-arcrank").addEventListener("change", (e) => {
        t.arcRank = e.target.value;
        markUserEdited();
        redrawAll();
        scheduleAutoSave();
      });
      pop.querySelector("#pop-hic-cmap").addEventListener("change", (e) => {
        t.colormap = e.target.value;
        markUserEdited();
        renderTrackList();
        redrawAll();
      });
      pop.querySelector("#pop-hic-ori").addEventListener("change", (e) => {
        t.orientation = e.target.value;
        markUserEdited();
        renderTrackList();
        redrawAll();
      });
      pop.querySelector("#pop-hic-md").addEventListener("change", (e) => {
        const v = e.target.value;
        t.maxDist = v === "auto" || v === "full" ? v : parseInt(v, 10);
        markUserEdited();
        redrawAll();
        scheduleAutoSave();
        if (!isModelHic) scheduleFetch(0);
      });
      pop.querySelector("#pop-hic-contrast").addEventListener("change", (e) => {
        const v = parseFloat(e.target.value);
        t.contrast = Math.max(0.25, Math.min(4, Number.isFinite(v) ? v : 1.0));
        markUserEdited();
        redrawAll();
        scheduleAutoSave();
      });
      pop.querySelector("#pop-hic-scale").addEventListener("change", (e) => {
        t.scaleMode = e.target.value;
        pop.querySelector("#pop-fixed-row").classList.toggle("hidden", t.scaleMode !== "fixed");
        markUserEdited();
        redrawAll();
        scheduleAutoSave();
      });
      pop.querySelector("#pop-hic-xform").addEventListener("change", (e) => {
        t.transform = e.target.value;
        markUserEdited();
        redrawAll();
        scheduleAutoSave();
      });
      pop.querySelector("#pop-ymin").addEventListener("change", (e) => {
        t.yMin = parseFloat(e.target.value);
        markUserEdited();
        redrawAll();
        scheduleAutoSave();
      });
      pop.querySelector("#pop-ymax").addEventListener("change", (e) => {
        t.yMax = parseFloat(e.target.value);
        markUserEdited();
        redrawAll();
        scheduleAutoSave();
      });
      pop.querySelector("#pop-group")?.addEventListener("change", (e) => {
        const v = e.target.value;
        if (v === "__new__") {
          const name = prompt("New Track Group name:", t.label || "Hi-C Group");
          if (!name || !name.trim()) {
            e.target.value = t.groupId || "";
            return;
          }
          const gid = genId("grp");
          state.trackGroups[gid] = {
            id: gid,
            label: name.trim(),
            color: safeColor(t.color || nextColor()),
            collapsed: false,
            sharedScale: false,
          };
          assignTrackToGroup(t.id, gid);
          closeTrackPopover();
          return;
        }
        assignTrackToGroup(t.id, v || null);
        closeTrackPopover();
      });
      const oeChk = pop.querySelector("#pop-hic-oe");
      if (oeChk) {
        oeChk.addEventListener("change", () => {
          t.norm = oeChk.checked ? "oe" : "none";
          if (t.norm === "oe" && (t.colormap === "fall" || t.colormap === "whiteRed")) t.colormap = "bwr";
          else if (t.norm !== "oe" && t.colormap === "bwr") t.colormap = "fall";
          markUserEdited();
          renderTrackList();
          scheduleFetch(0);
        });
      }
      pop.querySelector("#pop-hic-perturb")?.addEventListener("click", () => {
        closeTrackPopover();
        openModelModal("perturb", { modelAlias: t.modelAlias, plotHic: true, hicHead: t.head });
      });
      return;
    }

    if (t.kind === "fragments") {
      pop.innerHTML = `
        <div class="popover-title">
          <span>${escapeHtml(t.label)}</span>
          <button class="tiny-btn" id="pop-close">&times;</button>
        </div>
        <div class="popover-grid">
          <div class="popover-field">
            <label>Min Length (bp)</label>
            <input id="pop-fmin" type="number" min="1" max="2000" step="10" value="${safeNum(t.minLen, 20)}" />
          </div>
          <div class="popover-field">
            <label>Max Length (bp)</label>
            <input id="pop-fmax" type="number" min="10" max="5000" step="10" value="${safeNum(t.maxLen, 300)}" />
          </div>
        </div>
        <div class="popover-grid">
          <div class="popover-field">
            <label>Dot Size (px)</label>
            <input id="pop-fsize" type="number" min="1.2" max="5" step="0.2" value="${safeNum(t.dotSize, 2.2)}" />
          </div>
          <div class="popover-field">
            <label>Dot Opacity</label>
            <input id="pop-falpha" type="number" min="0.1" max="0.95" step="0.05" value="${safeNum(t.dotAlpha, 0.48)}" />
          </div>
        </div>
        <div style="display:flex;gap:4px;margin-top:4px;flex-wrap:wrap;">
          <button type="button" class="chip" data-fpreset="20,150">Sub-nuc (20\u2013150)</button>
          <button type="button" class="chip" data-fpreset="20,300">Default (20\u2013300)</button>
          <button type="button" class="chip" data-fpreset="20,500">Wide (20\u2013500)</button>
        </div>`;

      const rect = anchorEl.getBoundingClientRect();
      pop.classList.remove("hidden");
      const popRect = pop.getBoundingClientRect();
      pop.style.top = `${Math.max(8, Math.min(window.innerHeight - popRect.height - 12, rect.bottom + 6))}px`;
      pop.style.left = `${Math.min(window.innerWidth - popRect.width - 12, Math.max(8, rect.left))}px`;

      pop.querySelector("#pop-close").addEventListener("click", closeTrackPopover);
      const applyLenRange = () => {
        const rawMn = parseInt(pop.querySelector("#pop-fmin").value, 10);
        const rawMx = parseInt(pop.querySelector("#pop-fmax").value, 10);
        const mn = Math.max(1, Math.min(4994, Number.isFinite(rawMn) ? rawMn : 20));
        const mx = Math.max(mn + 5, Math.min(5000, Number.isFinite(rawMx) ? rawMx : 300));
        t.minLen = mn;
        t.maxLen = mx;
        pop.querySelector("#pop-fmin").value = String(mn);
        pop.querySelector("#pop-fmax").value = String(mx);
        markUserEdited();
        renderTrackList();
        scheduleFetch(0);
      };
      pop.querySelector("#pop-fmin").addEventListener("change", applyLenRange);
      pop.querySelector("#pop-fmax").addEventListener("change", applyLenRange);
      pop.querySelector("#pop-fsize").addEventListener("change", (e) => {
        const v = parseFloat(e.target.value);
        t.dotSize = Math.max(1.2, Math.min(5, Number.isFinite(v) ? v : 2.2));
        markUserEdited();
        redrawAll();
        scheduleAutoSave();
      });
      pop.querySelector("#pop-falpha").addEventListener("change", (e) => {
        const v = parseFloat(e.target.value);
        t.dotAlpha = Math.max(0.1, Math.min(0.95, Number.isFinite(v) ? v : 0.48));
        markUserEdited();
        redrawAll();
        scheduleAutoSave();
      });
      pop.querySelectorAll("[data-fpreset]").forEach((btn) => {
        btn.addEventListener("click", () => {
          const [mn, mx] = btn.dataset.fpreset.split(",").map((v) => parseInt(v, 10));
          pop.querySelector("#pop-fmin").value = String(mn);
          pop.querySelector("#pop-fmax").value = String(mx);
          applyLenRange();
        });
      });
      return;
    }

    if (t.kind === "model_2d") {
      const m = state.modelMap[t.modelAlias];
      const nMin = safeNum(m?.vplot_len_min, 40);
      const nMax = safeNum(m?.vplot_len_max, 296);
      pop.innerHTML = `
        <div class="popover-title">
          <span>${escapeHtml(t.label)}</span>
          <button class="tiny-btn" id="pop-close">&times;</button>
        </div>
        <div class="popover-grid">
          <div class="popover-field">
            <label>Min Length (bp)</label>
            <input id="pop-m2min" type="number" min="1" max="2000" step="4" value="${safeNum(t.minLen, 20)}" />
          </div>
          <div class="popover-field">
            <label>Max Length (bp)</label>
            <input id="pop-m2max" type="number" min="10" max="5000" step="4" value="${safeNum(t.maxLen, 300)}" />
          </div>
        </div>
        <div class="popover-grid">
          <div class="popover-field">
            <label>Output Scale</label>
            <select id="pop-m2scale">
              <option value="expected" ${(t.scale || "expected") === "expected" ? "selected" : ""}>Expected counts</option>
              <option value="prob" ${t.scale === "prob" ? "selected" : ""}>Probability</option>
            </select>
          </div>
          <div class="popover-field">
            <label>Contrast Gain</label>
            <input id="pop-m2contrast" type="number" min="0.25" max="4" step="0.25" value="${safeNum(t.contrast, 1.0)}" />
          </div>
        </div>
        <label class="check-row" style="margin-top:4px;">
          <input id="pop-m2bias" type="checkbox" ${t.biasFree ? "checked" : ""} />
          <span>Bias-free (remove MNase sequence bias)</span>
        </label>
        <div style="display:flex;gap:4px;margin-top:4px;flex-wrap:wrap;">
          <button type="button" class="chip" data-m2preset="20,150">Sub-nuc (20\u2013150)</button>
          <button type="button" class="chip" data-m2preset="20,300">Matched (20\u2013300)</button>
          <button type="button" class="chip" data-m2preset="${nMin},${nMax}">Native (${nMin}\u2013${nMax})</button>
        </div>
        <div style="margin-top:6px;padding-top:6px;border-top:1px solid var(--border-subtle);">
          <button id="pop-m2-perturb" class="btn btn-accent btn-sm" style="width:100%" type="button">+ Perturb / Compare 2D KO on ${escapeHtml(t.modelAlias)}</button>
        </div>`;

      const rect = anchorEl.getBoundingClientRect();
      pop.classList.remove("hidden");
      const popRect = pop.getBoundingClientRect();
      pop.style.top = `${Math.max(8, Math.min(window.innerHeight - popRect.height - 12, rect.bottom + 6))}px`;
      pop.style.left = `${Math.min(window.innerWidth - popRect.width - 12, Math.max(8, rect.left))}px`;

      pop.querySelector("#pop-close").addEventListener("click", closeTrackPopover);
      const applyM2Len = () => {
        const rawMn = parseInt(pop.querySelector("#pop-m2min").value, 10);
        const rawMx = parseInt(pop.querySelector("#pop-m2max").value, 10);
        const mn = Math.max(1, Math.min(4991, Number.isFinite(rawMn) ? rawMn : 20));
        const mx = Math.max(mn + 8, Math.min(5000, Number.isFinite(rawMx) ? rawMx : 300));
        t.minLen = mn;
        t.maxLen = mx;
        pop.querySelector("#pop-m2min").value = String(mn);
        pop.querySelector("#pop-m2max").value = String(mx);
        markUserEdited();
        renderTrackList();
        scheduleFetch(0);
      };
      pop.querySelector("#pop-m2min").addEventListener("change", applyM2Len);
      pop.querySelector("#pop-m2max").addEventListener("change", applyM2Len);
      pop.querySelector("#pop-m2scale").addEventListener("change", (e) => {
        t.scale = e.target.value;
        markUserEdited();
        scheduleFetch(0);
      });
      pop.querySelector("#pop-m2contrast").addEventListener("change", (e) => {
        const v = parseFloat(e.target.value);
        t.contrast = Math.max(0.25, Math.min(4, Number.isFinite(v) ? v : 1.0));
        markUserEdited();
        redrawAll();
        scheduleAutoSave();
      });
      pop.querySelector("#pop-m2bias").addEventListener("change", (e) => {
        t.biasFree = e.target.checked;
        markUserEdited();
        renderTrackList();
        scheduleFetch(0);
      });
      pop.querySelectorAll("[data-m2preset]").forEach((btn) => {
        btn.addEventListener("click", () => {
          const [mn, mx] = btn.dataset.m2preset.split(",").map((v) => parseInt(v, 10));
          pop.querySelector("#pop-m2min").value = String(mn);
          pop.querySelector("#pop-m2max").value = String(mx);
          applyM2Len();
        });
      });
      pop.querySelector("#pop-m2-perturb").addEventListener("click", () => {
        closeTrackPopover();
        openModelModal("perturb", { modelAlias: t.modelAlias, plot2d: true });
      });
      return;
    }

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
      pop.style.top = `${Math.max(8, Math.min(window.innerHeight - popRect.height - 12, rect.bottom + 6))}px`;
      pop.style.left = `${Math.min(window.innerWidth - popRect.width - 12, Math.max(8, rect.left))}px`;

      pop.querySelector("#pop-close").addEventListener("click", closeTrackPopover);
      pop.querySelector("#pop-hm-cmap").addEventListener("change", (e) => {
        t.colormap = e.target.value;
        markUserEdited();
        renderTrackList();
        redrawAll();
      });
      pop.querySelector("#pop-hm-xform").addEventListener("change", (e) => {
        t.transform = e.target.value;
        markUserEdited();
        redrawAll();
        scheduleAutoSave();
      });
      pop.querySelector("#pop-hm-scale").addEventListener("change", (e) => {
        t.scaleMode = e.target.value;
        pop.querySelector("#pop-fixed-row").classList.toggle("hidden", t.scaleMode !== "fixed");
        markUserEdited();
        redrawAll();
        scheduleAutoSave();
      });
      pop.querySelector("#pop-ymin").addEventListener("change", (e) => {
        t.yMin = parseFloat(e.target.value);
        markUserEdited();
        redrawAll();
        scheduleAutoSave();
      });
      pop.querySelector("#pop-ymax").addEventListener("change", (e) => {
        t.yMax = parseFloat(e.target.value);
        markUserEdited();
        redrawAll();
        scheduleAutoSave();
      });
      pop.querySelector("#pop-hm-labels").addEventListener("change", (e) => {
        t.showLabels = e.target.checked;
        markUserEdited();
        redrawAll();
        scheduleAutoSave();
      });
      pop.querySelector("#pop-nan0").addEventListener("change", (e) => {
        t.nanAsZero = e.target.checked;
        markUserEdited();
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
            ${
              t.groupId && state.trackGroups[t.groupId]
                ? `<option value="group:${escapeHtml(t.groupId)}" ${t.scaleMode === `group:${t.groupId}` ? "selected" : ""}>Group Sync (${escapeHtml(state.trackGroups[t.groupId].label)})</option>`
                : ""
            }
            <option value="group:A" ${t.scaleMode === "group:A" ? "selected" : ""}>Group Autoscale A</option>
            <option value="group:B" ${t.scaleMode === "group:B" ? "selected" : ""}>Group Autoscale B</option>
            <option value="group:C" ${t.scaleMode === "group:C" ? "selected" : ""}>Group Autoscale C</option>
            <option value="fixed" ${t.scaleMode === "fixed" ? "selected" : ""}>Fixed Min/Max</option>
          </select>
        </div>
      </div>
      <div class="popover-field" style="margin-bottom:8px;">
        <label>Track Group</label>
        <select id="pop-group">
          <option value="" ${!t.groupId ? "selected" : ""}>None (ungrouped)</option>
          ${Object.values(state.trackGroups || {})
            .map(
              (g) =>
                `<option value="${escapeHtml(g.id)}" ${t.groupId === g.id ? "selected" : ""}>${escapeHtml(g.label)}</option>`
            )
            .join("")}
          <option value="__new__">+ New group…</option>
        </select>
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
        t.kind === "track" || t.kind === "model"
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
          : t.kind === "model"
          ? `<div style="margin-top:6px;padding-top:6px;border-top:1px solid var(--border-subtle);display:flex;flex-direction:column;gap:5px;">
              ${t.vtrackName ? `<div style="font-family:var(--font-mono);font-size:10px;color:var(--text-dim);">vtrack: ${escapeHtml(t.vtrackName)}</div>` : ""}
              <button id="pop-model-perturb" class="btn btn-accent btn-sm" style="width:100%" type="button">+ Perturb / Compare KO on ${escapeHtml(t.modelAlias)}:${escapeHtml(t.head)}</button>
            </div>`
          : ""
      }
    `;

    const rect = anchorEl.getBoundingClientRect();
    pop.classList.remove("hidden");
    const popRect = pop.getBoundingClientRect();
    const top = Math.max(8, Math.min(window.innerHeight - popRect.height - 12, rect.bottom + 6));
    const left = Math.min(window.innerWidth - popRect.width - 12, Math.max(8, rect.left));
    pop.style.top = `${top}px`;
    pop.style.left = `${left}px`;

    pop.querySelector("#pop-close").addEventListener("click", closeTrackPopover);
    pop.querySelector("#pop-style").addEventListener("change", (e) => {
      t.style = e.target.value;
      markUserEdited();
      redrawAll();
      scheduleAutoSave();
    });
    pop.querySelector("#pop-scale").addEventListener("change", (e) => {
      t.scaleMode = e.target.value;
      pop.querySelector("#pop-fixed-row").classList.toggle("hidden", t.scaleMode !== "fixed");
      markUserEdited();
      renderTrackList();
      redrawAll();
    });
    const popGrpSel = pop.querySelector("#pop-group");
    if (popGrpSel) {
      popGrpSel.addEventListener("change", (e) => {
        const val = e.target.value;
        if (val === "__new__") {
          const name = prompt("New track group name:", t.label || "Group");
          if (name && name.trim()) {
            const gid = genId("grp");
            state.trackGroups[gid] = {
              id: gid,
              label: name.trim(),
              color: nextColor(),
              collapsed: false,
              sharedScale: false,
            };
            assignTrackToGroup(t.id, gid);
            closeTrackPopover();
          } else {
            popGrpSel.value = t.groupId || "";
          }
          return;
        }
        assignTrackToGroup(t.id, val || null);
        closeTrackPopover();
      });
    }
    pop.querySelector("#pop-ymin").addEventListener("change", (e) => {
      t.yMin = parseFloat(e.target.value);
      markUserEdited();
      redrawAll();
      scheduleAutoSave();
    });
    pop.querySelector("#pop-ymax").addEventListener("change", (e) => {
      t.yMax = parseFloat(e.target.value);
      markUserEdited();
      redrawAll();
      scheduleAutoSave();
    });
    pop.querySelector("#pop-smooth").addEventListener("change", (e) => {
      const v = parseInt(e.target.value, 10);
      t.smoothWindow = Math.max(0, Math.min(500, Number.isFinite(v) ? v : 0));
      markUserEdited();
      redrawAll();
      scheduleAutoSave();
    });
    pop.querySelector("#pop-hlines").addEventListener("change", (e) => {
      const statLines = (t.hlines || []).filter((h) => h && h.stat);
      const existingFixed = (t.hlines || []).filter((h) => h && !h.stat && h.y !== undefined && h.y !== null);
      const usedIdx = new Set();
      const parsedY = String(e.target.value || "")
        .split(/[,\s]+/)
        .map((s) => s.trim())
        .filter(Boolean)
        .map(Number)
        .filter(Number.isFinite)
        .map((y) => {
          const matchIdx = existingFixed.findIndex((h, i) => !usedIdx.has(i) && Number(h.y) === y);
          if (matchIdx >= 0) {
            usedIdx.add(matchIdx);
            return { ...existingFixed[matchIdx], y };
          }
          return { y, color: "#94a3b8", linetype: "dashed" };
        });
      t.hlines = [...parsedY, ...statLines];
      markUserEdited();
      redrawAll();
      scheduleAutoSave();
    });
    pop.querySelector("#pop-log").addEventListener("change", (e) => {
      t.logScale = e.target.checked;
      markUserEdited();
      redrawAll();
      scheduleAutoSave();
    });
    pop.querySelector("#pop-zscore").addEventListener("change", (e) => {
      t.zscore = e.target.checked;
      markUserEdited();
      redrawAll();
      scheduleAutoSave();
    });
    pop.querySelector("#pop-nan0").addEventListener("change", (e) => {
      t.nanAsZero = e.target.checked;
      markUserEdited();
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

    const perturbBtn = pop.querySelector("#pop-model-perturb");
    if (perturbBtn) {
      perturbBtn.addEventListener("click", () => {
        closeTrackPopover();
        openModelModal("perturb", { modelAlias: t.modelAlias, head: t.head });
      });
    }

    const exprBox = pop.querySelector("#pop-expr");
    if (exprBox) {
      exprBox.addEventListener("change", () => {
        const nextExpr = exprBox.value.trim();
        if (!nextExpr) {
          exprBox.value = t.expr || "";
          setStatus("Expression cannot be empty");
          return;
        }
        const prevExpr = t.expr;
        t.expr = nextExpr;
        if (!t.label || t.label === prevExpr) t.label = nextExpr;
        t.description = `Live expression: ${nextExpr}`;
        markUserEdited();
        renderTrackList();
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
        if (!state.tracks.includes(t)) return;
        if (res.value !== null && Number.isFinite(res.value)) {
          t.scaleMode = "fixed";
          t.yMin = 0;
          t.yMax = Number(res.value.toPrecision(4));
          markUserEdited();
          if (state.activePopoverTrackId === trackId && pop.isConnected) {
            const scEl = pop.querySelector("#pop-scale");
            const fxEl = pop.querySelector("#pop-fixed-row");
            const loEl = pop.querySelector("#pop-ymin");
            const hiEl = pop.querySelector("#pop-ymax");
            if (scEl) scEl.value = "fixed";
            if (fxEl) fxEl.classList.remove("hidden");
            if (loEl) loEl.value = t.yMin;
            if (hiEl) hiEl.value = t.yMax;
          }
          renderTrackList();
          redrawAll();
        }
        if (state.activePopoverTrackId === trackId && btn.isConnected) {
          btn.textContent = `99th %ile = ${R.formatVal(res.value)}`;
        }
      } catch (err) {
        if (state.activePopoverTrackId === trackId && btn.isConnected) {
          btn.textContent = `Error: ${err.message}`;
        }
      }
    });
  }

  function scheduleHoverRedraw() {
    if (state.hoverRafId != null) return;
    state.hoverRafId = requestAnimationFrame(() => {
      state.hoverRafId = null;
      redrawAll();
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
      const regionArmed = state.regionArmed;
      if (trackId && !e.shiftKey && !e.altKey && !regionArmed) {
        const td = state.data.signals[trackId] || state.data.fragments[trackId];
        if (td && (td.mode === "zoom_in" || td.zoom_required) && td.max_span) {
          e.preventDefault();
          const mid = Math.floor((state.start + state.end) / 2);
          const want = Math.max(100, Math.floor(td.max_span * 0.85));
          navigateTo(state.chrom, mid - Math.floor(want / 2), mid + Math.ceil(want / 2));
          return;
        }
      }
      // Alt + click on a motif hit or heatmap row acts on it; with a drag, Alt selects a region instead,
      // so the click action waits for mouse-up.
      let altClick = null;
      if (e.altKey && trackId && !regionArmed) {
        const t = state.tracks.find((tr) => tr.id === trackId);
        if (t && t.kind === "pssm_hits") {
          const rect = wrap.getBoundingClientRect();
          const x = e.clientX - rect.left;
          const y = e.clientY - rect.top;
          const boxes = state.hitBoxes[t.id] || [];
          const box = boxes.find((b) => x >= b.x0 && x <= b.x1 && y >= b.y0 && y <= b.y1);
          if (box && box.hit) {
            const chrom = state.chrom;
            altClick = () =>
              openModelModal("perturb", {
                chrom,
                start: box.hit.start,
                end: box.hit.end,
                name: `${sanitizeIdent(t.label.replace(/\s*hits$/i, ""))}_KO_${box.hit.start}`,
              });
          }
        }
        if (t && t.kind === "heatmap") {
          const rect = wrap.getBoundingClientRect();
          const x = e.clientX - rect.left;
          const y = e.clientY - rect.top;
          const coord = Math.floor(state.start + (x / Math.max(1, rect.width)) * (state.end - state.start));
          const hit = R.hitTestHeatmap(state.data.signals[t.id], coord, y, rect.height);
          if (hit && hit.trackName) {
            altClick = () => {
              const idx = state.tracks.findIndex((tr) => tr.id === t.id);
              if (idx < 0) return;
              if (state.trackMap[hit.trackName]) {
                addSignalTrack(hit.trackName, { label: hit.rowName, insertAt: idx + 1 });
              } else {
                addExpressionTrack({ label: hit.rowName, expr: hit.trackName, insertAt: idx + 1 });
              }
              setStatus(`Opened "${hit.rowName}" as wiggle track`);
            };
          }
        }
      }
      closeTrackPopover();
      const rect = wrap.getBoundingClientRect();
      dragStartX = e.clientX - rect.left;
      panStartCoord = state.start;
      panEndCoord = state.end;
      // 'region' keeps the dragged span as the selected region; 'select' (Shift) zooms to it.
      dragMode = regionArmed || e.altKey ? "region" : e.shiftKey ? "select" : "pan";
      if (dragMode === "region") e.preventDefault(); // no text selection while dragging
      wrap.classList.add(dragMode === "pan" ? "dragging" : "selecting");

      if (dragMode !== "pan") {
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
          syncTopbar({ syncHash: false });
          redrawAll();
        } else {
          state.selection = { x0: dragStartX, x1: Math.max(0, Math.min(w, x)) };
          redrawAll();
        }
      };

      const cleanupDrag = () => {
        window.removeEventListener("mousemove", onMove);
        window.removeEventListener("mouseup", onUp);
        window.removeEventListener("blur", onBlur);
        wrap.classList.remove("dragging", "selecting");
      };

      const onBlur = () => {
        cleanupDrag();
        if (dragMode === "pan" && (state.start !== panStartCoord || state.end !== panEndCoord)) {
          state.start = panStartCoord;
          state.end = panEndCoord;
          syncTopbar({ syncHash: true });
        }
        state.selection = null;
        dragMode = null;
        redrawAll();
      };

      const onUp = (ev) => {
        cleanupDrag();
        if (dragMode === "pan") {
          if (state.start !== panStartCoord || state.end !== panEndCoord) {
            navigateTo(state.chrom, state.start, state.end, { pushHistory: true, immediate: true });
          } else {
            writeUrlHash();
          }
        } else if (state.selection) {
          const w = Math.max(1, rect.width);
          const sx0 = Math.min(state.selection.x0, state.selection.x1);
          const sx1 = Math.max(state.selection.x0, state.selection.x1);
          state.selection = null;
          if (dragMode === "region") {
            if (sx1 - sx0 > 3) {
              const r = regionFromPixels(sx0, sx1, w, state.start, state.end, state.chromSizes[state.chrom]);
              setRegion({ chrom: state.chrom, start: r.start, end: r.end }, { openMenu: true, anchor: { x: ev.clientX, y: ev.clientY } });
              setStatus(
                `Selected ${state.chrom}:${R.formatCoord(r.start)}-${R.formatCoord(r.end)} (${R.formatBp(r.end - r.start)}). Use the Region menu to zoom, copy or mutate it; Esc clears.`
              );
            } else {
              // A click, not a drag: the selected region (if any) is kept, and an armed selector stays armed.
              redrawAll();
              if (altClick) altClick();
            }
          } else if (sx1 - sx0 > 6) {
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
      window.addEventListener("blur", onBlur);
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
      const hoverTr = trackId ? state.tracks.find((tr) => tr.id === trackId) : null;
      if (hoverTr && (hoverTr.kind === "hic" || hoverTr.kind === "model_hic")) {
        const hit = R.hitTestHic(state.data.hic[hoverTr.id], hoverTr, x, y, w, rect.height, state.start, state.end);
        state.hicHoverAnchors = hit ? { bp1: hit.bp1, bp2: hit.bp2 } : null;
      } else {
        state.hicHoverAnchors = null;
      }
      const coord = Math.floor(state.start + (x / w) * (state.end - state.start));
      el.cursorPosReadout.textContent = `${state.chrom}:${R.formatCoord(coord)}`;
      scheduleHoverRedraw();
      updateHoverTooltip(trackId, x, y, coord, e.clientX, e.clientY, rect.height);
    });

    wrap.addEventListener("mouseleave", () => {
      if (state.hoverRafId != null) {
        cancelAnimationFrame(state.hoverRafId);
        state.hoverRafId = null;
      }
      state.hoverX = null;
      state.hoverY = null;
      state.hoverTrackId = null;
      state.hicHoverAnchors = null;
      el.cursorPosReadout.textContent = "--";
      hideTooltip();
      redrawAll();
    });

    wrap.addEventListener("dblclick", (e) => {
      if (state.regionArmed) return;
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

  // `match_seq` reads along the motif (reverse complement for minus-strand hits); `seq` is
  // always the plus strand. Label whichever is shown so the orientation is unambiguous.
  function hitSequenceForDisplay(h) {
    return h.match_seq
      ? { label: "Sequence (motif 5'\u21923')", seq: h.match_seq }
      : { label: "Sequence (+ strand)", seq: h.seq };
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

    if (t.kind === "hic" || t.kind === "model_hic") {
      const hd = state.data.hic[t.id];
      const hit = R.hitTestHic(hd, t, x, y, getCanvasWidth(), canvasH, state.start, state.end);
      if (!hit) {
        hideTooltip();
        return;
      }
      const valStr = hit.value === null ? "NaN" : (hit.isDiff && hit.value > 0 ? "+" : "") + R.formatVal(hit.value);
      const valCol = hit.isDiff ? (hit.value > 0 ? "#f87171" : hit.value < 0 ? "#38bdf8" : "#94a3b8") : "";
      const valLbl = hit.isDiff
        ? "\u0394 Contact (KO \u2212 WT)"
        : hd?.norm === "oe"
        ? "log2 O/E"
        : hit.predicted
        ? "Pred contact"
        : `Contact (${hd?.func || "val"})`;
      showTooltip(
        `<div class="tooltip-title">${escapeHtml(t.label)}</div>
         <div class="tooltip-kv"><span class="tooltip-k">Anchor 1</span><span>${escapeHtml(state.chrom)}:${R.formatCoord(hit.bin1Start)}-${R.formatCoord(hit.bin1End)}</span></div>
         <div class="tooltip-kv"><span class="tooltip-k">Anchor 2</span><span>${escapeHtml(state.chrom)}:${R.formatCoord(hit.bin2Start)}-${R.formatCoord(hit.bin2End)}</span></div>
         <div class="tooltip-kv"><span class="tooltip-k">Distance</span><span>${R.formatBp(hit.dist)}</span></div>
         <div class="tooltip-kv"><span class="tooltip-k"${valCol ? ` style="color:${valCol};"` : ""}>${escapeHtml(valLbl)}</span><span>${valStr}</span></div>`,
        clientX,
        clientY
      );
      return;
    }

    if (t.kind === "fragments" || t.kind === "model_2d") {
      const fd = state.data.fragments[t.id];
      const hit = R.hitTestFragments(fd, coord, y, canvasH, state.start, state.end, getCanvasWidth());
      if (!hit) {
        hideTooltip();
        return;
      }
      const rows = [
        `<div class="tooltip-title">${escapeHtml(t.label)}</div>`,
        `<div class="tooltip-kv"><span class="tooltip-k">Position</span><span>${escapeHtml(state.chrom)}:${R.formatCoord(Math.round(coord))}</span></div>`,
        `<div class="tooltip-kv"><span class="tooltip-k">Frag length</span><span>${hit.fragLen} bp</span></div>`,
      ];
      if (hit.diffVal !== undefined) {
        const sign = hit.diffVal > 0 ? "+" : "";
        const col = hit.diffVal > 0 ? "#f87171" : hit.diffVal < 0 ? "#38bdf8" : "#94a3b8";
        rows.push(`<div class="tooltip-kv"><span class="tooltip-k" style="color:${col};">\u0394 (KO \u2212 WT)</span><span>${sign}${R.formatVal(hit.diffVal)}</span></div>`);
      } else {
        const fmt = hit.isContinuous ? (v) => R.formatVal(v) : (v) => String(v);
        const pfx = hit.predicted ? "Pred " : "";
        if (fd?.feature === "midpoint") {
          rows.push(`<div class="tooltip-kv"><span class="tooltip-k">${pfx ? "Pred mid" : "Nearby mid"}</span><span>${fmt(hit.midCount)}</span></div>`);
        } else {
          if (fd?.feature !== "cuts_right") {
            rows.push(`<div class="tooltip-kv"><span class="tooltip-k" style="color:#f87171;">${pfx}Left cuts</span><span>${fmt(hit.leftCount)}</span></div>`);
          }
          if (fd?.feature !== "cuts_left") {
            rows.push(`<div class="tooltip-kv"><span class="tooltip-k" style="color:#60a5fa;">${pfx}Right cuts</span><span>${fmt(hit.rightCount)}</span></div>`);
          }
        }
      }
      showTooltip(rows.join(""), clientX, clientY);
    } else if (t.kind === "heatmap") {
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
    } else if (t.kind === "track" || t.kind === "expr" || t.kind === "pwm" || t.kind === "model") {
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
      const hasModels = (state.meta?.models || []).length > 0;
      const shown = hitSequenceForDisplay(h);
      const html = `
        <div class="tooltip-title">${escapeHtml(t.label)} (${h.strand > 0 ? "+" : "-"} strand)</div>
        <div class="tooltip-kv"><span class="tooltip-k">${shown.label}</span><span style="color:#38bdf8;font-weight:700;">${escapeHtml(shown.seq)}</span></div>
        <div class="tooltip-kv"><span class="tooltip-k">Coords</span><span>${R.formatCoord(h.start)}-${R.formatCoord(h.end)} (${h.end - h.start} bp)</span></div>
        <div class="tooltip-kv"><span class="tooltip-k">Log-likelihood</span><span>${h.score}</span></div>
        <div class="tooltip-kv"><span class="tooltip-k">Match</span><span>${Math.round(h.rel_score * 100)}% of consensus</span></div>
        ${hasModels ? '<div style="color:#c084fc;font-size:10px;margin-top:3px;">Alt+Click to perturb / KO this motif</div>' : ""}`;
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
      if (e.button !== 0) return;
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
    const root = { name: "", children: Object.create(null), leaves: [], total: 0 };
    for (const t of tracks) {
      const parts = t.name.split(".");
      let node = root;
      for (let i = 0; i < parts.length - 1; i++) {
        const p = parts[i];
        if (!node.children[p]) node.children[p] = { name: p, children: Object.create(null), leaves: [], total: 0 };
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

    const makeLeafEl = (leaf) => {
      const isActive = state.tracks.some((t) => t.kind === "track" && t.track === leaf.name);
      const item = document.createElement("div");
      item.className = "tree-leaf" + (isActive ? " active" : "");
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
        const showAddGrp = total >= 2 && total <= MAX_GROUP_TRACKS;
        const showAddHm = total >= 2 && total <= MAX_HEATMAP_TRACKS;
        head.innerHTML = `
          <div class="tree-folder-left">
            <span class="tree-caret">${defaultExpanded ? "&#9662;" : "&#9656;"}</span>
            <span>${escapeHtml(fk)}</span>
            <span class="tree-folder-count">${total.toLocaleString()}</span>
          </div>
          <div class="tree-folder-actions">
            ${showAddGrp ? '<button class="tree-folder-add" data-fact="grp" title="Add folder as a draggable group of individual tracks">+ grp</button>' : ""}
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
            if (actBtn.dataset.fact === "grp") {
              addTrackGroup(
                leaves.map((lv) => lv.name),
                { label: folderPath }
              );
              setStatus(`Added track group "${folderPath}" (${leaves.length} tracks)`);
            } else if (actBtn.dataset.fact === "hm") {
              addHeatmapTrack(
                leaves.map((lv) => lv.name),
                { label: `${folderPath} (${leaves.length})` }
              );
              setStatus(`Added heatmap "${folderPath}" (${leaves.length} tracks)`);
            } else {
              let addedAny = false;
              for (const lv of leaves) {
                if (!state.tracks.some((t) => t.kind === "track" && t.track === lv.name)) {
                  addSignalTrack(lv.name, { deferFetch: true });
                  addedAny = true;
                }
              }
              if (addedAny) {
                renderTrackList();
                syncSidebarActiveStates();
                scheduleFetch(0);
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
    const showGenes = state.meta.has_genes && (!filter || "gene models refseq".includes(filter));
    el.countIntervals.textContent = filteredIvs.length + (showGenes ? 1 : 0);
    el.intervalList.innerHTML = "";

    if (showGenes) {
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

    renderFragStoresSidebar();
    renderHicTracksSidebar();
    renderPssmSidebar();
    renderVTrackSidebar();
    renderModelsSidebar();
    populateScreenTracks();
  }

  function renderHicTracksSidebar() {
    const tracks2d = state.meta?.tracks_2d || [];
    if (el.countHicTracks) el.countHicTracks.textContent = String(tracks2d.length);
    if (!el.hicTracksSection || !el.hicTrackList) return;
    if (tracks2d.length === 0) {
      el.hicTracksSection.classList.add("hidden");
      el.hicTrackList.innerHTML = "";
      return;
    }
    const filter = (el.sidebarSearch.value || "").trim().toLowerCase();
    const visible = filter
      ? tracks2d.filter(
          (t) =>
            t.name.toLowerCase().includes(filter) ||
            (t.description || "").toLowerCase().includes(filter)
        )
      : tracks2d;
    el.hicTracksSection.classList.remove("hidden");
    el.hicTrackList.innerHTML = "";
    const activeHic = new Set(state.tracks.filter((t) => t.kind === "hic").map((t) => t.track));
    for (const tr of visible) {
      const row = document.createElement("div");
      row.className = "tree-leaf" + (activeHic.has(tr.name) ? " active" : "");
      row.dataset.hicTrack = tr.name;
      row.title = tr.description ? `${tr.name}\n${tr.description}` : tr.name;
      row.innerHTML = `<span class="leaf-name">${escapeHtml(tr.name)}</span><span class="type-pill pill-2d">2D</span>`;
      row.addEventListener("click", () => toggleHicTrack(tr.name));
      el.hicTrackList.appendChild(row);
    }
  }

  function renderFragStoresSidebar() {
    syncModelIndexes();
    const frags = state.meta?.fragments || [];
    if (el.countFrags) el.countFrags.textContent = String(frags.length);
    if (!el.fragStoresSection || !el.fragStoreList) return;
    if (frags.length === 0) {
      el.fragStoresSection.classList.add("hidden");
      el.fragStoreList.innerHTML = "";
      return;
    }
    el.fragStoresSection.classList.remove("hidden");
    el.fragStoreList.innerHTML = "";
    const filter = (el.sidebarSearch.value || "").trim().toLowerCase();
    const visible = filter
      ? frags.filter((f) => f.alias.toLowerCase().includes(filter) || (f.assay || "").toLowerCase().includes(filter))
      : frags;
    for (const f of visible) {
      const card = document.createElement("div");
      card.className = "frag-store-card";
      const nf =
        f.n_fragments >= 1e6
          ? `${(f.n_fragments / 1e6).toFixed(1)}M`
          : f.n_fragments >= 1e3
          ? `${(f.n_fragments / 1e3).toFixed(1)}k`
          : String(f.n_fragments || 0);
      card.innerHTML = `
        <div class="frag-store-top">
          <span class="hm-swatch" style="background:linear-gradient(90deg,#d73027 50%,#4575b4 50%)"></span>
          <span class="frag-store-name" title="${escapeHtml(f.path)}">${escapeHtml(f.alias)}</span>
          <button type="button" class="tiny-btn close" data-fact="unload" title="Unload fragment store">&times;</button>
        </div>
        <div class="frag-store-meta">
          <span>${nf} frags \u2022 ${escapeHtml(f.assay || "2D")}</span>
          <span class="frag-store-actions">
            <button type="button" class="pssm-mini-btn" data-fact="cuts" title="Plot 2D left/right cut-ends">+ Cuts</button>
            <button type="button" class="pssm-mini-btn" data-fact="mid" title="Plot 2D fragment midpoints">+ Mid</button>
          </span>
        </div>`;
      card.querySelector('[data-fact="cuts"]').addEventListener("click", () => {
        addFragmentsTrack(f.alias, { feature: "cuts" });
      });
      card.querySelector('[data-fact="mid"]').addEventListener("click", () => {
        addFragmentsTrack(f.alias, { feature: "midpoint" });
      });
      card.querySelector('[data-fact="unload"]').addEventListener("click", async () => {
        try {
          const res = await apiJson(`/api/fragments/${encodeURIComponent(f.alias)}`, { method: "DELETE" });
          state.meta.fragments = res.fragments;
          syncModelIndexes();
          const removedIds = [];
          state.tracks = state.tracks.filter((t) => {
            if (t.kind === "fragments" && t.fragAlias === f.alias) {
              removedIds.push(t.id);
              return false;
            }
            return true;
          });
          for (const tid of removedIds) {
            if (state.activePopoverTrackId === tid) closeTrackPopover();
            delete state.data.fragments[tid];
            delete state.hitBoxes[tid];
          }
          renderFragStoresSidebar();
          if (removedIds.length > 0) {
            markUserEdited();
            renderTrackList();
            redrawAll();
            scheduleAutoSave();
          }
          setStatus(`Unloaded fragment store "${f.alias}"`);
        } catch (err) {
          setStatus(`Unload error: ${err.message}`);
        }
      });
      el.fragStoreList.appendChild(card);
    }
  }

  function renderPssmSidebar() {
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
          if (delBtn.disabled) return;
          delBtn.disabled = true;
          try {
            const res = await apiJson(`/api/pssms/${encodeURIComponent(p.id)}`, { method: "DELETE" });
            state.meta.pssms = res.pssms;
            state.pssmMap = Object.fromEntries(res.pssms.map((x) => [x.id, x]));
            const removedIds = [];
            state.tracks = state.tracks.filter((t) => {
              if ((t.kind === "pssm_hits" || t.kind === "pwm") && t.pssmId === p.id) {
                removedIds.push(t.id);
                return false;
              }
              return true;
            });
            for (const tid of removedIds) {
              if (state.activePopoverTrackId === tid) closeTrackPopover();
              dropTrackData(tid);
            }
            renderPssmSidebar();
            markUserEdited();
            if (removedIds.length > 0) {
              renderTrackList();
              redrawAll();
            }
            scheduleAutoSave();
          } catch (err) {
            setStatus(`Error: ${err.message}`);
            delBtn.disabled = false;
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
          <div style="font-size:10.5px;color:var(--text-dim);overflow:hidden;text-overflow:ellipsis;">${escapeHtml(vt.func)}(${escapeHtml(targetStr)})${escapeHtml(shiftStr)}</div>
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
      const delVtBtn = row.querySelector("[data-del]");
      delVtBtn.addEventListener("click", async () => {
        if (delVtBtn.disabled) return;
        delVtBtn.disabled = true;
        try {
          const res = await apiJson(`/api/vtracks/${encodeURIComponent(vt.name)}`, { method: "DELETE" });
          state.meta.vtracks = res.vtracks;
          const { mutated } = pruneTracksReferencingVtracks([vt.name]);
          renderVTrackSidebar();
          markUserEdited();
          if (mutated) {
            renderTrackList();
            redrawAll();
            scheduleFetch(0);
          }
          scheduleAutoSave();
        } catch (err) {
          setStatus(`Error: ${err.message}`);
          delVtBtn.disabled = false;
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
    if (el.hicTrackList) {
      const activeHicNames = new Set(state.tracks.filter((t) => t.kind === "hic").map((t) => t.track));
      el.hicTrackList.querySelectorAll(".tree-leaf[data-hic-track]").forEach((node) => {
        node.classList.toggle("active", activeHicNames.has(node.dataset.hicTrack));
      });
    }
    const activeIvNames = new Set(state.tracks.filter((t) => t.kind === "interval").map((t) => t.intervalName));
    if (state.tracks.some((t) => t.kind === "genes")) activeIvNames.add("__genes__");
    el.intervalList.querySelectorAll(".iv-item").forEach((node) => {
      node.classList.toggle("active", activeIvNames.has(node.dataset.iv));
    });
  }

  /* ------------------------------------------------------------------
   * ML Models Sidebar & Load / In-Silico Perturbation Modal
   * ------------------------------------------------------------------ */
  function buildStrideChoices(outSpan, binSize) {
    const out = [];
    for (const div of [1, 2, 4, 5, 10]) {
      if (outSpan % div === 0) {
        const s = Math.floor(outSpan / div);
        if (s >= binSize && s % binSize === 0 && !out.includes(s)) out.push(s);
      }
    }
    if (!out.includes(outSpan)) out.unshift(outSpan);
    return out;
  }

  function renderModelsSidebar() {
    syncModelIndexes();
    const ml = state.meta?.ml || {};
    const models = state.meta?.models || [];
    const edits = state.meta?.seq_edits || [];
    const filter = (el.sidebarSearch.value || "").trim().toLowerCase();

    if (el.countModels) el.countModels.textContent = String(models.length);
    if (el.countEdits) el.countEdits.textContent = String(edits.length);

    // Status bar
    if (el.mlStatusBar) {
      const dev = ml.default_device || "cpu";
      const devCls = dev.startsWith("cuda") ? "cuda" : dev === "mps" ? "mps" : "";
      const cap = ml.max_model_windows || 128;
      let html = `
        <span class="ml-pill ${devCls}" title="Default torch device">${escapeHtml(dev)}</span>
        <span class="ml-pill" title="Installed pymisha version">pm ${escapeHtml(ml.pymisha_version || "?")}</span>
        ${ml.has_pymisha_nn ? `<span class="ml-pill cuda" title="pymisha_nn detected">pmnn ${escapeHtml(ml.pymisha_nn_version || "")}</span>` : `<span class="ml-pill" title="pymisha_nn / torch not installed in this Python env">no torch/pmnn</span>`}
        <span style="margin-left:auto;display:inline-flex;align-items:center;gap:3px;" title="Max model windows evaluated per viewport">
          <span>cap</span>
          <input id="ml-win-cap" type="number" min="1" max="4096" value="${cap}" style="width:46px;height:18px;font-size:10px;padding:0 3px;font-family:var(--font-mono);" />
        </span>`;
      if (!ml.supports_model_vtracks) {
        html += `<div class="ml-status-note">Upgrade <code>pymisha &gt;= 0.31.0</code> to enable live ML model virtual tracks.</div>`;
      } else if (!ml.has_pymisha_nn && models.length === 0) {
        html += `<div class="ml-status-note">Install <code>torch</code> + <code>pymisha_nn</code> locally (or launch on a WEXAC GPU node and SSH-tunnel port 8765) to load CutHeadV4/Cherimoya checkpoints.</div>`;
      }
      el.mlStatusBar.innerHTML = html;
      const capInp = el.mlStatusBar.querySelector("#ml-win-cap");
      if (capInp) {
        capInp.addEventListener("change", async () => {
          const val = Math.max(1, Math.min(4096, parseInt(capInp.value, 10) || 128));
          try {
            const res = await apiJson("/api/models/settings", {
              method: "POST",
              headers: { "Content-Type": "application/json" },
              body: JSON.stringify({ max_model_windows: val }),
            });
            state.meta.ml = res.ml;
            state.meta.models = res.models;
            renderModelsSidebar();
            scheduleFetch(0);
            setStatus(`Set ML window limit to ${val} windows`);
          } catch (err) {
            setStatus(`Error: ${err.message}`);
          }
        });
      }
    }

    // Cross-model comparison bar when >= 2 models are loaded
    if (el.modelCompareBar) {
      if (models.length >= 2) {
        const headSets = models.map((m) => new Set((m.heads || []).filter((h) => !h.disabled_reason).map((h) => h.name)));
        const shared = [...headSets[0]].filter((h) => headSets.every((s) => s.has(h)));
        if (shared.length > 0) {
          const prefOrder = ["cuts_1d", "G_tether_tilde", "G_tilde", "G", "O", "P_motif", "log1p_count", "profile_counts", "count"];
          shared.sort((a, b) => {
            const ia = prefOrder.indexOf(a);
            const ib = prefOrder.indexOf(b);
            if (ia !== -1 || ib !== -1) return (ia === -1 ? 999 : ia) - (ib === -1 ? 999 : ib);
            return a.localeCompare(b);
          });
          el.modelCompareBar.className = "ml-compare-bar";
          el.modelCompareBar.innerHTML = `
            <div style="font-weight:600;color:var(--accent);">Compare ${models.length} models on shared head</div>
            <div style="display:flex;gap:4px;">
              <select id="ml-cmp-head" class="mini-select" style="flex:1;height:23px;">
                ${shared.map((h) => `<option value="${escapeHtml(h)}">${escapeHtml(h)}</option>`).join("")}
              </select>
              <button type="button" id="btn-ml-cmp-hm" class="pssm-mini-btn" title="Plot this head across all loaded models as a single heatmap">+ HM</button>
              <button type="button" id="btn-ml-cmp-tracks" class="pssm-mini-btn" title="Plot group-autoscaled tracks across all models">+ Tracks</button>
            </div>`;
          const cmpHmBtn = el.modelCompareBar.querySelector("#btn-ml-cmp-hm");
          cmpHmBtn.addEventListener("click", async () => {
            if (cmpHmBtn.disabled) return;
            cmpHmBtn.disabled = true;
            try {
              const head = el.modelCompareBar.querySelector("#ml-cmp-head").value;
              const vtNames = [];
              for (const m of models) {
                try {
                  const res = await apiJson(`/api/models/${encodeURIComponent(m.alias)}/vtracks`, {
                    method: "POST",
                    headers: { "Content-Type": "application/json" },
                    body: JSON.stringify({ head, func: "avg" }),
                  });
                  state.meta.models = res.models;
                  state.meta.model_vtracks = res.model_vtracks;
                  syncModelIndexes();
                  if (res.created?.[0]?.name) vtNames.push(res.created[0].name);
                } catch (err) {
                  setStatus(`Error registering ${m.alias}:${head}: ${err.message}`);
                }
              }
              if (vtNames.length > 0) {
                addHeatmapTrack(vtNames, { label: `${head} (${vtNames.length} models)`, scaleMode: "p98" });
                renderModelsSidebar();
                setStatus(`Added ${vtNames.length}-model heatmap for ${head}`);
              }
            } finally {
              cmpHmBtn.disabled = false;
            }
          });
          const cmpTrBtn = el.modelCompareBar.querySelector("#btn-ml-cmp-tracks");
          cmpTrBtn.addEventListener("click", async () => {
            if (cmpTrBtn.disabled) return;
            cmpTrBtn.disabled = true;
            try {
              const head = el.modelCompareBar.querySelector("#ml-cmp-head").value;
              for (const m of models) {
                await addModelTrack(m.alias, head, { scaleMode: "group:A", deferFetch: true });
              }
              scheduleFetch(0);
              setStatus(`Added ${models.length} group-autoscaled tracks for ${head}`);
            } finally {
              cmpTrBtn.disabled = false;
            }
          });
        } else {
          el.modelCompareBar.className = "hidden";
          el.modelCompareBar.innerHTML = "";
        }
      } else {
        el.modelCompareBar.className = "hidden";
        el.modelCompareBar.innerHTML = "";
      }
    }

    // Loaded models list
    if (el.modelList) {
      el.modelList.innerHTML = "";
      const visibleModels = filter
        ? models.filter(
            (m) =>
              m.alias.toLowerCase().includes(filter) ||
              (m.adapter || "").toLowerCase().includes(filter) ||
              (m.organism || "").toLowerCase().includes(filter) ||
              (m.heads || []).some((h) => (h.search || h.name).toLowerCase().includes(filter))
          )
        : models;

      if (visibleModels.length === 0) {
        el.modelList.innerHTML = `<div style="color:var(--text-dim);font-size:11.5px;padding:8px 4px;">No ML models loaded. Click <strong>+ Load Model</strong> or pass <code>--cuthead</code> / <code>--cherimoya</code> / <code>--alphagenome</code> on launch.</div>`;
      }

      const fmtBpShort = (bp) => (bp >= 1000000 ? `${(bp / 1000000).toFixed(1).replace(/\.0$/, "")}Mb` : bp >= 1000 ? `${Math.round(bp / 1000)}kb` : `${bp}bp`);

      for (const m of visibleModels) {
        const card = document.createElement("div");
        card.className = "ml-model-card";
        const devCls = (m.device || "").startsWith("cuda") ? "cuda" : m.device === "mps" ? "mps" : "";
        const expanded = state.modelExpanded[m.alias] ?? (visibleModels.length <= 2);
        const strides = buildStrideChoices(m.out_span || 1000, m.bin_size || 1);
        if (!strides.includes(m.stride)) strides.push(m.stride);
        strides.sort((a, b) => b - a);
        const isAg = m.adapter === "alphagenome";

        let extraCtrl = "";
        if (m.adapter === "cuthead" && Array.isArray(m.cond_names) && m.cond_names.length > 1) {
          extraCtrl = `<select class="mini-select" data-mact="cond" title="Model condition">
            ${m.cond_names.map((cn, ci) => `<option value="${ci}" ${ci === m.cond ? "selected" : ""}>${escapeHtml(cn)}</option>`).join("")}
          </select>`;
        } else if (m.adapter === "cherimoya" && Array.isArray(m.signal_groups)) {
          const totalCh = m.signal_groups.reduce((a, b) => a + b, 0);
          if (totalCh > 1) {
            extraCtrl = `<select class="mini-select" data-mact="track_idx" title="Cherimoya output channel">
              ${Array.from({ length: totalCh }, (_, i) => `<option value="${i}" ${i === m.track_idx ? "selected" : ""}>ch ${i}</option>`).join("")}
            </select>`;
          }
        } else if (isAg) {
          const winChoices = [16384, 131072, 524288, 1048576];
          if (m.seq_len && !winChoices.includes(m.seq_len)) winChoices.push(m.seq_len);
          winChoices.sort((a, b) => a - b);
          extraCtrl = `
            <select class="mini-select" data-mact="ag_org" title="AlphaGenome organism head (reuses GPU weights)">
              <option value="mouse" ${m.organism === "mouse" ? "selected" : ""}>mouse</option>
              <option value="human" ${m.organism === "human" ? "selected" : ""}>human</option>
            </select>
            <select class="mini-select" data-mact="ag_win" title="Context window length (reuses GPU weights)">
              ${winChoices.map((w) => `<option value="${w}" ${w === m.seq_len ? "selected" : ""}>${fmtBpShort(w)}</option>`).join("")}
            </select>
            <select class="mini-select" data-mact="ag_res" title="Output bin resolution (128bp skips 1bp decoder)">
              <option value="1" ${(m.resolution || m.bin_size) === 1 ? "selected" : ""}>1bp</option>
              <option value="128" ${(m.resolution || m.bin_size) === 128 ? "selected" : ""}>128bp</option>
            </select>`;
        }

        const spanLbl = fmtBpShort(m.max_span_bp || 0);
        const geomLbl = isAg ? `${fmtBpShort(m.seq_len)}\u2192${fmtBpShort(m.out_span)} (${m.bin_size}bp)` : `${m.seq_len}\u2192${m.out_span}bp (${m.bin_size}bp)`;
        card.innerHTML = `
          <div class="ml-model-head">
            <button type="button" class="tiny-btn" data-mact="toggle" title="Show / hide heads">${expanded ? "\u25be" : "\u25b8"}</button>
            <span class="ml-model-alias" title="${escapeHtml(m.path || m.alias)}">${escapeHtml(m.alias)}</span>
            <span class="ml-pill">${escapeHtml(isAg ? `ag·${m.organism || "?"}` : m.adapter)}</span>
            <span class="ml-pill ${devCls}">${escapeHtml(m.device || "cpu")}</span>
            <button type="button" class="tiny-btn close" data-mact="unload" title="Unload model">&times;</button>
          </div>
          <div class="ml-model-meta">
            ${geomLbl} \u2022 max ${spanLbl} \u2022 <span id="ml_stats_${escapeHtml(m.alias)}">${formatModelStatsText(m)}</span>
          </div>
          <div class="ml-model-controls">
            <select class="mini-select" data-mact="stride" title="Window tiling stride">
              ${strides.map((s) => `<option value="${s}" ${s === m.stride ? "selected" : ""}>stride ${fmtBpShort(s)}</option>`).join("")}
            </select>
            ${m.adapter !== "custom" ? `<label style="display:inline-flex;align-items:center;gap:3px;font-size:10.5px;color:var(--text-muted);cursor:pointer;" title="Reverse-complement averaging"><input type="checkbox" data-mact="rc" ${m.rc_average ? "checked" : ""} />RC</label>` : ""}
            ${extraCtrl}
          </div>
          <div class="ml-model-actions">
            <button type="button" class="pssm-mini-btn" data-mact="starter" title="Plot recommended heads">+ Starter</button>
            <button type="button" class="pssm-mini-btn" data-mact="hm" title="Plot recommended heads as a heatmap">+ Heatmap</button>
            ${m.supports_hic ? '<button type="button" class="pssm-mini-btn" data-mact="hic" title="Plot predicted 2D Hi-C / Micro-C contact map">+ Hi-C</button>' : ""}
            ${m.supports_2d ? '<button type="button" class="pssm-mini-btn" data-mact="vplot2d" title="Plot predicted 2D fragment cut-ends (V-plot)">+ 2D V-plot</button>' : ""}
            <button type="button" class="pssm-mini-btn" data-mact="ko" title="Create an in-silico perturbation for this model">+ Perturb</button>
          </div>`;

        card.querySelector('[data-mact="toggle"]').addEventListener("click", () => {
          state.modelExpanded[m.alias] = !expanded;
          renderModelsSidebar();
        });
        card.querySelector('[data-mact="unload"]').addEventListener("click", async () => {
          try {
            const removedVtNames = (state.meta.model_vtracks || [])
              .filter((v) => v.model_alias === m.alias)
              .map((v) => v.name);
            const res = await apiJson(`/api/models/${encodeURIComponent(m.alias)}`, { method: "DELETE" });
            state.meta.models = res.models;
            state.meta.model_vtracks = res.model_vtracks;
            syncModelIndexes();
            const { mutated } = pruneTracksReferencingVtracks(
              removedVtNames,
              (t) => (t.kind === "model" || t.kind === "model_2d" || t.kind === "model_hic") && t.modelAlias === m.alias
            );
            renderModelsSidebar();
            if (mutated) {
              renderTrackList();
              scheduleFetch(0);
              scheduleAutoSave();
            }
            setStatus(`Unloaded model "${m.alias}"`);
          } catch (err) {
            setStatus(`Unload error: ${err.message}`);
          }
        });
        card.querySelector('[data-mact="stride"]').addEventListener("change", async (e) => {
          await patchModelSettings(m.alias, { stride: parseInt(e.target.value, 10) });
        });
        const rcBox = card.querySelector('[data-mact="rc"]');
        if (rcBox) {
          rcBox.addEventListener("change", async () => {
            await patchModelSettings(m.alias, { rc_average: rcBox.checked });
          });
        }
        const condSel = card.querySelector('[data-mact="cond"]');
        if (condSel) {
          condSel.addEventListener("change", async () => {
            await patchModelSettings(m.alias, { cond: parseInt(condSel.value, 10) });
          });
        }
        const trSel = card.querySelector('[data-mact="track_idx"]');
        if (trSel) {
          trSel.addEventListener("change", async () => {
            await patchModelSettings(m.alias, { track_idx: parseInt(trSel.value, 10) });
          });
        }
        const agOrgSel = card.querySelector('[data-mact="ag_org"]');
        if (agOrgSel) {
          agOrgSel.addEventListener("change", async () => {
            const newOrg = agOrgSel.value;
            const prevVts = (state.meta.model_vtracks || [])
              .filter((v) => v.model_alias === m.alias)
              .map((v) => v.name);
            const ok = await patchModelSettings(m.alias, { organism: newOrg });
            if (ok) {
              const { mutated } = pruneTracksReferencingVtracks(
                prevVts,
                (t) => (t.kind === "model" || t.kind === "model_hic") && t.modelAlias === m.alias
              );
              if (mutated) {
                renderTrackList();
                scheduleFetch(0);
                scheduleAutoSave();
              }
            }
          });
        }
        const agWinSel = card.querySelector('[data-mact="ag_win"]');
        if (agWinSel) {
          agWinSel.addEventListener("change", async () => {
            await patchModelSettings(m.alias, { in_window: parseInt(agWinSel.value, 10) });
          });
        }
        const agResSel = card.querySelector('[data-mact="ag_res"]');
        if (agResSel) {
          agResSel.addEventListener("change", async () => {
            await patchModelSettings(m.alias, { resolution: parseInt(agResSel.value, 10) });
          });
        }
        card.querySelector('[data-mact="starter"]').addEventListener("click", async () => {
          const recHeads = (m.recommended_heads || []).slice(0, 5);
          for (const h of recHeads) {
            await addModelTrack(m.alias, h, { deferFetch: true });
          }
          scheduleFetch(0);
          setStatus(`Added ${recHeads.length} starter head(s) for ${m.alias}`);
        });
        card.querySelector('[data-mact="hm"]').addEventListener("click", async () => {
          const recHeads = (m.recommended_heads || []).filter((hn) => {
            const hm = (m.heads || []).find((x) => x.name === hn);
            return hm && !hm.scalar;
          });
          const pick = recHeads.length ? recHeads : (m.heads || []).filter((h) => !h.disabled_reason).slice(0, 8).map((h) => h.name);
          if (!pick.length) return;
          try {
            const res = await apiJson(`/api/models/${encodeURIComponent(m.alias)}/vtracks`, {
              method: "POST",
              headers: { "Content-Type": "application/json" },
              body: JSON.stringify({ heads: pick, func: "avg" }),
            });
            state.meta.models = res.models;
            state.meta.model_vtracks = res.model_vtracks;
            syncModelIndexes();
            const vtNames = (res.created || []).map((x) => x.name);
            if (vtNames.length) {
              addHeatmapTrack(vtNames, { label: `${m.alias} heads (${vtNames.length})`, scaleMode: "row" });
              renderModelsSidebar();
            }
          } catch (err) {
            setStatus(`Heatmap error: ${err.message}`);
          }
        });
        const hicBtn = card.querySelector('[data-mact="hic"]');
        if (hicBtn) {
          hicBtn.addEventListener("click", () => {
            const defHic = m.hic_heads?.[1]?.name || m.hic_heads?.[0]?.name || "contact_maps:mean";
            addModelHicTrack(m.alias, defHic);
            setStatus(`Added predicted Hi-C contact map (${defHic}) for ${m.alias}`);
          });
        }
        const vp2dBtn = card.querySelector('[data-mact="vplot2d"]');
        if (vp2dBtn) {
          vp2dBtn.addEventListener("click", () => {
            addModel2dTrack(m.alias, { feature: "cuts" });
            setStatus(`Added predicted 2D V-plot for ${m.alias}`);
          });
        }
        card.querySelector('[data-mact="ko"]').addEventListener("click", () => {
          openModelModal("perturb", { modelAlias: m.alias, head: m.recommended_heads?.[0] || m.heads?.[0]?.name });
        });

        if (expanded) {
          const headsWrap = document.createElement("div");
          headsWrap.className = "ml-heads-wrap";
          const allHeads = m.heads || [];
          const useCatalogUI = isAg || allHeads.length > 60;

          if (useCatalogUI) {
            const hicHeads = m.supports_hic && Array.isArray(m.hic_heads) ? m.hic_heads : [];
            const modShortLabels = {
              all: "All",
              summary: "Summary",
              contact_maps: "Hi-C",
              dnase: "DNase",
              atac: "ATAC",
              chip_histone: "Histone",
              chip_tf: "TF",
              rna_seq: "RNA",
              cage: "CAGE",
              procap: "PRO-cap",
              splice_sites: "Splice",
              splice_site_usage: "Usage",
            };
            const modOrder = ["summary", "contact_maps", "dnase", "atac", "chip_histone", "chip_tf", "rna_seq", "cage", "procap", "splice_sites", "splice_site_usage"];
            const counts = {};
            if (hicHeads.length > 0) counts.contact_maps = hicHeads.length;
            for (const h of allHeads) {
              const g = h.group || "profile";
              counts[g] = (counts[g] || 0) + 1;
            }
            const availMods = modOrder.filter((g) => counts[g] > 0);
            for (const g of Object.keys(counts)) {
              if (!availMods.includes(g)) availMods.push(g);
            }

            const searchInp = document.createElement("input");
            searchInp.type = "text";
            searchInp.className = "ml-head-search";
            searchInp.placeholder = `Filter ${(allHeads.length + hicHeads.length).toLocaleString()} tracks (biosample, TF, mark, Hi-C)…`;
            searchInp.spellcheck = false;
            searchInp.value = state.modelHeadFilter[m.alias] || "";
            headsWrap.appendChild(searchInp);

            const pillsWrap = document.createElement("div");
            pillsWrap.className = "ml-mod-pills";
            headsWrap.appendChild(pillsWrap);

            const listHost = document.createElement("div");
            listHost.className = "ml-heads-list";
            headsWrap.appendChild(listHost);

            const renderCatalogRows = () => {
              const activeMod = state.modelModalityFilter[m.alias] || "all";
              const localQ = (state.modelHeadFilter[m.alias] || "").trim().toLowerCase();
              const combinedQ = [filter && !m.alias.toLowerCase().includes(filter) ? filter : "", localQ]
                .filter(Boolean)
                .join(" ");
              const qTokens = combinedQ ? combinedQ.split(/\s+/).filter(Boolean) : [];
              const limit = state.modelHeadLimit[m.alias] || 20;

              pillsWrap.innerHTML = "";
              for (const key of ["all", ...availMods]) {
                const pill = document.createElement("button");
                pill.type = "button";
                pill.className = "ml-mod-pill" + (activeMod === key ? " active" : "");
                const cnt = key === "all" ? allHeads.length + hicHeads.length : counts[key];
                pill.textContent = `${modShortLabels[key] || key}${key === "all" ? "" : ` ${cnt}`}`;
                pill.title = `${modShortLabels[key] || key} (${cnt} tracks)`;
                pill.addEventListener("click", () => {
                  state.modelModalityFilter[m.alias] = key;
                  state.modelHeadLimit[m.alias] = 25;
                  renderCatalogRows();
                });
                pillsWrap.appendChild(pill);
              }

              const matched = [];
              if (activeMod === "contact_maps" || (activeMod === "all" && qTokens.length > 0)) {
                for (const hh of hicHeads) {
                  if (qTokens.length > 0) {
                    const hay = hh.search || `${hh.name} ${hh.label || ""} ${hh.description || ""}`.toLowerCase();
                    if (!qTokens.every((tok) => hay.includes(tok))) continue;
                  }
                  matched.push({ ...hh, group: "contact_maps", _isHic: true });
                }
              }
              if (activeMod !== "contact_maps") {
                for (const h of allHeads) {
                  const g = h.group || "profile";
                  if (activeMod !== "all" && g !== activeMod) continue;
                  if (qTokens.length > 0) {
                    const hay = h.search || `${h.name} ${h.label || ""} ${h.description || ""}`.toLowerCase();
                    if (!qTokens.every((tok) => hay.includes(tok))) continue;
                  }
                  matched.push(h);
                }
              }

              listHost.innerHTML = "";
              if (matched.length === 0) {
                listHost.innerHTML = `<div style="font-size:10.5px;color:var(--text-dim);padding:4px 2px;">No matching tracks.</div>`;
                return;
              }

              const showing = matched.slice(0, limit);
              let lastGrp = null;
              for (const h of showing) {
                const g = h.group || "profile";
                if (activeMod === "all" && g !== lastGrp) {
                  const gl = document.createElement("div");
                  gl.className = "ml-head-group-lbl";
                  gl.textContent = `${modShortLabels[g] || g} (${counts[g] || 0})`;
                  listHost.appendChild(gl);
                  lastGrp = g;
                }
                const row = document.createElement("div");
                row.className = "ml-head-row" + (h.disabled_reason ? " disabled" : "");
                row.title = h.disabled_reason || `${h.name} — ${h.description || h.label || ""}`;
                const displayLbl = h.label || h.name;
                if (h._isHic) {
                  row.innerHTML = `
                    <span class="ml-head-name">${escapeHtml(displayLbl)}</span>
                    <span class="ml-pill" title="2048 bp 2D contact map">2D</span>
                    <button type="button" class="tiny-btn" data-hact="plot-hic" title="Plot 2D Hi-C contact map">+</button>
                    <button type="button" class="tiny-btn" data-hact="ko-hic" title="Perturb / Δ Hi-C on this contact map" style="font-size:9.5px;">KO</button>`;
                  row.querySelector('[data-hact="plot-hic"]').addEventListener("click", () => addModelHicTrack(m.alias, h.name));
                  row.querySelector('[data-hact="ko-hic"]').addEventListener("click", () =>
                    openModelModal("perturb", { modelAlias: m.alias, plotHic: true, hicHead: h.name })
                  );
                } else {
                  row.innerHTML = `
                    <span class="ml-head-name">${escapeHtml(displayLbl)}</span>
                    ${h.native_resolution === 128 ? '<span class="ml-pill" title="128 bp native resolution">128b</span>' : ""}
                    ${h.vtrack ? '<span class="ml-pill cuda" title="Registered vtrack: ' + escapeHtml(h.vtrack) + '">vt</span>' : ""}
                    ${h.disabled_reason ? "" : '<button type="button" class="tiny-btn" data-hact="plot" title="Plot track">+</button><button type="button" class="tiny-btn" data-hact="ko" title="Perturb / KO on this track" style="font-size:9.5px;">KO</button>'}`;
                  const pBtn = row.querySelector('[data-hact="plot"]');
                  if (pBtn) pBtn.addEventListener("click", () => addModelTrack(m.alias, h.name));
                  const kBtn = row.querySelector('[data-hact="ko"]');
                  if (kBtn) kBtn.addEventListener("click", () => openModelModal("perturb", { modelAlias: m.alias, head: h.name }));
                }
                listHost.appendChild(row);
              }
              if (matched.length > showing.length) {
                const moreBtn = document.createElement("button");
                moreBtn.type = "button";
                moreBtn.className = "ml-more-btn";
                moreBtn.textContent = `Show +25 more (${showing.length} / ${matched.length.toLocaleString()})`;
                moreBtn.addEventListener("click", () => {
                  state.modelHeadLimit[m.alias] = limit + 25;
                  renderCatalogRows();
                });
                listHost.appendChild(moreBtn);
              }
            };

            searchInp.addEventListener("input", () => {
              state.modelHeadFilter[m.alias] = searchInp.value;
              state.modelHeadLimit[m.alias] = 30;
              renderCatalogRows();
            });
            renderCatalogRows();
          } else {
            const groupsOrder = ["profile", "multiscale", "dna_fast", "biophysical", "scalar", "bank"];
            const groupLabels = {
              profile: "Predicted 1D Profile",
              multiscale: "Multiscale (DNA-only fast)",
              dna_fast: "Local DNA (fast)",
              biophysical: "Biophysical (backbone)",
              scalar: "Scalar (1 / window)",
              bank: "Motif Bank (DNA-only fast)",
            };
            const grouped = new Map();
            for (const h of allHeads) {
              if (filter && !m.alias.toLowerCase().includes(filter) && !h.name.toLowerCase().includes(filter)) continue;
              const g = h.group || "profile";
              if (!grouped.has(g)) grouped.set(g, []);
              grouped.get(g).push(h);
            }

            for (const g of groupsOrder) {
              const list = grouped.get(g);
              if (!list || list.length === 0) continue;
              const gl = document.createElement("div");
              gl.className = "ml-head-group-lbl";
              gl.textContent = `${groupLabels[g] || g} (${list.length})`;
              headsWrap.appendChild(gl);

              const capList = g === "bank" && !filter ? list.slice(0, 12) : list;
              for (const h of capList) {
                const row = document.createElement("div");
                row.className = "ml-head-row" + (h.disabled_reason ? " disabled" : "");
                row.title = h.disabled_reason || h.description || h.name;
                row.innerHTML = `
                  <span class="ml-head-name">${escapeHtml(h.name)}</span>
                  ${h.dna_only ? '<span class="ml-pill fast" title="DNA-only fast path (skips backbone)">\u26a1</span>' : ""}
                  ${h.scalar ? '<span class="ml-pill" title="Scalar per-window head">1/w</span>' : ""}
                  ${h.vtrack ? '<span class="ml-pill cuda" title="Registered vtrack: ' + escapeHtml(h.vtrack) + '">vt</span>' : ""}
                  ${h.disabled_reason ? "" : '<button type="button" class="tiny-btn" data-hact="plot" title="Plot head">+</button><button type="button" class="tiny-btn" data-hact="ko" title="Perturb / KO on this head" style="font-size:9.5px;">KO</button>'}`;
                const pBtn = row.querySelector('[data-hact="plot"]');
                if (pBtn) pBtn.addEventListener("click", () => addModelTrack(m.alias, h.name));
                const kBtn = row.querySelector('[data-hact="ko"]');
                if (kBtn) kBtn.addEventListener("click", () => openModelModal("perturb", { modelAlias: m.alias, head: h.name }));
                headsWrap.appendChild(row);
              }
              if (list.length > capList.length) {
                const more = document.createElement("div");
                more.style.cssText = "font-size:10px;color:var(--text-dim);padding:2px 4px;";
                more.textContent = `\u2026 ${list.length - capList.length} more filters (type occ_dna: in search box)`;
                headsWrap.appendChild(more);
              }
            }
          }
          card.appendChild(headsWrap);
        }

        el.modelList.appendChild(card);
      }
    }

    // In-silico sequence edits list
    if (el.editList) {
      el.editList.innerHTML = "";
      if (edits.length === 0) {
        el.editList.innerHTML = `<div style="color:var(--text-dim);font-size:11px;padding:4px;">No active sequence edits. Click <strong>+ Perturb</strong> or <strong>Alt+Click</strong> a motif hit to test a KO/implant live.</div>`;
      } else {
        for (const ed of edits) {
          const ops = Array.isArray(ed.ops) ? ed.ops : [];
          const op0 = ops[0] || {};
          const opTypes = new Set(ops.map((o) => o.op).filter(Boolean));
          const cardPill = ops.length > 1 && opTypes.size > 1 ? "multi" : (op0.op || "edit");
          const card = document.createElement("div");
          card.className = "ml-edit-card";
          const first1dModel = models.find((mm) => (mm.heads || []).some((h) => !h.disabled_reason));
          const pick1dHead = (mm) => {
            if (!mm) return null;
            const avail = new Set((mm.heads || []).filter((h) => !h.disabled_reason).map((h) => h.name));
            for (const cand of ["cuts_1d", "profile_counts", ...(mm.recommended_heads || [])]) {
              if (avail.has(cand)) return cand;
            }
            return (mm.heads || []).find((h) => !h.disabled_reason)?.name || null;
          };
          const head1d = pick1dHead(first1dModel);
          const first2dModel = models.find((mm) => mm.supports_2d);
          const firstHicModel = models.find((mm) => mm.supports_hic);
          const sitesHtml = ops
            .map((siteOp, idx) => {
              const sCoord = formatEditOpCoord(siteOp);
              const sPreview = formatEditOpPreview(siteOp);
              return `
                <div class="ml-edit-site-row">
                  <div class="ml-edit-site-head">
                    ${ops.length > 1 ? `<span class="ml-edit-site-idx">#${idx + 1}</span>` : ""}
                    <span class="ml-pill edit-op">${escapeHtml(siteOp.op || "edit")}</span>
                    <span class="ml-edit-site-coord" title="${escapeHtml(sCoord)}">${escapeHtml(sCoord)}</span>
                    <button type="button" class="tiny-btn" data-eact="site-jump" data-site-idx="${idx}" title="Jump to ${escapeHtml(sCoord)}">\u2316</button>
                    ${ops.length > 1 ? `<button type="button" class="tiny-btn close" data-eact="site-del" data-site-idx="${idx}" title="Remove site #${idx + 1} from edit set">&times;</button>` : ""}
                  </div>
                  <div class="ml-edit-seq" title="${escapeHtml(sPreview)}">${escapeHtml(sPreview)}</div>
                </div>`;
            })
            .join("");
          card.innerHTML = `
            <div class="ml-model-head">
              <span class="ml-pill edit">${escapeHtml(cardPill)}</span>
              ${ops.length > 1 ? `<span class="ml-pill edit-count">${ops.length} sites</span>` : ""}
              <span class="ml-model-alias" title="${escapeHtml(ed.name)}">${escapeHtml(ed.name)}</span>
              <button type="button" class="tiny-btn" data-eact="add-site" style="width:auto;padding:0 4px;font-size:9.5px;" title="Append another motif KO / edit site to ${escapeHtml(ed.name)}">+ Site</button>
              ${first1dModel && head1d ? `<button type="button" class="tiny-btn" data-eact="vplot1d" style="width:auto;padding:0 4px;font-size:9.5px;" title="Plot WT + Edited + Delta 1D (${escapeHtml(head1d)}) for ${escapeHtml(first1dModel.alias)}">\u03941D</button>` : ""}
              ${firstHicModel ? `<button type="button" class="tiny-btn" data-eact="hic2d" style="width:auto;padding:0 4px;font-size:9.5px;" title="Plot WT + inverted Delta Hi-C contact map for ${escapeHtml(firstHicModel.alias)}">\u0394Hi-C</button>` : ""}
              ${first2dModel ? `<button type="button" class="tiny-btn" data-eact="vplot2d" style="width:auto;padding:0 4px;font-size:9.5px;" title="Plot predicted Edited + signed Delta 2D V-plot for ${escapeHtml(first2dModel.alias)}">\u03942D</button>` : ""}
              <button type="button" class="tiny-btn close" data-eact="del" title="Delete edit & its tracks">&times;</button>
            </div>
            <div class="ml-model-meta">anchor=${escapeHtml(String(ed.anchor ?? "none"))}</div>
            <div class="ml-edit-sites">${sitesHtml}</div>`;
          const addSiteBtn = card.querySelector('[data-eact="add-site"]');
          if (addSiteBtn) {
            addSiteBtn.addEventListener("click", () => {
              const existingTrack = state.tracks.find((t) => t.kind === "model" && t.editId === ed.id);
              const existing2d = state.tracks.find((t) => t.kind === "model_2d" && t.editId === ed.id);
              openModelModal("perturb", {
                targetEditId: ed.id,
                modelAlias: existingTrack?.modelAlias || existing2d?.modelAlias || first1dModel?.alias || null,
                head: existingTrack?.head || head1d || null,
              });
            });
          }
          const e1dBtn = card.querySelector('[data-eact="vplot1d"]');
          if (e1dBtn && first1dModel && head1d) {
            e1dBtn.addEventListener("click", async () => {
              try {
                const alias = first1dModel.alias;
                const wtRes = await apiJson(`/api/models/${encodeURIComponent(alias)}/vtracks`, {
                  method: "POST",
                  headers: { "Content-Type": "application/json" },
                  body: JSON.stringify({ head: head1d, func: "avg" }),
                });
                const koRes = await apiJson(`/api/models/${encodeURIComponent(alias)}/vtracks`, {
                  method: "POST",
                  headers: { "Content-Type": "application/json" },
                  body: JSON.stringify({ head: head1d, func: "avg", edit_id: ed.id }),
                });
                state.meta.models = koRes.models;
                state.meta.model_vtracks = koRes.model_vtracks;
                syncModelIndexes();
                const wtVt = wtRes.created?.[0]?.name;
                const koVt = koRes.created?.[0]?.name;
                const existingWt = state.tracks.find(
                  (t) => t.kind === "model" && t.modelAlias === alias && t.head === head1d && !t.editId
                );
                const existingKo = state.tracks.find(
                  (t) => t.kind === "model" && t.modelAlias === alias && t.head === head1d && t.editId === ed.id
                );
                const deltaExpr = wtVt && koVt ? `${koVt} - ${wtVt}` : "";
                const existingDelta = deltaExpr
                  ? state.tracks.find((t) => t.kind === "expr" && t.expr === deltaExpr)
                  : null;
                const pairGroup =
                  existingWt && existingWt.scaleMode && existingWt.scaleMode.startsWith("group:")
                    ? existingWt.scaleMode
                    : "group:A";
                let addedAny = false;
                let updatedScale = false;
                if (existingWt) {
                  if (existingWt.scaleMode !== pairGroup) {
                    existingWt.scaleMode = pairGroup;
                    updatedScale = true;
                  }
                } else {
                  await addModelTrack(alias, head1d, {
                    vtrackName: wtVt,
                    skipRegister: true,
                    scaleMode: pairGroup,
                    color: "#38bdf8",
                    deferFetch: true,
                  });
                  addedAny = true;
                }
                if (!existingKo) {
                  await addModelTrack(alias, head1d, {
                    editId: ed.id,
                    vtrackName: koVt,
                    skipRegister: true,
                    scaleMode: pairGroup,
                    color: "#c084fc",
                    deferFetch: true,
                  });
                  addedAny = true;
                }
                if (deltaExpr && !existingDelta) {
                  addExpressionTrack({
                    label: `\u0394 ${alias}:${head1d} (${ed.name} - WT)`,
                    expr: deltaExpr,
                    style: "bar",
                    color: "#22c55e",
                    deferFetch: true,
                  });
                  addedAny = true;
                }
                if (addedAny || updatedScale) {
                  renderTrackList();
                  scheduleFetch(0);
                }
                renderModelsSidebar();
                setStatus(
                  addedAny || updatedScale
                    ? `Added WT + Edited + \u0394 1D (${head1d}) for ${alias} [${ed.name}]`
                    : `WT + Edited + \u0394 1D (${head1d}) already plotted for ${alias} [${ed.name}]`
                );
              } catch (err) {
                setStatus(`1D KO plot error: ${err.message}`);
              }
            });
          }
          const eHicBtn = card.querySelector('[data-eact="hic2d"]');
          if (eHicBtn && firstHicModel) {
            eHicBtn.addEventListener("click", () => {
              const aliasHic = firstHicModel.alias;
              const existingHic = state.tracks.find((t) => t.kind === "model_hic" && t.modelAlias === aliasHic && !t.editId);
              const targetHead = existingHic?.head || firstHicModel.hic_heads?.[1]?.name || firstHicModel.hic_heads?.[0]?.name || "contact_maps:mean";
              const hasDiff = state.tracks.some(
                (t) => t.kind === "model_hic" && t.modelAlias === aliasHic && t.head === targetHead && t.editId === ed.id && !!t.diffMode
              );
              let added = 0;
              if (!existingHic) {
                addModelHicTrack(aliasHic, targetHead, { orientation: "upright", deferFetch: true });
                added += 1;
              }
              if (!hasDiff) {
                addModelHicTrack(aliasHic, targetHead, {
                  editId: ed.id,
                  diffMode: true,
                  orientation: "inverted",
                  deferFetch: true,
                });
                added += 1;
              }
              if (added > 0) {
                scheduleFetch(0);
                setStatus(`Added WT + inverted \u0394 Hi-C (${targetHead}) for ${aliasHic} [${ed.name}]`);
              } else {
                setStatus(`WT + \u0394 Hi-C (${targetHead}) already plotted for ${aliasHic} [${ed.name}]`);
              }
            });
          }
          const e2dBtn = card.querySelector('[data-eact="vplot2d"]');
          if (e2dBtn && first2dModel) {
            e2dBtn.addEventListener("click", () => {
              const alias2d = first2dModel.alias;
              const hasWt2d = state.tracks.some(
                (t) => t.kind === "model_2d" && t.modelAlias === alias2d && !t.editId
              );
              const hasEdit2d = state.tracks.some(
                (t) => t.kind === "model_2d" && t.modelAlias === alias2d && t.editId === ed.id && !t.diffMode
              );
              const hasDiff2d = state.tracks.some(
                (t) => t.kind === "model_2d" && t.modelAlias === alias2d && t.editId === ed.id && !!t.diffMode
              );
              let added = 0;
              if (!hasWt2d) {
                addModel2dTrack(alias2d, { deferFetch: true });
                added += 1;
              }
              if (!hasEdit2d) {
                addModel2dTrack(alias2d, { editId: ed.id, diffMode: false, deferFetch: true });
                added += 1;
              }
              if (!hasDiff2d) {
                addModel2dTrack(alias2d, { editId: ed.id, diffMode: true, deferFetch: true });
                added += 1;
              }
              if (added > 0) {
                scheduleFetch(0);
                setStatus(`Added WT/Edited/\u0394 2D V-plot(s) for ${alias2d} [${ed.name}]`);
              } else {
                setStatus(`WT + Edited + \u0394 2D V-plots already plotted for ${alias2d} [${ed.name}]`);
              }
            });
          }
          card.querySelectorAll('[data-eact="site-jump"]').forEach((btn) => {
            btn.addEventListener("click", () => {
              const idx = parseInt(btn.dataset.siteIdx, 10);
              const siteOp = ops[idx];
              if (!siteOp || !siteOp.chrom) return;
              const sEnd = siteOp.op === "insert" ? siteOp.start + 1 : siteOp.end;
              const span = siteOp.op === "insert" ? Math.max(1, siteOp.length_delta || 1) : Math.max(1, sEnd - siteOp.start);
              const pad = Math.max(1000, span * 20);
              navigateTo(siteOp.chrom, Math.max(0, siteOp.start - pad), sEnd + pad);
            });
          });
          card.querySelectorAll('[data-eact="site-del"]').forEach((btn) => {
            btn.addEventListener("click", async () => {
              if (btn.disabled) return;
              const idx = parseInt(btn.dataset.siteIdx, 10);
              const remainingOps = ops.filter((_, i) => i !== idx).map(toEditPayloadOp);
              if (remainingOps.length === 0) return;
              btn.disabled = true;
              try {
                const res = await apiJson("/api/edits", {
                  method: "POST",
                  headers: { "Content-Type": "application/json" },
                  body: JSON.stringify({
                    edit_id: ed.id,
                    name: ed.name,
                    anchor: ed.anchor ?? null,
                    ops: remainingOps,
                  }),
                });
                state.meta.seq_edits = res.seq_edits;
                state.meta.models = res.models;
                state.meta.model_vtracks = res.model_vtracks;
                syncModelIndexes();
                renderModelsSidebar();
                scheduleFetch(0);
                redrawAll();
                scheduleAutoSave();
                setStatus(`Removed site #${idx + 1} from "${ed.name}" (${remainingOps.length} remaining)`);
              } catch (err) {
                setStatus(`Error removing site: ${err.message}`);
              } finally {
                btn.disabled = false;
              }
            });
          });
          const delEdBtn = card.querySelector('[data-eact="del"]');
          delEdBtn.addEventListener("click", async () => {
            if (delEdBtn.disabled) return;
            delEdBtn.disabled = true;
            try {
              const removedVtNames = (state.meta.model_vtracks || [])
                .filter((v) => v.edit_id === ed.id)
                .map((v) => v.name);
              const res = await apiJson(`/api/edits/${encodeURIComponent(ed.id)}`, { method: "DELETE" });
              state.meta.seq_edits = res.seq_edits;
              state.meta.models = res.models;
              state.meta.model_vtracks = res.model_vtracks;
              syncModelIndexes();
              const { mutated } = pruneTracksReferencingVtracks(
                removedVtNames,
                (t) => (t.kind === "model" || t.kind === "model_2d" || t.kind === "model_hic") && t.editId === ed.id
              );
              renderModelsSidebar();
              markUserEdited();
              if (mutated) {
                renderTrackList();
                scheduleFetch(0);
              }
              scheduleAutoSave();
              redrawAll();
              setStatus(`Deleted edit "${ed.name}"`);
            } catch (err) {
              setStatus(`Error: ${err.message}`);
              delEdBtn.disabled = false;
            }
          });
          el.editList.appendChild(card);
        }
      }
    }
  }

  async function patchModelSettings(alias, body) {
    try {
      const res = await apiJson(`/api/models/${encodeURIComponent(alias)}`, {
        method: "PATCH",
        headers: { "Content-Type": "application/json" },
        body: JSON.stringify(body),
      });
      state.meta.models = res.models;
      state.meta.model_vtracks = res.model_vtracks;
      syncModelIndexes();
      renderModelsSidebar();
      scheduleFetch(0);
      setStatus(`Updated settings for model "${alias}"`);
      return true;
    } catch (err) {
      setStatus(`Model update error: ${err.message}`);
      renderModelsSidebar();
      return false;
    }
  }

  function resetPerturbDraftState() {
    lastTargetEditId = "";
    perturbDraftName = "";
    perturbDraftAnchor = "center";
    const targetSel = document.getElementById("ed-target-set");
    if (targetSel) targetSel.value = "";
    const nEl = document.getElementById("ed-name");
    if (nEl) nEl.value = "";
    const anchorEl = document.getElementById("ed-anchor");
    if (anchorEl) anchorEl.value = "center";
    const opEl = document.getElementById("ed-op");
    if (opEl) opEl.value = "shuffle";
    const chEl = document.getElementById("ed-chrom");
    if (chEl) chEl.value = "";
    const sEl = document.getElementById("ed-start");
    if (sEl) sEl.value = "";
    const eEl = document.getElementById("ed-end");
    if (eEl) eEl.value = "";
    const kEl = document.getElementById("ed-k");
    if (kEl) kEl.value = "2";
    const seedEl = document.getElementById("ed-seed");
    if (seedEl) seedEl.value = "60427";
    const seqEl = document.getElementById("ed-seq");
    if (seqEl) seqEl.value = "";
    const pairChk = document.getElementById("ed-plot-pair");
    if (pairChk) pairChk.checked = true;
    const deltaChk = document.getElementById("ed-plot-delta");
    if (deltaChk) deltaChk.checked = true;
    const p2dChk = document.getElementById("ed-plot-2d");
    if (p2dChk) p2dChk.checked = false;
    const pHicChk = document.getElementById("ed-plot-hic");
    if (pHicChk) pHicChk.checked = false;
    document.getElementById("ed-error")?.classList.add("hidden");
    syncEditOpFields();
    syncEditTargetSetUI(false);
  }

  function closeModelModal() {
    el.modelModal.classList.add("hidden");
    resetPerturbDraftState();
  }

  function switchModelModalTab(tab) {
    el.modelModal.querySelectorAll(".mtab").forEach((b) => b.classList.toggle("active", b.dataset.mltab === tab));
    el.modelModal.querySelectorAll(".modal-body").forEach((p) => p.classList.toggle("active", p.id === `mlpanel-${tab}`));
  }

  function syncMlAdapterFields() {
    const adapter = document.getElementById("ml-adapter").value;
    const isCheri = adapter === "cherimoya";
    const isAg = adapter === "alphagenome";
    const isCut = !isCheri && !isAg;
    document.getElementById("ml-cuthead-cond-wrap").classList.toggle("hidden", !isCut);
    document.getElementById("ml-cuthead-bc-wrap").classList.toggle("hidden", !isCut);
    document.getElementById("ml-cheri-track-wrap").classList.toggle("hidden", !isCheri);
    document.getElementById("ml-cheri-group-wrap").classList.toggle("hidden", !isCheri);
    document.getElementById("ml-ag-org-wrap")?.classList.toggle("hidden", !isAg);
    document.getElementById("ml-ag-win-wrap")?.classList.toggle("hidden", !isAg);
    document.getElementById("ml-ag-extra-row")?.classList.toggle("hidden", !isAg);

    const ml = state.meta?.ml || {};
    const pathEl = document.getElementById("ml-path");
    const batchEl = document.getElementById("ml-batch");
    const strideEl = document.getElementById("ml-stride");
    const rcEl = document.getElementById("ml-rc-avg");
    if (isAg) {
      if (ml.default_alphagenome_weights && (!pathEl.value.trim() || pathEl.value.trim() === (ml.models_root || ""))) {
        pathEl.value = ml.default_alphagenome_weights;
      }
      const win = parseInt(document.getElementById("ml-ag-window")?.value || "131072", 10);
      batchEl.value = String(win >= 131072 ? 1 : win >= 32768 ? 4 : 8);
      strideEl.placeholder = String(Math.floor(win / 2));
      rcEl.checked = false;
      const orgSel = document.getElementById("ml-ag-organism");
      if (orgSel && orgSel.options[0]) {
        const defOrg = ml.default_alphagenome_organism || "mouse";
        orgSel.options[0].textContent = `Auto (match DB: ${defOrg})`;
      }
    } else {
      strideEl.placeholder = "1000";
      if (parseInt(batchEl.value, 10) <= 1 && ml.default_batch_size) {
        batchEl.value = String(ml.default_batch_size);
      }
      rcEl.checked = true;
    }
  }

  function syncEditOpFields() {
    const op = document.getElementById("ed-op").value;
    document.getElementById("ed-end-wrap").classList.toggle("hidden", op === "insert");
    document.getElementById("ed-shuffle-opts").classList.toggle("hidden", op !== "shuffle");
    document.getElementById("ed-seq-opts").classList.toggle("hidden", op !== "implant" && op !== "insert");
  }

  function populateEditModelSelectors(presetAlias = null, presetHead = null) {
    const models = state.meta?.models || [];
    const mSel = document.getElementById("ed-model-select");
    const hSel = document.getElementById("ed-head-select");
    mSel.innerHTML = "";
    hSel.innerHTML = "";
    if (models.length === 0) {
      mSel.innerHTML = `<option value="">(no models loaded)</option>`;
      hSel.innerHTML = `<option value="">--</option>`;
      const p2dWrap = document.getElementById("ed-plot-2d-wrap");
      if (p2dWrap) p2dWrap.classList.add("hidden");
      const pHicWrap = document.getElementById("ed-plot-hic-wrap");
      if (pHicWrap) pHicWrap.classList.add("hidden");
      return;
    }
    for (const m of models) {
      const o = document.createElement("option");
      o.value = m.alias;
      o.textContent = m.alias;
      if (m.alias === presetAlias) o.selected = true;
      mSel.appendChild(o);
    }
    const updateHeads = (wantHead = null) => {
      const cur = state.modelMap[mSel.value] || models[0];
      const allAvail = (cur?.heads || []).filter((x) => !x.disabled_reason);
      const filterInp = document.getElementById("ed-head-filter");
      const showFilter = allAvail.length > 25;
      if (filterInp) {
        filterInp.classList.toggle("hidden", !showFilter);
        if (!showFilter) filterInp.value = "";
      }
      const renderOpts = (targetHead) => {
        const q = showFilter && filterInp ? filterInp.value.trim().toLowerCase() : "";
        const qTokens = q ? q.split(/\s+/).filter(Boolean) : [];
        let list = allAvail;
        if (qTokens.length > 0) {
          list = allAvail.filter((h) => {
            const hay = h.search || `${h.name} ${h.label || ""} ${h.description || ""}`.toLowerCase();
            return qTokens.every((tok) => hay.includes(tok));
          });
        } else if (showFilter) {
          const recSet = new Set(cur?.recommended_heads || []);
          const prio = [
            ...allAvail.filter((h) => h.vtrack || recSet.has(h.name) || h.name === targetHead),
            ...allAvail.filter((h) => !h.vtrack && !recSet.has(h.name) && h.name !== targetHead),
          ];
          list = prio.slice(0, 120);
        }
        hSel.innerHTML = "";
        for (const h of list.slice(0, 150)) {
          const o = document.createElement("option");
          o.value = h.name;
          const lbl = h.label && h.label !== h.name ? `${h.label} (${h.name})` : h.name;
          o.textContent = h.dna_only ? `${lbl} (\u26a1)` : lbl;
          if (h.name === targetHead) o.selected = true;
          hSel.appendChild(o);
        }
        if (hSel.options.length === 0) {
          hSel.innerHTML = `<option value="">(no matching heads)</option>`;
        }
      };
      if (filterInp) {
        filterInp.oninput = () => renderOpts(hSel.value || wantHead);
      }
      renderOpts(wantHead);
      const p2dWrap = document.getElementById("ed-plot-2d-wrap");
      if (p2dWrap) p2dWrap.classList.toggle("hidden", !cur?.supports_2d);
      const pHicWrap = document.getElementById("ed-plot-hic-wrap");
      const pHicSel = document.getElementById("ed-hic-head");
      if (pHicWrap && pHicSel) {
        const hasHic = !!(cur?.supports_hic && Array.isArray(cur?.hic_heads) && cur.hic_heads.length > 0);
        pHicWrap.classList.toggle("hidden", !hasHic);
        if (hasHic) {
          const prevVal = pHicSel.value;
          pHicSel.innerHTML = cur.hic_heads
            .map((hh) => `<option value="${escapeHtml(hh.name)}">${escapeHtml(hh.label)}</option>`)
            .join("");
          const defVal =
            cur.hic_heads.some((hh) => hh.name === prevVal)
              ? prevVal
              : cur.hic_heads[1]?.name || cur.hic_heads[0]?.name || "";
          if (defVal) pHicSel.value = defVal;
        }
      }
    };
    mSel.onchange = () => {
      const f = document.getElementById("ed-head-filter");
      if (f) f.value = "";
      updateHeads(state.modelMap[mSel.value]?.recommended_heads?.[0]);
    };
    updateHeads(presetHead || state.modelMap[mSel.value]?.recommended_heads?.[0]);
  }

  function clearDiscoveryBox(boxId) {
    const box = document.getElementById(boxId);
    if (box) {
      box.innerHTML = "";
      box.classList.add("hidden");
    }
  }

  let lastTargetEditId = "";
  let perturbDraftName = "";
  let perturbDraftAnchor = "center";

  function formatEditOpCoord(op) {
    if (!op || !op.chrom) return "";
    if (op.op === "insert") return `${op.chrom}:${R.formatCoord(op.start)}`;
    return `${op.chrom}:${R.formatCoord(op.start)}-${R.formatCoord(op.end)}`;
  }

  function formatEditOpPreview(op) {
    if (!op) return "";
    if (op.op === "delete") {
      const n = Math.abs(op.length_delta || ((op.end || 0) - (op.start || 0)) || 0);
      return `${op.ref_seq || ""} \u2192 [deleted ${n} bp]`;
    }
    if (op.op === "insert") {
      const seqShown = op.alt_seq || op.seq || "";
      const n = op.length_delta || (op.seq || seqShown).length;
      return `[insert +${n} bp] ${seqShown}`;
    }
    return `${op.ref_seq || ""} \u2192 ${op.alt_seq || op.seq || ""}`;
  }

  function toEditPayloadOp(op) {
    const out = { op: op.op, chrom: op.chrom, start: op.start };
    if (op.op !== "insert") out.end = op.end;
    if (op.op === "shuffle") {
      const kVal = op.k == null || op.k === "" ? NaN : Number(op.k);
      const seedVal = op.seed == null || op.seed === "" ? NaN : Number(op.seed);
      out.k = Number.isFinite(kVal) ? Math.trunc(kVal) : 2;
      out.seed = Number.isFinite(seedVal) ? Math.trunc(seedVal) : 60427;
    } else if (op.op === "implant" || op.op === "insert") {
      out.seq = op.seq ?? op.alt_seq ?? "";
    }
    return out;
  }

  function editHasViewportTracks(editId) {
    if (!editId) return false;
    const edVtNames = new Set(
      (state.meta?.model_vtracks || [])
        .filter((v) => v.edit_id === editId)
        .map((v) => v.name)
    );
    return state.tracks.some((t) => {
      if ((t.kind === "model" || t.kind === "model_2d") && t.editId === editId) return true;
      if (edVtNames.size === 0) return false;
      if (t.kind === "expr" && t.expr) {
        const toks = String(t.expr).match(/[A-Za-z_][A-Za-z0-9_.]*/g) || [];
        return toks.some((tok) => edVtNames.has(tok));
      }
      if (t.kind === "heatmap" && Array.isArray(t.tracks)) {
        return t.tracks.some((name) => edVtNames.has(name));
      }
      return false;
    });
  }

  function populateEditTargetSelector(presetTargetEditId = "") {
    const sel = document.getElementById("ed-target-set");
    if (!sel) return;
    const edits = state.meta?.seq_edits || [];
    sel.innerHTML = "";
    const newOpt = document.createElement("option");
    newOpt.value = "";
    newOpt.textContent = "Create new edit set";
    sel.appendChild(newOpt);
    let matched = false;
    for (const ed of edits) {
      const n = (ed.ops || []).length;
      const opt = document.createElement("option");
      opt.value = ed.id;
      opt.textContent = `Append to: ${ed.name} (${n} ${n === 1 ? "site" : "sites"})`;
      if (presetTargetEditId && ed.id === presetTargetEditId) {
        opt.selected = true;
        matched = true;
      }
      sel.appendChild(opt);
    }
    sel.value = matched ? presetTargetEditId : "";
  }

  function syncEditTargetSetUI(applyEditMeta = false) {
    const sel = document.getElementById("ed-target-set");
    const preview = document.getElementById("ed-existing-preview");
    const submitBtn = document.getElementById("btn-submit-ed");
    const nEl = document.getElementById("ed-name");
    const anchorEl = document.getElementById("ed-anchor");
    const targetId = sel?.value || "";
    const ed = targetId
      ? (state.meta?.seq_edits || []).find((e) => e.id === targetId) || null
      : null;

    if (submitBtn) {
      submitBtn.textContent = ed ? "Append Site & Re-Predict" : "Apply Edit & Predict";
    }
    if (!ed) {
      if (preview) {
        preview.innerHTML = "";
        preview.classList.add("hidden");
      }
      return;
    }

    if (applyEditMeta) {
      if (nEl) nEl.value = ed.name;
      if (anchorEl) anchorEl.value = ed.anchor === null || ed.anchor === undefined ? "none" : ed.anchor;
    }

    if (preview) {
      const ops = Array.isArray(ed.ops) ? ed.ops : [];
      const rows = ops
        .map((siteOp, idx) => {
          const sCoord = formatEditOpCoord(siteOp);
          const sPreview = formatEditOpPreview(siteOp);
          return `
            <div class="ed-existing-row">
              <span class="ml-edit-site-idx">#${idx + 1}</span>
              <span class="ml-pill edit-op">${escapeHtml(siteOp.op || "edit")}</span>
              <span class="ed-existing-coord" title="${escapeHtml(sCoord)}">${escapeHtml(sCoord)}</span>
              <span class="ed-existing-seq" title="${escapeHtml(sPreview)}">${escapeHtml(sPreview)}</span>
            </div>`;
        })
        .join("");
      const hint = editHasViewportTracks(ed.id)
        ? `<div class="ed-existing-hint">Existing WT / Edited / \u0394 tracks will re-predict in place.</div>`
        : "";
      preview.innerHTML = `<div class="ed-existing-hdr">Existing sites in ${escapeHtml(ed.name)} (${ops.length})</div>${rows}${hint}`;
      preview.classList.remove("hidden");
    }
  }

  function prefillPerturbDefaults(preset = {}, onlyIfEmpty = false) {
    const mid = Math.floor((state.start + state.end) / 2);
    const ch = preset.chrom || state.chrom;
    const s = preset.start ?? Math.max(0, mid - 10);
    const e = preset.end ?? s + 20;
    const chEl = document.getElementById("ed-chrom");
    const sEl = document.getElementById("ed-start");
    const eEl = document.getElementById("ed-end");
    const nEl = document.getElementById("ed-name");
    const anchorEl = document.getElementById("ed-anchor");
    const targetSel = document.getElementById("ed-target-set");

    const prevTargetId = targetSel?.value || lastTargetEditId;
    const wantTarget =
      preset.targetEditId !== undefined
        ? (preset.targetEditId || "")
        : (onlyIfEmpty ? (targetSel?.value || "") : "");
    populateEditTargetSelector(wantTarget);
    const activeTargetId = targetSel?.value || "";
    const activeEdit = activeTargetId
      ? (state.meta?.seq_edits || []).find((ed) => ed.id === activeTargetId) || null
      : null;
    const lostTargetEdit = !!prevTargetId && !activeEdit;
    if (lostTargetEdit) {
      if (nEl) nEl.value = "";
      if (anchorEl) anchorEl.value = "center";
      perturbDraftName = "";
      perturbDraftAnchor = "center";
    }

    if (!onlyIfEmpty || !chEl.value.trim()) chEl.value = ch;
    if (!onlyIfEmpty || !sEl.value.trim()) sEl.value = String(s);
    if (!onlyIfEmpty || !eEl.value.trim()) eEl.value = String(e);

    if (activeEdit) {
      if (!onlyIfEmpty || preset.targetEditId !== undefined) {
        perturbDraftName = preset.name || `KO_${ch}_${s}`;
        perturbDraftAnchor = "center";
        nEl.value = activeEdit.name;
        if (anchorEl) {
          anchorEl.value = activeEdit.anchor === null || activeEdit.anchor === undefined ? "none" : activeEdit.anchor;
        }
      }
    } else if (!lostTargetEdit && (!onlyIfEmpty || !nEl.value.trim())) {
      const draftName = preset.name || `KO_${ch}_${s}`;
      nEl.value = draftName;
      perturbDraftName = draftName;
      if (anchorEl && !onlyIfEmpty) {
        anchorEl.value = "center";
        perturbDraftAnchor = "center";
      }
    } else if (lostTargetEdit && !onlyIfEmpty && preset.name) {
      nEl.value = preset.name;
      perturbDraftName = preset.name;
    }
    lastTargetEditId = activeTargetId;
    syncEditTargetSetUI(false);

    populateEditModelSelectors(preset.modelAlias || null, preset.head || null);
    const p2dChk = document.getElementById("ed-plot-2d");
    if (p2dChk) {
      if (preset.plot2d !== undefined) p2dChk.checked = !!preset.plot2d;
      else if (preset.targetEditId) p2dChk.checked = false;
    }
    const pHicChk = document.getElementById("ed-plot-hic");
    if (pHicChk) {
      if (preset.plotHic !== undefined) pHicChk.checked = !!preset.plotHic;
      else if (preset.targetEditId) pHicChk.checked = false;
    }
    const pHicSel = document.getElementById("ed-hic-head");
    if (pHicSel && preset.hicHead && [...pHicSel.options].some((o) => o.value === preset.hicHead)) {
      pHicSel.value = preset.hicHead;
    }
  }

  function openModelModal(tab = "load", preset = {}) {
    document.getElementById("ml-load-error").classList.add("hidden");
    document.getElementById("ed-error").classList.add("hidden");
    const fragErr = document.getElementById("frag-load-error");
    if (fragErr) fragErr.classList.add("hidden");
    clearDiscoveryBox("ml-discover-box");
    clearDiscoveryBox("frag-discover-box");
    switchModelModalTab(tab);
    syncMlAdapterFields();
    syncEditOpFields();

    if (tab === "perturb") {
      if (!preset.targetEditId) resetPerturbDraftState();
      prefillPerturbDefaults(preset, false);
    } else if (tab === "frags") {
      const fcaps = state.meta?.fragment_caps || {};
      const fp = document.getElementById("frag-path");
      if (fp && !fp.value.trim() && fcaps.frags_root) {
        fp.value = fcaps.frags_root;
      }
    } else {
      const ml = state.meta?.ml || {};
      if (ml.models_root && !document.getElementById("ml-path").value.trim()) {
        document.getElementById("ml-path").value = ml.models_root;
      }
      if (ml.default_batch_size && document.getElementById("ml-adapter").value !== "alphagenome") {
        document.getElementById("ml-batch").value = String(ml.default_batch_size);
      }
      syncMlAdapterFields();
    }
    el.modelModal.classList.remove("hidden");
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
    if (state.searchAbortCtrl) state.searchAbortCtrl.abort();
    if (!q) {
      hideSearchDropdown();
      return;
    }
    const seq = ++state.searchSeq;
    const ctrl = new AbortController();
    state.searchAbortCtrl = ctrl;
    try {
      const res = await apiJson(`/api/search?q=${encodeURIComponent(q)}&limit=15`, {
        signal: ctrl.signal,
      });
      if (ctrl.signal.aborted || seq !== state.searchSeq) return;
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
    } catch (err) {
      if (err.name === "AbortError" || err.name === "StaleError") return;
    }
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

  // Text for a `# comment` in generated Python: kept on one line, so it cannot start a statement.
  function pyCommentText(raw) {
    return String(raw ?? "").replace(/\s+/g, " ").trim();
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
    document.getElementById("grp-error")?.classList.add("hidden");
    switchModalTab(tab);
    el.exprModal.classList.remove("hidden");
    if (tab === "vtrack") setVtMode("signal");
    if (tab === "pssm") setTimeout(updatePssmLogoPreview, 20);
    if (tab === "heatmap") renderHeatmapPicker();
    if (tab === "group") renderGroupPicker();
  }

  /* Multi-Track Heatmap Modal Builder */
  function getHeatmapCandidateNames() {
    const mvts = (state.meta?.model_vtracks || []).map((v) => v.name);
    const vts = (state.meta?.vtracks || []).map((v) => v.name);
    const dbs = (state.meta?.tracks || []).map((t) => t.name);
    return [...mvts, ...vts, ...dbs];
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

  function ensureSelectOption(selEl, val, label) {
    if (!selEl) return;
    const sVal = String(val);
    if (![...selEl.options].some((o) => o.value === sVal)) {
      const opt = document.createElement("option");
      opt.value = sVal;
      opt.textContent = label || sVal;
      opt.dataset.dynamicOpt = "1";
      selEl.appendChild(opt);
    }
    selEl.value = sVal;
  }

  function openHeatmapModal(editTrackId = null) {
    state.hmEditTrackId = editTrackId;
    const existing = editTrackId ? state.tracks.find((t) => t.id === editTrackId) : null;
    const scaleSel = document.getElementById("hm-scale");
    const binSel = document.getElementById("hm-binsize");
    const fnSel = document.getElementById("hm-func");
    for (const s of [scaleSel, binSel, fnSel]) {
      s?.querySelectorAll('option[data-dynamic-opt="1"]').forEach((o) => o.remove());
    }
    if (existing && existing.kind === "heatmap") {
      state.hmSelectedTracks = [...(existing.tracks || [])];
      document.getElementById("hm-label").value = existing.label || "";
      document.getElementById("hm-colormap").value = existing.colormap || "viridis";
      document.getElementById("hm-transform").value = existing.transform || "none";
      const scMode = existing.scaleMode || "p98";
      ensureSelectOption(scaleSel, scMode, scMode === "fixed" ? "Fixed Min/Max" : scMode);
      const bsVal = existing.binsize ?? "auto";
      ensureSelectOption(binSel, bsVal, formatBinShort(bsVal));
      const fnVal = existing.func || "auto";
      ensureSelectOption(fnSel, fnVal, fnVal);
      document.getElementById("btn-save-hm").textContent = "Update Heatmap Track";
    } else {
      state.hmSelectedTracks = [];
      document.getElementById("hm-label").value = "";
      document.getElementById("hm-colormap").value = state.theme === "light" ? "whiteRed" : "viridis";
      document.getElementById("hm-transform").value = "none";
      scaleSel.value = "p98";
      binSel.value = "auto";
      fnSel.value = "auto";
      document.getElementById("btn-save-hm").textContent = "Add Heatmap Track";
    }
    document.getElementById("hm-filter").value = "";
    openModal("heatmap");
  }

  function renderGroupPicker() {
    const filterVal = document.getElementById("grp-filter")?.value || "";
    const allNames = getHeatmapCandidateNames();
    const matched = matchHeatmapFilter(allNames, filterVal);
    const selSourceSet = new Set(state.grpSelectedTracks.map((x) => x.source).filter(Boolean));

    const mcEl = document.getElementById("grp-match-count");
    if (mcEl) mcEl.textContent = `${matched.length.toLocaleString()} matching`;
    const scEl = document.getElementById("grp-selected-count");
    if (scEl) scEl.textContent = String(state.grpSelectedTracks.length);

    const availEl = document.getElementById("grp-avail-list");
    availEl.innerHTML = "";
    const fragA = document.createDocumentFragment();
    let shown = 0;
    for (let i = 0; i < matched.length && shown < 200; i++) {
      const name = matched[i];
      if (selSourceSet.has(name)) continue;
      const row = document.createElement("div");
      row.className = "hm-row-item";
      row.title = name;
      row.innerHTML = `<span class="leaf-name">${escapeHtml(name)}</span><span style="color:var(--accent);">+</span>`;
      row.addEventListener("click", () => {
        if (state.grpSelectedTracks.length >= MAX_GROUP_TRACKS) return;
        state.grpSelectedTracks.push({ source: name, label: name, trackId: null });
        renderGroupPicker();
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

    const selEl = document.getElementById("grp-selected-list");
    selEl.innerHTML = "";
    const fragS = document.createDocumentFragment();
    state.grpSelectedTracks.forEach((item, idx) => {
      const row = document.createElement("div");
      row.className = "hm-row-item selected";
      row.title = item.label || item.source || "";
      row.innerHTML = `
        <span class="leaf-name">${idx + 1}. ${escapeHtml(item.label || item.source || "")}</span>
        <span style="display:flex;gap:2px;flex-shrink:0;">
          <button type="button" class="tiny-btn" data-gup="${idx}" title="Move up">&#8593;</button>
          <button type="button" class="tiny-btn" data-gdn="${idx}" title="Move down">&#8595;</button>
          <button type="button" class="tiny-btn close" data-grm="${idx}" title="Remove">&times;</button>
        </span>`;
      row.querySelector("[data-gup]").addEventListener("click", (e) => {
        e.stopPropagation();
        if (idx > 0) {
          [state.grpSelectedTracks[idx - 1], state.grpSelectedTracks[idx]] = [
            state.grpSelectedTracks[idx],
            state.grpSelectedTracks[idx - 1],
          ];
          renderGroupPicker();
        }
      });
      row.querySelector("[data-gdn]").addEventListener("click", (e) => {
        e.stopPropagation();
        if (idx < state.grpSelectedTracks.length - 1) {
          [state.grpSelectedTracks[idx + 1], state.grpSelectedTracks[idx]] = [
            state.grpSelectedTracks[idx],
            state.grpSelectedTracks[idx + 1],
          ];
          renderGroupPicker();
        }
      });
      row.querySelector("[data-grm]").addEventListener("click", (e) => {
        e.stopPropagation();
        state.grpSelectedTracks.splice(idx, 1);
        renderGroupPicker();
      });
      fragS.appendChild(row);
    });
    if (state.grpSelectedTracks.length === 0) {
      const empty = document.createElement("div");
      empty.style.cssText = "padding:8px;color:var(--text-dim);font-size:11px;";
      empty.textContent = "Click tracks on the left or use 'Add matched' above.";
      fragS.appendChild(empty);
    }
    selEl.appendChild(fragS);
  }

  function openGroupModal(editGroupId = null) {
    state.grpEditId = editGroupId;
    const grp = editGroupId ? state.trackGroups[editGroupId] : null;
    if (grp) {
      const members = state.tracks.filter((t) => t.groupId === grp.id);
      state.grpSelectedTracks = members.map((t) => ({
        trackId: t.id,
        source: t.kind === "track" ? t.track : t.kind === "model" ? t.vtrackName : t.kind === "expr" ? t.expr : null,
        label: t.label || t.track || t.expr || t.id,
      }));
      document.getElementById("grp-label").value = grp.label || "";
      document.getElementById("grp-color").value = safeColor(grp.color);
      document.getElementById("grp-shared-scale").checked = !!grp.sharedScale;
      document.getElementById("grp-style").value = "auto";
      document.getElementById("grp-binsize").value = "auto";
      document.getElementById("grp-height").value = "80";
      document.getElementById("btn-save-grp").textContent = "Update Track Group";
    } else {
      state.grpSelectedTracks = [];
      document.getElementById("grp-label").value = "";
      document.getElementById("grp-color").value = PALETTE[state.colorIdx % PALETTE.length];
      document.getElementById("grp-shared-scale").checked = false;
      document.getElementById("grp-style").value = "auto";
      document.getElementById("grp-binsize").value = "auto";
      document.getElementById("grp-height").value = "80";
      document.getElementById("btn-save-grp").textContent = "Add Track Group";
    }
    document.getElementById("grp-filter").value = "";
    openModal("group");
  }

  function closeModal() {
    el.exprModal.classList.add("hidden");
    state.hmEditTrackId = null;
    state.hmSelectedTracks = [];
    state.grpEditId = null;
    state.grpSelectedTracks = [];
    const saveHmBtn = document.getElementById("btn-save-hm");
    if (saveHmBtn) saveHmBtn.textContent = "Add Heatmap Track";
    const saveGrpBtn = document.getElementById("btn-save-grp");
    if (saveGrpBtn) saveGrpBtn.textContent = "Add Track Group";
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
    const mvts = state.meta?.model_vtracks || [];
    if (mvts.length) {
      const ogM = document.createElement("optgroup");
      ogM.label = "ML Model Virtual Tracks";
      for (const vt of mvts) {
        const o = document.createElement("option");
        o.value = vt.name;
        o.textContent = `${vt.name} (ML ${vt.model_alias}:${vt.head}${vt.edit_id ? " KO" : ""})`;
        ogM.appendChild(o);
      }
      insertSel.appendChild(ogM);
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
    let lastExportGid = null;
    for (const t of state.tracks) {
      if (isTrackInCollapsedGroup(t)) continue;
      if (t.groupId && state.trackGroups[t.groupId] && t.groupId !== lastExportGid) {
        const g = state.trackGroups[t.groupId];
        rows.push({ label: `\u25be ${g.label}`, color: g.color, h: 22, canvas: null, isGroupBanner: true });
        lastExportGid = t.groupId;
      } else if (!t.groupId) {
        lastExportGid = null;
      }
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
      ctx.fillRect(0, y, r.isGroupBanner ? totalW : gutterW, r.h);
      if (r.color) {
        ctx.fillStyle = r.color;
        ctx.fillRect(8, y + r.h / 2 - 5, 8, 10);
      }
      ctx.fillStyle = pal.text;
      const lbl = r.label.length > 30 ? r.label.slice(0, 29) + "\u2026" : r.label;
      ctx.fillText(lbl, r.color ? 22 : 10, y + r.h / 2);

      if (r.canvas && r.canvas.width > 0 && r.canvas.height > 0) {
        ctx.drawImage(r.canvas, 0, 0, r.canvas.width, r.canvas.height, gutterW, y, plotW, r.h);
      }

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
    return "mb_presets_" + (state.meta?.db_path || state.meta?.genome || "default");
  }

  function serializeSession() {
    return {
      version: 1,
      genome: state.meta?.genome || "",
      db_path: state.meta?.db_path || "",
      locus: { chrom: state.chrom, start: state.start, end: state.end },
      tracks: state.tracks.map((t) => ({ ...t })),
      trackGroups: Object.values(state.trackGroups || {}).map((g) => ({ ...g })),
      vtracks: (state.meta?.vtracks || []).map((v) => ({ ...v })),
      seqEdits: (state.meta?.seq_edits || []).map((e) => ({ ...e })),
      modelVtracks: collectActiveModelVtracks(),
      customPssms: (state.meta?.pssms || [])
        .filter((p) => p.source === "custom")
        .map((p) => ({ id: p.id, name: p.name, prior: p.prior, matrix: p.matrix })),
    };
  }

  // Disarm autosave and URL-hash writes that were scheduled for a session being abandoned.
  function cancelPendingSaves() {
    for (const key of ["saveTimer", "urlSyncTimer", "urlHashTimer"]) {
      if (state[key]) {
        clearTimeout(state[key]);
        state[key] = null;
      }
    }
  }

  function scheduleAutoSave() {
    if (!state.sessionReady || state.suppressAutoSaveUntilEdit) return;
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

  /* Session files, share links and autosaves are untrusted input. */
  function isSessionEntry(v) {
    return v !== null && typeof v === "object" && !Array.isArray(v);
  }

  function sessionEntries(list, what, warnings) {
    if (list === undefined || list === null) return [];
    if (!Array.isArray(list)) {
      warnings.push(`Ignored malformed ${what} list`);
      return [];
    }
    const out = list.filter(isSessionEntry);
    const bad = list.length - out.length;
    if (bad > 0) warnings.push(`Skipped ${bad} malformed ${what} ${bad === 1 ? "entry" : "entries"}`);
    return out;
  }

  /* The locus of a session, autosave or share link as {chrom, start, end}, or null when the
     chromosome is unknown or a coordinate is not a number, so callers use their own default. */
  function sessionLocusOrNull(locus) {
    const chrom = resolveChromName(locus?.chrom);
    if (!chrom || !Object.prototype.hasOwnProperty.call(state.chromSizes, chrom)) return null;
    // Only numbers and numeric strings: Number() would turn null, [] or true into 0 or 1.
    const num = (v) => (typeof v === "number" || (typeof v === "string" && v.trim() !== "") ? safeNum(v, NaN) : NaN);
    const start = num(locus.start);
    const end = num(locus.end);
    return Number.isFinite(start) && Number.isFinite(end) ? { chrom, start, end } : null;
  }

  // Display defaults shared by restored line/area signal tracks.
  function applySignalDisplayDefaults(t, style = "area") {
    t.style = t.style || style;
    t.scaleMode = t.scaleMode || "auto";
    t.smoothWindow = Math.max(0, Math.min(500, Math.trunc(safeNum(t.smoothWindow, 0))));
    t.zscore = !!t.zscore;
    t.hlines = Array.isArray(t.hlines) ? t.hlines.filter(isSessionEntry) : [];
  }

  // Display defaults shared by restored experimental and predicted Hi-C tracks.
  function applyHicDisplayDefaults(t) {
    t.displayMode = ["triangle", "arcs", "both"].includes(t.displayMode) ? t.displayMode : "triangle";
    t.arcTopK = Math.max(10, Math.min(500, Math.trunc(safeNum(t.arcTopK, 80))));
    t.arcRank = t.arcRank === "raw" ? "raw" : "enriched";
    t.orientation = t.orientation === "inverted" ? "inverted" : "upright";
    t.maxDist = t.maxDist ?? "auto";
    t.transform = t.transform === "log1p" ? "log1p" : "none";
    t.scaleMode = t.scaleMode || "p98";
    t.contrast = Math.max(0.25, Math.min(4, safeNum(t.contrast, 1.0)));
  }

  async function applySession(sess, { restoreLocus = true, allowEditOverwrite = false, fromShareHash = false, isUserImport = false } = {}) {
    if (!sess || !Array.isArray(sess.tracks)) return false;
    state.sessionReady = false;
    if (isUserImport) state.suppressAutoSaveUntilEdit = false;

    cancelViewportFetches();
    state.hicHoverAnchors = null;
    closeTrackPopover();

    const warnings = [];
    const editIdRemap = {};
    const vtNameRemap = {};
    const rewriteVtRefsInExpr = (expr) => {
      const keys = Object.keys(vtNameRemap);
      if (!expr || keys.length === 0) return expr;
      return String(expr).replace(/[A-Za-z_][A-Za-z0-9_.]*/g, (tok) => vtNameRemap[tok] || tok);
    };

    // 1. Restore custom PSSMs on backend if missing
    const pssmIdRemap = {};
    for (const cp of sessionEntries(sess.customPssms, "custom motif", warnings)) {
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
      } catch (err) {
        warnings.push(`PSSM "${cp.name || cp.id}": ${err.message}`);
      }
    }

    // 2. Restore session virtual tracks on backend
    for (const vt of sessionEntries(sess.vtracks, "virtual track", warnings)) {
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
            params: vt.params ?? null,
            kmer: vt.kmer ?? null,
            strand: vt.strand ?? null,
          }),
        });
        state.meta.vtracks = res.vtracks;
      } catch (err) {
        warnings.push(`VTrack "${vt.name}": ${err.message}`);
      }
    }

    // 2b. Restore in-silico sequence edits on backend if present
    const existingEdits = new Map((state.meta?.seq_edits || []).map((e) => [e.id, e]));
    for (const ed of sessionEntries(sess.seqEdits, "sequence edit", warnings)) {
      if (!Array.isArray(ed.ops) || ed.ops.length === 0) continue;
      // Applying only some of an edit's operations would change the sequence: skip it whole.
      if (!ed.ops.every(isSessionEntry)) {
        warnings.push(`Edit "${ed.name || ed.id}": skipped (malformed operation)`);
        continue;
      }
      const payloadOps = ed.ops.map(toEditPayloadOp);
      let targetEditId = ed.id;
      const existing = targetEditId ? existingEdits.get(targetEditId) : null;
      if (existing && !allowEditOverwrite) {
        const same =
          existing.name === ed.name &&
          (existing.anchor ?? null) === (ed.anchor ?? null) &&
          JSON.stringify((existing.ops || []).map(toEditPayloadOp)) === JSON.stringify(payloadOps);
        if (same) {
          editIdRemap[ed.id] = ed.id;
          continue;
        }
        let n = 2;
        let cand = `${ed.id}_${n}`;
        while (existingEdits.has(cand)) {
          n++;
          cand = `${ed.id}_${n}`;
        }
        targetEditId = cand;
        editIdRemap[ed.id] = cand;
        warnings.push(`Remapped colliding edit "${ed.id}" to "${cand}"`);
      }
      try {
        const res = await apiJson("/api/edits", {
          method: "POST",
          headers: { "Content-Type": "application/json" },
          body: JSON.stringify({
            edit_id: targetEditId,
            name: ed.name,
            anchor: ed.anchor ?? "center",
            ops: payloadOps,
          }),
        });
        state.meta.seq_edits = res.seq_edits;
        if (res.edit) {
          existingEdits.set(res.edit.id, res.edit);
          if (ed.id) editIdRemap[ed.id] = res.edit.id;
        }
      } catch (err) {
        warnings.push(`Edit "${ed.name || ed.id}": ${err.message}`);
      }
    }
    // 2c. Re-register saved model vtracks for loaded models BEFORE filtering heatmaps
    for (const mv of sessionEntries(sess.modelVtracks, "model virtual track", warnings)) {
      if (!mv.model_alias || !mv.head) continue;
      if (!state.modelMap[mv.model_alias]) {
        warnings.push(`Model "${mv.model_alias}" not loaded (vtrack "${mv.name || mv.head}" skipped)`);
        continue;
      }
      const mappedEditId = mv.edit_id ? (editIdRemap[mv.edit_id] || mv.edit_id) : null;
      const editRemapped = Boolean(mv.edit_id && mappedEditId !== mv.edit_id);
      try {
        const res = await apiJson(`/api/models/${encodeURIComponent(mv.model_alias)}/vtracks`, {
          method: "POST",
          headers: { "Content-Type": "application/json" },
          body: JSON.stringify({
            head: mv.head,
            name: editRemapped ? null : (mv.name || null),
            func: mv.func || "avg",
            stride: mv.stride || null,
            edit_id: mappedEditId,
            anchor: mv.anchor ?? null,
            sshift: mv.sshift || 0,
            eshift: mv.eshift || 0,
          }),
        });
        state.meta.models = res.models;
        state.meta.model_vtracks = res.model_vtracks;
        const createdName = res.created?.[0]?.name;
        if (mv.name && createdName && createdName !== mv.name) {
          vtNameRemap[mv.name] = createdName;
        }
      } catch (err) {
        warnings.push(`Model vtrack "${mv.name || mv.head}": ${err.message}`);
      }
    }
    syncModelIndexes();

    // 3. Restore track groups + tracks that are valid in the current DB
    const restoredGroups = {};
    const groupIdRemap = {};
    for (const rawG of sessionEntries(sess.trackGroups, "track group", warnings)) {
      if (!rawG.id) continue;
      const newGid = genId("grp");
      groupIdRemap[String(rawG.id)] = newGid;
      restoredGroups[newGid] = {
        id: newGid,
        label: String(rawG.label || "Group").slice(0, 120),
        color: safeColor(rawG.color || nextColor()),
        collapsed: !!rawG.collapsed,
        sharedScale: !!rawG.sharedScale,
      };
    }

    const ivSet = new Set(state.meta?.intervals || []);
    const vtSet = new Set([
      ...(state.meta?.vtracks || []).map((v) => v.name),
      ...(state.meta?.model_vtracks || []).map((v) => v.name),
    ]);
    const restored = [];
    const trackEntries = sessionEntries(sess.tracks, "track", warnings);
    let droppedCount = sess.tracks.length - trackEntries.length;
    for (const t of trackEntries) {
      const copy = { ...t, id: genId(t.kind || "tr") };
      // A non-string scaleMode would throw later, in drawing code; drop it so the default applies.
      const hasExplicitScaleMode = typeof copy.scaleMode === "string" && copy.scaleMode.length > 0;
      if (typeof copy.scaleMode !== "string") delete copy.scaleMode;
      if (copy.kind === "track") {
        if (!state.trackMap[copy.track]) {
          droppedCount += 1;
          warnings.push(`Missing track "${copy.track}"`);
          continue;
        }
        const info = state.trackMap[copy.track];
        copy.label = copy.label || copy.track;
        copy.trackType = info.type;
        copy.nativeBin = info.bin_size ?? null;
        copy.binsize = copy.binsize ?? (info.type === "sparse" ? "1" : "auto");
        copy.func = copy.func || (info.type === "sparse" ? "sum" : "avg");
        applySignalDisplayDefaults(copy, info.type === "sparse" ? "bar" : "area");
      } else if (copy.kind === "expr") {
        if (!copy.expr || !String(copy.expr).trim()) {
          droppedCount += 1;
          warnings.push("Skipped empty expression track");
          continue;
        }
        copy.expr = rewriteVtRefsInExpr(String(copy.expr).trim());
        copy.label = copy.label || copy.expr;
        copy.description = `Live expression: ${copy.expr}`;
        copy.binsize = copy.binsize ?? "auto";
        copy.func = "expr";
        applySignalDisplayDefaults(copy);
      } else if (copy.kind === "heatmap") {
        const list = (Array.isArray(copy.tracks) ? copy.tracks : [])
          .map((n) => {
            const s = String(n || "").trim();
            return vtNameRemap[s] || s;
          })
          .filter((n) => n && (state.trackMap[n] || vtSet.has(n)))
          .slice(0, MAX_HEATMAP_TRACKS);
        if (list.length === 0) {
          droppedCount += 1;
          warnings.push(`Empty heatmap "${copy.label || "heatmap"}"`);
          continue;
        }
        copy.tracks = list;
        copy.label = copy.label || `Heatmap (${list.length} tracks)`;
        copy.description = `${list.length} tracks stacked as heatmap`;
        copy.binsize = copy.binsize ?? "auto";
        copy.func = copy.func || "auto";
        copy.colormap = copy.colormap || (state.theme === "light" ? "whiteRed" : "viridis");
        copy.transform = copy.transform || "none";
        copy.scaleMode = copy.scaleMode || "p98";
        copy.showLabels = copy.showLabels ?? list.length <= 24;
      } else if (copy.kind === "model") {
        if (copy.editId && editIdRemap[copy.editId]) {
          copy.editId = editIdRemap[copy.editId];
        }
        if (copy.vtrackName && vtNameRemap[copy.vtrackName]) {
          copy.vtrackName = vtNameRemap[copy.vtrackName];
        }
        copy.label = copy.label || `${copy.modelAlias}:${copy.head}`;
        copy.binsize = copy.binsize ?? "auto";
        copy.func = copy.func || "avg";
        applySignalDisplayDefaults(copy);
        if (state.modelMap[copy.modelAlias]) {
          const alreadyRegistered =
            copy.vtrackName && (state.meta?.model_vtracks || []).some((v) => v.name === copy.vtrackName);
          if (!alreadyRegistered) {
            try {
              const res = await apiJson(`/api/models/${encodeURIComponent(copy.modelAlias)}/vtracks`, {
                method: "POST",
                headers: { "Content-Type": "application/json" },
                body: JSON.stringify({
                  head: copy.head,
                  name: copy.vtrackName || null,
                  func: copy.func,
                  stride: copy.stride || null,
                  edit_id: copy.editId || null,
                  anchor: copy.anchor ?? null,
                  sshift: copy.sshift || 0,
                  eshift: copy.eshift || 0,
                }),
              });
              state.meta.models = res.models;
              state.meta.model_vtracks = res.model_vtracks;
              syncModelIndexes();
              if (res.created?.[0]?.name) copy.vtrackName = res.created[0].name;
            } catch (err) {
              warnings.push(`Model vtrack ${copy.modelAlias}:${copy.head}: ${err.message}`);
            }
          }
        }
      } else if (copy.kind === "fragments") {
        copy.fragAlias = String(copy.fragAlias || "");
        copy.feature = copy.feature || "cuts";
        copy.minLen = Math.max(1, Math.trunc(safeNum(copy.minLen, 20)));
        copy.maxLen = Math.max(copy.minLen + 5, Math.trunc(safeNum(copy.maxLen, 300)));
        copy.renderMode = copy.renderMode || "auto";
        copy.dotSize = Math.max(1.2, Math.min(5, safeNum(copy.dotSize, 2.2)));
        copy.dotAlpha = Math.max(0.1, Math.min(0.95, safeNum(copy.dotAlpha, 0.48)));
        copy.label = copy.label || `${copy.fragAlias} (${copy.feature})`;
      } else if (copy.kind === "model_2d") {
        if (copy.editId && editIdRemap[copy.editId]) {
          copy.editId = editIdRemap[copy.editId];
        }
        copy.modelAlias = String(copy.modelAlias || "");
        copy.feature = copy.feature || "cuts";
        copy.minLen = Math.max(1, Math.trunc(safeNum(copy.minLen, 20)));
        copy.maxLen = Math.max(copy.minLen + 8, Math.trunc(safeNum(copy.maxLen, 300)));
        copy.biasFree = !!copy.biasFree;
        copy.scale = copy.scale === "prob" ? "prob" : "expected";
        copy.contrast = Math.max(0.25, Math.min(4, safeNum(copy.contrast, 1.0)));
        copy.editId = copy.editId || null;
        copy.diffMode = !!copy.diffMode && !!copy.editId;
        copy.label = copy.label || `${copy.modelAlias} (pred 2D)`;
      } else if (copy.kind === "hic") {
        if (!state.track2dMap[copy.track] && !state.trackMap[copy.track]) {
          droppedCount += 1;
          warnings.push(`Missing 2D track "${copy.track}"`);
          continue;
        }
        copy.label = copy.label || copy.track;
        copy.binsize = copy.binsize ?? "auto";
        copy.func = copy.func || "auto";
        copy.norm = copy.norm === "oe" ? "oe" : "none";
        copy.colormap = copy.colormap || (copy.norm === "oe" ? "bwr" : "fall");
        applyHicDisplayDefaults(copy);
      } else if (copy.kind === "model_hic") {
        if (copy.editId && editIdRemap[copy.editId]) {
          copy.editId = editIdRemap[copy.editId];
        }
        copy.modelAlias = String(copy.modelAlias || "");
        copy.head = String(copy.head || "contact_maps:mean");
        copy.editId = copy.editId || null;
        copy.diffMode = !!copy.diffMode && !!copy.editId;
        copy.label = copy.label || `${copy.modelAlias} · ${copy.head}`;
        copy.colormap = copy.colormap || (copy.diffMode ? "bwr" : "fall");
        applyHicDisplayDefaults(copy);
      } else if (copy.kind === "interval") {
        if (!ivSet.has(copy.intervalName)) {
          droppedCount += 1;
          warnings.push(`Missing interval set "${copy.intervalName}"`);
          continue;
        }
        copy.label = copy.label || copy.intervalName;
        copy.colorBy = typeof copy.colorBy === "string" && copy.colorBy ? copy.colorBy.slice(0, 128) : "auto";
      } else if (copy.kind === "genes") {
        if (!state.meta?.has_genes) {
          droppedCount += 1;
          warnings.push("Gene models unavailable in current DB");
          continue;
        }
        copy.label = copy.label || "Gene Models";
      } else if (copy.kind === "pssm_hits" || copy.kind === "pwm") {
        const mapped = pssmIdRemap[copy.pssmId] || copy.pssmId;
        if (!state.pssmMap[mapped]) {
          droppedCount += 1;
          warnings.push(`Missing PSSM "${copy.pssmId}"`);
          continue;
        }
        copy.pssmId = mapped;
        const p = state.pssmMap[mapped];
        copy.label = copy.label || (copy.kind === "pwm" ? `${p.name} score` : `${p.name} hits`);
        if (copy.kind === "pwm") {
          copy.binsize = copy.binsize ?? "auto";
          copy.func = copy.func || "pwm.max";
          applySignalDisplayDefaults(copy);
        }
      } else {
        droppedCount += 1;
        continue;
      }
      // Coerce untrusted session fields cleanly
      copy.color = safeColor(copy.color || nextColor());
      const maxH = copy.kind === "heatmap" || copy.kind === "fragments" || copy.kind === "model_2d" || copy.kind === "hic" || copy.kind === "model_hic" ? 640 : 420;
      const DEFAULT_HEIGHTS = {
        interval: 54,
        genes: 78,
        track: 86,
        model: 86,
        expr: 92,
        pssm_hits: 52,
        heatmap: 156,
        fragments: 156,
        model_2d: 156,
        hic: 170,
        model_hic: 170,
      };
      copy.height = Math.max(36, Math.min(maxH, safeNum(copy.height, DEFAULT_HEIGHTS[copy.kind] ?? 80)));
      if (copy.yMin !== undefined) copy.yMin = safeNum(copy.yMin, 0);
      if (copy.yMax !== undefined) copy.yMax = safeNum(copy.yMax, 10);
      if (copy.sshift !== undefined) copy.sshift = Math.trunc(safeNum(copy.sshift, 0));
      if (copy.eshift !== undefined) copy.eshift = Math.trunc(safeNum(copy.eshift, 0));
      if (copy.prior !== undefined) copy.prior = safeNum(copy.prior, 0.01);
      if (copy.relThresh !== undefined) copy.relThresh = Math.max(0, Math.min(1, safeNum(copy.relThresh, 0.85)));
      if (copy.groupId && groupIdRemap[String(copy.groupId)]) {
        const oldGid = String(copy.groupId);
        const newGid = groupIdRemap[oldGid];
        copy.groupId = newGid;
        if (copy.scaleMode === `group:${oldGid}`) {
          copy.scaleMode = `group:${newGid}`;
        } else if (
          !hasExplicitScaleMode &&
          restoredGroups[newGid]?.sharedScale &&
          (copy.kind === "track" || copy.kind === "expr" || copy.kind === "pwm" || copy.kind === "model")
        ) {
          copy.scaleMode = `group:${newGid}`;
        }
      } else if (copy.groupId) {
        delete copy.groupId;
      }
      restored.push(copy);
    }

    const foreignGenome = Boolean(sess.genome && state.meta?.genome && sess.genome !== state.meta.genome);
    const foreignDb = Boolean(sess.db_path && state.meta?.db_path && sess.db_path !== state.meta.db_path);
    const isForeignShare =
      fromShareHash && (foreignGenome || ((foreignDb || (!sess.genome && !sess.db_path)) && droppedCount > 0));
    if (isForeignShare) {
      state.suppressAutoSaveUntilEdit = true;
      warnings.unshift(
        foreignGenome
          ? `Shared link is for ${sess.genome} (loaded ${state.meta.genome}); local autosave preserved`
          : `Shared link dropped ${droppedCount} track(s) on this DB; local autosave preserved`
      );
    }

    state.tracks = restored;
    state.trackGroups = restoredGroups;
    normalizeTrackGroupContiguity();
    state.data.signals = {};
    state.data.fragments = {};
    state.data.hic = {};
    state.data.pssmHits = {};
    state.hitBoxes = {};

    if (restoreLocus && sess.locus) {
      const locus = sessionLocusOrNull(sess.locus);
      if (locus) {
        const c = clampRegion(locus.chrom, locus.start, locus.end);
        state.chrom = c.chrom;
        state.start = c.start;
        state.end = c.end;
        state.history = [{ ...c }];
        state.historyIdx = 0;
        fetchCytobands(c.chrom);
      } else {
        warnings.push("Ignored an unusable session locus; kept the current view");
      }
    }

    state.sessionReady = true;
    renderSidebar();
    renderTrackList();
    syncTopbar();
    if (!isForeignShare) scheduleUrlStateSync();
    scheduleFetch(0);
    if (warnings.length > 0) {
      console.warn("Session restore warnings:", warnings);
      const extra = warnings.length > 1 ? ` (+${warnings.length - 1} more)` : "";
      // Also queued as a notice: the fetch started above overwrites the status when it completes.
      state.statusNotice = `Session warning: ${warnings[0]}${extra}`;
      setStatus(state.statusNotice);
    }
    return true;
  }

  /* Apply a session over a working view (share link, preset, file import). Returns what
     applySession returns, or null after it threw: the previous view and its autosave state are
     then back in place and the failure is on the status line. */
  async function applySessionKeepingView(sess, opts, label) {
    const keys = ["tracks", "trackGroups", "chrom", "start", "end", "history", "historyIdx"];
    const before = Object.fromEntries(keys.map((k) => [k, state[k]]));
    const suppressed = state.suppressAutoSaveUntilEdit;
    const switchGen = state.dbSwitchGen;
    try {
      return await applySession(sess, opts);
    } catch (err) {
      console.warn(`Could not apply ${label}:`, err);
      // A DB switch during the apply owns the view now; the old tracks belong to the old DB.
      if (switchGen !== state.dbSwitchGen) return null;
      cancelViewportFetches();
      cancelPendingSaves(); // applySession may have armed a save before it threw
      const chromChanged = state.chrom !== before.chrom;
      // Untouched tracks mean the failure came before anything in the view was replaced.
      if (state.tracks !== before.tracks) Object.assign(state, before);
      state.suppressAutoSaveUntilEdit = suppressed;
      state.sessionReady = true;
      state.statusNotice = `Could not apply ${label} (${err.message}); kept the previous view`;
      renderSidebar();
      renderTrackList();
      syncTopbar();
      if (chromChanged) fetchCytobands(state.chrom);
      scheduleFetch(0);
      setStatus(state.statusNotice);
      return null;
    }
  }

  /* Restore a stored session at startup or after a DB switch. If that fails, show the starter
     tracks instead of a half-built view and leave the stored autosave untouched. */
  async function applySessionOrStarters(sess, opts) {
    let reason = "not a valid session";
    try {
      if (await applySession(sess, opts)) return true;
    } catch (err) {
      console.warn("Session restore failed:", err);
      reason = err.message;
    }
    cancelViewportFetches();
    cancelPendingSaves(); // applySession may have armed a save before it threw
    state.sessionReady = false; // no autosave while the starter tracks are added
    loadDefaultStarterTracks();
    state.suppressAutoSaveUntilEdit = true;
    state.sessionReady = true;
    state.statusNotice = [`Could not restore session (${reason}); showing starter tracks`, state.statusNotice]
      .filter(Boolean)
      .join(" \u2022 ");
    renderSidebar();
    renderTrackList();
    syncTopbar({ syncHash: false });
    scheduleFetch(0);
    setStatus(state.statusNotice);
    return false;
  }

  function loadDefaultStarterTracks() {
    const meta = state.meta;
    state.tracks = [];
    state.trackGroups = {};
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
    if (!denseSample && !sparseSample && (meta.tracks || []).length > 0) {
      // Callers start a fetch right after this, which shows the notice when it completes.
      state.statusNotice = "No starter signal tracks (track types unknown): add tracks from the explorer or the + Add menu";
    }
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
      cancelViewportFetches();
      closeTrackPopover();
      state.suppressAutoSaveUntilEdit = false;
      state.data.signals = {};
      state.data.fragments = {};
      state.data.hic = {};
      state.data.pssmHits = {};
      state.data.genes = null;
      state.data.intervals = {};
      state.hitBoxes = {};
      state.hicHoverAnchors = null;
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
        const ok = await applySessionKeepingView(p.session, { restoreLocus: false, isUserImport: true }, `preset "${p.name}"`);
        if (ok) setStatus(`Loaded preset "${p.name}"`);
        else if (ok === false) setStatus(`Preset "${p.name}" is not a valid session`);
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
        const hasWs = /[\t\s]/.test(line);
        let toks;
        if (hasWs) {
          toks = line.split(/[\t\s]+/);
        } else {
          const csvMatch = line.match(
            /^([^,\s]+),(\d{1,3}(?:,\d{3})+|\d+),(\d{1,3}(?:,\d{3})+|\d+)(?:,(.*))?$/
          );
          if (csvMatch) {
            toks = [csvMatch[1], csvMatch[2], csvMatch[3]];
            if (csvMatch[4]) toks.push(...csvMatch[4].split(","));
          } else {
            toks = line.split(",");
          }
        }
        toks = toks.map((t) => t.trim()).filter(Boolean);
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
      let ok = false;
      try {
        ok = document.execCommand("copy");
      } catch (_err) {
        ok = false;
      }
      document.body.removeChild(ta);
      setStatus(ok ? okMsg : "Could not copy to clipboard");
    }
  }

  // FASTA of the view, or of `region` ({ chrom, start, end }) when one is given.
  async function copyFasta(region = null) {
    const r = region || { chrom: state.chrom, start: state.start, end: state.end };
    if (r.end - r.start > 50000) {
      setStatus(region ? "Select \u2264 50 kb to copy DNA FASTA" : "Zoom in to \u2264 50 kb to copy DNA FASTA");
      return;
    }
    setStatus("Extracting DNA FASTA...");
    try {
      const res = await apiJson(`/api/sequence?chrom=${encodeURIComponent(r.chrom)}&start=${r.start}&end=${r.end}`);
      if (!res.sequence) {
        setStatus(region ? "No sequence returned for this region" : "No sequence returned for this window");
        return;
      }
      let seq = res.sequence;
      let seqStart = res.start;
      let seqEnd = res.end;
      // The server widens windows under 10 bp; a selected region gets exactly its own bases.
      if (region && res.start <= r.start && res.end >= r.end && (res.start !== r.start || res.end !== r.end)) {
        seq = seq.slice(r.start - res.start, r.end - res.start);
        seqStart = r.start;
        seqEnd = r.end;
      }
      const wrapped = seq.match(/.{1,80}/g)?.join("\n") || seq;
      const fasta = `>${state.meta?.genome || "genome"}|${res.chrom}:${seqStart}-${seqEnd}\n${wrapped}\n`;
      await copyTextToClipboard(fasta, `Copied ${seq.length} bp FASTA to clipboard`);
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
      const ok = await applySessionKeepingView(sess, { restoreLocus: !!sess?.locus }, sourceLabel);
      if (ok === null) return; // already reported
      if (!ok) {
        setStatus(`YAML import failed: ${sourceLabel} produced no session`);
        return;
      }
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

  function buildPymishaSnippet(ctx = null) {
    const pyVal = (v) =>
      v === null || v === undefined ? "None" : typeof v === "boolean" ? (v ? "True" : "False") : JSON.stringify(v);
    const skipCollapsed = Boolean(ctx?.skipCollapsed);
    const activeTracks = skipCollapsed ? state.tracks.filter((t) => !isTrackInCollapsedGroup(t)) : state.tracks;
    // Imports go in one block at the top, in this order, whichever section asks for them.
    const IMPORT_ORDER = ["numpy as np", "pandas as pd", "pymisha as pm", "pymisha_nn as pmnn", "pyvplot as pv"];
    const imports = new Set(["numpy as np", "pymisha as pm"]);
    const lines = [
      `pm.gsetroot(${JSON.stringify(state.meta?.db_path || "db")})`,
      ...(state.meta?.datasets || []).map((ds) => `pm.gdataset_load(${JSON.stringify(ds)})`),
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
        args.push(`src=${pyVal(vt.src)}`, `func=${JSON.stringify(vt.func)}`);
      }
      if (vt.sshift) args.push(`sshift=${vt.sshift}`);
      if (vt.eshift) args.push(`eshift=${vt.eshift}`);
      lines.push(`pm.gvtrack_create(${args.join(", ")})`);
    }
    if ((state.meta?.vtracks || []).length) lines.push("");

    // Emit loaded ML models & edits if referenced by active model, expr, heatmap, or Hi-C tracks
    const activeModels = new Set();
    const activeModelVts = (() => {
      if (!skipCollapsed) return collectActiveModelVtracks();
      const allMvts = state.meta?.model_vtracks || [];
      if (allMvts.length === 0) return [];
      const byName = Object.fromEntries(allMvts.map((v) => [v.name, v]));
      const used = new Map();
      const addVt = (name) => {
        if (name && byName[name] && !used.has(name)) used.set(name, byName[name]);
      };
      for (const t of activeTracks) {
        if (t.kind === "model") addVt(t.vtrackName);
        else if (t.kind === "expr" && t.expr) {
          for (const tok of String(t.expr).match(/[A-Za-z_][A-Za-z0-9_.]*/g) || []) addVt(tok);
        } else if (t.kind === "heatmap" && Array.isArray(t.tracks)) {
          for (const rname of t.tracks) addVt(rname);
        }
      }
      return [...used.values()];
    })();
    for (const t of activeTracks) {
      if ((t.kind === "model" || t.kind === "model_2d" || t.kind === "model_hic") && t.modelAlias) {
        activeModels.add(t.modelAlias);
      }
    }
    for (const mv of activeModelVts) {
      if (mv.model_alias) activeModels.add(mv.model_alias);
    }
    if (activeModels.size > 0) {
      imports.add("pymisha_nn as pmnn");
      for (const alias of activeModels) {
        const m = state.modelMap[alias];
        if (!m) continue;
        const rVar = `runner_${sanitizeIdent(alias)}`;
        // A runner only scores the heads listed in track_names; list every head its virtual tracks use.
        const heads = [
          ...new Set([
            ...(state.meta?.model_vtracks || []).filter((mv) => mv.model_alias === alias).map((mv) => String(mv.head)),
            ...activeTracks.filter((t) => t.kind === "model" && t.modelAlias === alias && t.head).map((t) => String(t.head)),
          ]),
        ];
        const headsArg = heads.length > 0 ? `, track_names=[${heads.map((h) => JSON.stringify(h)).join(", ")}]` : "";
        if (m.adapter === "cuthead") {
          const chArgs = [
            JSON.stringify(m.path || "<checkpoint>"),
            `cond=${pyVal(m.cond ?? 0)}`,
            `rc_average=${m.rc_average ? "True" : "False"}`,
          ];
          if (m.stride != null) chArgs.push(`stride=${pyVal(m.stride)}`);
          if (m.bias_center != null) chArgs.push(`bias_center=${pyVal(m.bias_center)}`);
          lines.push(`${rVar} = pmnn.CutHeadV4Runner(${chArgs.join(", ")}${headsArg})`);
        } else if (m.adapter === "cherimoya") {
          const cmArgs = [
            JSON.stringify(m.path || "<checkpoint>"),
            `track_idx=${pyVal(m.track_idx ?? 0)}`,
            `rc_average=${m.rc_average ? "True" : "False"}`,
          ];
          if (m.stride != null) cmArgs.push(`stride=${pyVal(m.stride)}`);
          lines.push(`${rVar} = pmnn.CherimoyaRunner(${cmArgs.join(", ")}${headsArg})`);
        } else if (m.adapter === "alphagenome") {
          const agArgs = [
            JSON.stringify(m.path || "<weights>"),
            `organism=${JSON.stringify(m.organism || "mouse")}`,
            `in_window=${Number(m.seq_len) || 131072}`,
          ];
          if (Number(m.out_span) > 0) agArgs.push(`out_span=${Number(m.out_span)}`);
          agArgs.push(`resolution=${Number(m.resolution) || 1}`);
          if (m.metadata_path) agArgs.push(`metadata_path=${JSON.stringify(m.metadata_path)}`);
          agArgs.push(`rc_average=${m.rc_average ? "True" : "False"}`);
          if (Number(m.stride) > 0) agArgs.push(`stride=${Number(m.stride)}`);
          lines.push(`${rVar} = pmnn.AlphaGenomeRunner(${agArgs.join(", ")}${headsArg})`);
        } else {
          lines.push(`# ${rVar} = <your pymisha model object for ${pyCommentText(alias)}>`);
        }
      }
      const fmtEditOp = (op) => {
        const ivExpr = `pm.gintervals(${JSON.stringify(op.chrom)}, ${op.start}, ${op.op === "insert" ? op.start : op.end})`;
        if (op.op === "delete") return `pm.gseq_edit_delete(${ivExpr})`;
        if (op.op === "revcomp") return `pm.gseq_edit_revcomp(${ivExpr})`;
        if (op.op === "insert") {
          const seq = op.seq || op.alt_seq || "";
          return `pd.DataFrame({"chrom": [${JSON.stringify(op.chrom)}], "start": [${op.start}], "end": [${op.start}], "op": ["seq"], "seq": [${JSON.stringify(seq)}]})`;
        }
        if (op.op === "shuffle") {
          return `pm.gseq_edit_implant(${ivExpr}, [pm.gseq_shuffle(pm.gseq_extract(${ivExpr})[0].upper(), k=${op.k ?? 2}, seed=${op.seed ?? 60427})])`;
        }
        const seq = op.seq || op.alt_seq || "";
        const span = Number(op.end) - Number(op.start);
        if (seq.length !== span) {
          return `pd.DataFrame({"chrom": [${JSON.stringify(op.chrom)}], "start": [${op.start}], "end": [${op.end}], "op": ["seq"], "seq": [${JSON.stringify(seq)}]})`;
        }
        return `pm.gseq_edit_implant(${ivExpr}, [${JSON.stringify(seq)}])`;
      };
      const editLines = [];
      for (const ed of state.meta?.seq_edits || []) {
        const opsList = ed.ops || [];
        if (opsList.length === 0) continue;
        const eVar = `edit_${sanitizeIdent(ed.id)}`;
        if (opsList.length === 1) {
          editLines.push(`${eVar} = ${fmtEditOp(opsList[0])}`);
        } else {
          editLines.push(
            `${eVar} = pd.concat([\n` +
              opsList.map((op) => `    ${fmtEditOp(op)},`).join("\n") +
              `\n], ignore_index=True)`
          );
        }
      }
      if (editLines.some((l) => l.includes("pd.DataFrame(") || l.includes("pd.concat("))) {
        imports.add("pandas as pd");
      }
      lines.push(...editLines);
      for (const mv of state.meta?.model_vtracks || []) {
        if (!activeModels.has(mv.model_alias)) continue;
        const margs = [
          JSON.stringify(mv.name),
          `runner_${sanitizeIdent(mv.model_alias)}`,
          `head=${JSON.stringify(mv.head)}`,
          `func=${JSON.stringify(mv.func)}`,
        ];
        if (mv.stride != null) margs.push(`stride=${pyVal(mv.stride)}`);
        if (mv.sshift) margs.push(`sshift=${mv.sshift}`);
        if (mv.eshift) margs.push(`eshift=${mv.eshift}`);
        if (mv.edit_id) {
          margs.push(`edits=edit_${sanitizeIdent(mv.edit_id)}`);
          margs.push(`anchor=${pyVal(mv.anchor)}`);
        }
        lines.push(`pm.gvtrack_create(${margs.join(", ")})`);
      }
      lines.push("");
    }

    const vtNames = new Set([
      ...(state.meta?.vtracks || []).map((v) => v.name),
      ...(state.meta?.model_vtracks || []).map((v) => v.name),
    ]);

    // Emit unified gextract grouped by effective bin size (Rule 2 / A10)
    const sigTracks = activeTracks.filter(
      (t) => t.kind === "track" || t.kind === "expr" || t.kind === "heatmap" || t.kind === "model"
    );
    const groups = new Map();
    let vtIdx = 0;
    for (const t of sigTracks) {
      const td = state.data.signals[t.id];
      const parsedBin = Number(t.binsize);
      const effBin = td?.effective_binsize || (Number.isFinite(parsedBin) && parsedBin >= 1 ? Math.trunc(parsedBin) : 20);
      if (t.kind === "heatmap") {
        const rowList = (Array.isArray(t.tracks) ? t.tracks : []).filter(Boolean);
        if (rowList.length === 0) continue;
        if (!groups.has(effBin)) groups.set(effBin, []);
        for (const rname of rowList) {
          const col = sanitizeIdent(rname.split(".").pop() || `hm_${vtIdx++}`);
          let expr = rname;
          const isVtrackRow = !state.trackMap?.[rname] && vtNames.has(rname);
          const isSparseRow = state.trackMap?.[rname]?.type === "sparse";
          const hmFunc = !t.func || t.func === "auto" ? (isSparseRow ? "sum" : "avg") : t.func;
          if (!isVtrackRow && (t.sshift || t.eshift || hmFunc !== "avg")) {
            const vname = `vt_${col}_${vtIdx++}`;
            const vargs = [JSON.stringify(vname), `src=${JSON.stringify(rname)}`, `func=${JSON.stringify(hmFunc)}`];
            if (t.sshift) vargs.push(`sshift=${t.sshift}`);
            if (t.eshift) vargs.push(`eshift=${t.eshift}`);
            lines.push(`pm.gvtrack_create(${vargs.join(", ")})`);
            expr = vname;
          }
          if (t.nanAsZero) expr = `np.nan_to_num((${expr}), nan=0.0, posinf=np.inf, neginf=-np.inf)`;
          groups.get(effBin).push({ expr, col, tid: t.id, hm: true });
        }
        continue;
      }
      let expr = t.kind === "expr" ? t.expr : t.kind === "model" ? (t.vtrackName || `${t.modelAlias}_${t.head}`) : t.track;
      const col = sanitizeIdent(t.label.split(".").pop() || `t_${vtIdx}`);
      if (t.kind === "track" && (t.sshift || t.eshift || (t.func && t.func !== "avg"))) {
        const vname = `vt_${col}_${vtIdx++}`;
        const vargs = [JSON.stringify(vname), `src=${JSON.stringify(t.track)}`, `func=${JSON.stringify(t.func)}`];
        if (t.sshift) vargs.push(`sshift=${t.sshift}`);
        if (t.eshift) vargs.push(`eshift=${t.eshift}`);
        lines.push(`pm.gvtrack_create(${vargs.join(", ")})`);
        expr = vname;
      } else if (t.kind === "model") {
        const mv = (state.meta?.model_vtracks || []).find((v) => v.name === expr);
        const effFunc = t.func || mv?.func || "avg";
        const effSshift = t.sshift != null && t.sshift !== "" ? Math.trunc(Number(t.sshift) || 0) : (mv?.sshift || 0);
        const effEshift = t.eshift != null && t.eshift !== "" ? Math.trunc(Number(t.eshift) || 0) : (mv?.eshift || 0);
        const effStride = t.stride ?? mv?.stride;
        const hasOverride = mv
          ? effFunc !== (mv.func || "avg") || effSshift !== (mv.sshift || 0) || effEshift !== (mv.eshift || 0) || (t.stride != null && effStride !== mv.stride)
          : Boolean(t.sshift || t.eshift || (t.func && t.func !== "avg") || t.stride != null);
        if (hasOverride && state.modelMap[t.modelAlias]) {
          const vname = `vt_${col}_${vtIdx++}`;
          const margs = [
            JSON.stringify(vname),
            `runner_${sanitizeIdent(t.modelAlias)}`,
            `head=${JSON.stringify(t.head || mv?.head)}`,
            `func=${JSON.stringify(effFunc)}`,
          ];
          if (effStride != null) margs.push(`stride=${pyVal(effStride)}`);
          if (effSshift) margs.push(`sshift=${effSshift}`);
          if (effEshift) margs.push(`eshift=${effEshift}`);
          const effEditId = t.editId ?? mv?.edit_id;
          if (effEditId) {
            margs.push(`edits=edit_${sanitizeIdent(effEditId)}`);
            margs.push(`anchor=${pyVal(mv?.anchor ?? null)}`);
          }
          lines.push(`pm.gvtrack_create(${margs.join(", ")})`);
          expr = vname;
        }
      }
      if (t.nanAsZero) expr = `np.nan_to_num((${expr}), nan=0.0, posinf=np.inf, neginf=-np.inf)`;
      if (!groups.has(effBin)) groups.set(effBin, []);
      groups.get(effBin).push({ expr, col, tid: t.id });
    }

    let gIdx = 0;
    for (const [bin, items] of groups.entries()) {
      const usedCols = new Set();
      const dedupItems = items.map((x) => {
        let col = x.col;
        if (usedCols.has(col)) {
          let n = 2;
          while (usedCols.has(`${x.col}_${n}`)) n++;
          col = `${x.col}_${n}`;
        }
        usedCols.add(col);
        return { expr: x.expr, col, tid: x.tid, hm: x.hm };
      });
      const varName = groups.size === 1 ? "df" : `df_${bin}bp`;
      const exprs = dedupItems.map((x) => JSON.stringify(x.expr)).join(", ");
      const cols = dedupItems.map((x) => JSON.stringify(x.col)).join(", ");
      lines.push(`${varName} = pm.gextract([${exprs}], intervals=vp, iterator=${bin}, colnames=[${cols}])`);
      if (ctx) {
        // Tell the plotting-code builder which table and column(s) hold each track.
        for (const x of dedupItems) {
          if (x.hm) {
            if (!ctx.heatmaps[x.tid]) ctx.heatmaps[x.tid] = { df: varName, cols: [] };
            ctx.heatmaps[x.tid].cols.push(x.col);
          } else {
            ctx.signals[x.tid] = { df: varName, col: x.col };
          }
        }
      }
      gIdx++;
    }

    if (state.end - state.start <= 5000) {
      lines.push("", "seq = pm.gseq_extract(vp)[0]");
    }
    const activeModel2dTracks = activeTracks.filter((t) => t.kind === "model_2d");
    if (activeModel2dTracks.length > 0) {
      lines.push("", "# Predicted 2D V-plots (CutHeadV4.predict_2d_vplot)");
      const seen2d = new Set();
      let idx2d = 0;
      for (const mt of activeModel2dTracks) {
        const key = `${mt.modelAlias}_${mt.feature || "cuts"}_${mt.editId || "wt"}_${mt.diffMode ? "diff" : "raw"}_${mt.biasFree ? "nb" : "full"}_${mt.scale || "expected"}`;
        if (seen2d.has(key)) continue;
        seen2d.add(key);
        const safeAlias = sanitizeIdent(mt.modelAlias);
        const v2d = `vp2d_${safeAlias}_${idx2d++}`;
        const editNote = mt.editId
          ? (mt.diffMode ? ` (delta ${pyCommentText(mt.editId)} - WT)` : ` (edit ${pyCommentText(mt.editId)})`)
          : "";
        lines.push(
          `# Extract 2114 bp one-hot window around locus center${editNote}, then:`
        );
        lines.push(
          `# ${v2d} = runner_${safeAlias}.model.predict_2d_vplot(x_ohe, rc_average=True, bias_free=${mt.biasFree ? "True" : "False"}, scale=${JSON.stringify(mt.scale || "expected")}, include_midpoints=${mt.feature === "midpoint" ? "True" : "False"})`
        );
      }
    }
    const activeFragTracks = activeTracks.filter((t) => t.kind === "fragments");
    if (activeFragTracks.length > 0) {
      lines.push("", "# 2D fragment cut-end plots (pyvplot)");
      imports.add("pyvplot as pv");
      const seenFrags = new Set();
      let idxFrag = 0;
      for (const ft of activeFragTracks) {
        const safeAlias = sanitizeIdent(ft.fragAlias);
        const fmeta = state.fragMap[ft.fragAlias];
        // The store may name chromosomes differently from the genome database (chr1 vs 1).
        const storeChroms = Array.isArray(fmeta?.chroms) ? fmeta.chroms : [];
        const altChrom = /^chr/i.test(state.chrom) ? state.chrom.slice(3) : `chr${state.chrom}`;
        const storeChrom = !storeChroms.includes(state.chrom) && storeChroms.includes(altChrom) ? altChrom : state.chrom;
        if (!seenFrags.has(ft.fragAlias)) {
          seenFrags.add(ft.fragAlias);
          // Only the viewed chromosome is read from the file.
          lines.push(
            `store_${safeAlias} = pv.FragmentStore.load(${JSON.stringify(fmeta?.path || `${ft.fragAlias}.frags.npz`)}, chroms=[${JSON.stringify(storeChrom)}])`
          );
        }
        const pvFeat = ft.feature === "cuts_left" ? "cuts_plus" : ft.feature === "cuts_right" ? "cuts_minus" : (ft.feature || "cuts");
        // Same length clamp as the server applies.
        const lenOr = (v, fallback) => (Number.isFinite(Number(v ?? fallback)) ? Math.trunc(Number(v ?? fallback)) : fallback);
        const loLen = Math.max(1, Math.min(4999, lenOr(ft.minLen, 20)));
        const hiLen = Math.max(loLen + 1, Math.min(5000, lenOr(ft.maxLen, 300)));
        const lvVar = `lv_${safeAlias}_${idxFrag++}`;
        lines.push(
          `${lvVar} = store_${safeAlias}.locus_vplot((${JSON.stringify(storeChrom)}, ${state.start}, ${state.end}), feature=${JSON.stringify(pvFeat)}, len_range=(${loLen}, ${hiLen}))`
        );
        if (ctx) ctx.fragments[ft.id] = { lv: lvVar, loLen, hiLen };
      }
    }
    const activeHicTracks = activeTracks.filter((t) => t.kind === "hic");
    if (activeHicTracks.length > 0) {
      lines.push("", "# 2D Misha Hi-C contact tracks");
      lines.push(`vp_2d = pm.gintervals_2d(${JSON.stringify(state.chrom)}, ${state.start}, ${state.end}, ${JSON.stringify(state.chrom)}, ${state.start}, ${state.end})`);
      const usedHicVars = new Set();
      for (const ht of activeHicTracks) {
        const hd = state.data.hic[ht.id];
        const eb = hd?.effective_binsize || (Number(ht.binsize) || 10000);
        const col = sanitizeIdent(ht.track.split(".").pop() || "hic");
        let hicVar = `hic_${col}`;
        if (usedHicVars.has(hicVar)) {
          let n = 2;
          while (usedHicVars.has(`hic_${col}_${n}`)) n++;
          hicVar = `hic_${col}_${n}`;
        }
        usedHicVars.add(hicVar);
        lines.push(`${hicVar} = pm.gextract(${JSON.stringify(ht.track)}, intervals=vp_2d, iterator=[${eb}, ${eb}])`);
      }
    }
    const activeModelHicTracks = activeTracks.filter((t) => t.kind === "model_hic");
    if (activeModelHicTracks.length > 0) {
      lines.push("", "# AlphaGenome predicted 2D Hi-C contact maps (2048 bp bins)");
      for (const mt of activeModelHicTracks) {
        const safeAlias = sanitizeIdent(mt.modelAlias);
        lines.push(
          `# hic_${safeAlias} = runner_${safeAlias}.predict_contact_maps(x_ohe, [${JSON.stringify(mt.head)}], rc_average=${state.modelMap[mt.modelAlias]?.rc_average ? "True" : "False"})`
        );
      }
    }
    const header = IMPORT_ORDER.filter((m) => imports.has(m)).map((m) => `import ${m}`);
    return [...header, "", ...lines].join("\n") + "\n";
  }

  /* ------------------------------------------------------------------
   * Copy pygenomic_tracks plotting code.
   * Reuses the pymisha snippet for data extraction, then adds one pygt call
   * per visible track (top to bottom) with the browser's display settings.
   * ------------------------------------------------------------------ */
  const PYGT_HELPERS = {
    transform: [
      "def browser_transform(s, smooth=0, log=False, zscore=False):",
      '    """Browser display transforms, in the browser\'s order: rolling mean over bins,',
      '    sign(x) * log2(|x| + 1), then z-score over the plotted window."""',
      "    s = s.astype(float)",
      "    if smooth > 1:",
      "        # centred window; an even window takes its extra bin on the right, as the browser does",
      "        s = s[::-1].rolling(smooth, center=True, min_periods=1).mean()[::-1].where(s.notna())",
      "    if log:",
      "        s = np.sign(s) * np.log2(s.abs() + 1)",
      "    if zscore:",
      "        sd = s.std(ddof=0)",
      "        s = (s - s.mean()) / sd if sd > 1e-12 else s * 0.0",
      "    return s",
    ],
    threshold: [
      "def motif_threshold(pssm, rel_thresh, prior=0.01):",
      '    """Log-odds cutoff at a fraction of the motif\'s score range (worst to best match)."""',
      '    mat = pssm[list("ACGT")].to_numpy(dtype=float)',
      '    worst = "".join("ACGT"[i] for i in mat.argmin(axis=1))',
      '    best = "".join("ACGT"[i] for i in mat.argmax(axis=1))',
      "    lo, hi = np.ravel(pm.gseq_pwm([worst, best], pssm, mode=\"max\", prior=prior,",
      "                                  bidirect=False, strand=1, extend=False))",
      "    return float(lo + rel_thresh * (hi - lo))",
    ],
    hits: [
      "def motif_hits(pssm, region, rel_thresh=0.85, prior=0.01, strands=(1, -1)):",
      '    """Strand-resolved motif matches in the region as a BED-like table (0-based, half-open)."""',
      "    n = len(pssm)",
      "    sizes = pm.gintervals_all()",
      '    chrom_len = int(sizes.loc[sizes["chrom"] == region.chrom, "end"].iloc[0])',
      "    scope = pm.gintervals(region.chrom, region.start, min(chrom_len, region.end + n - 1))",
      "    seq = str(pm.gseq_extract(scope)[0])",
      "    thr = motif_threshold(pssm, rel_thresh, prior)",
      "    rows = []",
      "    for st in strands:",
      "        sc = np.asarray(pm.gseq_pwm([seq], pssm, mode=\"scores\", prior=prior, bidirect=False,",
      "                                    strand=st, extend=False)[0], dtype=float)[: region.end - region.start]",
      "        for i in np.flatnonzero(np.isfinite(sc) & (sc >= thr)):",
      "            pos = region.start + int(i)",
      '            rows.append((region.chrom, pos, pos + n, "+" if st > 0 else "-", float(sc[i])))',
      '    return pd.DataFrame(rows, columns=["chrom", "start", "end", "strand", "score"])',
    ],
    colorbar: [
      "def side_colorbar(ax, mappable, label=None):",
      '    """A slim colour scale to the right of a track, clear of its tick labels. It sits outside the',
      '    axes, so the track keeps its width and stays aligned with the others."""',
      "    box = ax.yaxis.get_tightbbox()  # the y tick labels, in display units",
      "    right = ax.transAxes.inverted().transform((box.x1, 0))[0] if box is not None else 1.0",
      "    cax = ax.inset_axes([max(1.0, right) + 0.015, 0.1, 0.012, 0.8])",
      "    bar = ax.figure.colorbar(mappable, cax=cax)",
      "    lo, hi = mappable.get_clim()",
      "    if lo is not None and hi is not None and hi > lo:",
      '        bar.set_ticks([lo, hi], labels=[f"{lo:.3g}", f"{hi:.3g}"])',
      "    bar.ax.tick_params(labelsize=6, length=2)",
      "    bar.outline.set_linewidth(0.4)",
      "    if label:",
      "        bar.set_label(label, fontsize=6, labelpad=1)",
      "    return bar",
    ],
    heatmap: [
      "def heatmap_rows(ax, table, mat, labels, cmap, vmin, vmax, label=None, scale_label=None):",
      '    """One row per track, one column per extracted bin, drawn in genomic coordinates."""',
      "    if table is None or len(table) == 0 or mat.size == 0:",
      "        if label:",
      '            ax.set_ylabel(label, rotation=0, ha="right", va="center")',
      "        return",
      "    if vmin is None or vmax is None or not np.isfinite(vmin) or not np.isfinite(vmax) or vmax <= vmin:",
      '        vmin, vmax = (-1.0, 1.0) if cmap in ("RdBu_r", "bwr") else (0.0, 1.0)',
      '    edges = np.r_[table["start"].to_numpy(), table["end"].iloc[-1]]',
      "    mesh = ax.pcolormesh(edges, np.arange(mat.shape[0] + 1), mat, cmap=cmap, vmin=vmin, vmax=vmax,",
      "                         rasterized=True)",
      "    ax.set_ylim(mat.shape[0], 0)",
      "    ax.set_yticks(np.arange(mat.shape[0]) + 0.5, labels, fontsize=6)",
      "    ax.yaxis.tick_right()",
      "    if label:",
      '        ax.set_ylabel(label, rotation=0, ha="right", va="center")',
      "    side_colorbar(ax, mesh, scale_label)",
    ],
    vplot: [
      "def vplot_track(ax, lv, region, len_range, label=None, density=None, **style):",
      '    """A pyvplot single-locus V-plot on a shared genomic axis: one point per fragment end,',
      '    or, with density=(pos_bin, len_bin) in bp, the fragments binned into a heatmap."""',
      "    xlabel = ax.get_xlabel()",
      "    if density is None:",
      '        style.setdefault("palette", {"left": "#d73027", "right": "#4575b4", "midpoint": "#2c3e50"})',
      '        lv.plot(ax=ax, title="", **style)',
      "    else:",
      "        binned = lv.to_vplot(pos_bin=density[0], len_bin=density[1], min_len=len_range[0],",
      "                             max_len=len_range[1] + 1)",
      '        style.setdefault("cmap", "Reds")  # pale where there are no fragments',
      "        binned.plot(ax=ax, colorbar=False, center_line=False, **style)",
      "    ax.set_xlabel(xlabel)  # pyvplot labels the axis itself; keep the figure's shared one",
      "    ax.set_xlim(region.start, region.end)",
      "    ax.set_ylim(*len_range)",
      "    ax.yaxis.tick_right()",
      '    ax.tick_params(axis="y", labelsize=6)',
      '    ax.spines["left"].set_visible(False)',
      "    if ax.get_legend() is not None:  # move pyvplot's legend clear of the points",
      '        ax.legend(loc="center left", bbox_to_anchor=(1.05, 0.5), frameon=False, fontsize=7, markerscale=2)',
      '    ax.set_ylabel(label or "", rotation=0, ha="right", va="center")',
      "    if density is not None and ax.images:",
      '        side_colorbar(ax, ax.images[-1], "fragments")',
    ],
  };
  const PYGT_HELPER_ORDER = ["transform", "threshold", "hits", "colorbar", "heatmap", "vplot"];
  const PYGT_CMAPS = {
    viridis: "viridis", magma: "magma", inferno: "inferno", whiteRed: "YlOrRd",
    blues: "Blues", rdbu: "RdBu_r", fall: "afmhot_r", bwr: "bwr",
  };
  // The renderer's fixed motif-hit colours (drawPssmHitsTrack).
  const PYGT_HIT_COLORS = { "+": "#0ea5e9", "-": "#f43f5e" };

  function buildPygtSnippet() {
    const ctx = { signals: {}, heatmaps: {}, fragments: {}, skipCollapsed: true };
    const core = buildPymishaSnippet(ctx).replace(/\n+$/, "").split("\n");
    const q = (v) => JSON.stringify(String(v ?? ""));
    const pyDict = (obj) => `{${Object.entries(obj).map(([k, v]) => `${q(k)}: ${q(v)}`).join(", ")}}`;
    const maxPaletteSize = 24; // beyond this many categories, pygt picks the colours
    const num = (v, fallback = 0) => {
      const n = Number(v);
      return String(Number.isFinite(n) ? Number(n.toPrecision(6)) : fallback);
    };
    // A browser (CSS) colour as a matplotlib one; anything matplotlib cannot read becomes `fallback`.
    const pyColor = (c, fallback = "#38bdf8") => {
      const s = String(c || "").trim();
      if (/^#([0-9a-fA-F]{3}|[0-9a-fA-F]{6}|[0-9a-fA-F]{8})$/.test(s) || /^[a-zA-Z]{3,20}$/.test(s)) return q(s);
      const rgb = /^rgba?\(\s*(\d{1,3})\s*,\s*(\d{1,3})\s*,\s*(\d{1,3})\s*(?:,\s*[\d.]+%?\s*)?\)$/.exec(s);
      if (!rgb) return q(fallback);
      return q(`#${[1, 2, 3].map((i) => Math.min(255, Number(rgb[i])).toString(16).padStart(2, "0")).join("")}`);
    };
    // The figure is drawn on white, so fixed browser colours come from the light theme.
    const lightPal = R.getThemePalette("light");
    const relHeight = (px, fallback) => {
      const n = Number(px);
      return String(Math.max(0.3, Math.min(4, Number(((Number.isFinite(n) && n > 0 ? n : fallback) / 80).toFixed(2)))));
    };
    const usedVars = new Set(["df", "vp", "seq", "region", "fig", "axes", "vp_2d"]);
    for (const line of core) {
      const m = /^([A-Za-z_][A-Za-z0-9_]*)\s*=/.exec(line);
      if (m) usedVars.add(m[1]);
    }
    const uniq = (base) => {
      let v = base;
      let n = 2;
      while (usedVars.has(v)) v = `${base}_${n++}`;
      usedVars.add(v);
      return v;
    };

    const data = []; // data-preparation lines beyond the pymisha snippet
    const helpers = new Set();
    const extraImports = new Set(); // beyond what the pymisha snippet and pygt need
    const plots = []; // { h, lines: (axisExpr) => [...] }
    const skipped = [];
    const scaleGroups = new Map(); // "group:<id>" -> [axis index]
    const pssmVars = {};
    const ivVars = {};
    const castIvCols = new Set();

    const pssmVar = (id) => {
      if (pssmVars[id]) return pssmVars[id];
      const p = state.pssmMap[id];
      if (!p || !Array.isArray(p.matrix) || p.matrix.length === 0) return null;
      const v = uniq(`pssm_${sanitizeIdent(id).toLowerCase()}`);
      data.push(`${v} = pd.DataFrame([  # ${pyCommentText(p.name || id)}`);
      // Matrix entries are written at full precision: scores must match the browser's.
      const entry = (x) => (Number.isFinite(Number(x)) ? String(Number(x)) : "0");
      for (const row of p.matrix) data.push(`    [${[0, 1, 2, 3].map((i) => entry(row?.[i])).join(", ")}],`);
      data.push(`], columns=list("ACGT"))`);
      pssmVars[id] = v;
      return v;
    };
    const strandMode = (t) => (t.strandMode === "fwd" ? "fwd" : t.strandMode === "rev" ? "rev" : "both");
    // How many rows named features ([start, end, name]) pack into, each widened to the width of its name.
    // An estimate of pygt's own packing: its track axis is about 520 pt wide, a 7 pt character about 4.2 pt.
    const labelledRowCount = (features) => {
      const bpPerPt = Math.max(1, state.end - state.start) / 520;
      const boxes = features
        .filter(([s, e]) => e > state.start && s < state.end)
        .map(([s, e, name]) => {
          const lo = Math.max(state.start, s);
          const hi = Math.min(state.end, e);
          const half = (name.length * 4.2 * bpPerPt) / 2;
          return [Math.min(lo, (lo + hi) / 2 - half), Math.max(hi, (lo + hi) / 2 + half) + 4 * bpPerPt];
        })
        .sort((a, b) => a[0] - b[0]);
      const rowEnds = [];
      for (const [s, e] of boxes) {
        const free = rowEnds.findIndex((end) => end <= s);
        if (free < 0) rowEnds.push(e);
        else rowEnds[free] = e;
      }
      return Math.max(1, rowEnds.length);
    };

    // A 1D signal already extracted into `dfVar[col]`: transforms, colours, scale, reference lines.
    const signalPlot = (t, dfVar, col) => {
      const cell = `${dfVar}[${q(col)}]`;
      const td = state.data.signals?.[t.id];
      const smooth = Math.max(0, Math.floor(Number(t.smoothWindow) || 0));
      const hlines = (Array.isArray(t.hlines) ? t.hlines : []).filter((hl) => hl && typeof hl === "object");
      const isFixedLine = (hl) => hl.y !== "" && hl.y != null && Number.isFinite(Number(hl.y));
      const preZ = [];
      if (smooth > 1) preZ.push(`smooth=${smooth}`);
      if (t.logScale) preZ.push("log=True");
      // A fixed reference line on a z-scored track is placed with the mean and SD from before the z-score.
      let zStats = null;
      if (t.zscore && hlines.some(isFixedLine)) {
        zStats = uniq(`${sanitizeIdent(col).toLowerCase()}_stats`);
        if (preZ.length > 0) data.push(`${cell} = browser_transform(${cell}, ${preZ.join(", ")})`);
        data.push(`${zStats} = (${cell}.mean(), ${cell}.std(ddof=0))  # for the reference lines`);
        data.push(`${cell} = browser_transform(${cell}, zscore=True)`);
      } else if (preZ.length > 0 || t.zscore) {
        data.push(`${cell} = browser_transform(${cell}, ${[...preZ, ...(t.zscore ? ["zscore=True"] : [])].join(", ")})`);
      }
      if (preZ.length > 0 || t.zscore) helpers.add("transform");

      const args = [`value=${q(col)}`, `color=${pyColor(t.color)}`];
      // Bars, areas and points below zero take the browser's negative colour; a line keeps one colour.
      const scoresBelowZero = t.kind === "pwm" && t.func !== "pwm.count";
      const hasNegative = Array.isArray(td?.values) && td.values.some((v) => typeof v === "number" && v < 0);
      if (t.style !== "line" && (t.zscore || scoresBelowZero || hasNegative)) args.push(`neg_color=${q(lightPal.negSignal)}`);
      if (t.style === "line" || t.style === "points") args.push("fill=False");
      if (t.scaleMode === "fixed") {
        const lo = t.yMin !== "" && t.yMin != null && Number.isFinite(Number(t.yMin)) ? Number(t.yMin) : 0;
        const hiRaw = t.yMax !== "" && t.yMax != null && Number.isFinite(Number(t.yMax)) ? Number(t.yMax) : 10;
        args.push(`ylim=(${num(lo)}, ${num(hiRaw > lo ? hiRaw : lo + 1)})`);
      }
      args.push(`label=${q(t.label || col)}`);
      const idx = plots.length;
      if (typeof t.scaleMode === "string" && t.scaleMode.startsWith("group:")) {
        if (!scaleGroups.has(t.scaleMode)) scaleGroups.set(t.scaleMode, []);
        scaleGroups.get(t.scaleMode).push(idx);
      }

      const refLines = []; // [y expression, colour, line style]
      for (const hl of hlines) {
        let y = null;
        if (isFixedLine(hl)) {
          const v = t.logScale ? Math.sign(Number(hl.y)) * Math.log2(Math.abs(Number(hl.y)) + 1) : Number(hl.y);
          y = zStats ? `((${num(v)} - ${zStats}[0]) / ${zStats}[1] if ${zStats}[1] > 1e-12 else 0.0)` : num(v);
        } else if (hl.stat === "mean") {
          y = `${cell}.mean()`;
        } else if (hl.stat === "median") {
          y = `${cell}.quantile(0.5, interpolation="higher")`;
        } else if (hl.stat === "quantile" || hl.stat === "quantile_global") {
          const qq = Number(hl.q ?? 0.95);
          y = `${cell}.quantile(${num(Math.max(0, Math.min(1, Number.isFinite(qq) ? qq : 0.95)))}, interpolation="lower")`;
        }
        if (y === null) continue;
        const dash = hl.linetype === "solid" ? "-" : hl.linetype === "dotted" ? ":" : "--";
        refLines.push([y, hl.color ? pyColor(hl.color, "0.5") : q("0.5"), q(dash)]);
      }

      const notes = [];
      if (td?.zoom_required || td?.mode === "zoom_in") {
        notes.push(`# The browser asks to zoom in before it computes "${pyCommentText(t.label || col)}"; over this window it may be slow.`);
      } else if (td?.error) {
        notes.push(`# The browser reports an error for "${pyCommentText(t.label || col)}": ${pyCommentText(td.error)}`);
      }
      plots.push({
        h: relHeight(t.height, 80),
        lines: (ax) => [
          ...notes,
          `pygt.signal(${dfVar}, ${ax}, region, ${args.join(", ")})`,
          ...refLines.map(([y, color, dash]) => `${ax}.axhline(${y}, color=${color}, linewidth=0.6, linestyle=${dash})`),
        ],
      });
    };

    const span = state.end - state.start;
    if (span <= 400) {
      plots.push({ h: "0.3", lines: (ax) => [`pygt.sequence(seq, ${ax}, region)`] });
    }

    for (const t of state.tracks) {
      if (isTrackInCollapsedGroup(t)) continue;
      const label = pyCommentText(t.label || t.kind || "track");
      if (t.kind === "track" || t.kind === "expr" || t.kind === "model") {
        const src = ctx.signals[t.id];
        if (!src) {
          skipped.push(`${label}: no extracted column`);
          continue;
        }
        signalPlot(t, src.df, src.col);
      } else if (t.kind === "pwm") {
        const pv = pssmVar(t.pssmId);
        if (!pv) {
          skipped.push(`${label}: motif matrix not available`);
          continue;
        }
        const p = state.pssmMap[t.pssmId];
        const prior = num(t.prior ?? p.prior, 0.01);
        const func = ["pwm", "pwm.max", "pwm.count"].includes(t.func) ? t.func : "pwm.max";
        const sm = strandMode(t);
        const sshift = Math.trunc(Number(t.sshift) || 0);
        const eshift = Math.trunc(Number(t.eshift) || 0);
        const shiftArgs = `${sshift ? `, sshift=${sshift}` : ""}${eshift ? `, eshift=${eshift}` : ""}`;
        // The bin size the browser used; before its data arrives, the configured one (as for other signals).
        const ownBin = Number(t.binsize);
        const bin = Number(state.data.signals?.[t.id]?.effective_binsize) || (Number.isFinite(ownBin) && ownBin >= 1 ? Math.trunc(ownBin) : 20);
        const vt = uniq(pv.replace(/^pssm_/, "pwm_"));
        let expr = vt;
        if (func === "pwm.count") {
          helpers.add("threshold");
          const thr = `motif_threshold(${pv}, ${num(t.relThresh ?? 0.85, 0.85)}, prior=${prior})`;
          const mk = (name, st) =>
            `pm.gvtrack_create(${q(name)}, src=None, func="pwm.count", pssm=${pv}, prior=${prior}, bidirect=False, strand=${st}, score_thresh=${thr}${shiftArgs})`;
          if (sm === "both") {
            // Count each strand against the single-strand cutoff, then add (as the browser does).
            data.push(mk(`${vt}_fwd`, 1), mk(`${vt}_rev`, -1));
            expr = `(${vt}_fwd) + (${vt}_rev)`;
          } else {
            data.push(mk(vt, sm === "fwd" ? 1 : -1));
          }
        } else {
          const strandArg = sm === "both" ? "bidirect=True" : `bidirect=False, strand=${sm === "fwd" ? 1 : -1}`;
          data.push(`pm.gvtrack_create(${q(vt)}, src=None, func=${q(func)}, pssm=${pv}, prior=${prior}, ${strandArg}${shiftArgs})`);
        }
        if (t.nanAsZero) expr = `np.nan_to_num((${expr}), nan=0.0, posinf=np.inf, neginf=-np.inf)`;
        data.push(`${vt} = pm.gextract(${q(expr)}, intervals=vp, iterator=${bin}, colnames=[${q(vt)}])`);
        signalPlot(t, vt, vt);
      } else if (t.kind === "pssm_hits") {
        const pv = pssmVar(t.pssmId);
        if (!pv) {
          skipped.push(`${label}: motif matrix not available`);
          continue;
        }
        helpers.add("threshold");
        helpers.add("hits");
        const p = state.pssmMap[t.pssmId];
        const sm = strandMode(t);
        const hv = uniq(pv.replace(/^pssm_/, "hits_"));
        const strands = sm === "both" ? "(1, -1)" : sm === "fwd" ? "(1,)" : "(-1,)";
        if (state.data.pssmHits?.[t.id]?.mode === "density") {
          data.push("# The browser shows a hit-density summary at this zoom; exact hits over a wide window can be slow.");
        }
        data.push(
          `${hv} = motif_hits(${pv}, region, rel_thresh=${num(t.relThresh ?? 0.85, 0.85)}, prior=${num(t.prior ?? p.prior, 0.01)}, strands=${strands})`
        );
        // The browser colours hits by strand whatever the track colour is.
        plots.push({
          h: relHeight(t.height, 52),
          lines: (ax) => [
            `pygt.intervals(${hv}, ${ax}, region, color_by="strand", palette=${pyDict(PYGT_HIT_COLORS)}, strand="strand", label=${q(label)})`,
          ],
        });
      } else if (t.kind === "interval") {
        const name = t.intervalName;
        if (!ivVars[name]) {
          ivVars[name] = uniq(`iv_${sanitizeIdent(name)}`);
          data.push(`${ivVars[name]} = pm.gintervals_load(${q(name)}, chrom=region.chrom)`);
          data.push(`if ${ivVars[name]} is None: ${ivVars[name]} = pd.DataFrame(columns=["chrom", "start", "end"])`);
        }
        const ivData = state.data.intervals?.[name];
        const items = Array.isArray(ivData?.items) ? ivData.items : [];
        const args = [`color=${pyColor(t.color, "#f59e0b")}`];
        const colMeta = R.resolveIntervalColorBy(ivData, t);
        if (colMeta && colMeta.kind === "num") {
          args.push(`color_by=${q(colMeta.name)}`, `palette="viridis"`, `vmin=${num(colMeta.lo)}`, `vmax=${num(colMeta.hi)}`);
        } else if (colMeta) {
          const castKey = `${name}\0${colMeta.name}`;
          if (!castIvCols.has(castKey)) {
            castIvCols.add(castKey);
            data.push(
              `if ${q(colMeta.name)} in ${ivVars[name]}.columns: ${ivVars[name]} = ${ivVars[name]}.assign(**{${q(colMeta.name)}: ${ivVars[name]}[${q(colMeta.name)}].astype(str)})`
            );
          }
          args.push(`color_by=${q(colMeta.name)}`);
          // Give each category in view the colour the browser gives it.
          const cats = [...new Set(items.map((it) => it[colMeta.name]).filter((v) => v !== undefined && v !== null).map(String))];
          if (cats.length > 0 && cats.length <= maxPaletteSize) {
            args.push(`palette=${pyDict(Object.fromEntries(cats.map((c) => [c, R.intervalCategoryColor(colMeta, c)])))}`);
          }
          args.push("legend=True");
        }
        // The browser names features while few enough are in view, from the first of these columns it finds.
        const nameCol = ["geneName", "geneSymbol", "name", "kgID", "class", "accession"].find((k) => items.some((it) => it[k]));
        let h = relHeight(t.height, 48);
        if (nameCol && items.length <= 160) {
          args.push(`label_by=${q(nameCol)}`);
          // pygt fits every row of named features into the axis, so the axis must be tall enough for them.
          const rows = labelledRowCount(items.map((it) => [it.start, it.end, String(it[nameCol] ?? "")]));
          h = String(Math.min(4, Math.max(Number(h), Number((0.15 + 0.27 * rows).toFixed(2)))));
        }
        args.push(`label=${q(label)}`);
        const iv = ivVars[name];
        const after = []; // drawn after the track itself
        if (colMeta && colMeta.kind === "num" && Number(colMeta.hi) > Number(colMeta.lo)) {
          helpers.add("colorbar");
          extraImports.add("matplotlib as mpl");
          after.push((ax) => `side_colorbar(${ax}, mpl.cm.ScalarMappable(mpl.colors.Normalize(${num(colMeta.lo)}, ${num(colMeta.hi)}), "viridis"), ${q(colMeta.name)})`);
        }
        plots.push({ h, lines: (ax) => [`pygt.intervals(${iv}, ${ax}, region, ${args.join(", ")})`, ...after.map((fn) => fn(ax))] });
      } else if (t.kind === "genes") {
        const genome = pyCommentText(state.meta?.genome);
        if (!genome) {
          skipped.push(`${label}: genome name unknown (pass a GTF path or an exon/CDS DataFrame to pygt.genes)`);
          continue;
        }
        const mode = t.collapseIsoforms !== false ? "collapse" : "all";
        plots.push({
          h: relHeight(t.height, 82),
          lines: (ax) => [
            `# Gene models come from the UCSC annotation for this genome (cached by \`pygt download ${genome}\`);`,
            "# a GTF path or an exon/CDS DataFrame works in its place.",
            `pygt.genes(${q(genome)}, ${ax}, region, transcripts=${q(mode)}, label=${q(label)})`,
          ],
        });
      } else if (t.kind === "heatmap") {
        const src = ctx.heatmaps[t.id];
        if (!src || src.cols.length === 0) {
          skipped.push(`${label}: no extracted columns`);
          continue;
        }
        helpers.add("colorbar");
        helpers.add("heatmap");
        const transform = t.transform || "none";
        const cmapName = t.colormap || (transform === "zscore" ? "rdbu" : state.theme === "light" ? "whiteRed" : "viridis");
        const diverging = cmapName === "rdbu" || transform === "zscore";
        const mv = uniq("hm");
        const rowStat = (fn, of = mv) => `np.${fn}(${of}, axis=1, keepdims=True)`;
        data.push(`${mv} = ${src.df}[[${src.cols.map(q).join(", ")}]].to_numpy(dtype=float).T  # one row per track`);
        if (transform === "log2") data.push(`${mv} = np.sign(${mv}) * np.log2(np.abs(${mv}) + 1)`);
        if (transform === "zscore") {
          // A constant row has no spread: it becomes zeros, as in the browser.
          data.push(`${mv}_sd = ${rowStat("nanstd")}`);
          data.push(`${mv} = (${mv} - ${rowStat("nanmean")}) / np.where(${mv}_sd > 1e-12, ${mv}_sd, np.inf)  # z-score per row`);
        }
        const scaleMode = t.scaleMode || "p98";
        let vmin = `${mv}_lo`;
        let vmax = `${mv}_hi`;
        if (scaleMode === "fixed") {
          const lo = Number.isFinite(Number(t.yMin)) && t.yMin !== "" && t.yMin != null ? Number(t.yMin) : 0;
          const hiRaw = Number.isFinite(Number(t.yMax)) && t.yMax !== "" && t.yMax != null ? Number(t.yMax) : 10;
          vmin = num(lo);
          vmax = num(hiRaw > lo ? hiRaw : lo + 1);
        } else if (scaleMode === "row") {
          // Each row on its own scale: symmetric about zero for a diverging map, else from min(0, low) to its high.
          if (diverging) {
            data.push(`${mv} = ${mv} / np.fmax(${rowStat("nanmax", `np.abs(${mv})`)}, 1e-6)`);
          } else {
            data.push(`${mv}_lo, ${mv}_hi = np.fmin(${rowStat("nanmin")}, 0), ${rowStat("nanmax")}`);
            data.push(`${mv} = (${mv} - ${mv}_lo) / np.where(${mv}_hi > ${mv}_lo, ${mv}_hi - ${mv}_lo, 1)`);
          }
          vmin = diverging ? "-1" : "0";
          vmax = "1";
        } else if (scaleMode === "p98") {
          data.push(`${mv}_lo, ${mv}_hi = np.nanpercentile(${mv}, [2, 98]) if np.isfinite(${mv}).any() else (${diverging ? "-1.0, 1.0" : "0.0, 1.0"})  # robust colour range`);
          data.push(
            diverging
              ? `${mv}_hi = max(abs(${mv}_lo), abs(${mv}_hi)); ${mv}_lo = -${mv}_hi`
              : `${mv}_lo = min(${mv}_lo, 0); ${mv}_hi = ${mv}_hi if ${mv}_hi > ${mv}_lo else (np.nanmax(${mv}) if np.isfinite(${mv}).any() else 1.0)`
          );
        } else {
          data.push(`${mv}_lo, ${mv}_hi = (np.nanmin(${mv}), np.nanmax(${mv})) if np.isfinite(${mv}).any() else (${diverging ? "-1.0, 1.0" : "0.0, 1.0"})`);
          data.push(diverging ? `${mv}_hi = max(abs(${mv}_lo), abs(${mv}_hi)); ${mv}_lo = -${mv}_hi` : `${mv}_lo = min(${mv}_lo, 0)`);
        }
        // Row names as the browser prints them (its common-prefix-stripped names) once its data is in.
        const shown = state.data.signals?.[t.id]?.row_names;
        const rowNames = Array.isArray(shown) && shown.length === src.cols.length
          ? shown
          : (t.tracks || []).slice(0, src.cols.length).map((n) => String(n).split(".").pop());
        const labels = t.showLabels === false ? "[]" : `[${rowNames.map(q).join(", ")}]`;
        const df = src.df;
        // What the colour scale measures, when it is not the plain track value.
        const scaleParts = [];
        if (transform === "log2") scaleParts.push("log2");
        if (transform === "zscore") scaleParts.push("z-score");
        if (scaleMode === "row") scaleParts.push("per row");
        const scaleArg = scaleParts.length > 0 ? `, scale_label=${q(scaleParts.join(", "))}` : "";
        plots.push({
          h: relHeight(t.height, 156),
          lines: (ax) => [
            `heatmap_rows(${ax}, ${df}, ${mv}, ${labels}, cmap=${q(PYGT_CMAPS[cmapName] || "viridis")}, vmin=${vmin}, vmax=${vmax}, label=${q(label)}${scaleArg})`,
          ],
        });
      } else if (t.kind === "fragments") {
        const src = ctx.fragments[t.id];
        if (!src) {
          skipped.push(`${label}: no fragment store`);
          continue;
        }
        helpers.add("colorbar");
        helpers.add("vplot");
        // Points or binned density, whichever the browser is showing for this view.
        const fd = state.data.fragments?.[t.id];
        const density = fd?.mode
          ? fd.mode === "density"
          : t.renderMode === "density" || (t.renderMode !== "scatter" && span > 50000);
        const args = [];
        if (density) {
          const posBins = Number(fd?.pos_bins) > 0 ? Number(fd.pos_bins) : Math.max(1, Math.min(span, 600));
          const lenSpan = src.hiLen - src.loLen + 1;
          const lenBins = Number(fd?.len_bins) > 0 ? Number(fd.len_bins) : Math.min(lenSpan, 70);
          args.push(`density=(${Math.max(1, Math.ceil(span / posBins))}, ${Math.max(1, Math.ceil(lenSpan / lenBins))})`);
        } else {
          // The browser's dot radius is in screen pixels; matplotlib's `size` is an area in points^2.
          const r = Number.isFinite(Number(t.dotSize)) && Number(t.dotSize) > 0 ? Number(t.dotSize) : 2.2;
          const a = Number.isFinite(Number(t.dotAlpha)) ? Math.max(0.05, Math.min(1, Number(t.dotAlpha))) : 0.48;
          args.push(`size=${num((1.3 * r) ** 2)}`, `alpha=${num(a)}`);
        }
        const lv = src.lv;
        const lenRange = `(${src.loLen}, ${src.hiLen})`;
        plots.push({
          h: relHeight(t.height, 156),
          lines: (ax) => [`vplot_track(${ax}, ${lv}, region, ${lenRange}, label=${q(label)}, ${args.join(", ")})`],
        });
      } else if (t.kind === "model_2d" || t.kind === "hic" || t.kind === "model_hic") {
        skipped.push(
          t.kind === "model_2d"
            ? `${label}: model-predicted V-plot (see the commented predict_2d_vplot lines above)`
            : `${label}: Hi-C map (pygenomic_tracks has no matching track; its data is extracted above)`
        );
      }
    }

    // Assemble: imports, helper functions, setup + extraction (from the pymisha snippet), extra data, figure.
    // The pymisha snippet opens with its import block; pandas and pygt join it here.
    const importOrder = ["matplotlib as mpl", "numpy as np", "pandas as pd", "pymisha as pm", "pymisha_nn as pmnn", "pyvplot as pv", "pygenomic_tracks as pygt"];
    const bodyStart = core.findIndex((l) => !l.startsWith("import "));
    const imports = new Set([...core.slice(0, bodyStart).map((l) => l.slice("import ".length)), "pandas as pd", "pygenomic_tracks as pygt", ...extraImports]);
    const body = core.slice(bodyStart);
    while (body.length > 0 && body[0] === "") body.shift();
    const vpIdx = body.findIndex((l) => l.startsWith("vp = pm.gintervals("));
    const regionLine = `region = pygt.Region(${JSON.stringify(state.chrom)}, ${state.start}, ${state.end})`;
    if (vpIdx >= 0) body.splice(vpIdx, 0, regionLine);
    else body.unshift(regionLine);

    const out = [
      `# misha-browser view ${pyCommentText(state.chrom)}:${state.start}-${state.end} (${pyCommentText(state.meta?.genome) || "genome"}) drawn with pygenomic_tracks.`,
      ...importOrder.filter((m) => imports.has(m)).map((m) => `import ${m}`),
      "",
    ];
    for (const key of PYGT_HELPER_ORDER) {
      if (helpers.has(key)) out.push(...PYGT_HELPERS[key], "", "");
    }
    out.push(...body);
    if (data.length > 0) out.push("", ...data);
    out.push("", "# One axis per browser track, top to bottom.");
    if (plots.length === 0) {
      out.push("# (no track in the current view can be drawn with pygenomic_tracks)");
    } else {
      out.push(`fig, axes = pygt.figure(region, heights=[${plots.map((p) => p.h).join(", ")}], width=10)`);
      plots.forEach((p, i) => out.push(...p.lines(`axes[${i}]`)));
      for (const idxs of scaleGroups.values()) {
        if (idxs.length > 1) out.push(`pygt.shared_ylim([${idxs.map((i) => `axes[${i}]`).join(", ")}])  # group autoscale`);
      }
      const edits = (getActiveEditRanges() || []).filter((e) => e.end > state.start && e.start < state.end);
      if (edits.length > 0) {
        out.push(`pygt.highlight(axes, [${edits.map((e) => `(${e.start}, ${e.end})`).join(", ")}], color="gold")  # in-silico edits`);
      }
      const picked = state.region;
      if (picked && picked.chrom === state.chrom && picked.end > state.start && picked.start < state.end) {
        out.push(`pygt.highlight(axes, [(${picked.start}, ${picked.end})], color="#0284c7")  # selected region`);
      }
      out.push(`fig.savefig(${q(`${sanitizeIdent(state.chrom)}_${state.start}_${state.end}.png`)}, dpi=200, bbox_inches="tight")`);
    }
    if (skipped.length > 0) {
      out.push("", "# Not drawn:");
      for (const s of skipped) out.push(`#   ${s}`);
    }
    return out.join("\n") + "\n";
  }

  // Data is binned for the canvas width it was fetched at: refetch once resizing settles,
  // if the width has moved far enough from that to matter.
  function scheduleResizeRefetch() {
    if (state.resizeTimer) clearTimeout(state.resizeTimer);
    state.resizeTimer = setTimeout(() => {
      state.resizeTimer = null;
      if (!state.sessionReady) return;
      if (Math.abs(getCanvasWidth() - state.fetchedWidthPx) >= 32) scheduleFetch(0);
    }, 250);
  }

  /* Bind Global Events */
  function bindEvents() {
    el.btnToggleSidebar.addEventListener("click", () => {
      el.sidebar.classList.toggle("collapsed");
      redrawAll();
      scheduleResizeRefetch();
    });
    setupColumnResizers();

    el.btnReloadDb.addEventListener("click", async () => {
      setStatus("Reloading Misha DB...");
      try {
        const meta = await apiJson("/api/reload", { method: "POST" });
        state.chromSizes = Object.fromEntries((meta.chromosomes || []).map((c) => [c.chrom, c.size]));
        el.chromSelect.innerHTML = (meta.chromosomes || [])
          .map((c) => `<option value="${escapeHtml(c.chrom)}">${escapeHtml(c.chrom)} (${R.formatBp(c.size)})</option>`)
          .join("");
        const resolved = resolveChromName(state.chrom) || meta.chromosomes?.[0]?.chrom || state.chrom;
        const clamped = clampRegion(resolved, state.start, state.end);
        state.chrom = clamped.chrom;
        state.start = clamped.start;
        state.end = clamped.end;
        const info = applyMetaAfterDatasetChange(meta);
        syncTopbar();
        fetchCytobands(state.chrom);
        setStatus(
          info?.note
            ? `Reloaded Misha DB catalog (${info.note})`
            : "Reloaded Misha DB catalog"
        );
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
      closeTopMenus(el.bookmarksPopover);
      closeTrackPopover();
      renderBookmarksPopover();
      el.bookmarksPopover.classList.toggle("hidden");
    });

    // Theme, Sessions & Export/Copy Menus
    el.btnTheme.addEventListener("click", () => applyTheme(state.theme === "dark" ? "light" : "dark"));

    el.btnSessionsMenu.addEventListener("click", (e) => {
      e.stopPropagation();
      closeTopMenus(el.sessionsPopover);
      closeTrackPopover();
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
          const ok = await applySessionKeepingView(obj, { restoreLocus: true, isUserImport: true }, file.name);
          if (ok === false) setStatus(`Invalid session JSON in ${file.name}: missing tracks array`);
          else if (ok) setStatus(`Imported session from ${file.name}`);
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
      closeTopMenus(el.copyPopover);
      closeTrackPopover();
      el.copyPopover.classList.toggle("hidden");
    });

    // "+ Add" menu: one entry point for everything that creates a track or loads data
    el.btnAddMenu.addEventListener("click", (e) => {
      e.stopPropagation();
      closeTopMenus(el.addPopover);
      closeTrackPopover();
      el.addPopover.classList.toggle("hidden");
    });
    el.addPopover.addEventListener("click", (e) => {
      if (e.target.closest(".menu-item")) el.addPopover.classList.add("hidden");
    });
    document.getElementById("act-add-vtrack").addEventListener("click", () => openModal("vtrack"));
    document.getElementById("act-add-heatmap").addEventListener("click", () => openHeatmapModal(null));
    document.getElementById("act-add-group")?.addEventListener("click", () => openGroupModal(null));
    document.getElementById("act-add-edit").addEventListener("click", () => openModelModal("perturb"));

    // Shortcuts dialog
    el.btnHelp.addEventListener("click", () => el.helpModal.classList.remove("hidden"));
    document.getElementById("btn-close-help").addEventListener("click", () => el.helpModal.classList.add("hidden"));
    el.helpModal.addEventListener("click", (e) => {
      if (e.target === el.helpModal) el.helpModal.classList.add("hidden");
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
    // A code builder that fails says so in the status bar; the click must not just do nothing.
    const copyGeneratedCode = (build, okMsg) => {
      el.copyPopover.classList.add("hidden");
      let code;
      try {
        code = build();
      } catch (err) {
        console.error(err);
        setStatus(`Could not build the code: ${err.message}`);
        return;
      }
      copyTextToClipboard(code, okMsg);
    };
    document.getElementById("act-copy-code").addEventListener("click", () => {
      copyGeneratedCode(buildPymishaSnippet, "Copied pymisha Python snippet to clipboard");
    });
    document.getElementById("act-copy-pygt").addEventListener("click", () => {
      copyGeneratedCode(buildPygtSnippet, "Copied pygenomic_tracks plot code to clipboard");
    });

    // Region selector: the button arms a drag when nothing is selected, else opens the region's menu.
    el.btnRegion.addEventListener("click", (e) => {
      e.stopPropagation();
      if (!state.region) {
        armRegionSelect(!state.regionArmed);
      } else if (el.regionPopover.classList.contains("hidden")) {
        showRegionMenu();
      } else {
        el.regionPopover.classList.add("hidden");
      }
    });
    const applyRegionInput = () => {
      const parsed = parseRegionText(el.regionInput.value, state.region?.chrom || state.chrom, state.chromSizes);
      el.regionInput.classList.toggle("invalid", !parsed);
      if (!parsed) {
        setStatus("Region must be chrom:start-end (0-based, half-open) inside the chromosome");
        return;
      }
      setRegion(parsed);
      setStatus(`Selected ${formatRegion(parsed)} (${R.formatBp(parsed.end - parsed.start)})`);
    };
    el.regionInput.addEventListener("keydown", (e) => {
      if (e.key === "Enter") {
        e.preventDefault();
        applyRegionInput();
      }
    });
    el.regionInput.addEventListener("change", applyRegionInput);
    document.getElementById("act-region-zoom").addEventListener("click", () => zoomToRegion());
    document.getElementById("act-region-coords").addEventListener("click", () => {
      if (!state.region) return;
      el.regionPopover.classList.add("hidden");
      copyTextToClipboard(formatRegion(state.region), "Copied region coordinates (0-based, half-open)");
    });
    document.getElementById("act-region-fasta").addEventListener("click", () => {
      if (!state.region) return;
      el.regionPopover.classList.add("hidden");
      copyFasta(state.region);
    });
    document.getElementById("act-region-code").addEventListener("click", () => {
      copyRegionCode(buildPymishaSnippet, "pymisha Python snippet");
    });
    document.getElementById("act-region-pygt").addEventListener("click", () => {
      copyRegionCode(buildPygtSnippet, "pygenomic_tracks plot code");
    });
    document.getElementById("act-region-mutate").addEventListener("click", () => {
      const r = state.region;
      if (!r) return;
      el.regionPopover.classList.add("hidden");
      openModelModal("perturb", { chrom: r.chrom, start: r.start, end: r.end });
    });
    document.getElementById("act-region-reselect").addEventListener("click", () => {
      el.regionPopover.classList.add("hidden");
      armRegionSelect(true);
    });
    document.getElementById("act-region-clear").addEventListener("click", () => {
      setRegion(null);
      setStatus("Cleared the selected region");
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

    const scrFillBtn = document.getElementById("btn-scr-fill");
    scrFillBtn.addEventListener("click", async () => {
      if (scrFillBtn.disabled) return;
      const tr = document.getElementById("scr-track-select").value;
      const pct = parseFloat(document.getElementById("scr-pct").value) || 0.999;
      const scope = document.getElementById("scr-scope").value;
      const errEl = document.getElementById("peak-error");
      errEl.classList.add("hidden");
      if (!tr) return;
      scrFillBtn.disabled = true;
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
      } finally {
        scrFillBtn.disabled = false;
      }
    });

    const runScrBtn = document.getElementById("btn-run-screen");
    runScrBtn.addEventListener("click", async () => {
      if (runScrBtn.disabled) return;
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
      runScrBtn.disabled = true;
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
      } finally {
        runScrBtn.disabled = false;
      }
    });

    document.getElementById("bed-file-input").addEventListener("change", (e) => {
      const file = e.target.files?.[0];
      e.target.value = "";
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
    // The rail stays visible when the explorer is collapsed: clicking a section opens it,
    // clicking the section that is already open collapses the explorer (user clicks only,
    // so code that calls .click() to reveal a section never hides it).
    document.querySelectorAll(".stab").forEach((btn) => {
      btn.addEventListener("click", (e) => {
        const wasCollapsed = el.sidebar.classList.contains("collapsed");
        if (e.isTrusted && !wasCollapsed && btn.classList.contains("active")) {
          el.sidebar.classList.add("collapsed");
          redrawAll();
          return;
        }
        document.querySelectorAll(".stab").forEach((b) => {
          b.classList.toggle("active", b === btn);
          b.setAttribute("aria-selected", b === btn ? "true" : "false");
        });
        document.querySelectorAll(".sidebar-panel").forEach((p) => {
          p.classList.toggle("active", p.id === `panel-${btn.dataset.tab}`);
        });
        if (el.sidebarTitle) el.sidebarTitle.textContent = btn.dataset.label || btn.dataset.tab;
        if (wasCollapsed) {
          el.sidebar.classList.remove("collapsed");
          redrawAll();
        }
      });
    });
    el.sidebarSearch.addEventListener("input", () => {
      if (state.sidebarSearchTimer) clearTimeout(state.sidebarSearchTimer);
      state.sidebarSearchTimer = setTimeout(renderSidebar, 160);
    });

    // Modal controls
    el.btnOpenModel.addEventListener("click", () => openModelModal("load"));
    el.btnOpenFrags.addEventListener("click", () => openModelModal("frags"));
    el.btnLoadFragsSidebar.addEventListener("click", () => openModelModal("frags"));
    el.btnOpenPssm.addEventListener("click", () => openModal("pssm"));
    el.btnOpenExpr.addEventListener("click", () => openModal("expr"));
    el.btnLoadModelSidebar.addEventListener("click", () => openModelModal("load"));
    el.btnNewEditSidebar.addEventListener("click", () => openModelModal("perturb"));
    el.btnToggleEditBands.addEventListener("click", () => {
      state.showEditBands = !state.showEditBands;
      el.btnToggleEditBands.textContent = state.showEditBands ? "Hide bands" : "Show bands";
      redrawAll();
    });
    el.btnClearAllEdits.addEventListener("click", async () => {
      const edits = [...(state.meta?.seq_edits || [])];
      if (edits.length === 0 || el.btnClearAllEdits.disabled) return;
      el.btnClearAllEdits.disabled = true;
      const preVtracks = [...(state.meta?.model_vtracks || [])];
      const deletedIds = new Set();
      let lastRes = null;
      let firstErr = null;
      try {
        for (const ed of edits) {
          try {
            lastRes = await apiJson(`/api/edits/${encodeURIComponent(ed.id)}`, { method: "DELETE" });
            deletedIds.add(ed.id);
          } catch (err) {
            if (!firstErr) firstErr = err;
          }
        }
      } finally {
        if (lastRes) {
          state.meta.seq_edits = lastRes.seq_edits;
          state.meta.models = lastRes.models;
          state.meta.model_vtracks = lastRes.model_vtracks;
        }
        const removedVtNames = preVtracks
          .filter((v) => v.edit_id && deletedIds.has(v.edit_id))
          .map((v) => v.name);
        syncModelIndexes();
        const { mutated } = pruneTracksReferencingVtracks(
          removedVtNames,
          (t) =>
            ((t.kind === "model" || t.kind === "model_2d" || t.kind === "model_hic") && !!t.editId && deletedIds.has(t.editId)) ||
            (t.kind === "model" && !!t.vtrackName && !state.modelVtrackSet.has(t.vtrackName))
        );
        renderModelsSidebar();
        if (mutated) {
          markUserEdited();
          renderTrackList();
          scheduleFetch(0);
          scheduleAutoSave();
        }
        redrawAll();
        el.btnClearAllEdits.disabled = false;
        if (firstErr) {
          setStatus(`Cleared ${deletedIds.size}/${edits.length} edit(s); error: ${firstErr.message}`);
        } else {
          setStatus(`Cleared ${deletedIds.size} in-silico edit(s)`);
        }
      }
    });
    el.btnClearModelCache.addEventListener("click", async () => {
      try {
        const res = await apiJson("/api/models/cache/clear", {
          method: "POST",
          headers: { "Content-Type": "application/json" },
          body: JSON.stringify({ reset_stats: true }),
        });
        state.meta.models = res.models;
        syncModelIndexes();
        renderModelsSidebar();
        setStatus("Cleared pymisha model prediction cache");
      } catch (err) {
        setStatus(`Cache clear error: ${err.message}`);
      }
    });
    el.btnCloseModelModal.addEventListener("click", closeModelModal);
    document.getElementById("btn-cancel-ml-load").addEventListener("click", closeModelModal);
    document.getElementById("btn-cancel-ed").addEventListener("click", closeModelModal);
    document.getElementById("btn-cancel-frag").addEventListener("click", closeModelModal);
    el.modelModal.addEventListener("click", (e) => {
      if (e.target === el.modelModal) closeModelModal();
    });

    // Scan directory for pyvplot .frags.npz files
    document.getElementById("btn-frag-scan").addEventListener("click", async () => {
      const pathVal = document.getElementById("frag-path").value.trim();
      const box = document.getElementById("frag-discover-box");
      const errEl = document.getElementById("frag-load-error");
      errEl.classList.add("hidden");
      if (!pathVal) {
        errEl.textContent = "Enter a directory path to scan for .frags.npz files.";
        errEl.classList.remove("hidden");
        return;
      }
      try {
        const res = await apiJson("/api/fragments/discover", {
          method: "POST",
          headers: { "Content-Type": "application/json" },
          body: JSON.stringify({ path: pathVal }),
        });
        const files = res.files || [];
        box.innerHTML = "";
        if (files.length === 0) {
          box.innerHTML = `<div style="color:var(--text-dim);">No .frags.npz files found in this directory.</div>`;
          box.classList.remove("hidden");
          return;
        }
        const hdr = document.createElement("div");
        hdr.className = "ml-head-group-lbl";
        hdr.textContent = `Found ${files.length} fragment store(s) — click one or check multiple`;
        box.appendChild(hdr);
        for (const f of files) {
          const row = document.createElement("label");
          row.className = "ml-discover-row";
          row.innerHTML = `<input type="checkbox" class="frag-disc-chk" value="${escapeHtml(f.name)}" /><span class="ml-head-name" title="${escapeHtml(f.path)}">${escapeHtml(f.name)}</span><span class="ml-pill">${escapeHtml(f.size_mb)} MB</span>`;
          row.querySelector(".ml-head-name").addEventListener("click", (ev) => {
            ev.preventDefault();
            document.getElementById("frag-path").value = f.path;
            document.getElementById("frag-alias").value = f.alias;
            clearDiscoveryBox("frag-discover-box");
          });
          box.appendChild(row);
        }
        box.classList.remove("hidden");
      } catch (err) {
        errEl.textContent = err.message;
        errEl.classList.remove("hidden");
      }
    });

    // Load 2D Fragment Store Submit
    document.getElementById("btn-submit-frag").addEventListener("click", async () => {
      const btn = document.getElementById("btn-submit-frag");
      const errEl = document.getElementById("frag-load-error");
      errEl.classList.add("hidden");
      const pathVal = document.getElementById("frag-path").value.trim();
      if (!pathVal) {
        errEl.textContent = "Please enter a .frags.npz file or directory path.";
        errEl.classList.remove("hidden");
        return;
      }
      const alias = document.getElementById("frag-alias").value.trim() || null;
      const feature = document.getElementById("frag-feature").value || "cuts";
      const minLen = parseInt(document.getElementById("frag-min-len").value, 10) || 20;
      const maxLen = parseInt(document.getElementById("frag-max-len").value, 10) || 300;
      const plotNow = document.getElementById("frag-plot-now").checked;
      const checkedNames = [...document.querySelectorAll("#frag-discover-box .frag-disc-chk:checked")].map((c) => c.value);

      btn.disabled = true;
      btn.textContent = "Loading\u2026";
      try {
        const res = await apiJson("/api/fragments/load", {
          method: "POST",
          headers: { "Content-Type": "application/json" },
          body: JSON.stringify({
            path: pathVal,
            alias,
            names: checkedNames.length > 0 ? checkedNames : null,
          }),
        });
        state.meta.fragments = res.fragments;
        syncModelIndexes();
        renderFragStoresSidebar();
        if (plotNow && Array.isArray(res.loaded)) {
          for (const st of res.loaded) {
            addFragmentsTrack(st.alias, { feature, minLen, maxLen, deferFetch: true });
          }
          scheduleFetch(0);
        }
        closeModelModal();
        setStatus(`Loaded ${res.loaded?.length || 1} 2D fragment store(s)`);
      } catch (err) {
        errEl.textContent = err.message;
        errEl.classList.remove("hidden");
      } finally {
        btn.disabled = false;
        btn.textContent = "Load Fragment Store";
      }
    });
    document.getElementById("frag-path").addEventListener("input", () => clearDiscoveryBox("frag-discover-box"));
    document.getElementById("ml-path").addEventListener("input", () => clearDiscoveryBox("ml-discover-box"));
    el.modelModal.querySelectorAll(".mtab").forEach((b) => {
      b.addEventListener("click", () => {
        const tab = b.dataset.mltab;
        switchModelModalTab(tab);
        if (tab === "perturb") {
          const mSel = document.getElementById("ed-model-select");
          if (!mSel || mSel.options.length === 0) {
            prefillPerturbDefaults({}, true);
          } else {
            syncEditTargetSetUI(false);
          }
          syncEditOpFields();
        } else if (tab === "frags") {
          const fcaps = state.meta?.fragment_caps || {};
          const fp = document.getElementById("frag-path");
          if (fp && !fp.value.trim() && fcaps.frags_root) fp.value = fcaps.frags_root;
        }
      });
    });
    document.getElementById("ml-adapter").addEventListener("change", syncMlAdapterFields);
    document.getElementById("ml-ag-window")?.addEventListener("change", syncMlAdapterFields);
    document.getElementById("ed-op").addEventListener("change", syncEditOpFields);
    document.getElementById("ed-target-set").addEventListener("change", (ev) => {
      const newId = ev.target.value || "";
      const nEl = document.getElementById("ed-name");
      const anchorEl = document.getElementById("ed-anchor");
      if (newId) {
        if (!lastTargetEditId) {
          perturbDraftName = nEl.value;
          perturbDraftAnchor = anchorEl.value;
        }
        syncEditTargetSetUI(true);
      } else {
        if (lastTargetEditId) {
          nEl.value = perturbDraftName;
          anchorEl.value = perturbDraftAnchor || "center";
        }
        syncEditTargetSetUI(false);
      }
      lastTargetEditId = newId;
    });
    document.getElementById("btn-ed-center-vp").addEventListener("click", () => {
      const mid = Math.floor((state.start + state.end) / 2);
      document.getElementById("ed-chrom").value = state.chrom;
      document.getElementById("ed-start").value = String(Math.max(0, mid - 10));
      document.getElementById("ed-end").value = String(mid + 10);
    });
    document.getElementById("btn-ed-center-50").addEventListener("click", () => {
      const mid = Math.floor((state.start + state.end) / 2);
      document.getElementById("ed-chrom").value = state.chrom;
      document.getElementById("ed-start").value = String(Math.max(0, mid - 25));
      document.getElementById("ed-end").value = String(mid + 25);
    });

    // Scan directory for CutHeadV4 runs / Cherimoya checkpoints
    document.getElementById("btn-ml-scan").addEventListener("click", async () => {
      const pathVal = document.getElementById("ml-path").value.trim();
      const box = document.getElementById("ml-discover-box");
      const errEl = document.getElementById("ml-load-error");
      errEl.classList.add("hidden");
      if (!pathVal) {
        errEl.textContent = "Enter a directory path to scan.";
        errEl.classList.remove("hidden");
        return;
      }
      try {
        const res = await apiJson("/api/models/discover", {
          method: "POST",
          headers: { "Content-Type": "application/json" },
          body: JSON.stringify({ path: pathVal }),
        });
        const runs = res.cuthead_runs || [];
        const cheris = res.cherimoya_checkpoints || [];
        const ags = res.alphagenome_weights || [];
        box.innerHTML = "";
        if (runs.length === 0 && cheris.length === 0 && ags.length === 0) {
          box.innerHTML = `<div style="color:var(--text-dim);">No CutHeadV4 (.best.pt), Cherimoya (.torch), or AlphaGenome (.safetensors) files found in this directory.</div>`;
          box.classList.remove("hidden");
          return;
        }
        if (runs.length > 0) {
          const hdr = document.createElement("div");
          hdr.className = "ml-head-group-lbl";
          hdr.textContent = `CutHeadV4 runs (${runs.length}) — check to load as ladder, or click name to pick one`;
          box.appendChild(hdr);
          for (const r of runs) {
            const row = document.createElement("label");
            row.className = "ml-discover-row";
            row.innerHTML = `<input type="checkbox" class="ml-disc-chk" value="${escapeHtml(r.name)}" checked /><span class="ml-head-name" title="${escapeHtml(r.path)}">${escapeHtml(r.name)}</span>`;
            row.querySelector(".ml-head-name").addEventListener("click", (ev) => {
              ev.preventDefault();
              document.getElementById("ml-adapter").value = "cuthead";
              document.getElementById("ml-path").value = r.path;
              document.getElementById("ml-alias").value = r.alias;
              clearDiscoveryBox("ml-discover-box");
              syncMlAdapterFields();
            });
            box.appendChild(row);
          }
          if (runs.length > 1) {
            document.getElementById("ml-adapter").value = "cuthead_runs";
            syncMlAdapterFields();
          }
        }
        if (cheris.length > 0) {
          const hdr = document.createElement("div");
          hdr.className = "ml-head-group-lbl";
          hdr.textContent = `Cherimoya checkpoints (${cheris.length})`;
          box.appendChild(hdr);
          for (const c of cheris) {
            const row = document.createElement("div");
            row.className = "ml-discover-row";
            row.innerHTML = `<span class="ml-head-name" title="${escapeHtml(c.path)}">${escapeHtml(c.name)}</span><span class="ml-pill">.torch</span>`;
            row.addEventListener("click", () => {
              document.getElementById("ml-adapter").value = "cherimoya";
              document.getElementById("ml-path").value = c.path;
              document.getElementById("ml-alias").value = c.alias;
              clearDiscoveryBox("ml-discover-box");
              syncMlAdapterFields();
            });
            box.appendChild(row);
          }
        }
        if (ags.length > 0) {
          const hdr = document.createElement("div");
          hdr.className = "ml-head-group-lbl";
          hdr.textContent = `AlphaGenome weights (${ags.length})`;
          box.appendChild(hdr);
          for (const a of ags) {
            const row = document.createElement("div");
            row.className = "ml-discover-row";
            row.innerHTML = `<span class="ml-head-name" title="${escapeHtml(a.path)}">${escapeHtml(a.name)}</span><span class="ml-pill cuda">.safetensors</span>`;
            row.addEventListener("click", () => {
              document.getElementById("ml-adapter").value = "alphagenome";
              document.getElementById("ml-path").value = a.path;
              document.getElementById("ml-alias").value = "";
              clearDiscoveryBox("ml-discover-box");
              syncMlAdapterFields();
            });
            box.appendChild(row);
          }
        }
        box.classList.remove("hidden");
      } catch (err) {
        errEl.textContent = err.message;
        errEl.classList.remove("hidden");
      }
    });

    // Load ML Model Submit
    document.getElementById("btn-submit-ml-load").addEventListener("click", async () => {
      const btn = document.getElementById("btn-submit-ml-load");
      const errEl = document.getElementById("ml-load-error");
      errEl.classList.add("hidden");
      const adapter = document.getElementById("ml-adapter").value;
      const pathVal = document.getElementById("ml-path").value.trim();
      if (!pathVal) {
        errEl.textContent = "Please enter a checkpoint or run directory path.";
        errEl.classList.remove("hidden");
        return;
      }
      const alias = document.getElementById("ml-alias").value.trim() || null;
      const device = document.getElementById("ml-device").value;
      const amp = document.getElementById("ml-amp").value;
      const batchSize = parseInt(document.getElementById("ml-batch").value, 10) || 32;
      const strideRaw = document.getElementById("ml-stride").value.trim();
      const stride = strideRaw ? parseInt(strideRaw, 10) : null;
      const rcAverage = document.getElementById("ml-rc-avg").checked;
      const plotStarter = document.getElementById("ml-plot-starter").checked;

      const body = {
        adapter,
        path: pathVal,
        alias,
        device,
        amp_dtype: amp,
        batch_size: batchSize,
        stride,
        rc_average: rcAverage,
      };
      if (adapter === "cherimoya") {
        body.track_idx = parseInt(document.getElementById("ml-track-idx").value, 10) || 0;
        const gRaw = document.getElementById("ml-group-idx").value.trim();
        body.group_idx = gRaw ? parseInt(gRaw, 10) : null;
      } else if (adapter === "alphagenome") {
        body.organism = document.getElementById("ml-ag-organism").value || "auto";
        body.in_window = parseInt(document.getElementById("ml-ag-window").value, 10) || 131072;
        body.resolution = parseInt(document.getElementById("ml-ag-resolution").value, 10) || 1;
        const metaRaw = document.getElementById("ml-ag-meta").value.trim();
        if (metaRaw) body.metadata_path = metaRaw;
      } else {
        const condRaw = document.getElementById("ml-cond").value.trim();
        body.cond = /^\d+$/.test(condRaw) ? parseInt(condRaw, 10) : (condRaw || 0);
        const bcRaw = document.getElementById("ml-bias-center").value.trim();
        if (bcRaw && bcRaw.toLowerCase() !== "none") {
          body.bias_center = bcRaw === "batch" ? "batch" : parseFloat(bcRaw);
        }
        if (adapter === "cuthead_runs") {
          const checks = [...document.querySelectorAll("#ml-discover-box .ml-disc-chk:checked")].map((c) => c.value);
          if (checks.length > 0) body.names = checks;
        }
      }

      btn.disabled = true;
      btn.textContent = "Loading\u2026";
      try {
        const res = await apiJson("/api/models/load", {
          method: "POST",
          headers: { "Content-Type": "application/json" },
          body: JSON.stringify(body),
        });
        state.meta.models = res.models;
        state.meta.model_vtracks = res.model_vtracks;
        syncModelIndexes();
        renderModelsSidebar();
        // Switch sidebar to Models tab so user immediately sees loaded heads
        document.querySelector('.stab[data-tab="models"]')?.click();
        if (plotStarter && Array.isArray(res.loaded)) {
          for (const m of res.loaded.slice(0, 3)) {
            const pick = (m.recommended_heads || []).slice(0, res.loaded.length > 1 ? 1 : 3);
            for (const h of pick) {
              await addModelTrack(m.alias, h, { deferFetch: true });
            }
          }
          scheduleFetch(0);
        }
        closeModelModal();
        setStatus(`Loaded ${res.loaded?.length || 1} ML model(s)`);
      } catch (err) {
        errEl.textContent = err.message;
        errEl.classList.remove("hidden");
      } finally {
        btn.disabled = false;
        btn.textContent = "Load Model";
      }
    });

    // Submit In-Silico Perturbation (edits=)
    const submitEdBtn = document.getElementById("btn-submit-ed");
    submitEdBtn.addEventListener("click", async () => {
      if (submitEdBtn.disabled) return;
      const errEl = document.getElementById("ed-error");
      errEl.classList.add("hidden");
      const targetEditId = document.getElementById("ed-target-set")?.value || "";
      const existingEdit = targetEditId
        ? (state.meta?.seq_edits || []).find((e) => e.id === targetEditId)
        : null;
      if (targetEditId && !existingEdit) {
        errEl.textContent = "Selected target edit set no longer exists.";
        errEl.classList.remove("hidden");
        return;
      }
      const rawName = document.getElementById("ed-name").value.trim();
      const name = targetEditId ? (rawName || existingEdit.name) : (rawName || "edit");
      const op = document.getElementById("ed-op").value;
      const chrom = document.getElementById("ed-chrom").value.trim() || state.chrom;
      const start = parseInt(document.getElementById("ed-start").value, 10);
      const end = parseInt(document.getElementById("ed-end").value, 10);
      const anchorVal = document.getElementById("ed-anchor").value;
      const anchor = anchorVal === "none" ? null : anchorVal;
      const opObj = { op, chrom, start };
      if (op !== "insert") opObj.end = end;
      if (op === "shuffle") {
        const kRaw = parseInt(document.getElementById("ed-k").value, 10);
        const seedRaw = parseInt(document.getElementById("ed-seed").value, 10);
        opObj.k = Number.isFinite(kRaw) ? kRaw : 2;
        opObj.seed = Number.isFinite(seedRaw) ? seedRaw : 60427;
      } else if (op === "implant" || op === "insert") {
        opObj.seq = document.getElementById("ed-seq").value.trim();
      }

      let reqBody;
      if (targetEditId) {
        const existingOps = (existingEdit.ops || []).map(toEditPayloadOp);
        reqBody = { edit_id: targetEditId, name, anchor, ops: [...existingOps, opObj] };
      } else {
        reqBody = { name, anchor, ops: [opObj] };
      }

      submitEdBtn.disabled = true;
      try {
        const res = await apiJson("/api/edits", {
          method: "POST",
          headers: { "Content-Type": "application/json" },
          body: JSON.stringify(reqBody),
        });
        state.meta.seq_edits = res.seq_edits;
        state.meta.models = res.models;
        state.meta.model_vtracks = res.model_vtracks;
        syncModelIndexes();
        const ed = res.edit;

        // Immediately commit the saved edit to UI/autosave before follow-up /vtracks calls
        markUserEdited();
        renderModelsSidebar();
        redrawAll();
        scheduleAutoSave();

        const targetModel = document.getElementById("ed-model-select").value;
        const targetHead = document.getElementById("ed-head-select").value;
        const plotPair = document.getElementById("ed-plot-pair").checked;
        const plotDelta = document.getElementById("ed-plot-delta").checked;
        const plot2d = !!document.getElementById("ed-plot-2d")?.checked && !!state.modelMap[targetModel]?.supports_2d;
        const plotHic = !!document.getElementById("ed-plot-hic")?.checked && !!state.modelMap[targetModel]?.supports_hic;
        const targetHicHead = document.getElementById("ed-hic-head")?.value || state.modelMap[targetModel]?.hic_heads?.[0]?.name || "contact_maps:mean";

        let tracksChanged = false;
        let vtrackError = null;

        if ((plotPair || plotDelta) && targetModel && targetHead && state.modelMap[targetModel]) {
          try {
            // Register WT and Edited vtracks (idempotent on server)
            const wtRes = await apiJson(`/api/models/${encodeURIComponent(targetModel)}/vtracks`, {
              method: "POST",
              headers: { "Content-Type": "application/json" },
              body: JSON.stringify({ head: targetHead, func: "avg" }),
            });
            const koRes = await apiJson(`/api/models/${encodeURIComponent(targetModel)}/vtracks`, {
              method: "POST",
              headers: { "Content-Type": "application/json" },
              body: JSON.stringify({ head: targetHead, func: "avg", edit_id: ed.id }),
            });
            state.meta.models = koRes.models;
            state.meta.model_vtracks = koRes.model_vtracks;
            syncModelIndexes();
            const wtVt = wtRes.created?.[0]?.name;
            const koVt = koRes.created?.[0]?.name;

            if (plotPair) {
              const existingWt = state.tracks.find(
                (t) => t.kind === "model" && t.modelAlias === targetModel && t.head === targetHead && !t.editId
              );
              const existingKo = state.tracks.find(
                (t) => t.kind === "model" && t.modelAlias === targetModel && t.head === targetHead && t.editId === ed.id
              );
              const pairGroup =
                existingWt && existingWt.scaleMode && existingWt.scaleMode.startsWith("group:")
                  ? existingWt.scaleMode
                  : "group:A";
              if (existingWt) {
                if (existingWt.scaleMode !== pairGroup) {
                  existingWt.scaleMode = pairGroup;
                  tracksChanged = true;
                }
              } else {
                await addModelTrack(targetModel, targetHead, {
                  vtrackName: wtVt,
                  skipRegister: true,
                  scaleMode: pairGroup,
                  color: "#38bdf8",
                  deferFetch: true,
                });
                tracksChanged = true;
              }
              if (!existingKo) {
                await addModelTrack(targetModel, targetHead, {
                  editId: ed.id,
                  vtrackName: koVt,
                  skipRegister: true,
                  scaleMode: pairGroup,
                  color: "#c084fc",
                  deferFetch: true,
                });
                tracksChanged = true;
              }
            }
            if (plotDelta && wtVt && koVt) {
              const deltaExpr = `${koVt} - ${wtVt}`;
              const existingDelta = state.tracks.find(
                (t) => t.kind === "expr" && t.expr === deltaExpr
              );
              if (!existingDelta) {
                addExpressionTrack({
                  label: `\u0394 ${targetModel}:${targetHead} (${ed.name} - WT)`,
                  expr: deltaExpr,
                  style: "bar",
                  color: "#22c55e",
                  deferFetch: true,
                });
                tracksChanged = true;
              }
            }
          } catch (vErr) {
            vtrackError = vErr;
          }
        }
        if (plot2d && targetModel) {
          const hasWt2d = state.tracks.some(
            (t) => t.kind === "model_2d" && t.modelAlias === targetModel && !t.editId
          );
          const hasEdit2d = state.tracks.some(
            (t) => t.kind === "model_2d" && t.modelAlias === targetModel && t.editId === ed.id && !t.diffMode
          );
          const hasDiff2d = state.tracks.some(
            (t) => t.kind === "model_2d" && t.modelAlias === targetModel && t.editId === ed.id && !!t.diffMode
          );
          if (!hasWt2d) {
            addModel2dTrack(targetModel, { deferFetch: true });
            tracksChanged = true;
          }
          if (!hasEdit2d) {
            addModel2dTrack(targetModel, { editId: ed.id, diffMode: false, deferFetch: true });
            tracksChanged = true;
          }
          if (!hasDiff2d) {
            addModel2dTrack(targetModel, { editId: ed.id, diffMode: true, deferFetch: true });
            tracksChanged = true;
          }
        }
        if (plotHic && targetModel) {
          const hasWtHic = state.tracks.some(
            (t) => t.kind === "model_hic" && t.modelAlias === targetModel && t.head === targetHicHead && !t.editId
          );
          const hasDiffHic = state.tracks.some(
            (t) => t.kind === "model_hic" && t.modelAlias === targetModel && t.head === targetHicHead && t.editId === ed.id && !!t.diffMode
          );
          if (!hasWtHic) {
            addModelHicTrack(targetModel, targetHicHead, { orientation: "upright", deferFetch: true });
            tracksChanged = true;
          }
          if (!hasDiffHic) {
            addModelHicTrack(targetModel, targetHicHead, {
              editId: ed.id,
              diffMode: true,
              orientation: "inverted",
              deferFetch: true,
            });
            tracksChanged = true;
          }
        }
        if (tracksChanged) {
          renderTrackList();
        }
        if (targetEditId || tracksChanged) {
          scheduleFetch(0);
          scheduleAutoSave();
        }
        renderModelsSidebar();
        redrawAll();
        closeModelModal();
        if (vtrackError) {
          setStatus(`Saved edit "${ed.name}", but vtrack registration failed: ${vtrackError.message}`);
        } else {
          setStatus(
            targetEditId
              ? `Appended site #${(ed.ops || []).length} to "${ed.name}"`
              : `Created in-silico edit "${ed.name}"`
          );
        }
      } catch (err) {
        errEl.textContent = err.message;
        errEl.classList.remove("hidden");
      } finally {
        submitEdBtn.disabled = false;
      }
    });

    el.btnNewGroupSidebar?.addEventListener("click", () => openGroupModal(null));
    el.btnNewHeatmapSidebar.addEventListener("click", () => openHeatmapModal(null));
    el.btnNewVtrackSidebar.addEventListener("click", () => openModal("vtrack"));
    el.btnNewPssmSidebar.addEventListener("click", () => openModal("pssm"));
    el.btnCloseModal.addEventListener("click", closeModal);
    document.getElementById("btn-cancel-expr").addEventListener("click", closeModal);
    document.getElementById("btn-cancel-vt").addEventListener("click", closeModal);
    document.getElementById("btn-cancel-pssm").addEventListener("click", closeModal);
    document.getElementById("btn-cancel-hm").addEventListener("click", closeModal);
    document.getElementById("btn-cancel-grp")?.addEventListener("click", closeModal);
    el.exprModal.addEventListener("click", (e) => {
      if (e.target === el.exprModal) closeModal();
    });
    el.exprModal.querySelectorAll(".mtab").forEach((b) => {
      b.addEventListener("click", () => {
        switchModalTab(b.dataset.mtab);
        if (b.dataset.mtab === "vtrack" && document.getElementById("vt-func").options.length === 0) {
          setVtMode(vtBuilder.mode);
        }
        if (b.dataset.mtab === "pssm") setTimeout(updatePssmLogoPreview, 20);
        if (b.dataset.mtab === "heatmap") renderHeatmapPicker();
        if (b.dataset.mtab === "group") renderGroupPicker();
      });
    });

    // Track Group modal events
    let grpFilterTimer = null;
    document.getElementById("grp-filter")?.addEventListener("input", () => {
      if (grpFilterTimer) clearTimeout(grpFilterTimer);
      grpFilterTimer = setTimeout(renderGroupPicker, 120);
    });
    document.getElementById("btn-grp-add-matched")?.addEventListener("click", () => {
      const q = document.getElementById("grp-filter").value || "";
      const matched = matchHeatmapFilter(getHeatmapCandidateNames(), q).sort(naturalTrackCompare);
      const selSet = new Set(state.grpSelectedTracks.map((x) => x.source).filter(Boolean));
      for (const n of matched) {
        if (state.grpSelectedTracks.length >= MAX_GROUP_TRACKS) break;
        if (!selSet.has(n)) {
          selSet.add(n);
          state.grpSelectedTracks.push({ source: n, label: n, trackId: null });
        }
      }
      renderGroupPicker();
    });
    document.getElementById("btn-grp-clear")?.addEventListener("click", () => {
      state.grpSelectedTracks = [];
      renderGroupPicker();
    });
    document.getElementById("btn-save-grp")?.addEventListener("click", () => {
      const errEl = document.getElementById("grp-error");
      errEl.classList.add("hidden");
      if (state.grpSelectedTracks.length === 0) {
        errEl.textContent = "Select at least one track for the group.";
        errEl.classList.remove("hidden");
        return;
      }
      const label =
        document.getElementById("grp-label").value.trim() ||
        `Group (${state.grpSelectedTracks.length} tracks)`;
      const color = document.getElementById("grp-color").value || nextColor();
      const style = document.getElementById("grp-style").value || "auto";
      const bsVal = document.getElementById("grp-binsize").value;
      const binsize = bsVal === "auto" ? "auto" : parseInt(bsVal, 10);
      const height = parseInt(document.getElementById("grp-height").value, 10) || 80;
      const sharedScale = !!document.getElementById("grp-shared-scale").checked;

      if (state.grpEditId && state.trackGroups[state.grpEditId]) {
        updateTrackGroup(state.grpEditId, {
          label,
          color,
          sharedScale,
          style,
          binsize,
          height,
          selectedItems: [...state.grpSelectedTracks],
        });
        setStatus(`Updated track group "${label}" (${state.grpSelectedTracks.length} tracks)`);
      } else {
        addTrackGroup(
          state.grpSelectedTracks.map((x) => x.source).filter(Boolean),
          { label, color, style, binsize, height, sharedScale }
        );
        setStatus(`Added track group "${label}" (${state.grpSelectedTracks.length} tracks)`);
      }
      state.grpEditId = null;
      closeModal();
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
        markUserEdited();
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
      e.target.value = "";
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
        markUserEdited();
        for (const m of (res.created || []).slice(0, 4)) {
          if (viewMode === "hits" || viewMode === "both") {
            addPssmHitsTrack(m.id, { relThresh, prior });
          }
          if (viewMode === "score" || viewMode === "both") {
            addPssmScoreTrack(m.id, { relThresh, prior });
          }
        }
        scheduleAutoSave();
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
        markUserEdited();
        const usesVt = state.tracks.some((t) => {
          if (t.kind === "expr" && t.expr) {
            const toks = String(t.expr).match(/[A-Za-z_][A-Za-z0-9_.]*/g) || [];
            return toks.includes(name);
          }
          if (t.kind === "heatmap" && Array.isArray(t.tracks)) {
            return t.tracks.includes(name);
          }
          return false;
        });
        if (usesVt) {
          scheduleFetch(0);
        } else if (alsoPlot) {
          addExpressionTrack({ label: `${name} (${func})`, expr: name });
        }
        scheduleAutoSave();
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
      if (!el.addPopover.contains(e.target) && e.target !== el.btnAddMenu) {
        el.addPopover.classList.add("hidden");
      }
      // The click that ends a region drag arrives just after the menu opened; it must not close it.
      if (
        !el.regionPopover.contains(e.target) &&
        e.target !== el.btnRegion &&
        performance.now() - regionMenuShownAt > 350
      ) {
        el.regionPopover.classList.add("hidden");
      }
    });

    document.addEventListener("keydown", (e) => {
      if (e.key === "Escape") {
        if (state.regionArmed) {
          armRegionSelect(false);
          setStatus("Region selection cancelled");
          return;
        }
        if (!el.helpModal.classList.contains("hidden")) {
          el.helpModal.classList.add("hidden");
          return;
        }
        if ([el.bookmarksPopover, el.sessionsPopover, el.copyPopover, el.addPopover, el.regionPopover].some((pop) => !pop.classList.contains("hidden"))) {
          closeTopMenus();
          return;
        }
        const dbModal = document.getElementById("db-modal");
        if (dbModal && !dbModal.classList.contains("hidden")) {
          closeDbModal();
          return;
        }
        if (!el.modelModal.classList.contains("hidden")) {
          closeModelModal();
          return;
        }
        if (!el.exprModal.classList.contains("hidden")) {
          closeModal();
          return;
        }
        if (state.activePopoverTrackId || (el.trackPopover && !el.trackPopover.classList.contains("hidden"))) {
          closeTrackPopover();
          return;
        }
        // Esc typed into a form field (the locus search, say) belongs to that field.
        const escTag = document.activeElement?.tagName;
        const escInField = escTag === "INPUT" || escTag === "TEXTAREA" || escTag === "SELECT";
        if (state.region && (!escInField || document.activeElement === el.regionInput)) {
          setRegion(null);
          setStatus("Cleared the selected region");
          return;
        }
      }
      if (e.metaKey || e.ctrlKey || e.altKey) return;
      const active = document.activeElement;
      const tag = active?.tagName;
      if (tag === "INPUT" || tag === "TEXTAREA" || tag === "SELECT" || active?.isContentEditable) return;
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
      } else if (e.key === "?") {
        el.helpModal.classList.toggle("hidden");
      }
    });

    window.addEventListener("resize", () => {
      redrawAll();
      scheduleResizeRefetch();
    });

    window.addEventListener("hashchange", async () => {
      if (!state.meta) return;
      const parsed = await parseHashState();
      if (parsed.session) {
        if (parsed.locus) parsed.session.locus = parsed.locus;
        await applySessionKeepingView(parsed.session, { restoreLocus: !!parsed.locus, fromShareHash: true }, "shared link");
      } else if (parsed.locus) {
        navigateTo(parsed.locus.chrom, parsed.locus.start, parsed.locus.end, { pushHistory: true, immediate: true });
      }
    });

    // Ruler & Sequence interactions
    attachCanvasInteractions(el.canvasRuler.parentElement, null);
    attachCanvasInteractions(el.canvasSequence.parentElement, null);
    setupIdeogramInteraction();
  }

  /* Drag the explorer edge or the track label column edge to resize; widths persist per browser. */
  function setupColumnResizers() {
    const KEY = "mb_layout";
    const root = document.documentElement;
    let saved = {};
    try {
      saved = JSON.parse(localStorage.getItem(KEY) || "{}") || {};
    } catch (_) {
      saved = {};
    }
    const persist = () => {
      try {
        localStorage.setItem(KEY, JSON.stringify(saved));
      } catch (_) {
        /* storage full or disabled: the layout just won't persist */
      }
    };
    const specs = [
      { handle: document.getElementById("sidebar-resizer"), cssVar: "--sidebar-w", key: "sidebarW", min: 240, max: 640, originEl: el.sidebar },
      { handle: document.getElementById("gutter-resizer"), cssVar: "--gutter-w", key: "gutterW", min: 150, max: 480, originEl: document.querySelector(".browser-main") },
    ];
    for (const spec of specs) {
      if (!spec.handle || !spec.originEl) continue;
      const clamp = (v) => Math.max(spec.min, Math.min(spec.max, Math.round(v)));
      const stored = Number(saved[spec.key]);
      if (Number.isFinite(stored) && stored > 0) root.style.setProperty(spec.cssVar, `${clamp(stored)}px`);

      spec.handle.addEventListener("mousedown", (e) => {
        if (e.button !== 0) return;
        e.preventDefault();
        const originX = spec.originEl.getBoundingClientRect().left;
        let raf = 0;
        spec.handle.classList.add("dragging");
        document.body.classList.add("is-col-resizing");
        const onMove = (ev) => {
          saved[spec.key] = clamp(ev.clientX - originX);
          root.style.setProperty(spec.cssVar, `${saved[spec.key]}px`);
          if (!raf) {
            raf = requestAnimationFrame(() => {
              raf = 0;
              redrawAll();
            });
          }
        };
        const onUp = () => {
          window.removeEventListener("mousemove", onMove);
          window.removeEventListener("mouseup", onUp);
          spec.handle.classList.remove("dragging");
          document.body.classList.remove("is-col-resizing");
          persist();
          redrawAll();
          scheduleFetch(0);
        };
        window.addEventListener("mousemove", onMove);
        window.addEventListener("mouseup", onUp);
      });

      spec.handle.addEventListener("dblclick", () => {
        delete saved[spec.key];
        root.style.removeProperty(spec.cssVar);
        persist();
        redrawAll();
        scheduleFetch(0);
      });
    }
  }

  function resolveChromName(chrom) {
    if (!chrom || typeof chrom === "object") return null; // untrusted session loci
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

  function safeDecodeURIComponent(s) {
    try {
      return decodeURIComponent(s);
    } catch (_) {
      return s;
    }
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
        if (i === 0) params.loc = safeDecodeURIComponent(part);
      } else {
        const k = safeDecodeURIComponent(part.slice(0, eq));
        const v = safeDecodeURIComponent(part.slice(eq + 1));
        params[k] = v;
      }
    }

    if (params.loc) {
      const m = params.loc.match(/^([^:]+):([\d,]+)-([\d,]+)$/);
      if (m) {
        locus = sessionLocusOrNull({
          chrom: m[1],
          start: parseInt(m[2].replace(/,/g, ""), 10),
          end: parseInt(m[3].replace(/,/g, ""), 10),
        });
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

  /* ------------------------------------------------------------------
   * Runtime Dataset Mounting & Live Root DB Switching (#db-modal)
   * ------------------------------------------------------------------ */
  let dbToastTimer = null;

  function showDbToast(msg, isError = false) {
    setStatus(msg);
    let toast = document.getElementById("db-toast");
    if (!toast) {
      toast = document.createElement("div");
      toast.id = "db-toast";
      toast.className = "db-toast";
      document.body.appendChild(toast);
    }
    toast.textContent = msg;
    toast.classList.toggle("is-error", !!isError);
    toast.classList.add("show");
    if (dbToastTimer) clearTimeout(dbToastTimer);
    dbToastTimer = setTimeout(() => {
      toast.classList.remove("show");
    }, 3500);
  }

  function dbParentDir(p) {
    if (!p) return "";
    const trimmed = String(p).replace(/\/+$/, "");
    const idx = trimmed.lastIndexOf("/");
    return idx > 0 ? trimmed.slice(0, idx) : trimmed;
  }

  function parseDatasetListInput(raw) {
    return String(raw || "")
      .split(/[\n,]+/)
      .map((s) => s.trim())
      .filter(Boolean);
  }

  function setDbError(elId, msg) {
    const errEl = document.getElementById(elId);
    if (!errEl) return;
    if (!msg) {
      errEl.textContent = "";
      errEl.classList.add("hidden");
      return;
    }
    errEl.textContent = msg;
    errEl.classList.remove("hidden");
  }

  function switchDbModalTab(tab) {
    const modal = document.getElementById("db-modal");
    if (!modal) return;
    modal.querySelectorAll(".mtab[data-dbtab]").forEach((b) => {
      b.classList.toggle("active", b.dataset.dbtab === tab);
    });
    modal.querySelectorAll(".modal-body").forEach((p) => {
      p.classList.toggle("active", p.id === `dbpanel-${tab}`);
    });
  }

  function closeDbModal() {
    document.getElementById("db-modal")?.classList.add("hidden");
  }

  function renderDbModal() {
    const caps = state.meta?.db_caps || {};
    const curRoot = state.meta?.db_path || caps.db_path || "--";
    const mounted = Array.isArray(state.meta?.datasets) ? state.meta.datasets : (caps.datasets || []);
    const allowed = caps.allow_runtime_db_switch !== false;

    const rootDsEl = document.getElementById("db-cur-root-ds");
    const rootSwEl = document.getElementById("db-cur-root-sw");
    if (rootDsEl) rootDsEl.textContent = curRoot;
    if (rootSwEl) rootSwEl.textContent = curRoot;

    const policyMsg = allowed
      ? ""
      : "Runtime DB switching and dataset mounting are disabled on this server (launch with --db-root DIR or --allow-db-switch).";
    for (const bid of ["db-policy-banner", "db-sw-policy-banner"]) {
      const b = document.getElementById(bid);
      if (!b) continue;
      b.textContent = policyMsg;
      b.classList.toggle("hidden", allowed);
    }
    for (const elId of [
      "btn-db-ds-scan",
      "btn-db-ds-mount",
      "btn-db-sw-scan",
      "btn-db-sw-submit",
      "db-ds-path",
      "db-sw-path",
      "db-sw-datasets",
    ]) {
      const node = document.getElementById(elId);
      if (node) node.disabled = !allowed;
    }

    const cntEl = document.getElementById("db-mounted-count");
    if (cntEl) cntEl.textContent = String(mounted.length);
    const listEl = document.getElementById("db-mounted-list");
    if (!listEl) return;
    listEl.innerHTML = "";
    if (mounted.length === 0) {
      const empty = document.createElement("div");
      empty.className = "db-mounted-empty";
      empty.textContent = "No extra datasets mounted.";
      listEl.appendChild(empty);
      return;
    }
    for (const dsPath of mounted) {
      const parts = String(dsPath).replace(/\/+$/, "").split("/");
      const base = parts[parts.length - 1] || dsPath;
      const item = document.createElement("div");
      item.className = "db-mounted-item";
      item.innerHTML = `
        <div class="db-mounted-info">
          <div class="db-mounted-name" title="${escapeHtml(dsPath)}">${escapeHtml(base)}</div>
          <div class="db-mounted-path" title="${escapeHtml(dsPath)}">${escapeHtml(dsPath)}</div>
        </div>
        <button type="button" class="btn btn-ghost btn-sm db-unload-btn"${allowed ? "" : " disabled"}>Unload</button>
      `;
      item.querySelector(".db-unload-btn").addEventListener("click", async (ev) => {
        const btn = ev.currentTarget;
        setDbError("db-ds-error", "");
        btn.disabled = true;
        btn.textContent = "Unloading\u2026";
        try {
          const meta = await apiJson("/api/datasets/unload", {
            method: "POST",
            headers: { "Content-Type": "application/json" },
            body: JSON.stringify({ path: dsPath }),
          });
          const info = applyMetaAfterDatasetChange(meta);
          showDbToast(info?.note ? `Unloaded dataset ${base} (${info.note})` : `Unloaded dataset ${base}`);
        } catch (err) {
          setDbError("db-ds-error", err.message);
          btn.disabled = false;
          btn.textContent = "Unload";
        }
      });
      listEl.appendChild(item);
    }
  }

  function openDbModal(tab = "datasets") {
    const modal = document.getElementById("db-modal");
    if (!modal) return;
    setDbError("db-ds-error", "");
    setDbError("db-sw-error", "");
    const caps = state.meta?.db_caps || {};
    const defaultDir = caps.db_root || dbParentDir(state.meta?.db_path || "");
    const dsInput = document.getElementById("db-ds-path");
    const swInput = document.getElementById("db-sw-path");
    if (dsInput && !dsInput.value.trim() && defaultDir) dsInput.value = defaultDir;
    if (swInput && !swInput.value.trim() && defaultDir) swInput.value = defaultDir;
    renderDbModal();
    switchDbModalTab(tab);
    modal.classList.remove("hidden");
  }

  function renderDbDiscoverBox(boxId, res, mode) {
    const box = document.getElementById(boxId);
    if (!box) return;
    box.innerHTML = "";
    const dbs = res.databases || [];
    const datasets = res.datasets || [];
    if (dbs.length === 0 && datasets.length === 0) {
      box.innerHTML = `<div class="db-mounted-empty">No Misha root DBs or datasets found in this directory.</div>`;
      box.classList.remove("hidden");
      return;
    }

    if (mode === "datasets") {
      if (datasets.length === 0) {
        box.innerHTML = `<div class="db-mounted-empty">No directories with tracks/ or intervals/ found here.</div>`;
        box.classList.remove("hidden");
        return;
      }
      const hdr = document.createElement("div");
      hdr.className = "db-discover-group";
      hdr.textContent = `Datasets (${datasets.length}) — click to select`;
      box.appendChild(hdr);
      for (const ds of datasets) {
        const row = document.createElement("div");
        row.className = "db-discover-row";
        const badges = [];
        if (ds.is_current_root) badges.push(`<span class="db-pill db-pill-active">root</span>`);
        else if (ds.is_mounted) badges.push(`<span class="db-pill db-pill-mounted">mounted</span>`);
        if (ds.is_root_db) badges.push(`<span class="db-pill">DB</span>`);
        if (ds.has_tracks) badges.push(`<span class="db-pill">tracks</span>`);
        if (ds.has_intervals) badges.push(`<span class="db-pill">intervals</span>`);
        row.innerHTML = `
          <div class="db-discover-main">
            <div class="db-discover-name" title="${escapeHtml(ds.path)}">${escapeHtml(ds.name)}</div>
            <div class="db-discover-sub" title="${escapeHtml(ds.path)}">${escapeHtml(ds.path)}</div>
          </div>
          <div class="db-discover-badges">${badges.join("")}</div>
        `;
        row.addEventListener("click", () => {
          document.getElementById("db-ds-path").value = ds.path;
          box.classList.add("hidden");
        });
        box.appendChild(row);
      }
    } else {
      if (dbs.length > 0) {
        const hdr = document.createElement("div");
        hdr.className = "db-discover-group";
        hdr.textContent = `Root DBs (${dbs.length}) — click to select`;
        box.appendChild(hdr);
        for (const db of dbs) {
          const row = document.createElement("div");
          row.className = "db-discover-row";
          const badges = [];
          if (db.is_current) badges.push(`<span class="db-pill db-pill-active">current</span>`);
          if (db.has_seq) badges.push(`<span class="db-pill">seq</span>`);
          if (db.has_tracks) badges.push(`<span class="db-pill">tracks</span>`);
          row.innerHTML = `
            <div class="db-discover-main">
              <div class="db-discover-name" title="${escapeHtml(db.path)}">${escapeHtml(db.name)}</div>
              <div class="db-discover-sub" title="${escapeHtml(db.path)}">${escapeHtml(db.path)}</div>
            </div>
            <div class="db-discover-badges">${badges.join("")}</div>
          `;
          row.addEventListener("click", () => {
            document.getElementById("db-sw-path").value = db.path;
            box.classList.add("hidden");
          });
          box.appendChild(row);
        }
      }
      if (datasets.length > 0) {
        const hdr = document.createElement("div");
        hdr.className = "db-discover-group";
        hdr.textContent = `Datasets (${datasets.length}) — click to append`;
        box.appendChild(hdr);
        for (const ds of datasets) {
          const row = document.createElement("div");
          row.className = "db-discover-row";
          const badges = [];
          if (ds.has_tracks) badges.push(`<span class="db-pill">tracks</span>`);
          if (ds.has_intervals) badges.push(`<span class="db-pill">intervals</span>`);
          row.innerHTML = `
            <div class="db-discover-main">
              <div class="db-discover-name" title="${escapeHtml(ds.path)}">${escapeHtml(ds.name)}</div>
              <div class="db-discover-sub" title="${escapeHtml(ds.path)}">${escapeHtml(ds.path)}</div>
            </div>
            <div class="db-discover-badges">${badges.join("")}</div>
          `;
          row.addEventListener("click", () => {
            const ta = document.getElementById("db-sw-datasets");
            const cur = parseDatasetListInput(ta.value);
            if (!cur.includes(ds.path)) cur.push(ds.path);
            ta.value = cur.join("\n");
          });
          box.appendChild(row);
        }
      }
    }
    box.classList.remove("hidden");
  }

  function applyMetaAfterDatasetChange(meta) {
    const hadCytoband = !!state.meta?.has_cytoband;
    state.meta = meta;
    state.trackMap = Object.fromEntries((meta.tracks || []).map((t) => [t.name, t]));
    state.track2dMap = Object.fromEntries((meta.tracks_2d || []).map((t) => [t.name, t]));
    state.pssmMap = Object.fromEntries((meta.pssms || []).map((p) => [p.id, p]));
    state.fullTrackTree = null;
    syncModelIndexes();
    if (Boolean(meta.has_cytoband) !== hadCytoband) {
      state.data.cytobands = null;
      fetchCytobands(state.chrom);
    }
    const dsDisc = document.getElementById("db-ds-discover-box");
    if (dsDisc) {
      dsDisc.innerHTML = "";
      dsDisc.classList.add("hidden");
    }

    const validIntervals = new Set(meta.intervals || []);
    const vtrackNames = new Set([
      ...(meta.vtracks || []).map((v) => v.name),
      ...(meta.model_vtracks || []).map((v) => v.name),
    ]);
    const isValidTrackName = (name) => !!state.trackMap[name] || vtrackNames.has(name);

    const removedIds = [];
    let prunedHmRows = 0;
    let mutated = false;
    state.tracks = state.tracks.filter((t) => {
      if (t.kind === "track" && !isValidTrackName(t.track)) {
        removedIds.push(t.id);
        mutated = true;
        return false;
      }
      if (t.kind === "hic" && !state.track2dMap[t.track] && !state.trackMap[t.track]) {
        removedIds.push(t.id);
        mutated = true;
        return false;
      }
      if (t.kind === "interval" && !validIntervals.has(t.intervalName)) {
        removedIds.push(t.id);
        mutated = true;
        return false;
      }
      if (t.kind === "genes" && !meta.has_genes) {
        removedIds.push(t.id);
        mutated = true;
        return false;
      }
      if (t.kind === "heatmap" && Array.isArray(t.tracks)) {
        const nextRows = t.tracks.filter(isValidTrackName);
        if (nextRows.length !== t.tracks.length) {
          prunedHmRows += t.tracks.length - nextRows.length;
          mutated = true;
          if (nextRows.length === 0) {
            removedIds.push(t.id);
            return false;
          }
          t.tracks = nextRows;
          t.description = `${nextRows.length} tracks stacked as heatmap`;
          delete state.data.signals[t.id];
        }
      }
      return true;
    });

    for (const ivName of Object.keys(state.data.intervals)) {
      if (!validIntervals.has(ivName)) {
        delete state.data.intervals[ivName];
      }
    }
    if (!meta.has_genes) {
      state.data.genes = null;
    }
    for (const tid of removedIds) {
      if (state.activePopoverTrackId === tid) closeTrackPopover();
      dropTrackData(tid);
    }
    const activeTrackIds = new Set(state.tracks.map((t) => t.id));
    for (const sigId of Object.keys(state.data.signals)) {
      if (!activeTrackIds.has(sigId)) {
        delete state.data.signals[sigId];
      }
    }

    let note = "";
    if (mutated) {
      renderTrackList();
      scheduleAutoSave();
      const parts = [];
      if (removedIds.length > 0) {
        parts.push(`${removedIds.length} removed track${removedIds.length === 1 ? "" : "s"}`);
      }
      if (prunedHmRows > 0) {
        parts.push(`${prunedHmRows} heatmap row${prunedHmRows === 1 ? "" : "s"}`);
      }
      note = `cleared ${parts.join(", ")}`;
      setStatus(`Dataset updated — ${note}`);
    }

    renderSidebar();
    renderDbModal();
    scheduleFetch(0);
    return { removedCount: removedIds.length, prunedHmRows, note };
  }

  async function applyMetaAfterDbSwitch(meta) {
    // Pause auto-save and URL sync before clearing state so the previous DB's session/hash isn't preserved.
    state.dbSwitchGen += 1;
    state.sessionReady = false;
    state.suppressAutoSaveUntilEdit = false;
    state.isLoading = false;
    cancelPendingSaves();
    if (searchTimer) {
      clearTimeout(searchTimer);
      searchTimer = null;
    }
    if (state.searchAbortCtrl) state.searchAbortCtrl.abort();
    if (state.sidebarSearchTimer) {
      clearTimeout(state.sidebarSearchTimer);
      state.sidebarSearchTimer = null;
    }
    state.urlStateToken = "";
    try {
      history.replaceState(null, "", window.location.pathname + window.location.search);
    } catch (_) {}
    cancelViewportFetches();
    closeTrackPopover();
    closeModelModal();
    closeModal();
    hideTooltip();
    closeTopMenus();
    hideSearchDropdown();

    state.meta = meta;
    state.chromSizes = Object.fromEntries((meta.chromosomes || []).map((c) => [c.chrom, c.size]));
    state.trackMap = Object.fromEntries((meta.tracks || []).map((t) => [t.name, t]));
    state.track2dMap = Object.fromEntries((meta.tracks_2d || []).map((t) => [t.name, t]));
    state.pssmMap = Object.fromEntries((meta.pssms || []).map((p) => [p.id, p]));
    state.fullTrackTree = null;
    el.sidebarSearch.value = "";
    state.modelExpanded = {};
    state.hmEditTrackId = null;
    state.hmSelectedTracks = [];
    state.grpEditId = null;
    state.grpSelectedTracks = [];
    state.hoverX = null;
    state.hoverY = null;
    state.hoverTrackId = null;
    state.hicHoverAnchors = null;
    state.selection = null;
    state.region = null;
    state.regionArmed = false;
    syncRegionUi();
    syncModelIndexes();

    state.tracks = [];
    state.trackGroups = {};
    state.data = {
      cytobands: null,
      sequence: null,
      signals: {},
      fragments: {},
      hic: {},
      pssmHits: {},
      genes: null,
      intervals: {},
    };
    state.hitBoxes = {};
    setPeakQueue([], "No regions loaded");
    const peakErr = document.getElementById("peak-error");
    if (peakErr) {
      peakErr.textContent = "";
      peakErr.classList.add("hidden");
      peakErr.classList.remove("is-note");
    }
    const scrExpr = document.getElementById("scr-expr");
    if (scrExpr) scrExpr.value = "";
    const bedPaste = document.getElementById("bed-paste-input");
    if (bedPaste) bedPaste.value = "";

    el.genomeBadge.textContent = meta.genome;
    el.dbPathLabel.textContent = meta.db_path;
    el.dbPathLabel.title = meta.db_path;
    el.chromSelect.innerHTML = (meta.chromosomes || [])
      .map((c) => `<option value="${escapeHtml(c.chrom)}">${escapeHtml(c.chrom)} (${R.formatBp(c.size)})</option>`)
      .join("");

    loadBookmarks();

    let savedSession = null;
    try {
      const raw = localStorage.getItem(sessionStorageKey());
      if (raw) savedSession = JSON.parse(raw);
    } catch (_) {}
    const validSaved =
      savedSession && Array.isArray(savedSession.tracks) && savedSession.tracks.length > 0
        ? savedSession
        : null;

    const savedLocus = sessionLocusOrNull(validSaved?.locus);

    const fallbackChrom = meta.chromosomes?.[0] || { chrom: "chr1", size: 50000 };
    const initial =
      savedLocus ||
      meta.default_locus || {
        chrom: fallbackChrom.chrom,
        start: 0,
        end: Math.min(50000, fallbackChrom.size),
      };
    const clamped = clampRegion(initial.chrom, initial.start, initial.end);
    state.chrom = clamped.chrom;
    state.start = clamped.start;
    state.end = clamped.end;
    state.history = [{ ...clamped }];
    state.historyIdx = 0;

    if (validSaved) {
      await applySessionOrStarters(validSaved, { restoreLocus: false });
      fetchCytobands(state.chrom);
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
    renderDbModal();
    document.getElementById("db-ds-discover-box")?.classList.add("hidden");
    document.getElementById("db-sw-discover-box")?.classList.add("hidden");
    const swDsEl = document.getElementById("db-sw-datasets");
    if (swDsEl) swDsEl.value = "";
    closeDbModal();
    showDbToast(`Switched root DB to ${meta.genome} (${meta.tracks?.length || 0} tracks)`);
  }

  function bindDbModalEvents() {
    const modal = document.getElementById("db-modal");
    if (!modal) return;
    const btnOpen = document.getElementById("btn-open-db");
    const btnClose = document.getElementById("btn-close-db-modal");
    const btnCancelDs = document.getElementById("btn-cancel-db-ds");
    const btnCancelSw = document.getElementById("btn-cancel-db-sw");

    btnOpen?.addEventListener("click", () => openDbModal("datasets"));
    el.genomeBadge?.addEventListener("click", () => openDbModal("datasets"));
    btnClose?.addEventListener("click", closeDbModal);
    btnCancelDs?.addEventListener("click", closeDbModal);
    btnCancelSw?.addEventListener("click", closeDbModal);

    modal.addEventListener("click", (e) => {
      if (e.target === modal) closeDbModal();
    });
    modal.querySelectorAll(".mtab[data-dbtab]").forEach((b) => {
      b.addEventListener("click", () => switchDbModalTab(b.dataset.dbtab));
    });

    document.getElementById("db-ds-path")?.addEventListener("input", () => {
      document.getElementById("db-ds-discover-box")?.classList.add("hidden");
    });
    document.getElementById("db-sw-path")?.addEventListener("input", () => {
      document.getElementById("db-sw-discover-box")?.classList.add("hidden");
    });

    document.getElementById("btn-db-ds-scan")?.addEventListener("click", async () => {
      const pathVal = document.getElementById("db-ds-path").value.trim();
      setDbError("db-ds-error", "");
      if (!pathVal) {
        setDbError("db-ds-error", "Enter a directory path to scan.");
        return;
      }
      try {
        const res = await apiJson("/api/db/discover", {
          method: "POST",
          headers: { "Content-Type": "application/json" },
          body: JSON.stringify({ path: pathVal }),
        });
        renderDbDiscoverBox("db-ds-discover-box", res, "datasets");
      } catch (err) {
        setDbError("db-ds-error", err.message);
      }
    });

    document.getElementById("btn-db-sw-scan")?.addEventListener("click", async () => {
      const pathVal = document.getElementById("db-sw-path").value.trim();
      setDbError("db-sw-error", "");
      if (!pathVal) {
        setDbError("db-sw-error", "Enter a directory path to scan.");
        return;
      }
      try {
        const res = await apiJson("/api/db/discover", {
          method: "POST",
          headers: { "Content-Type": "application/json" },
          body: JSON.stringify({ path: pathVal }),
        });
        renderDbDiscoverBox("db-sw-discover-box", res, "switch");
      } catch (err) {
        setDbError("db-sw-error", err.message);
      }
    });

    document.getElementById("btn-db-ds-mount")?.addEventListener("click", async () => {
      const btn = document.getElementById("btn-db-ds-mount");
      const pathVal = document.getElementById("db-ds-path").value.trim();
      setDbError("db-ds-error", "");
      if (!pathVal) {
        setDbError("db-ds-error", "Enter a dataset directory path to mount.");
        return;
      }
      btn.disabled = true;
      btn.textContent = "Mounting\u2026";
      try {
        const meta = await apiJson("/api/datasets/load", {
          method: "POST",
          headers: { "Content-Type": "application/json" },
          body: JSON.stringify({ path: pathVal }),
        });
        const info = applyMetaAfterDatasetChange(meta);
        const base = String(meta.loaded_dataset || pathVal).replace(/\/+$/, "").split("/").pop();
        const suffix = info?.note ? ` (${info.note})` : "";
        showDbToast(
          meta.already_loaded
            ? `Dataset already mounted: ${base}${suffix}`
            : `Mounted dataset ${base} (${meta.tracks?.length || 0} tracks total)${suffix}`
        );
      } catch (err) {
        setDbError("db-ds-error", err.message);
        showDbToast(`Mount failed: ${err.message}`, true);
      } finally {
        btn.disabled = state.meta?.db_caps?.allow_runtime_db_switch === false;
        btn.textContent = "Mount Dataset";
      }
    });

    document.getElementById("btn-db-sw-submit")?.addEventListener("click", async () => {
      const btn = document.getElementById("btn-db-sw-submit");
      const dbPathVal = document.getElementById("db-sw-path").value.trim();
      const datasets = parseDatasetListInput(document.getElementById("db-sw-datasets").value);
      setDbError("db-sw-error", "");
      if (!dbPathVal) {
        setDbError("db-sw-error", "Enter a root DB directory path.");
        return;
      }
      btn.disabled = true;
      btn.textContent = "Switching\u2026";
      try {
        const meta = await apiJson("/api/db/switch", {
          method: "POST",
          headers: { "Content-Type": "application/json" },
          body: JSON.stringify({ db_path: dbPathVal, datasets }),
        });
        await applyMetaAfterDbSwitch(meta);
      } catch (err) {
        setDbError("db-sw-error", err.message);
        showDbToast(`DB switch failed: ${err.message}`, true);
      } finally {
        btn.disabled = state.meta?.db_caps?.allow_runtime_db_switch === false;
        btn.textContent = "Switch Root DB";
      }
    });
  }

  /* Bootstrap */
  async function init() {
    applyTheme(state.theme);
    bindEvents();
    bindDbModalEvents();
    setStatus("Connecting to Misha DB...");

    try {
      const meta = await apiJson("/api/meta");
      state.meta = meta;
      state.chromSizes = Object.fromEntries(meta.chromosomes.map((c) => [c.chrom, c.size]));
      state.trackMap = Object.fromEntries((meta.tracks || []).map((t) => [t.name, t]));
      state.track2dMap = Object.fromEntries((meta.tracks_2d || []).map((t) => [t.name, t]));
      state.pssmMap = Object.fromEntries((meta.pssms || []).map((p) => [p.id, p]));
      syncModelIndexes();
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

      const sessionLocus = sessionLocusOrNull(chosenSession?.locus);

      const fallbackChrom = meta.chromosomes?.[0] || { chrom: "chr1", size: 50000 };
      const initial = hashState.locus || sessionLocus || meta.default_locus || {
        chrom: fallbackChrom.chrom,
        start: 0,
        end: Math.min(50000, fallbackChrom.size),
      };
      const clampedInit = clampRegion(initial.chrom, initial.start, initial.end);
      state.chrom = clampedInit.chrom;
      state.start = clampedInit.start;
      state.end = clampedInit.end;
      state.history = [{ ...clampedInit }];
      state.historyIdx = 0;

      if (chosenSession) {
        await applySessionOrStarters(chosenSession, {
          restoreLocus: false,
          allowEditOverwrite: !hashState.session && !cliSession,
          fromShareHash: !!hashState.session,
        });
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
