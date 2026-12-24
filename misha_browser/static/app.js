/* Main controller for Misha Genome Browser */

(function () {
  "use strict";

  const R = window.MishaRenderer;

  // Identifies this page to the server so it can skip superseded viewport requests.
  const VIEW_CLIENT_ID = Math.random().toString(36).slice(2) + Date.now().toString(36);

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
    tracks: [], // { id, kind: 'track'|'expr'|'pwm'|'heatmap'|'model'|'pssm_hits'|'moodspy_hits'|'genes'|'interval', groupId?, ... }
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
    moodspyModal: document.getElementById("moodspy-modal"),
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

  /* Module wiring (classic <script> namespace modules) */
  const ctx = { R, VIEW_CLIENT_ID, state, el };
  Object.assign(ctx, window.MishaUtils);
  Object.assign(ctx, {
    clearSearchTimer,
    nextColor,
    genId,
    setStatus,
    clampRegion,
    getCanvasWidth,
    resolveChromName,
    closeTopMenus,
    applyTheme,
    bookmarksStorageKey,
    loadBookmarks,
    saveBookmarks,
    currentLocusKey,
    updateBookmarkStar,
    renderBookmarksPopover,
    navigateTo,
    syncTopbar,
    zoomBy,
    syncModelIndexes,
    getActiveEditRanges,
    isModelSignalTrack,
    collectActiveModelVtracks,
    dropTrackData,
    pruneTracksReferencingVtracks,
    computeAllYBounds,
    redrawAll,
    markUserEdited,
    addSignalTrack,
    addHeatmapTrack,
    addExpressionTrack,
    addModelTrack,
    addFragmentsTrack,
    addModel2dTrack,
    addHicTrack,
    addModelHicTrack,
    toggleHicTrack,
    addGeneTrack,
    addIntervalTrack,
    addPssmHitsTrack,
    addMoodspyHitsTrack,
    addPssmScoreTrack,
    toggleSignalTrack,
    toggleIntervalTrack,
    createTrackFromSourceName,
    removeTrack,
    moveTrack,
    renderTrackList,
    syncIntervalColorSelect,
    updateTrackBadges,
    scheduleHoverRedraw,
    attachCanvasInteractions,
    hideTooltip,
    showTooltip,
    hitSequenceForDisplay,
    updateHoverTooltip,
    setupIdeogramInteraction,
    hideSearchDropdown,
    runSearch,
    renderSearchDropdown,
    exportPng,
    populateScreenTracks,
    setPeakQueue,
    updatePeakNavPill,
    renderPeakList,
    jumpToPeak,
    stepPeak,
    copyTextToClipboard,
    copyFasta,
    parseBedOrLociText: (text) => window.MishaUtils.parseBedOrLociText(text, state.chromSizes, resolveChromName),
  });
  Object.assign(ctx, window.MishaFetch.create(ctx));
  Object.assign(ctx, window.MishaGroups.create(ctx));
  Object.assign(ctx, window.MishaPopover.create(ctx));
  Object.assign(ctx, window.MishaRegion.create(ctx));
  Object.assign(ctx, window.MishaCodegen.create(ctx));
  Object.assign(ctx, window.MishaSessions.create(ctx));
  Object.assign(ctx, window.MishaSidebar.create(ctx));
  Object.assign(ctx, window.MishaModals.create(ctx));
  Object.assign(ctx, window.MishaModelsUi.create(ctx));
  Object.assign(ctx, window.MishaDbModal.create(ctx));
  if (window.MishaMoodspy) Object.assign(ctx, window.MishaMoodspy.create(ctx));

  const {
    // utils.js
    PALETTE,
    BIN_OPTIONS,
    FUNC_OPTIONS,
    MODEL_FUNC_OPTIONS,
    HIC_BIN_OPTIONS,
    HIC_FUNC_OPTIONS,
    HM_SWATCH_GRADIENTS,
    SIDEBAR_LEAF_CHUNK,
    SIDEBAR_FILTER_CAP,
    SELECT_TRACK_CAP,
    MAX_HEATMAP_TRACKS,
    MAX_GROUP_TRACKS,
    CLIENT_IUPAC,
    VT_MODES,
    naturalTrackCompare,
    formatBinShort,
    escapeHtml,
    safeColor,
    safeNum,
    bytesToBase64Url,
    base64UrlToBytes,
    formatModelStatsText,
    buildTrackTree,
    collectNodeLeaves,
    buildStrideChoices,
    formatEditOpCoord,
    formatEditOpPreview,
    toEditPayloadOp,
    sanitizeIdent,
    pyCommentText,
    matchHeatmapFilter,
    isSessionEntry,
    sessionEntries,
    applySignalDisplayDefaults,
    applyHicDisplayDefaults,
    parseBedOrLociText,
    safeDecodeURIComponent,
    dbParentDir,
    parseDatasetListInput,
    // fetch.js
    apiJson,
    fetchCytobands,
    buildSignalTrackReq,
    applyModelStats,
    scheduleFetch,
    cancelKindFetch,
    cancelViewportFetches,
    scheduleKindFetch,
    scheduleModelFetch,
    scheduleModel2dFetch,
    scheduleHicFetch,
    fetchViewportData,
    scheduleResizeRefetch,
    // groups.js
    isTrackInCollapsedGroup,
    isScalableSignalTrack,
    normalizeTrackGroupContiguity,
    getTopLevelTrackUnits,
    addTrackGroup,
    updateTrackGroup,
    toggleGroupCollapse,
    toggleGroupSharedScale,
    ungroupTrackGroup,
    removeTrackGroup,
    moveTrackGroup,
    assignTrackToGroup,
    beginGroupDrag,
    beginTrackDrag,
    // popover.js
    closeTrackPopover,
    openTrackPopover,
    // region.js
    regionFromPixels,
    regionToPixels,
    parseRegionText,
    formatRegion,
    modelTrackRegionBin,
    buildCodeForRegion,
    currentSelectionPx,
    syncRegionUi,
    showRegionMenu,
    getRegionMenuShownAt,
    setRegion,
    armRegionSelect,
    zoomToRegion,
    fetchRegionSignals,
    copyRegionCode,
    // codegen.js
    PYGT_HELPERS,
    PYGT_HELPER_ORDER,
    PYGT_CMAPS,
    PYGT_HIT_COLORS,
    buildPymishaSnippet,
    buildPygtSnippet,
    // sessions.js
    MAX_DECOMPRESSED_BYTES,
    compactTrackForUrl,
    sessionStorageKey,
    presetsStorageKey,
    serializeSession,
    cancelPendingSaves,
    scheduleAutoSave,
    loadPresets,
    savePresets,
    sessionLocusOrNull,
    writeUrlHash,
    scheduleWriteUrlHash,
    encodeShareState,
    decodeShareState,
    syncUrlStateNow,
    scheduleUrlStateSync,
    copyShareableLink,
    parseHashState,
    applySession,
    applySessionKeepingView,
    applySessionOrStarters,
    loadDefaultStarterTracks,
    renderSessionsPopover,
    exportMishaBrowserYaml,
    importMishaBrowserYamlText,
    // sidebar.js
    renderSidebar,
    renderHicTracksSidebar,
    renderFragStoresSidebar,
    renderPssmSidebar,
    updatePssmLogoPreview,
    renderVTrackSidebar,
    syncSidebarActiveStates,
    // modals.js
    vtBuilder,
    autoSuggestVtName,
    updateVtCodePreview,
    renderVtSourceList,
    selectVtSource,
    setVtMode,
    openVTrackBuilder,
    openModal,
    getHeatmapCandidateNames,
    renderHeatmapPicker,
    ensureSelectOption,
    openHeatmapModal,
    renderGroupPicker,
    openGroupModal,
    closeModal,
    switchModalTab,
    populateModalSelectors,
    // models_ui.js
    renderModelsSidebar,
    patchModelSettings,
    resetPerturbDraftState,
    closeModelModal,
    switchModelModalTab,
    syncMlAdapterFields,
    syncEditOpFields,
    populateEditModelSelectors,
    clearDiscoveryBox,
    editHasViewportTracks,
    populateEditTargetSelector,
    syncEditTargetSetUI,
    prefillPerturbDefaults,
    openModelModal,
    handleEditTargetChange,
    // db_modal.js
    showDbToast,
    setDbError,
    switchDbModalTab,
    closeDbModal,
    renderDbModal,
    openDbModal,
    renderDbDiscoverBox,
    applyMetaAfterDatasetChange,
    applyMetaAfterDbSwitch,
    bindDbModalEvents,
    // moodspy_modal.js
    openMoodspyModal,
    closeMoodspyModal,
    bindMoodspyModalEvents,
  } = ctx;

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

  function zoomBy(factor, anchorFrac = 0.5) {
    const span = state.end - state.start;
    const anchor = state.start + span * anchorFrac;
    const newSpan = Math.max(10, Math.min(state.chromSizes[state.chrom] || 1e9, span * factor));
    const ns = anchor - newSpan * anchorFrac;
    const ne = ns + newSpan;
    navigateTo(state.chrom, ns, ne, { pushHistory: false, immediate: false });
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
      } else if (t.kind === "moodspy_hits") {
        state.hitBoxes[t.id] = R.drawMoodspyHitsTrack(
          canvas,
          state.start,
          state.end,
          t,
          state.theme,
          state.hoverX,
          sel,
          { chrom: state.chrom, editRanges }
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

  function addMoodspyHitsTrack(scanRes, opts = {}) {
    if (!scanRes) return null;
    const { trackId = null, source = "browser", scanParams = null, filterMotif = null } = opts;
    const hits = Array.isArray(scanRes.hits) ? scanRes.hits : [];
    const motifs = Array.isArray(scanRes.motifs) ? scanRes.motifs : [];
    const label = `moodspy: ${scanRes.chrom}:${R.formatCoord(scanRes.start)}-${R.formatCoord(scanRes.end)} (${hits.length} hits)`;
    const existing = trackId
      ? state.tracks.find((t) => t.id === trackId && t.kind === "moodspy_hits")
      : null;
    let track;
    if (existing) {
      existing.region = { chrom: scanRes.chrom, start: scanRes.start, end: scanRes.end };
      existing.scanParams = opts.scanParams !== undefined ? (scanParams || null) : (existing.scanParams || null);
      existing.motifs = motifs;
      existing.hits = hits;
      existing.filterMotif = filterMotif || null;
      existing.label = label;
      if (opts.source) existing.source = source;
      track = existing;
    } else {
      track = {
        id: genId("mspy"),
        kind: "moodspy_hits",
        label,
        height: 76,
        color: "#38bdf8",
        region: { chrom: scanRes.chrom, start: scanRes.start, end: scanRes.end },
        scanParams: scanParams || null,
        source: source || "browser",
        motifs,
        hits,
        showLabels: true,
        filterMotif: filterMotif || null,
      };
      state.tracks.push(track);
    }
    markUserEdited();
    renderTrackList();
    redrawAll();
    scheduleAutoSave();
    scheduleUrlStateSync();
    setStatus(
      `${existing ? "Updated" : "Added"} moodspy track: ${hits.length} hit${hits.length === 1 ? "" : "s"} across ${motifs.length} motif${motifs.length === 1 ? "" : "s"}`
    );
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
      } else if (t.kind === "moodspy_hits") {
        const allHits = Array.isArray(t.hits) ? t.hits : [];
        const motifs = Array.isArray(t.motifs) ? t.motifs : [];
        const motSel = document.createElement("select");
        motSel.className = "mini-select";
        motSel.title = "Filter displayed motif hits";
        const allOpt = document.createElement("option");
        allOpt.value = "";
        allOpt.textContent = `All motifs (${allHits.length})`;
        motSel.appendChild(allOpt);
        for (const m of motifs) {
          const o = document.createElement("option");
          o.value = m.label || "";
          o.textContent = `${m.name || m.label} (${m.n_hits ?? 0})`;
          motSel.appendChild(o);
        }
        motSel.value = t.filterMotif && motifs.some((m) => m.label === t.filterMotif) ? t.filterMotif : "";
        motSel.addEventListener("change", () => {
          t.filterMotif = motSel.value || null;
          redrawAll();
          scheduleAutoSave();
        });
        ctrlRow.appendChild(motSel);

        const rescanBtn = document.createElement("button");
        rescanBtn.type = "button";
        rescanBtn.className = "mini-badge";
        rescanBtn.textContent = "Rescan";
        rescanBtn.title = "Rescan region with moodspy";
        rescanBtn.addEventListener("click", () => openMoodspyModal?.({ trackId: t.id }));
        ctrlRow.appendChild(rescanBtn);

        const lblBtn = document.createElement("button");
        lblBtn.type = "button";
        lblBtn.className = "mini-badge";
        const showLabels = t.showLabels !== false;
        lblBtn.textContent = "Lbl";
        lblBtn.title = showLabels ? "Hide motif hit labels" : "Show motif hit labels";
        if (showLabels) lblBtn.classList.add("group-badge");
        lblBtn.addEventListener("click", () => {
          const next = !(t.showLabels !== false);
          t.showLabels = next;
          lblBtn.classList.toggle("group-badge", next);
          lblBtn.title = next ? "Hide motif hit labels" : "Show motif hit labels";
          redrawAll();
          scheduleAutoSave();
        });
        ctrlRow.appendChild(lblBtn);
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
        if (t && t.kind === "moodspy_hits") {
          const rect = wrap.getBoundingClientRect();
          const x = e.clientX - rect.left;
          const y = e.clientY - rect.top;
          const boxes = state.hitBoxes[t.id] || [];
          const box = boxes.find((b) => x >= b.x0 && x <= b.x1 && y >= b.y0 && y <= b.y1);
          if (box && box.hit) {
            const chrom = state.chrom;
            altClick = () =>
              openModelModal("perturb", {
                chrom: box.hit.chrom || chrom,
                start: box.hit.start,
                end: box.hit.end,
                name: `${sanitizeIdent(box.hit.motif)}_KO_${box.hit.start}`,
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
    } else if (t.kind === "moodspy_hits") {
      const boxes = state.hitBoxes[t.id] || [];
      const box = boxes.find((b) => x >= b.x0 && x <= b.x1 && y >= b.y0 && y <= b.y1);
      if (!box || !box.hit) {
        hideTooltip();
        return;
      }
      const h = box.hit;
      const motifName = h.name || h.motif || h.label || "Motif";
      const hitChrom = h.chrom || state.chrom;
      const strandStr = h.strand > 0 || h.strand === "+" ? "+" : h.strand < 0 || h.strand === "-" ? "\u2212" : ".";
      const hasScore = h.score !== null && h.score !== undefined && h.score !== "" && Number.isFinite(Number(h.score));
      const scoreStr = hasScore ? Number(h.score).toFixed(2) : escapeHtml(h.score ?? "--");
      const rawP = h.pvalue ?? h.p_value;
      const hasP = rawP !== null && rawP !== undefined && rawP !== "" && Number.isFinite(Number(rawP));
      const pVal = hasP ? Number(rawP) : NaN;
      const pStr = !hasP
        ? "--"
        : pVal > 0 && pVal < 1e-3
          ? pVal.toExponential(2)
          : pVal >= 1e-3
            ? pVal.toPrecision(3)
            : String(pVal);
      const shown = hitSequenceForDisplay(h);
      const html = `
        <div class="tooltip-title">${escapeHtml(motifName)} (${strandStr} strand)</div>
        <div class="tooltip-kv"><span class="tooltip-k">Coords</span><span>${escapeHtml(hitChrom)}:${R.formatCoord(h.start)}-${R.formatCoord(h.end)} (${h.end - h.start} bp)</span></div>
        <div class="tooltip-kv"><span class="tooltip-k">Log2-odds score</span><span>${scoreStr}</span></div>
        <div class="tooltip-kv"><span class="tooltip-k">p-value</span><span>${escapeHtml(pStr)}</span></div>
        ${shown.seq ? `<div class="tooltip-kv"><span class="tooltip-k">${shown.label}</span><span style="color:#38bdf8;font-weight:700;">${escapeHtml(shown.seq)}</span></div>` : ""}
        <div style="color:#c084fc;font-size:10px;margin-top:3px;">Alt+Click to knock out / mutate</div>`;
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

  /* Live Search (Gene + Locus Autocomplete) */
  function clearSearchTimer() {
    if (searchTimer) {
      clearTimeout(searchTimer);
      searchTimer = null;
    }
  }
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
    document.getElementById("act-add-moodspy")?.addEventListener("click", () => {
      el.addPopover?.classList.add("hidden");
      openMoodspyModal?.();
    });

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
    document.getElementById("act-region-moodspy")?.addEventListener("click", () => {
      el.regionPopover?.classList.add("hidden");
      openMoodspyModal?.({ region: state.region });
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
      handleEditTargetChange(ev.target.value || "");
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
        performance.now() - getRegionMenuShownAt() > 350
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
        if (el.moodspyModal && !el.moodspyModal.classList.contains("hidden")) {
          closeMoodspyModal?.();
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

  /* Bootstrap */
  async function init() {
    applyTheme(state.theme);
    bindEvents();
    bindDbModalEvents();
    if (typeof bindMoodspyModalEvents === "function") bindMoodspyModalEvents();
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
