/* Region selector: genomic sub-region math, parsing, UI sync, and region-scoped queries */

(function () {
  "use strict";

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

  // Run a code builder as if the selected region were the viewport. `signalData` is the server's answer
  // for the region (it carries the bin sizes the browser would use there); view-wide data that does not
  // apply to the region is set aside while the builder runs.
  function buildCodeForRegion(build, region, signalData, state) {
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
  function modelTrackRegionBin(t, span, widthPx, state) {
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

  function create(ctx) {
    const {
      el,
      R,
      VIEW_CLIENT_ID,
      getCanvasWidth,
      closeTopMenus,
      closeTrackPopover,
      redrawAll,
      setStatus,
      navigateTo,
      isTrackInCollapsedGroup,
      isModelSignalTrack,
      buildSignalTrackReq,
      apiJson,
      copyTextToClipboard,
    } = ctx;

    let regionMenuShownAt = 0;
    let regionQuerySeq = 0;

    // What the canvases draw: a drag in progress, else the selected region where it crosses the view.
    function currentSelectionPx() {
      const state = ctx.state;
      return state.selection || regionToPixels(state.region, state.chrom, state.start, state.end, getCanvasWidth());
    }

    function syncRegionUi() {
      const state = ctx.state;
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

    // Open the region menu beside `anchor` ({ x, y } in viewport pixels), or under the Region button.
    function showRegionMenu(anchor = null) {
      const state = ctx.state;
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
      const state = ctx.state;
      state.region = region ? { chrom: region.chrom, start: region.start, end: region.end } : null;
      state.regionArmed = false;
      syncRegionUi();
      redrawAll();
      if (state.region && openMenu) showRegionMenu(anchor);
    }

    // Arm or disarm "the next drag on the tracks selects a region".
    function armRegionSelect(on) {
      const state = ctx.state;
      state.regionArmed = !!on;
      if (on) {
        closeTopMenus();
        setStatus("Drag across the ruler or any track to select a region (Esc cancels)");
      }
      syncRegionUi();
    }

    function zoomToRegion() {
      const state = ctx.state;
      const r = state.region;
      if (!r) return;
      setRegion(null);
      navigateTo(r.chrom, r.start, r.end, { pushHistory: true, immediate: true });
    }

    // The region's 1D signals as a zoom to it would fetch them, without touching the view. Only the bin
    // sizes matter to the code builders, so tracks that would run a model are worked out here instead.
    async function fetchRegionSignals(region) {
      const state = ctx.state;
      const tracks = state.tracks.filter(
        (t) => !isTrackInCollapsedGroup(t) && ["track", "expr", "heatmap", "model", "pwm"].includes(t.kind)
      );
      const widthPx = getCanvasWidth();
      const span = Math.max(10, region.end - region.start); // the server's minimum window
      const out = {};
      for (const t of tracks.filter(isModelSignalTrack)) {
        const prev = state.data.signals?.[t.id];
        const stub = { id: t.id, effective_binsize: modelTrackRegionBin(t, span, widthPx, state) };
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
      const state = ctx.state;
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
        code = buildCodeForRegion(build, region, signalData, state);
      } catch (err) {
        console.error(err);
        setStatus(`Could not build the code: ${err.message}`);
        return;
      }
      const note = signalData ? "" : " (bin sizes are the tracks' configured ones: the server query failed)";
      await copyTextToClipboard(code, `Copied ${what} for ${formatRegion(region)}${note}`);
    }

    return {
      regionFromPixels,
      regionToPixels,
      parseRegionText,
      formatRegion,
      modelTrackRegionBin: (t, span, widthPx) => modelTrackRegionBin(t, span, widthPx, ctx.state),
      buildCodeForRegion: (build, region, signalData) => buildCodeForRegion(build, region, signalData, ctx.state),
      currentSelectionPx,
      syncRegionUi,
      showRegionMenu,
      getRegionMenuShownAt: () => regionMenuShownAt,
      setRegion,
      armRegionSelect,
      zoomToRegion,
      fetchRegionSignals,
      copyRegionCode,
    };
  }

  const api = {
    regionFromPixels,
    regionToPixels,
    parseRegionText,
    formatRegion,
    modelTrackRegionBin,
    buildCodeForRegion,
    create,
  };
  if (typeof window !== "undefined") window.MishaRegion = api;
  if (typeof module !== "undefined" && module.exports) module.exports = api;
})();
