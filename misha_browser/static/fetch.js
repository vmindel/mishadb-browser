/* Viewport and API fetch controller for Misha Genome Browser */

(function () {
  "use strict";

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

  function create(ctx) {
    const { state, el, VIEW_CLIENT_ID } = ctx;
    let VIEW_SEQ = 0;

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
        ctx.R.drawIdeogram(el.canvasIdeogram, state.data.cytobands, state.start, state.end, state.theme);
      } catch (err) {
        if (err.name === "AbortError" || err.name === "StaleError") return;
      }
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
          metaEl.textContent = ctx.formatModelStatsText(st);
        }
      }
    }

    function scheduleFetch(delayMs = 0) {
      ctx.scheduleAutoSave();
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
        ctx.updateTrackBadges();
        ctx.redrawAll();
        return;
      }
      for (const t of tracks) state[pendingKey][t.id] = true;
      ctx.updateTrackBadges();
      ctx.redrawAll();

      const run = async () => {
        const liveSet = new Set(state.tracks.map((t) => t.id));
        const liveTracks = tracks.filter((t) => liveSet.has(t.id));
        const liveIds = liveTracks.map((t) => t.id);
        if (liveTracks.length === 0) {
          state[pendingKey] = {};
          ctx.updateTrackBadges();
          ctx.redrawAll();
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
          ctx.setStatus(
            `${chrom}:${ctx.R.formatCoord(start)}-${ctx.R.formatCoord(end)} (${ctx.R.formatBp(end - start)}) \u2022 ${label} ${liveTracks.length} track${liveTracks.length === 1 ? "" : "s"} in ${ms} ms`
          );
          ctx.updateTrackBadges();
          ctx.redrawAll();
        } catch (err) {
          if (sig.aborted || err.name === "AbortError" || err.name === "StaleError") return;
          const stillAlive = new Set(state.tracks.map((t) => t.id));
          for (const id of liveIds) {
            delete state[pendingKey][id];
            if (stillAlive.has(id)) {
              state.data[dataKey][id] = { id, error: err.message };
            }
          }
          ctx.updateTrackBadges();
          ctx.redrawAll();
          ctx.setStatus(`${label} query error: ${err.message}`);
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
      const widthPx = ctx.getCanvasWidth();
      state.fetchedWidthPx = widthPx;

      const t0 = performance.now();
      state.isLoading = true;
      ctx.setStatus(`Querying ${chrom}:${ctx.R.formatCoord(start)}-${ctx.R.formatCoord(end)}...`);

      const visibleTracks = state.tracks.filter((t) => !ctx.isTrackInCollapsedGroup(t));
      const allSignalTracks = visibleTracks.filter(
        (t) => t.kind === "track" || t.kind === "expr" || t.kind === "pwm" || t.kind === "heatmap" || t.kind === "model"
      );
      const fastSignalTracks = allSignalTracks.filter((t) => !ctx.isModelSignalTrack(t));
      const modelSignalTracks = allSignalTracks.filter((t) => ctx.isModelSignalTrack(t));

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
              ctx.updateTrackBadges();
              ctx.redrawAll();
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
        ctx.setStatus(
          `${chrom}:${ctx.R.formatCoord(start)}-${ctx.R.formatCoord(end)} (${ctx.R.formatBp(span)}) \u2022 ${state.tracks.length} tracks \u2022 ${ms} ms${notice}`
        );
        ctx.updateTrackBadges();
        ctx.redrawAll();
      } catch (err) {
        if (sig.aborted || err.name === "AbortError" || err.name === "StaleError") return;
        state.isLoading = false;
        ctx.setStatus(`Error: ${err.message}`);
      }
    }

    // Data is binned for the canvas width it was fetched at: refetch once resizing settles,
    // if the width has moved far enough from that to matter.
    function scheduleResizeRefetch() {
      if (state.resizeTimer) clearTimeout(state.resizeTimer);
      state.resizeTimer = setTimeout(() => {
        state.resizeTimer = null;
        if (!state.sessionReady) return;
        if (Math.abs(ctx.getCanvasWidth() - state.fetchedWidthPx) >= 32) scheduleFetch(0);
      }, 250);
    }

    return {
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
    };
  }

  const api = {
    apiJson,
    buildSignalTrackReq,
    create,
  };
  if (typeof window !== "undefined") window.MishaFetch = api;
  if (typeof module !== "undefined" && module.exports) module.exports = api;
})();
