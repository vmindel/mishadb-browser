(function () {
  "use strict";

  function create(ctx) {
    const { state, el, R } = ctx;

    let dbToastTimer = null;

    function showDbToast(msg, isError = false) {
      ctx.setStatus(msg);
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
          <div class="db-mounted-name" title="${ctx.escapeHtml(dsPath)}">${ctx.escapeHtml(base)}</div>
          <div class="db-mounted-path" title="${ctx.escapeHtml(dsPath)}">${ctx.escapeHtml(dsPath)}</div>
        </div>
        <button type="button" class="btn btn-ghost btn-sm db-unload-btn"${allowed ? "" : " disabled"}>Unload</button>
      `;
        item.querySelector(".db-unload-btn").addEventListener("click", async (ev) => {
          const btn = ev.currentTarget;
          setDbError("db-ds-error", "");
          btn.disabled = true;
          btn.textContent = "Unloading\u2026";
          try {
            const meta = await ctx.apiJson("/api/datasets/unload", {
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
      const defaultDir = caps.db_root || ctx.dbParentDir(state.meta?.db_path || "");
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
            <div class="db-discover-name" title="${ctx.escapeHtml(ds.path)}">${ctx.escapeHtml(ds.name)}</div>
            <div class="db-discover-sub" title="${ctx.escapeHtml(ds.path)}">${ctx.escapeHtml(ds.path)}</div>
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
              <div class="db-discover-name" title="${ctx.escapeHtml(db.path)}">${ctx.escapeHtml(db.name)}</div>
              <div class="db-discover-sub" title="${ctx.escapeHtml(db.path)}">${ctx.escapeHtml(db.path)}</div>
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
              <div class="db-discover-name" title="${ctx.escapeHtml(ds.path)}">${ctx.escapeHtml(ds.name)}</div>
              <div class="db-discover-sub" title="${ctx.escapeHtml(ds.path)}">${ctx.escapeHtml(ds.path)}</div>
            </div>
            <div class="db-discover-badges">${badges.join("")}</div>
          `;
            row.addEventListener("click", () => {
              const ta = document.getElementById("db-sw-datasets");
              const cur = ctx.parseDatasetListInput(ta.value);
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
      ctx.syncModelIndexes();
      if (Boolean(meta.has_cytoband) !== hadCytoband) {
        state.data.cytobands = null;
        ctx.fetchCytobands(state.chrom);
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
        if (state.activePopoverTrackId === tid) ctx.closeTrackPopover();
        ctx.dropTrackData(tid);
      }
      const activeTrackIds = new Set(state.tracks.map((t) => t.id));
      for (const sigId of Object.keys(state.data.signals)) {
        if (!activeTrackIds.has(sigId)) {
          delete state.data.signals[sigId];
        }
      }

      let note = "";
      if (mutated) {
        ctx.renderTrackList();
        ctx.scheduleAutoSave();
        const parts = [];
        if (removedIds.length > 0) {
          parts.push(`${removedIds.length} removed track${removedIds.length === 1 ? "" : "s"}`);
        }
        if (prunedHmRows > 0) {
          parts.push(`${prunedHmRows} heatmap row${prunedHmRows === 1 ? "" : "s"}`);
        }
        note = `cleared ${parts.join(", ")}`;
        ctx.setStatus(`Dataset updated — ${note}`);
      }

      ctx.renderSidebar();
      renderDbModal();
      ctx.scheduleFetch(0);
      return { removedCount: removedIds.length, prunedHmRows, note };
    }

    async function applyMetaAfterDbSwitch(meta) {
      // Pause auto-save and URL sync before clearing state so the previous DB's session/hash isn't preserved.
      state.dbSwitchGen += 1;
      state.sessionReady = false;
      state.suppressAutoSaveUntilEdit = false;
      state.isLoading = false;
      ctx.cancelPendingSaves();
      ctx.clearSearchTimer();
      if (state.searchAbortCtrl) state.searchAbortCtrl.abort();
      if (state.sidebarSearchTimer) {
        clearTimeout(state.sidebarSearchTimer);
        state.sidebarSearchTimer = null;
      }
      state.urlStateToken = "";
      try {
        history.replaceState(null, "", window.location.pathname + window.location.search);
      } catch (_) {}
      ctx.cancelViewportFetches();
      ctx.closeTrackPopover();
      ctx.closeModelModal();
      ctx.closeMoodspyModal?.();
      ctx.closeModal();
      ctx.hideTooltip();
      ctx.closeTopMenus();
      ctx.hideSearchDropdown();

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
      ctx.syncRegionUi();
      ctx.syncModelIndexes();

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
      ctx.setPeakQueue([], "No regions loaded");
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
        .map((c) => `<option value="${ctx.escapeHtml(c.chrom)}">${ctx.escapeHtml(c.chrom)} (${R.formatBp(c.size)})</option>`)
        .join("");

      ctx.loadBookmarks();

      let savedSession = null;
      try {
        const raw = localStorage.getItem(ctx.sessionStorageKey());
        if (raw) savedSession = JSON.parse(raw);
      } catch (_) {}
      const validSaved =
        savedSession && Array.isArray(savedSession.tracks) && savedSession.tracks.length > 0
          ? savedSession
          : null;

      const savedLocus = ctx.sessionLocusOrNull(validSaved?.locus);

      const fallbackChrom = meta.chromosomes?.[0] || { chrom: "chr1", size: 50000 };
      const initial =
        savedLocus ||
        meta.default_locus || {
          chrom: fallbackChrom.chrom,
          start: 0,
          end: Math.min(50000, fallbackChrom.size),
        };
      const clamped = ctx.clampRegion(initial.chrom, initial.start, initial.end);
      state.chrom = clamped.chrom;
      state.start = clamped.start;
      state.end = clamped.end;
      state.history = [{ ...clamped }];
      state.historyIdx = 0;

      if (validSaved) {
        await ctx.applySessionOrStarters(validSaved, { restoreLocus: false });
        ctx.fetchCytobands(state.chrom);
      } else {
        ctx.loadDefaultStarterTracks();
        state.sessionReady = true;
        ctx.renderSidebar();
        ctx.renderTrackList();
        ctx.syncTopbar();
        ctx.scheduleUrlStateSync();
        ctx.fetchCytobands(state.chrom);
        ctx.scheduleFetch(0);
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
          const res = await ctx.apiJson("/api/db/discover", {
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
          const res = await ctx.apiJson("/api/db/discover", {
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
          const meta = await ctx.apiJson("/api/datasets/load", {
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
        const datasets = ctx.parseDatasetListInput(document.getElementById("db-sw-datasets").value);
        setDbError("db-sw-error", "");
        if (!dbPathVal) {
          setDbError("db-sw-error", "Enter a root DB directory path.");
          return;
        }
        btn.disabled = true;
        btn.textContent = "Switching\u2026";
        try {
          const meta = await ctx.apiJson("/api/db/switch", {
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

    return {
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
    };
  }

  const api = { create };
  if (typeof window !== "undefined") window.MishaDbModal = api;
  if (typeof module !== "undefined" && module.exports) module.exports = api;
})();
