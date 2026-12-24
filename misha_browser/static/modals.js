/* Live expression, virtual track, heatmap, and track group modals for Misha Genome Browser */

(function () {
  "use strict";

  function create(ctx) {
    const { state, el } = ctx;

    const vtBuilder = {
      mode: "signal",
      nameTouched: false,
    };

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
      document.getElementById("vt-name").value = ctx.sanitizeIdent(base);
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
        div.innerHTML = `<span class="leaf-name" title="${ctx.escapeHtml(name)}">${ctx.escapeHtml(name)}</span>${pillText ? `<span class="type-pill ${pillCls}">${ctx.escapeHtml(pillText)}</span>` : ""}`;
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
      vtBuilder.mode = ctx.VT_MODES[mode] ? mode : "signal";
      const cfg = ctx.VT_MODES[vtBuilder.mode];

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
        .map((f) => `<option value="${f.val}">${ctx.escapeHtml(f.label)}</option>`)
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
      if (tab === "pssm") setTimeout(() => ctx.updatePssmLogoPreview(), 20);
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

    function renderHeatmapPicker() {
      const filterVal = document.getElementById("hm-filter").value || "";
      const allNames = getHeatmapCandidateNames();
      const matched = ctx.matchHeatmapFilter(allNames, filterVal);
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
        row.innerHTML = `<span class="leaf-name">${ctx.escapeHtml(name)}</span><span style="color:var(--accent);">+</span>`;
        row.addEventListener("click", () => {
          if (state.hmSelectedTracks.length >= ctx.MAX_HEATMAP_TRACKS) return;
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
          <span class="leaf-name">${idx + 1}. ${ctx.escapeHtml(name)}</span>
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
        ensureSelectOption(binSel, bsVal, ctx.formatBinShort(bsVal));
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
      const matched = ctx.matchHeatmapFilter(allNames, filterVal);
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
        row.innerHTML = `<span class="leaf-name">${ctx.escapeHtml(name)}</span><span style="color:var(--accent);">+</span>`;
        row.addEventListener("click", () => {
          if (state.grpSelectedTracks.length >= ctx.MAX_GROUP_TRACKS) return;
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
          <span class="leaf-name">${idx + 1}. ${ctx.escapeHtml(item.label || item.source || "")}</span>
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
        document.getElementById("grp-color").value = ctx.safeColor(grp.color);
        document.getElementById("grp-shared-scale").checked = !!grp.sharedScale;
        document.getElementById("grp-style").value = "auto";
        document.getElementById("grp-binsize").value = "auto";
        document.getElementById("grp-height").value = "80";
        document.getElementById("btn-save-grp").textContent = "Update Track Group";
      } else {
        state.grpSelectedTracks = [];
        document.getElementById("grp-label").value = "";
        document.getElementById("grp-color").value = ctx.PALETTE[state.colorIdx % ctx.PALETTE.length];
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
      ogT.label = tracks.length > ctx.SELECT_TRACK_CAP ? `DB Tracks (first ${ctx.SELECT_TRACK_CAP} of ${tracks.length.toLocaleString()})` : "DB Tracks";
      let added = 0;
      for (const t of tracks) {
        if (plottedSet.has(t.name)) continue;
        if (added >= ctx.SELECT_TRACK_CAP) break;
        const o = document.createElement("option");
        o.value = t.name;
        o.textContent = t.name;
        ogT.appendChild(o);
        added++;
      }
      if (tracks.length > ctx.SELECT_TRACK_CAP) {
        const note = document.createElement("option");
        note.disabled = true;
        note.textContent = `\u2026 ${(tracks.length - added).toLocaleString()} more (type track name directly)`;
        ogT.appendChild(note);
      }
      insertSel.appendChild(ogT);
    }

    return {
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
    };
  }

  const api = { create };
  if (typeof window !== "undefined") window.MishaModals = api;
  if (typeof module !== "undefined" && module.exports) module.exports = api;
})();
