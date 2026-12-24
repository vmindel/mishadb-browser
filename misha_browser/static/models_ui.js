(function () {
  "use strict";

  function create(ctx) {
    const { state, el } = ctx;

    let lastTargetEditId = "";
    let perturbDraftName = "";
    let perturbDraftAnchor = "center";

    function renderModelsSidebar() {
      ctx.syncModelIndexes();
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
        <span class="ml-pill ${devCls}" title="Default torch device">${ctx.escapeHtml(dev)}</span>
        <span class="ml-pill" title="Installed pymisha version">pm ${ctx.escapeHtml(ml.pymisha_version || "?")}</span>
        ${ml.has_pymisha_nn ? `<span class="ml-pill cuda" title="pymisha_nn detected">pmnn ${ctx.escapeHtml(ml.pymisha_nn_version || "")}</span>` : `<span class="ml-pill" title="pymisha_nn / torch not installed in this Python env">no torch/pmnn</span>`}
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
              const res = await ctx.apiJson("/api/models/settings", {
                method: "POST",
                headers: { "Content-Type": "application/json" },
                body: JSON.stringify({ max_model_windows: val }),
              });
              state.meta.ml = res.ml;
              state.meta.models = res.models;
              renderModelsSidebar();
              ctx.scheduleFetch(0);
              ctx.setStatus(`Set ML window limit to ${val} windows`);
            } catch (err) {
              ctx.setStatus(`Error: ${err.message}`);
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
                ${shared.map((h) => `<option value="${ctx.escapeHtml(h)}">${ctx.escapeHtml(h)}</option>`).join("")}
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
                    const res = await ctx.apiJson(`/api/models/${encodeURIComponent(m.alias)}/vtracks`, {
                      method: "POST",
                      headers: { "Content-Type": "application/json" },
                      body: JSON.stringify({ head, func: "avg" }),
                    });
                    state.meta.models = res.models;
                    state.meta.model_vtracks = res.model_vtracks;
                    ctx.syncModelIndexes();
                    if (res.created?.[0]?.name) vtNames.push(res.created[0].name);
                  } catch (err) {
                    ctx.setStatus(`Error registering ${m.alias}:${head}: ${err.message}`);
                  }
                }
                if (vtNames.length > 0) {
                  ctx.addHeatmapTrack(vtNames, { label: `${head} (${vtNames.length} models)`, scaleMode: "p98" });
                  renderModelsSidebar();
                  ctx.setStatus(`Added ${vtNames.length}-model heatmap for ${head}`);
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
                  await ctx.addModelTrack(m.alias, head, { scaleMode: "group:A", deferFetch: true });
                }
                ctx.scheduleFetch(0);
                ctx.setStatus(`Added ${models.length} group-autoscaled tracks for ${head}`);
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
          const strides = ctx.buildStrideChoices(m.out_span || 1000, m.bin_size || 1);
          if (!strides.includes(m.stride)) strides.push(m.stride);
          strides.sort((a, b) => b - a);
          const isAg = m.adapter === "alphagenome";

          let extraCtrl = "";
          if (m.adapter === "cuthead" && Array.isArray(m.cond_names) && m.cond_names.length > 1) {
            extraCtrl = `<select class="mini-select" data-mact="cond" title="Model condition">
            ${m.cond_names.map((cn, ci) => `<option value="${ci}" ${ci === m.cond ? "selected" : ""}>${ctx.escapeHtml(cn)}</option>`).join("")}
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
            <span class="ml-model-alias" title="${ctx.escapeHtml(m.path || m.alias)}">${ctx.escapeHtml(m.alias)}</span>
            <span class="ml-pill">${ctx.escapeHtml(isAg ? `ag·${m.organism || "?"}` : m.adapter)}</span>
            <span class="ml-pill ${devCls}">${ctx.escapeHtml(m.device || "cpu")}</span>
            <button type="button" class="tiny-btn close" data-mact="unload" title="Unload model">&times;</button>
          </div>
          <div class="ml-model-meta">
            ${geomLbl} \u2022 max ${spanLbl} \u2022 <span id="ml_stats_${ctx.escapeHtml(m.alias)}">${ctx.formatModelStatsText(m)}</span>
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
              const res = await ctx.apiJson(`/api/models/${encodeURIComponent(m.alias)}`, { method: "DELETE" });
              state.meta.models = res.models;
              state.meta.model_vtracks = res.model_vtracks;
              ctx.syncModelIndexes();
              const { mutated } = ctx.pruneTracksReferencingVtracks(
                removedVtNames,
                (t) => (t.kind === "model" || t.kind === "model_2d" || t.kind === "model_hic") && t.modelAlias === m.alias
              );
              renderModelsSidebar();
              if (mutated) {
                ctx.renderTrackList();
                ctx.scheduleFetch(0);
                ctx.scheduleAutoSave();
              }
              ctx.setStatus(`Unloaded model "${m.alias}"`);
            } catch (err) {
              ctx.setStatus(`Unload error: ${err.message}`);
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
                const { mutated } = ctx.pruneTracksReferencingVtracks(
                  prevVts,
                  (t) => (t.kind === "model" || t.kind === "model_hic") && t.modelAlias === m.alias
                );
                if (mutated) {
                  ctx.renderTrackList();
                  ctx.scheduleFetch(0);
                  ctx.scheduleAutoSave();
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
              await ctx.addModelTrack(m.alias, h, { deferFetch: true });
            }
            ctx.scheduleFetch(0);
            ctx.setStatus(`Added ${recHeads.length} starter head(s) for ${m.alias}`);
          });
          card.querySelector('[data-mact="hm"]').addEventListener("click", async () => {
            const recHeads = (m.recommended_heads || []).filter((hn) => {
              const hm = (m.heads || []).find((x) => x.name === hn);
              return hm && !hm.scalar;
            });
            const pick = recHeads.length ? recHeads : (m.heads || []).filter((h) => !h.disabled_reason).slice(0, 8).map((h) => h.name);
            if (!pick.length) return;
            try {
              const res = await ctx.apiJson(`/api/models/${encodeURIComponent(m.alias)}/vtracks`, {
                method: "POST",
                headers: { "Content-Type": "application/json" },
                body: JSON.stringify({ heads: pick, func: "avg" }),
              });
              state.meta.models = res.models;
              state.meta.model_vtracks = res.model_vtracks;
              ctx.syncModelIndexes();
              const vtNames = (res.created || []).map((x) => x.name);
              if (vtNames.length) {
                ctx.addHeatmapTrack(vtNames, { label: `${m.alias} heads (${vtNames.length})`, scaleMode: "row" });
                renderModelsSidebar();
              }
            } catch (err) {
              ctx.setStatus(`Heatmap error: ${err.message}`);
            }
          });
          const hicBtn = card.querySelector('[data-mact="hic"]');
          if (hicBtn) {
            hicBtn.addEventListener("click", () => {
              const defHic = m.hic_heads?.[1]?.name || m.hic_heads?.[0]?.name || "contact_maps:mean";
              ctx.addModelHicTrack(m.alias, defHic);
              ctx.setStatus(`Added predicted Hi-C contact map (${defHic}) for ${m.alias}`);
            });
          }
          const vp2dBtn = card.querySelector('[data-mact="vplot2d"]');
          if (vp2dBtn) {
            vp2dBtn.addEventListener("click", () => {
              ctx.addModel2dTrack(m.alias, { feature: "cuts" });
              ctx.setStatus(`Added predicted 2D V-plot for ${m.alias}`);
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
                    <span class="ml-head-name">${ctx.escapeHtml(displayLbl)}</span>
                    <span class="ml-pill" title="2048 bp 2D contact map">2D</span>
                    <button type="button" class="tiny-btn" data-hact="plot-hic" title="Plot 2D Hi-C contact map">+</button>
                    <button type="button" class="tiny-btn" data-hact="ko-hic" title="Perturb / Δ Hi-C on this contact map" style="font-size:9.5px;">KO</button>`;
                    row.querySelector('[data-hact="plot-hic"]').addEventListener("click", () => ctx.addModelHicTrack(m.alias, h.name));
                    row.querySelector('[data-hact="ko-hic"]').addEventListener("click", () =>
                      openModelModal("perturb", { modelAlias: m.alias, plotHic: true, hicHead: h.name })
                    );
                  } else {
                    row.innerHTML = `
                    <span class="ml-head-name">${ctx.escapeHtml(displayLbl)}</span>
                    ${h.native_resolution === 128 ? '<span class="ml-pill" title="128 bp native resolution">128b</span>' : ""}
                    ${h.vtrack ? '<span class="ml-pill cuda" title="Registered vtrack: ' + ctx.escapeHtml(h.vtrack) + '">vt</span>' : ""}
                    ${h.disabled_reason ? "" : '<button type="button" class="tiny-btn" data-hact="plot" title="Plot track">+</button><button type="button" class="tiny-btn" data-hact="ko" title="Perturb / KO on this track" style="font-size:9.5px;">KO</button>'}`;
                    const pBtn = row.querySelector('[data-hact="plot"]');
                    if (pBtn) pBtn.addEventListener("click", () => ctx.addModelTrack(m.alias, h.name));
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
                  <span class="ml-head-name">${ctx.escapeHtml(h.name)}</span>
                  ${h.dna_only ? '<span class="ml-pill fast" title="DNA-only fast path (skips backbone)">\u26a1</span>' : ""}
                  ${h.scalar ? '<span class="ml-pill" title="Scalar per-window head">1/w</span>' : ""}
                  ${h.vtrack ? '<span class="ml-pill cuda" title="Registered vtrack: ' + ctx.escapeHtml(h.vtrack) + '">vt</span>' : ""}
                  ${h.disabled_reason ? "" : '<button type="button" class="tiny-btn" data-hact="plot" title="Plot head">+</button><button type="button" class="tiny-btn" data-hact="ko" title="Perturb / KO on this head" style="font-size:9.5px;">KO</button>'}`;
                  const pBtn = row.querySelector('[data-hact="plot"]');
                  if (pBtn) pBtn.addEventListener("click", () => ctx.addModelTrack(m.alias, h.name));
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
                const sCoord = ctx.formatEditOpCoord(siteOp);
                const sPreview = ctx.formatEditOpPreview(siteOp);
                return `
                <div class="ml-edit-site-row">
                  <div class="ml-edit-site-head">
                    ${ops.length > 1 ? `<span class="ml-edit-site-idx">#${idx + 1}</span>` : ""}
                    <span class="ml-pill edit-op">${ctx.escapeHtml(siteOp.op || "edit")}</span>
                    <span class="ml-edit-site-coord" title="${ctx.escapeHtml(sCoord)}">${ctx.escapeHtml(sCoord)}</span>
                    <button type="button" class="tiny-btn" data-eact="site-jump" data-site-idx="${idx}" title="Jump to ${ctx.escapeHtml(sCoord)}">\u2316</button>
                    ${ops.length > 1 ? `<button type="button" class="tiny-btn close" data-eact="site-del" data-site-idx="${idx}" title="Remove site #${idx + 1} from edit set">&times;</button>` : ""}
                  </div>
                  <div class="ml-edit-seq" title="${ctx.escapeHtml(sPreview)}">${ctx.escapeHtml(sPreview)}</div>
                </div>`;
              })
              .join("");
            card.innerHTML = `
            <div class="ml-model-head">
              <span class="ml-pill edit">${ctx.escapeHtml(cardPill)}</span>
              ${ops.length > 1 ? `<span class="ml-pill edit-count">${ops.length} sites</span>` : ""}
              <span class="ml-model-alias" title="${ctx.escapeHtml(ed.name)}">${ctx.escapeHtml(ed.name)}</span>
              <button type="button" class="tiny-btn" data-eact="add-site" style="width:auto;padding:0 4px;font-size:9.5px;" title="Append another motif KO / edit site to ${ctx.escapeHtml(ed.name)}">+ Site</button>
              ${first1dModel && head1d ? `<button type="button" class="tiny-btn" data-eact="vplot1d" style="width:auto;padding:0 4px;font-size:9.5px;" title="Plot WT + Edited + Delta 1D (${ctx.escapeHtml(head1d)}) for ${ctx.escapeHtml(first1dModel.alias)}">\u03941D</button>` : ""}
              ${firstHicModel ? `<button type="button" class="tiny-btn" data-eact="hic2d" style="width:auto;padding:0 4px;font-size:9.5px;" title="Plot WT + inverted Delta Hi-C contact map for ${ctx.escapeHtml(firstHicModel.alias)}">\u0394Hi-C</button>` : ""}
              ${first2dModel ? `<button type="button" class="tiny-btn" data-eact="vplot2d" style="width:auto;padding:0 4px;font-size:9.5px;" title="Plot predicted Edited + signed Delta 2D V-plot for ${ctx.escapeHtml(first2dModel.alias)}">\u03942D</button>` : ""}
              <button type="button" class="tiny-btn close" data-eact="del" title="Delete edit & its tracks">&times;</button>
            </div>
            <div class="ml-model-meta">anchor=${ctx.escapeHtml(String(ed.anchor ?? "none"))}</div>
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
                  const wtRes = await ctx.apiJson(`/api/models/${encodeURIComponent(alias)}/vtracks`, {
                    method: "POST",
                    headers: { "Content-Type": "application/json" },
                    body: JSON.stringify({ head: head1d, func: "avg" }),
                  });
                  const koRes = await ctx.apiJson(`/api/models/${encodeURIComponent(alias)}/vtracks`, {
                    method: "POST",
                    headers: { "Content-Type": "application/json" },
                    body: JSON.stringify({ head: head1d, func: "avg", edit_id: ed.id }),
                  });
                  state.meta.models = koRes.models;
                  state.meta.model_vtracks = koRes.model_vtracks;
                  ctx.syncModelIndexes();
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
                    await ctx.addModelTrack(alias, head1d, {
                      vtrackName: wtVt,
                      skipRegister: true,
                      scaleMode: pairGroup,
                      color: "#38bdf8",
                      deferFetch: true,
                    });
                    addedAny = true;
                  }
                  if (!existingKo) {
                    await ctx.addModelTrack(alias, head1d, {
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
                    ctx.addExpressionTrack({
                      label: `\u0394 ${alias}:${head1d} (${ed.name} - WT)`,
                      expr: deltaExpr,
                      style: "bar",
                      color: "#22c55e",
                      deferFetch: true,
                    });
                    addedAny = true;
                  }
                  if (addedAny || updatedScale) {
                    ctx.renderTrackList();
                    ctx.scheduleFetch(0);
                  }
                  renderModelsSidebar();
                  ctx.setStatus(
                    addedAny || updatedScale
                      ? `Added WT + Edited + \u0394 1D (${head1d}) for ${alias} [${ed.name}]`
                      : `WT + Edited + \u0394 1D (${head1d}) already plotted for ${alias} [${ed.name}]`
                  );
                } catch (err) {
                  ctx.setStatus(`1D KO plot error: ${err.message}`);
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
                  ctx.addModelHicTrack(aliasHic, targetHead, { orientation: "upright", deferFetch: true });
                  added += 1;
                }
                if (!hasDiff) {
                  ctx.addModelHicTrack(aliasHic, targetHead, {
                    editId: ed.id,
                    diffMode: true,
                    orientation: "inverted",
                    deferFetch: true,
                  });
                  added += 1;
                }
                if (added > 0) {
                  ctx.scheduleFetch(0);
                  ctx.setStatus(`Added WT + inverted \u0394 Hi-C (${targetHead}) for ${aliasHic} [${ed.name}]`);
                } else {
                  ctx.setStatus(`WT + \u0394 Hi-C (${targetHead}) already plotted for ${aliasHic} [${ed.name}]`);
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
                  ctx.addModel2dTrack(alias2d, { deferFetch: true });
                  added += 1;
                }
                if (!hasEdit2d) {
                  ctx.addModel2dTrack(alias2d, { editId: ed.id, diffMode: false, deferFetch: true });
                  added += 1;
                }
                if (!hasDiff2d) {
                  ctx.addModel2dTrack(alias2d, { editId: ed.id, diffMode: true, deferFetch: true });
                  added += 1;
                }
                if (added > 0) {
                  ctx.scheduleFetch(0);
                  ctx.setStatus(`Added WT/Edited/\u0394 2D V-plot(s) for ${alias2d} [${ed.name}]`);
                } else {
                  ctx.setStatus(`WT + Edited + \u0394 2D V-plots already plotted for ${alias2d} [${ed.name}]`);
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
                ctx.navigateTo(siteOp.chrom, Math.max(0, siteOp.start - pad), sEnd + pad);
              });
            });
            card.querySelectorAll('[data-eact="site-del"]').forEach((btn) => {
              btn.addEventListener("click", async () => {
                if (btn.disabled) return;
                const idx = parseInt(btn.dataset.siteIdx, 10);
                const remainingOps = ops.filter((_, i) => i !== idx).map(ctx.toEditPayloadOp);
                if (remainingOps.length === 0) return;
                btn.disabled = true;
                try {
                  const res = await ctx.apiJson("/api/edits", {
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
                  ctx.syncModelIndexes();
                  renderModelsSidebar();
                  ctx.scheduleFetch(0);
                  ctx.redrawAll();
                  ctx.scheduleAutoSave();
                  ctx.setStatus(`Removed site #${idx + 1} from "${ed.name}" (${remainingOps.length} remaining)`);
                } catch (err) {
                  ctx.setStatus(`Error removing site: ${err.message}`);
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
                const res = await ctx.apiJson(`/api/edits/${encodeURIComponent(ed.id)}`, { method: "DELETE" });
                state.meta.seq_edits = res.seq_edits;
                state.meta.models = res.models;
                state.meta.model_vtracks = res.model_vtracks;
                ctx.syncModelIndexes();
                const { mutated } = ctx.pruneTracksReferencingVtracks(
                  removedVtNames,
                  (t) => (t.kind === "model" || t.kind === "model_2d" || t.kind === "model_hic") && t.editId === ed.id
                );
                renderModelsSidebar();
                ctx.markUserEdited();
                if (mutated) {
                  ctx.renderTrackList();
                  ctx.scheduleFetch(0);
                }
                ctx.scheduleAutoSave();
                ctx.redrawAll();
                ctx.setStatus(`Deleted edit "${ed.name}"`);
              } catch (err) {
                ctx.setStatus(`Error: ${err.message}`);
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
        const res = await ctx.apiJson(`/api/models/${encodeURIComponent(alias)}`, {
          method: "PATCH",
          headers: { "Content-Type": "application/json" },
          body: JSON.stringify(body),
        });
        state.meta.models = res.models;
        state.meta.model_vtracks = res.model_vtracks;
        ctx.syncModelIndexes();
        renderModelsSidebar();
        ctx.scheduleFetch(0);
        ctx.setStatus(`Updated settings for model "${alias}"`);
        return true;
      } catch (err) {
        ctx.setStatus(`Model update error: ${err.message}`);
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
              .map((hh) => `<option value="${ctx.escapeHtml(hh.name)}">${ctx.escapeHtml(hh.label)}</option>`)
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
            const sCoord = ctx.formatEditOpCoord(siteOp);
            const sPreview = ctx.formatEditOpPreview(siteOp);
            return `
            <div class="ed-existing-row">
              <span class="ml-edit-site-idx">#${idx + 1}</span>
              <span class="ml-pill edit-op">${ctx.escapeHtml(siteOp.op || "edit")}</span>
              <span class="ed-existing-coord" title="${ctx.escapeHtml(sCoord)}">${ctx.escapeHtml(sCoord)}</span>
              <span class="ed-existing-seq" title="${ctx.escapeHtml(sPreview)}">${ctx.escapeHtml(sPreview)}</span>
            </div>`;
          })
          .join("");
        const hint = editHasViewportTracks(ed.id)
          ? `<div class="ed-existing-hint">Existing WT / Edited / \u0394 tracks will re-predict in place.</div>`
          : "";
        preview.innerHTML = `<div class="ed-existing-hdr">Existing sites in ${ctx.escapeHtml(ed.name)} (${ops.length})</div>${rows}${hint}`;
        preview.classList.remove("hidden");
      }
    }

    function handleEditTargetChange(newId) {
      const targetId = newId || "";
      const nEl = document.getElementById("ed-name");
      const anchorEl = document.getElementById("ed-anchor");
      if (targetId) {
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
      lastTargetEditId = targetId;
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

    return {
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
    };
  }

  const api = { create };
  if (typeof window !== "undefined") window.MishaModelsUi = api;
  if (typeof module !== "undefined" && module.exports) module.exports = api;
})();
