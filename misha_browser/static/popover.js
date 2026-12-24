/* Track settings popover for Misha Genome Browser */

(function () {
  "use strict";

  function create(ctx) {
    const { state, el, R } = ctx;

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
            <span>${ctx.escapeHtml(t.label)}</span>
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
                          `<option value="${ctx.escapeHtml(h.name)}" ${h.name === t.head ? "selected" : ""}>${ctx.escapeHtml(h.label)}</option>`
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
              <input id="pop-hic-topk" type="number" min="10" max="500" step="10" value="${ctx.safeNum(t.arcTopK, 80)}" />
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
              <input id="pop-hic-contrast" type="number" min="0.25" max="4" step="0.25" value="${ctx.safeNum(t.contrast, 1.0)}" />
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
              <input id="pop-ymin" type="number" step="any" value="${ctx.safeNum(t.yMin, 0)}" />
            </div>
            <div class="popover-field">
              <label>Max</label>
              <input id="pop-ymax" type="number" step="any" value="${ctx.safeNum(t.yMax, 5)}" />
            </div>
          </div>
          <div class="popover-field" style="margin-bottom:8px;">
            <label>Track Group</label>
            <select id="pop-group">
              <option value="" ${!t.groupId ? "selected" : ""}>None (ungrouped)</option>
              ${Object.values(state.trackGroups || {})
                .map(
                  (g) =>
                    `<option value="${ctx.escapeHtml(g.id)}" ${t.groupId === g.id ? "selected" : ""}>${ctx.escapeHtml(g.label)}</option>`
                )
                .join("")}
              <option value="__new__">+ New group…</option>
            </select>
          </div>
          ${
            !isModelHic
              ? `<label class="check-row"><input id="pop-hic-oe" type="checkbox" ${t.norm === "oe" ? "checked" : ""}/> <span>Distance-normalized Observed / Expected (log2 O/E)</span></label>`
              : `<div style="margin-top:6px;padding-top:6px;border-top:1px solid var(--border-subtle);">
                  <button id="pop-hic-perturb" class="btn btn-accent btn-sm" style="width:100%" type="button">+ Perturb / Compare \u0394 Hi-C on ${ctx.escapeHtml(t.modelAlias)}</button>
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
            ctx.markUserEdited();
            ctx.renderTrackList();
            ctx.scheduleFetch(0);
          });
        }
        pop.querySelector("#pop-hic-display").addEventListener("change", (e) => {
          t.displayMode = e.target.value;
          pop.querySelector("#pop-hic-arc-opts")?.classList.toggle("hidden", t.displayMode === "triangle");
          ctx.markUserEdited();
          ctx.renderTrackList();
          ctx.redrawAll();
        });
        pop.querySelector("#pop-hic-topk").addEventListener("change", (e) => {
          const v = parseInt(e.target.value, 10);
          t.arcTopK = Math.max(10, Math.min(500, Number.isFinite(v) ? v : 80));
          e.target.value = String(t.arcTopK);
          ctx.markUserEdited();
          ctx.redrawAll();
          ctx.scheduleAutoSave();
        });
        pop.querySelector("#pop-hic-arcrank").addEventListener("change", (e) => {
          t.arcRank = e.target.value;
          ctx.markUserEdited();
          ctx.redrawAll();
          ctx.scheduleAutoSave();
        });
        pop.querySelector("#pop-hic-cmap").addEventListener("change", (e) => {
          t.colormap = e.target.value;
          ctx.markUserEdited();
          ctx.renderTrackList();
          ctx.redrawAll();
        });
        pop.querySelector("#pop-hic-ori").addEventListener("change", (e) => {
          t.orientation = e.target.value;
          ctx.markUserEdited();
          ctx.renderTrackList();
          ctx.redrawAll();
        });
        pop.querySelector("#pop-hic-md").addEventListener("change", (e) => {
          const v = e.target.value;
          t.maxDist = v === "auto" || v === "full" ? v : parseInt(v, 10);
          ctx.markUserEdited();
          ctx.redrawAll();
          ctx.scheduleAutoSave();
          if (!isModelHic) ctx.scheduleFetch(0);
        });
        pop.querySelector("#pop-hic-contrast").addEventListener("change", (e) => {
          const v = parseFloat(e.target.value);
          t.contrast = Math.max(0.25, Math.min(4, Number.isFinite(v) ? v : 1.0));
          ctx.markUserEdited();
          ctx.redrawAll();
          ctx.scheduleAutoSave();
        });
        pop.querySelector("#pop-hic-scale").addEventListener("change", (e) => {
          t.scaleMode = e.target.value;
          pop.querySelector("#pop-fixed-row").classList.toggle("hidden", t.scaleMode !== "fixed");
          ctx.markUserEdited();
          ctx.redrawAll();
          ctx.scheduleAutoSave();
        });
        pop.querySelector("#pop-hic-xform").addEventListener("change", (e) => {
          t.transform = e.target.value;
          ctx.markUserEdited();
          ctx.redrawAll();
          ctx.scheduleAutoSave();
        });
        pop.querySelector("#pop-ymin").addEventListener("change", (e) => {
          t.yMin = parseFloat(e.target.value);
          ctx.markUserEdited();
          ctx.redrawAll();
          ctx.scheduleAutoSave();
        });
        pop.querySelector("#pop-ymax").addEventListener("change", (e) => {
          t.yMax = parseFloat(e.target.value);
          ctx.markUserEdited();
          ctx.redrawAll();
          ctx.scheduleAutoSave();
        });
        pop.querySelector("#pop-group")?.addEventListener("change", (e) => {
          const v = e.target.value;
          if (v === "__new__") {
            const name = prompt("New Track Group name:", t.label || "Hi-C Group");
            if (!name || !name.trim()) {
              e.target.value = t.groupId || "";
              return;
            }
            const gid = ctx.genId("grp");
            state.trackGroups[gid] = {
              id: gid,
              label: name.trim(),
              color: ctx.safeColor(t.color || ctx.nextColor()),
              collapsed: false,
              sharedScale: false,
            };
            ctx.assignTrackToGroup(t.id, gid);
            closeTrackPopover();
            return;
          }
          ctx.assignTrackToGroup(t.id, v || null);
          closeTrackPopover();
        });
        const oeChk = pop.querySelector("#pop-hic-oe");
        if (oeChk) {
          oeChk.addEventListener("change", () => {
            t.norm = oeChk.checked ? "oe" : "none";
            if (t.norm === "oe" && (t.colormap === "fall" || t.colormap === "whiteRed")) t.colormap = "bwr";
            else if (t.norm !== "oe" && t.colormap === "bwr") t.colormap = "fall";
            ctx.markUserEdited();
            ctx.renderTrackList();
            ctx.scheduleFetch(0);
          });
        }
        pop.querySelector("#pop-hic-perturb")?.addEventListener("click", () => {
          closeTrackPopover();
          ctx.openModelModal("perturb", { modelAlias: t.modelAlias, plotHic: true, hicHead: t.head });
        });
        return;
      }

      if (t.kind === "fragments") {
        pop.innerHTML = `
          <div class="popover-title">
            <span>${ctx.escapeHtml(t.label)}</span>
            <button class="tiny-btn" id="pop-close">&times;</button>
          </div>
          <div class="popover-grid">
            <div class="popover-field">
              <label>Min Length (bp)</label>
              <input id="pop-fmin" type="number" min="1" max="2000" step="10" value="${ctx.safeNum(t.minLen, 20)}" />
            </div>
            <div class="popover-field">
              <label>Max Length (bp)</label>
              <input id="pop-fmax" type="number" min="10" max="5000" step="10" value="${ctx.safeNum(t.maxLen, 300)}" />
            </div>
          </div>
          <div class="popover-grid">
            <div class="popover-field">
              <label>Dot Size (px)</label>
              <input id="pop-fsize" type="number" min="1.2" max="5" step="0.2" value="${ctx.safeNum(t.dotSize, 2.2)}" />
            </div>
            <div class="popover-field">
              <label>Dot Opacity</label>
              <input id="pop-falpha" type="number" min="0.1" max="0.95" step="0.05" value="${ctx.safeNum(t.dotAlpha, 0.48)}" />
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
          ctx.markUserEdited();
          ctx.renderTrackList();
          ctx.scheduleFetch(0);
        };
        pop.querySelector("#pop-fmin").addEventListener("change", applyLenRange);
        pop.querySelector("#pop-fmax").addEventListener("change", applyLenRange);
        pop.querySelector("#pop-fsize").addEventListener("change", (e) => {
          const v = parseFloat(e.target.value);
          t.dotSize = Math.max(1.2, Math.min(5, Number.isFinite(v) ? v : 2.2));
          ctx.markUserEdited();
          ctx.redrawAll();
          ctx.scheduleAutoSave();
        });
        pop.querySelector("#pop-falpha").addEventListener("change", (e) => {
          const v = parseFloat(e.target.value);
          t.dotAlpha = Math.max(0.1, Math.min(0.95, Number.isFinite(v) ? v : 0.48));
          ctx.markUserEdited();
          ctx.redrawAll();
          ctx.scheduleAutoSave();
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
        const nMin = ctx.safeNum(m?.vplot_len_min, 40);
        const nMax = ctx.safeNum(m?.vplot_len_max, 296);
        pop.innerHTML = `
          <div class="popover-title">
            <span>${ctx.escapeHtml(t.label)}</span>
            <button class="tiny-btn" id="pop-close">&times;</button>
          </div>
          <div class="popover-grid">
            <div class="popover-field">
              <label>Min Length (bp)</label>
              <input id="pop-m2min" type="number" min="1" max="2000" step="4" value="${ctx.safeNum(t.minLen, 20)}" />
            </div>
            <div class="popover-field">
              <label>Max Length (bp)</label>
              <input id="pop-m2max" type="number" min="10" max="5000" step="4" value="${ctx.safeNum(t.maxLen, 300)}" />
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
              <input id="pop-m2contrast" type="number" min="0.25" max="4" step="0.25" value="${ctx.safeNum(t.contrast, 1.0)}" />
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
            <button id="pop-m2-perturb" class="btn btn-accent btn-sm" style="width:100%" type="button">+ Perturb / Compare 2D KO on ${ctx.escapeHtml(t.modelAlias)}</button>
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
          ctx.markUserEdited();
          ctx.renderTrackList();
          ctx.scheduleFetch(0);
        };
        pop.querySelector("#pop-m2min").addEventListener("change", applyM2Len);
        pop.querySelector("#pop-m2max").addEventListener("change", applyM2Len);
        pop.querySelector("#pop-m2scale").addEventListener("change", (e) => {
          t.scale = e.target.value;
          ctx.markUserEdited();
          ctx.scheduleFetch(0);
        });
        pop.querySelector("#pop-m2contrast").addEventListener("change", (e) => {
          const v = parseFloat(e.target.value);
          t.contrast = Math.max(0.25, Math.min(4, Number.isFinite(v) ? v : 1.0));
          ctx.markUserEdited();
          ctx.redrawAll();
          ctx.scheduleAutoSave();
        });
        pop.querySelector("#pop-m2bias").addEventListener("change", (e) => {
          t.biasFree = e.target.checked;
          ctx.markUserEdited();
          ctx.renderTrackList();
          ctx.scheduleFetch(0);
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
          ctx.openModelModal("perturb", { modelAlias: t.modelAlias, plot2d: true });
        });
        return;
      }

      if (t.kind === "heatmap") {
        pop.innerHTML = `
          <div class="popover-title">
            <span>${ctx.escapeHtml(t.label)}</span>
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
              <input id="pop-ymin" type="number" step="any" value="${ctx.safeNum(t.yMin, 0)}" />
            </div>
            <div class="popover-field">
              <label>Max</label>
              <input id="pop-ymax" type="number" step="any" value="${ctx.safeNum(t.yMax, 10)}" />
            </div>
          </div>
          <div class="popover-grid">
            <div class="popover-field">
              <label>sshift (bp)</label>
              <input id="pop-sshift" type="number" step="100" value="${ctx.safeNum(t.sshift, 0)}" />
            </div>
            <div class="popover-field">
              <label>eshift (bp)</label>
              <input id="pop-eshift" type="number" step="100" value="${ctx.safeNum(t.eshift, 0)}" />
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
          ctx.markUserEdited();
          ctx.renderTrackList();
          ctx.redrawAll();
        });
        pop.querySelector("#pop-hm-xform").addEventListener("change", (e) => {
          t.transform = e.target.value;
          ctx.markUserEdited();
          ctx.redrawAll();
          ctx.scheduleAutoSave();
        });
        pop.querySelector("#pop-hm-scale").addEventListener("change", (e) => {
          t.scaleMode = e.target.value;
          pop.querySelector("#pop-fixed-row").classList.toggle("hidden", t.scaleMode !== "fixed");
          ctx.markUserEdited();
          ctx.redrawAll();
          ctx.scheduleAutoSave();
        });
        pop.querySelector("#pop-ymin").addEventListener("change", (e) => {
          t.yMin = parseFloat(e.target.value);
          ctx.markUserEdited();
          ctx.redrawAll();
          ctx.scheduleAutoSave();
        });
        pop.querySelector("#pop-ymax").addEventListener("change", (e) => {
          t.yMax = parseFloat(e.target.value);
          ctx.markUserEdited();
          ctx.redrawAll();
          ctx.scheduleAutoSave();
        });
        pop.querySelector("#pop-hm-labels").addEventListener("change", (e) => {
          t.showLabels = e.target.checked;
          ctx.markUserEdited();
          ctx.redrawAll();
          ctx.scheduleAutoSave();
        });
        pop.querySelector("#pop-nan0").addEventListener("change", (e) => {
          t.nanAsZero = e.target.checked;
          ctx.markUserEdited();
          ctx.scheduleFetch(0);
        });
        const ss = pop.querySelector("#pop-sshift");
        const es = pop.querySelector("#pop-eshift");
        const onShift = () => {
          t.sshift = parseInt(ss.value, 10) || 0;
          t.eshift = parseInt(es.value, 10) || 0;
          ctx.scheduleFetch(0);
        };
        ss.addEventListener("change", onShift);
        es.addEventListener("change", onShift);
        pop.querySelector("#pop-hm-edit").addEventListener("click", () => {
          closeTrackPopover();
          ctx.openHeatmapModal(t.id);
        });
        return;
      }

      const fixedHlinesStr = (t.hlines || [])
        .filter((h) => h && h.y !== undefined && h.y !== null)
        .map((h) => String(h.y))
        .join(", ");

      pop.innerHTML = `
        <div class="popover-title">
          <span>${ctx.escapeHtml(t.label)}</span>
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
                  ? `<option value="group:${ctx.escapeHtml(t.groupId)}" ${t.scaleMode === `group:${t.groupId}` ? "selected" : ""}>Group Sync (${ctx.escapeHtml(state.trackGroups[t.groupId].label)})</option>`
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
                  `<option value="${ctx.escapeHtml(g.id)}" ${t.groupId === g.id ? "selected" : ""}>${ctx.escapeHtml(g.label)}</option>`
              )
              .join("")}
            <option value="__new__">+ New group…</option>
          </select>
        </div>
        <div id="pop-fixed-row" class="popover-grid ${t.scaleMode === "fixed" ? "" : "hidden"}">
          <div class="popover-field">
            <label>Y Min</label>
            <input id="pop-ymin" type="number" step="any" value="${ctx.safeNum(t.yMin, 0)}" />
          </div>
          <div class="popover-field">
            <label>Y Max</label>
            <input id="pop-ymax" type="number" step="any" value="${ctx.safeNum(t.yMax, 10)}" />
          </div>
        </div>
        ${
          t.kind === "track" || t.kind === "expr"
            ? `<div style="margin-bottom:8px;">
                <button id="pop-q99" class="btn btn-ghost btn-sm" style="width:100%" type="button">Set Fixed Y-Max = 99th %ile (${ctx.escapeHtml(state.chrom)})</button>
              </div>`
            : ""
        }
        <div class="popover-grid">
          <div class="popover-field">
            <label>Smooth (bins, 0=off)</label>
            <input id="pop-smooth" type="number" min="0" max="500" step="1" value="${ctx.safeNum(t.smoothWindow, 0)}" />
          </div>
          <div class="popover-field">
            <label>Ref line(s) y</label>
            <input id="pop-hlines" type="text" placeholder="e.g. 0.5 or 2, 6" value="${ctx.escapeHtml(fixedHlinesStr)}" />
          </div>
        </div>
        ${
          t.kind === "track" || t.kind === "model"
            ? `<div class="popover-grid">
                <div class="popover-field">
                  <label>sshift (bp)</label>
                  <input id="pop-sshift" type="number" step="100" value="${ctx.safeNum(t.sshift, 0)}" />
                </div>
                <div class="popover-field">
                  <label>eshift (bp)</label>
                  <input id="pop-eshift" type="number" step="100" value="${ctx.safeNum(t.eshift, 0)}" />
                </div>
              </div>`
            : t.kind === "expr"
            ? `<div class="popover-field" style="margin-bottom:8px;">
                <label>Formula (Python/NumPy)</label>
                <textarea id="pop-expr" rows="2" style="width:100%;font-family:var(--font-mono);font-size:11px;">${ctx.escapeHtml(t.expr || "")}</textarea>
              </div>`
            : `<div class="popover-grid">
                <div class="popover-field">
                  <label>Prior</label>
                  <input id="pop-prior" type="number" step="0.005" min="0.0001" max="0.4" value="${ctx.safeNum(t.prior, 0.01)}" />
                </div>
                <div class="popover-field">
                  <label>Count Thresh (%)</label>
                  <input id="pop-relthresh" type="number" step="1" min="50" max="100" value="${Math.round(ctx.safeNum(t.relThresh, 0.85) * 100)}" />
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
                ${t.vtrackName ? `<div style="font-family:var(--font-mono);font-size:10px;color:var(--text-dim);">vtrack: ${ctx.escapeHtml(t.vtrackName)}</div>` : ""}
                <button id="pop-model-perturb" class="btn btn-accent btn-sm" style="width:100%" type="button">+ Perturb / Compare KO on ${ctx.escapeHtml(t.modelAlias)}:${ctx.escapeHtml(t.head)}</button>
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
        ctx.markUserEdited();
        ctx.redrawAll();
        ctx.scheduleAutoSave();
      });
      pop.querySelector("#pop-scale").addEventListener("change", (e) => {
        t.scaleMode = e.target.value;
        pop.querySelector("#pop-fixed-row").classList.toggle("hidden", t.scaleMode !== "fixed");
        ctx.markUserEdited();
        ctx.renderTrackList();
        ctx.redrawAll();
      });
      const popGrpSel = pop.querySelector("#pop-group");
      if (popGrpSel) {
        popGrpSel.addEventListener("change", (e) => {
          const val = e.target.value;
          if (val === "__new__") {
            const name = prompt("New track group name:", t.label || "Group");
            if (name && name.trim()) {
              const gid = ctx.genId("grp");
              state.trackGroups[gid] = {
                id: gid,
                label: name.trim(),
                color: ctx.nextColor(),
                collapsed: false,
                sharedScale: false,
              };
              ctx.assignTrackToGroup(t.id, gid);
              closeTrackPopover();
            } else {
              popGrpSel.value = t.groupId || "";
            }
            return;
          }
          ctx.assignTrackToGroup(t.id, val || null);
          closeTrackPopover();
        });
      }
      pop.querySelector("#pop-ymin").addEventListener("change", (e) => {
        t.yMin = parseFloat(e.target.value);
        ctx.markUserEdited();
        ctx.redrawAll();
        ctx.scheduleAutoSave();
      });
      pop.querySelector("#pop-ymax").addEventListener("change", (e) => {
        t.yMax = parseFloat(e.target.value);
        ctx.markUserEdited();
        ctx.redrawAll();
        ctx.scheduleAutoSave();
      });
      pop.querySelector("#pop-smooth").addEventListener("change", (e) => {
        const v = parseInt(e.target.value, 10);
        t.smoothWindow = Math.max(0, Math.min(500, Number.isFinite(v) ? v : 0));
        ctx.markUserEdited();
        ctx.redrawAll();
        ctx.scheduleAutoSave();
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
        ctx.markUserEdited();
        ctx.redrawAll();
        ctx.scheduleAutoSave();
      });
      pop.querySelector("#pop-log").addEventListener("change", (e) => {
        t.logScale = e.target.checked;
        ctx.markUserEdited();
        ctx.redrawAll();
        ctx.scheduleAutoSave();
      });
      pop.querySelector("#pop-zscore").addEventListener("change", (e) => {
        t.zscore = e.target.checked;
        ctx.markUserEdited();
        ctx.redrawAll();
        ctx.scheduleAutoSave();
      });
      pop.querySelector("#pop-nan0").addEventListener("change", (e) => {
        t.nanAsZero = e.target.checked;
        ctx.markUserEdited();
        ctx.scheduleFetch(0);
      });

      const ss = pop.querySelector("#pop-sshift");
      const es = pop.querySelector("#pop-eshift");
      if (ss && es) {
        const onShift = () => {
          t.sshift = parseInt(ss.value, 10) || 0;
          t.eshift = parseInt(es.value, 10) || 0;
          ctx.scheduleFetch(0);
        };
        ss.addEventListener("change", onShift);
        es.addEventListener("change", onShift);
      }

      const deriveBtn = pop.querySelector("#pop-derive-vt");
      if (deriveBtn) {
        deriveBtn.addEventListener("click", () => {
          closeTrackPopover();
          ctx.openVTrackBuilder({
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
          ctx.openModelModal("perturb", { modelAlias: t.modelAlias, head: t.head });
        });
      }

      const exprBox = pop.querySelector("#pop-expr");
      if (exprBox) {
        exprBox.addEventListener("change", () => {
          const nextExpr = exprBox.value.trim();
          if (!nextExpr) {
            exprBox.value = t.expr || "";
            ctx.setStatus("Expression cannot be empty");
            return;
          }
          const prevExpr = t.expr;
          t.expr = nextExpr;
          if (!t.label || t.label === prevExpr) t.label = nextExpr;
          t.description = `Live expression: ${nextExpr}`;
          ctx.markUserEdited();
          ctx.renderTrackList();
          ctx.scheduleFetch(0);
        });
      }

      const priorInp = pop.querySelector("#pop-prior");
      const rtInp = pop.querySelector("#pop-relthresh");
      if (priorInp && rtInp) {
        priorInp.addEventListener("change", () => {
          const v = parseFloat(priorInp.value);
          if (v > 0 && v < 0.5) {
            t.prior = v;
            ctx.scheduleFetch(0);
          }
        });
        rtInp.addEventListener("change", () => {
          const v = parseFloat(rtInp.value);
          if (v >= 0 && v <= 100) {
            t.relThresh = v / 100;
            ctx.scheduleFetch(0);
          }
        });
      }

      const q99Btn = pop.querySelector("#pop-q99");
      if (q99Btn) q99Btn.addEventListener("click", async () => {
        const btn = q99Btn;
        btn.textContent = "Computing 99th %ile...";
        try {
          const expr = t.kind === "track" ? t.track : t.expr;
          const res = await ctx.apiJson("/api/quantile", {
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
            ctx.markUserEdited();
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
            ctx.renderTrackList();
            ctx.redrawAll();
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

    return { closeTrackPopover, openTrackPopover };
  }

  const api = { create };
  if (typeof window !== "undefined") window.MishaPopover = api;
  if (typeof module !== "undefined" && module.exports) module.exports = api;
})();
