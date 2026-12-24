/* Sidebar tree, Hi-C, fragment store, PSSM, and virtual track lists for Misha Genome Browser */

(function () {
  "use strict";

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

  function create(ctx) {
    const { state, el, R } = ctx;

    function renderSidebar() {
      const filter = (el.sidebarSearch.value || "").trim().toLowerCase();
      const allTracks = state.meta.tracks || [];
      const isLargeDb = allTracks.length > 500;

      let tree;
      let totalMatched = allTracks.length;
      let truncatedFilter = false;

      if (!filter) {
        if (!state.fullTrackTree) {
          state.fullTrackTree = ctx.buildTrackTree(allTracks);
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
            if (matched.length < ctx.SIDEBAR_FILTER_CAP) {
              matched.push(t);
            } else {
              truncatedFilter = true;
            }
          }
        }
        tree = ctx.buildTrackTree(matched);
      }

      el.countTracks.textContent = totalMatched.toLocaleString();
      el.trackTree.innerHTML = "";

      if (truncatedFilter) {
        const note = document.createElement("div");
        note.className = "tree-limit-note";
        note.textContent = `Showing first ${ctx.SIDEBAR_FILTER_CAP.toLocaleString()} of ${totalMatched.toLocaleString()} matches — type more to narrow.`;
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
          <span class="leaf-name">${ctx.escapeHtml(leaf.shortName)}</span>
          <span class="type-pill ${pillCls}">${ctx.escapeHtml(pillTxt)}</span>`;
        item.addEventListener("click", () => ctx.toggleSignalTrack(leaf.name));
        return item;
      };

      const renderNode = (node, container, depth = 0, pathPrefix = "") => {
        const folderKeys = Object.keys(node.children).sort(ctx.naturalTrackCompare);
        for (const fk of folderKeys) {
          const child = node.children[fk];
          const total = child.total;
          const folderPath = pathPrefix ? `${pathPrefix}.${fk}` : fk;
          const wrap = document.createElement("div");

          const head = document.createElement("div");
          head.className = "tree-folder-head";
          const defaultExpanded = !!filter || (!isLargeDb && (depth < 1 || total <= 8));
          const showAddAll = total <= 8;
          const showAddGrp = total >= 2 && total <= ctx.MAX_GROUP_TRACKS;
          const showAddHm = total >= 2 && total <= ctx.MAX_HEATMAP_TRACKS;
          head.innerHTML = `
            <div class="tree-folder-left">
              <span class="tree-caret">${defaultExpanded ? "&#9662;" : "&#9656;"}</span>
              <span>${ctx.escapeHtml(fk)}</span>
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
              const leaves = ctx.collectNodeLeaves(child);
              leaves.sort((a, b) => ctx.naturalTrackCompare(a.name, b.name));
              if (actBtn.dataset.fact === "grp") {
                ctx.addTrackGroup(
                  leaves.map((lv) => lv.name),
                  { label: folderPath }
                );
                ctx.setStatus(`Added track group "${folderPath}" (${leaves.length} tracks)`);
              } else if (actBtn.dataset.fact === "hm") {
                ctx.addHeatmapTrack(
                  leaves.map((lv) => lv.name),
                  { label: `${folderPath} (${leaves.length})` }
                );
                ctx.setStatus(`Added heatmap "${folderPath}" (${leaves.length} tracks)`);
              } else {
                let addedAny = false;
                for (const lv of leaves) {
                  if (!state.tracks.some((t) => t.kind === "track" && t.track === lv.name)) {
                    ctx.addSignalTrack(lv.name, { deferFetch: true });
                    addedAny = true;
                  }
                }
                if (addedAny) {
                  ctx.renderTrackList();
                  syncSidebarActiveStates();
                  ctx.scheduleFetch(0);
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
          const sortedLeaves = [...node.leaves].sort((a, b) => ctx.naturalTrackCompare(a.shortName, b.shortName));
          let rendered = 0;
          const appendChunk = () => {
            const frag = document.createDocumentFragment();
            const endIdx = Math.min(sortedLeaves.length, rendered + ctx.SIDEBAR_LEAF_CHUNK);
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
              moreBtn.textContent = `Show ${Math.min(ctx.SIDEBAR_LEAF_CHUNK, rem)} more (${rem.toLocaleString()} remaining)...`;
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
        row.addEventListener("click", () => ctx.toggleIntervalTrack("__genes__"));
        el.intervalList.appendChild(row);
      }

      const activeIvs = new Set(state.tracks.filter((t) => t.kind === "interval").map((t) => t.intervalName));
      for (const ivName of filteredIvs) {
        const row = document.createElement("div");
        row.className = "iv-item" + (activeIvs.has(ivName) ? " active" : "");
        row.dataset.iv = ivName;
        row.innerHTML = `<span class="leaf-name">${ctx.escapeHtml(ivName)}</span><span class="type-pill pill-iv">set</span>`;
        row.addEventListener("click", () => ctx.toggleIntervalTrack(ivName));
        el.intervalList.appendChild(row);
      }

      renderFragStoresSidebar();
      renderHicTracksSidebar();
      renderPssmSidebar();
      renderVTrackSidebar();
      ctx.renderModelsSidebar();
      ctx.populateScreenTracks();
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
        row.innerHTML = `<span class="leaf-name">${ctx.escapeHtml(tr.name)}</span><span class="type-pill pill-2d">2D</span>`;
        row.addEventListener("click", () => ctx.toggleHicTrack(tr.name));
        el.hicTrackList.appendChild(row);
      }
    }

    function renderFragStoresSidebar() {
      ctx.syncModelIndexes();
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
            <span class="frag-store-name" title="${ctx.escapeHtml(f.path)}">${ctx.escapeHtml(f.alias)}</span>
            <button type="button" class="tiny-btn close" data-fact="unload" title="Unload fragment store">&times;</button>
          </div>
          <div class="frag-store-meta">
            <span>${nf} frags \u2022 ${ctx.escapeHtml(f.assay || "2D")}</span>
            <span class="frag-store-actions">
              <button type="button" class="pssm-mini-btn" data-fact="cuts" title="Plot 2D left/right cut-ends">+ Cuts</button>
              <button type="button" class="pssm-mini-btn" data-fact="mid" title="Plot 2D fragment midpoints">+ Mid</button>
            </span>
          </div>`;
        card.querySelector('[data-fact="cuts"]').addEventListener("click", () => {
          ctx.addFragmentsTrack(f.alias, { feature: "cuts" });
        });
        card.querySelector('[data-fact="mid"]').addEventListener("click", () => {
          ctx.addFragmentsTrack(f.alias, { feature: "midpoint" });
        });
        card.querySelector('[data-fact="unload"]').addEventListener("click", async () => {
          try {
            const res = await ctx.apiJson(`/api/fragments/${encodeURIComponent(f.alias)}`, { method: "DELETE" });
            state.meta.fragments = res.fragments;
            ctx.syncModelIndexes();
            const removedIds = [];
            state.tracks = state.tracks.filter((t) => {
              if (t.kind === "fragments" && t.fragAlias === f.alias) {
                removedIds.push(t.id);
                return false;
              }
              return true;
            });
            for (const tid of removedIds) {
              if (state.activePopoverTrackId === tid) ctx.closeTrackPopover();
              delete state.data.fragments[tid];
              delete state.hitBoxes[tid];
            }
            renderFragStoresSidebar();
            if (removedIds.length > 0) {
              ctx.markUserEdited();
              ctx.renderTrackList();
              ctx.redrawAll();
              ctx.scheduleAutoSave();
            }
            ctx.setStatus(`Unloaded fragment store "${f.alias}"`);
          } catch (err) {
            ctx.setStatus(`Unload error: ${err.message}`);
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
            <span class="pssm-item-name" title="${ctx.escapeHtml(p.name)}">${ctx.escapeHtml(p.name)}</span>
            <span class="type-pill pill-dense">${p.length}bp</span>
          </div>
          <div class="pssm-item-top">
            <span class="pssm-item-cons">${ctx.escapeHtml(p.consensus)}</span>
            <div class="pssm-item-actions">
              <button class="pssm-mini-btn" data-act="hits" title="Add oriented motif hits track">+ Hits</button>
              <button class="pssm-mini-btn" data-act="score" title="Add continuous PWM score track">+ Score</button>
              ${p.source === "custom" ? '<button class="tiny-btn close" data-act="del" title="Delete motif">&times;</button>' : ""}
            </div>
          </div>`;
        card.querySelector('[data-act="hits"]').addEventListener("click", () => ctx.addPssmHitsTrack(p.id));
        card.querySelector('[data-act="score"]').addEventListener("click", () => ctx.addPssmScoreTrack(p.id));
        const delBtn = card.querySelector('[data-act="del"]');
        if (delBtn) {
          delBtn.addEventListener("click", async () => {
            if (delBtn.disabled) return;
            delBtn.disabled = true;
            try {
              const res = await ctx.apiJson(`/api/pssms/${encodeURIComponent(p.id)}`, { method: "DELETE" });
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
                if (state.activePopoverTrackId === tid) ctx.closeTrackPopover();
                ctx.dropTrackData(tid);
              }
              renderPssmSidebar();
              ctx.markUserEdited();
              if (removedIds.length > 0) {
                ctx.renderTrackList();
                ctx.redrawAll();
              }
              ctx.scheduleAutoSave();
            } catch (err) {
              ctx.setStatus(`Error: ${err.message}`);
              delBtn.disabled = false;
            }
          });
        }
        el.pssmList.appendChild(card);
      }
    }

    function updatePssmLogoPreview() {
      if (!el.canvasPssmLogo) return;
      const iupac = ctx.CLIENT_IUPAC || CLIENT_IUPAC;
      const fmt = document.getElementById("pssm-fmt").value;
      const text = (document.getElementById("pssm-content").value || "").trim();
      let mat = null;
      if (fmt === "iupac") {
        const cleaned = text.replace(/\s+/g, "").toUpperCase();
        if (cleaned.length >= 3 && [...cleaned].every((ch) => iupac[ch])) {
          mat = [...cleaned].map((ch) => iupac[ch]);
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
      ctx.populateScreenTracks();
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
            <div class="leaf-name" style="color:var(--text);font-family:var(--font-mono);">${ctx.escapeHtml(vt.name)}</div>
            <div style="font-size:10.5px;color:var(--text-dim);overflow:hidden;text-overflow:ellipsis;">${ctx.escapeHtml(vt.func)}(${ctx.escapeHtml(targetStr)})${ctx.escapeHtml(shiftStr)}</div>
          </div>
          <button class="tiny-btn" data-edit="${ctx.escapeHtml(vt.name)}" title="Edit virtual track">&#9998;</button>
          <button class="tiny-btn" data-plot="${ctx.escapeHtml(vt.name)}" title="Plot virtual track">+</button>
          <button class="tiny-btn close" data-del="${ctx.escapeHtml(vt.name)}" title="Delete virtual track">&times;</button>`;
        row.querySelector("[data-edit]").addEventListener("click", () => {
          const mode = vt.func.startsWith("kmer.")
            ? "kmer"
            : vt.func.startsWith("distance")
            ? "distance"
            : vt.func === "coverage" || vt.func === "exists"
            ? "interval"
            : "signal";
          ctx.openVTrackBuilder({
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
          ctx.addExpressionTrack({ label: `${vt.name} (vtrack)`, expr: vt.name });
        });
        const delVtBtn = row.querySelector("[data-del]");
        delVtBtn.addEventListener("click", async () => {
          if (delVtBtn.disabled) return;
          delVtBtn.disabled = true;
          try {
            const res = await ctx.apiJson(`/api/vtracks/${encodeURIComponent(vt.name)}`, { method: "DELETE" });
            state.meta.vtracks = res.vtracks;
            const { mutated } = ctx.pruneTracksReferencingVtracks([vt.name]);
            renderVTrackSidebar();
            ctx.markUserEdited();
            if (mutated) {
              ctx.renderTrackList();
              ctx.redrawAll();
              ctx.scheduleFetch(0);
            }
            ctx.scheduleAutoSave();
          } catch (err) {
            ctx.setStatus(`Error: ${err.message}`);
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

    return {
      renderSidebar,
      renderHicTracksSidebar,
      renderFragStoresSidebar,
      renderPssmSidebar,
      updatePssmLogoPreview,
      renderVTrackSidebar,
      syncSidebarActiveStates,
    };
  }

  const api = { create };
  if (typeof window !== "undefined") window.MishaSidebar = api;
  if (typeof module !== "undefined" && module.exports) module.exports = api;
})();
