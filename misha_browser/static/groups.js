/* Track group management and drag-and-drop reordering for Misha Genome Browser */

(function () {
  "use strict";

  function isTrackInCollapsedGroup(state, t) {
    return Boolean(t && t.groupId && state.trackGroups[t.groupId]?.collapsed);
  }

  function isScalableSignalTrack(t) {
    return Boolean(t && (t.kind === "track" || t.kind === "expr" || t.kind === "pwm" || t.kind === "model"));
  }

  function normalizeTrackGroupContiguity(state) {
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

  function getTopLevelTrackUnits(state) {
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

  function create(ctx) {
    const { state, el } = ctx;

    function addTrackGroup(trackNames, opts = {}) {
      ctx.markUserEdited();
      const seen = new Set();
      const clean = [];
      for (const raw of trackNames || []) {
        const n = String(raw || "").trim();
        if (!n || seen.has(n)) continue;
        seen.add(n);
        clean.push(n);
        if (clean.length >= ctx.MAX_GROUP_TRACKS) break;
      }
      if (clean.length === 0) return null;

      const gid = ctx.genId("grp");
      const sharedScale = !!opts.sharedScale;
      const grp = {
        id: gid,
        label: String(opts.label || `Group (${clean.length})`).trim() || `Group (${clean.length})`,
        color: ctx.safeColor(opts.color || ctx.nextColor()),
        collapsed: false,
        sharedScale,
      };
      state.trackGroups[gid] = grp;

      const created = [];
      for (const name of clean) {
        const tr = ctx.createTrackFromSourceName(name, {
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
      normalizeTrackGroupContiguity(state);
      ctx.renderTrackList();
      ctx.syncSidebarActiveStates();
      ctx.scheduleFetch(0);
      return grp;
    }

    function updateTrackGroup(groupId, opts = {}) {
      const grp = state.trackGroups[groupId];
      if (!grp) return null;
      ctx.markUserEdited();
      if (opts.label !== undefined) {
        const lbl = String(opts.label || "").trim();
        if (lbl) grp.label = lbl;
      }
      if (opts.color) grp.color = ctx.safeColor(opts.color);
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
        for (const item of opts.selectedItems.slice(0, ctx.MAX_GROUP_TRACKS)) {
          let tr = null;
          if (item.trackId && byTrackId.has(item.trackId)) {
            tr = byTrackId.get(item.trackId);
          } else if (item.source && bySourceKey.has(item.source) && !keptIds.has(bySourceKey.get(item.source).id)) {
            tr = bySourceKey.get(item.source);
          } else if (item.source) {
            tr = ctx.createTrackFromSourceName(item.source, {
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
            ctx.dropTrackData(old.id);
            if (state.activePopoverTrackId === old.id) ctx.closeTrackPopover();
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

      normalizeTrackGroupContiguity(state);
      if (!state.tracks.some((t) => !isTrackInCollapsedGroup(state, t) && ctx.isModelSignalTrack(t))) ctx.cancelKindFetch("model");
      if (!state.tracks.some((t) => !isTrackInCollapsedGroup(state, t) && t.kind === "model_2d")) ctx.cancelKindFetch("model2d");
      if (!state.tracks.some((t) => !isTrackInCollapsedGroup(state, t) && (t.kind === "hic" || t.kind === "model_hic"))) {
        ctx.cancelKindFetch("hic");
        state.hicHoverAnchors = null;
      }
      ctx.renderTrackList();
      ctx.syncSidebarActiveStates();
      ctx.scheduleFetch(0);
      return grp;
    }

    function toggleGroupCollapse(groupId) {
      const grp = state.trackGroups[groupId];
      if (!grp) return;
      ctx.markUserEdited();
      grp.collapsed = !grp.collapsed;
      if (grp.collapsed) {
        if (!state.tracks.some((t) => !isTrackInCollapsedGroup(state, t) && ctx.isModelSignalTrack(t))) ctx.cancelKindFetch("model");
        if (!state.tracks.some((t) => !isTrackInCollapsedGroup(state, t) && t.kind === "model_2d")) ctx.cancelKindFetch("model2d");
        if (!state.tracks.some((t) => !isTrackInCollapsedGroup(state, t) && (t.kind === "hic" || t.kind === "model_hic"))) {
          ctx.cancelKindFetch("hic");
          state.hicHoverAnchors = null;
        }
      }
      ctx.closeTrackPopover();
      ctx.renderTrackList();
      ctx.redrawAll();
      if (!grp.collapsed) ctx.scheduleFetch(0);
    }

    function toggleGroupSharedScale(groupId) {
      const grp = state.trackGroups[groupId];
      if (!grp) return;
      ctx.markUserEdited();
      grp.sharedScale = !grp.sharedScale;
      for (const t of state.tracks) {
        if (t.groupId !== groupId || !isScalableSignalTrack(t)) continue;
        if (grp.sharedScale) t.scaleMode = `group:${groupId}`;
        else if (t.scaleMode === `group:${groupId}`) t.scaleMode = "auto";
      }
      ctx.renderTrackList();
      ctx.redrawAll();
    }

    function ungroupTrackGroup(groupId) {
      const grp = state.trackGroups[groupId];
      if (!grp) return;
      ctx.markUserEdited();
      const wasCollapsed = !!grp.collapsed;
      for (const t of state.tracks) {
        if (t.groupId === groupId) {
          delete t.groupId;
          if (t.scaleMode === `group:${groupId}`) t.scaleMode = "auto";
        }
      }
      delete state.trackGroups[groupId];
      ctx.renderTrackList();
      ctx.redrawAll();
      if (wasCollapsed) ctx.scheduleFetch(0);
      ctx.setStatus(`Ungrouped "${grp.label}"`);
    }

    function removeTrackGroup(groupId) {
      const grp = state.trackGroups[groupId];
      if (!grp) return;
      ctx.markUserEdited();
      const removedIds = new Set(state.tracks.filter((t) => t.groupId === groupId).map((t) => t.id));
      state.tracks = state.tracks.filter((t) => t.groupId !== groupId);
      delete state.trackGroups[groupId];
      for (const id of removedIds) {
        ctx.dropTrackData(id);
        if (state.activePopoverTrackId === id) ctx.closeTrackPopover();
      }
      if (!state.tracks.some((t) => !isTrackInCollapsedGroup(state, t) && ctx.isModelSignalTrack(t))) ctx.cancelKindFetch("model");
      if (!state.tracks.some((t) => !isTrackInCollapsedGroup(state, t) && t.kind === "model_2d")) ctx.cancelKindFetch("model2d");
      if (!state.tracks.some((t) => !isTrackInCollapsedGroup(state, t) && (t.kind === "hic" || t.kind === "model_hic"))) {
        ctx.cancelKindFetch("hic");
        state.hicHoverAnchors = null;
      }
      ctx.renderTrackList();
      ctx.syncSidebarActiveStates();
      ctx.redrawAll();
      ctx.setStatus(`Removed group "${grp.label}" (${removedIds.size} tracks)`);
    }

    function moveTrackGroup(groupId, delta) {
      normalizeTrackGroupContiguity(state);
      const units = getTopLevelTrackUnits(state);
      const uIdx = units.findIndex((u) => u.type === "group" && u.groupId === groupId);
      const targetUIdx = uIdx + delta;
      if (uIdx < 0 || targetUIdx < 0 || targetUIdx >= units.length) return;
      ctx.markUserEdited();
      const [movedUnit] = units.splice(uIdx, 1);
      units.splice(targetUIdx, 0, movedUnit);
      const nextTracks = [];
      for (const unit of units) {
        nextTracks.push(...state.tracks.slice(unit.startIdx, unit.endIdx));
      }
      state.tracks = nextTracks;
      ctx.renderTrackList();
      ctx.redrawAll();
    }

    function assignTrackToGroup(trackId, targetGroupId) {
      const idx = state.tracks.findIndex((t) => t.id === trackId);
      if (idx < 0) return;
      const t = state.tracks[idx];
      const oldGid = t.groupId || null;
      const newGid = targetGroupId && state.trackGroups[targetGroupId] ? targetGroupId : null;
      if (oldGid === newGid) return;
      ctx.markUserEdited();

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
      normalizeTrackGroupContiguity(state);
      ctx.renderTrackList();
      ctx.redrawAll();
    }

    /* Drag an entire Track Group block by its header grip to reorder among top-level units. */
    function beginGroupDrag(e, groupId, blockEl) {
      if (e.button !== 0) return;
      e.preventDefault();
      normalizeTrackGroupContiguity(state);
      const container = el.tracksContainer;
      const units = getTopLevelTrackUnits(state);
      const unitEls = Array.from(container.querySelectorAll(":scope > .track-row, :scope > .track-group-block"));
      const fromUIdx = units.findIndex((u) => u.type === "group" && u.groupId === groupId);
      if (fromUIdx < 0 || units.length < 2 || unitEls.length !== units.length) return;

      ctx.closeTrackPopover();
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
        const curUnits = getTopLevelTrackUnits(state);
        const curFrom = curUnits.findIndex((u) => u.type === "group" && u.groupId === groupId);
        if (curFrom !== fromUIdx || curUnits.length !== units.length) return;
        const target = insertUIdx > fromUIdx ? insertUIdx - 1 : insertUIdx;
        if (target === fromUIdx) return;
        ctx.markUserEdited();
        const [moved] = curUnits.splice(fromUIdx, 1);
        curUnits.splice(target, 0, moved);
        const nextTracks = [];
        for (const u of curUnits) {
          nextTracks.push(...state.tracks.slice(u.startIdx, u.endIdx));
        }
        state.tracks = nextTracks;
        ctx.renderTrackList();
        ctx.redrawAll();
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
      normalizeTrackGroupContiguity(state);
      const container = el.tracksContainer;
      const fromIdx = state.tracks.findIndex((t) => t.id === trackId);
      if (fromIdx < 0 || state.tracks.length < 1) return;

      const unitEls = Array.from(container.querySelectorAll(":scope > .track-row, :scope > .track-group-block"));
      const units = getTopLevelTrackUnits(state);
      if (unitEls.length !== units.length) return;

      ctx.closeTrackPopover();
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

        ctx.markUserEdited();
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
        normalizeTrackGroupContiguity(state);
        ctx.renderTrackList();
        ctx.redrawAll();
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

    return {
      isTrackInCollapsedGroup: (t) => isTrackInCollapsedGroup(state, t),
      isScalableSignalTrack,
      normalizeTrackGroupContiguity: () => normalizeTrackGroupContiguity(state),
      getTopLevelTrackUnits: () => getTopLevelTrackUnits(state),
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
    };
  }

  const api = {
    isTrackInCollapsedGroup,
    isScalableSignalTrack,
    normalizeTrackGroupContiguity,
    getTopLevelTrackUnits,
    create,
  };
  if (typeof window !== "undefined") window.MishaGroups = api;
  if (typeof module !== "undefined" && module.exports) module.exports = api;
})();
