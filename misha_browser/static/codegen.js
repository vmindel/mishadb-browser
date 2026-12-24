/* Python snippet generators: pymisha extraction & pygenomic_tracks plotting code */

(function () {
  "use strict";

  let cachedUtils = null;
  function getUtils() {
    if (typeof window !== "undefined" && window.MishaUtils) return window.MishaUtils;
    if (cachedUtils) return cachedUtils;
    if (typeof require === "function") {
      try {
        cachedUtils = require("./utils.js");
        return cachedUtils;
      } catch (_) {}
    }
    return {};
  }

  function defaultGetActiveEditRanges(state) {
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

  function defaultCollectActiveModelVtracks(state) {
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

  function resolveCodegenCtx(ctx) {
    const state = ctx.state;
    const U = getUtils();
    const R = ctx.R || (typeof window !== "undefined" ? window.MishaRenderer : null);
    const sanitizeIdent = ctx.sanitizeIdent || U.sanitizeIdent;
    const pyCommentText = ctx.pyCommentText || U.pyCommentText;
    const isTrackInCollapsedGroup =
      ctx.isTrackInCollapsedGroup ||
      ((t) => Boolean(t && t.groupId && state.trackGroups?.[t.groupId]?.collapsed));
    const getActiveEditRanges =
      ctx.getActiveEditRanges || (() => defaultGetActiveEditRanges(state));
    const collectActiveModelVtracks =
      ctx.collectActiveModelVtracks || (() => defaultCollectActiveModelVtracks(state));
    return {
      state,
      R,
      sanitizeIdent,
      pyCommentText,
      isTrackInCollapsedGroup,
      getActiveEditRanges,
      collectActiveModelVtracks,
    };
  }

  function buildPymishaSnippet(ctx, opt = null) {
    const {
      state,
      sanitizeIdent,
      pyCommentText,
      isTrackInCollapsedGroup,
      collectActiveModelVtracks,
    } = resolveCodegenCtx(ctx);
    const pyVal = (v) =>
      v === null || v === undefined ? "None" : typeof v === "boolean" ? (v ? "True" : "False") : JSON.stringify(v);
    const skipCollapsed = Boolean(opt?.skipCollapsed);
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
      if (opt) {
        // Tell the plotting-code builder which table and column(s) hold each track.
        for (const x of dedupItems) {
          if (x.hm) {
            if (!opt.heatmaps[x.tid]) opt.heatmaps[x.tid] = { df: varName, cols: [] };
            opt.heatmaps[x.tid].cols.push(x.col);
          } else {
            opt.signals[x.tid] = { df: varName, col: x.col };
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
        if (opt) opt.fragments[ft.id] = { lv: lvVar, loLen, hiLen };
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
    const activeMoodspyTracks = activeTracks.filter((t) => t.kind === "moodspy_hits");
    if (!opt && activeMoodspyTracks.length > 0) {
      lines.push("", "# Multi-motif moodspy scan tracks (use the Moodspy modal Copy Python button to reproduce each scan)");
      for (const ms of activeMoodspyTracks) {
        const nHits = Array.isArray(ms.hits) ? ms.hits.length : 0;
        const mLabel = pyCommentText(ms.label || "Motif scan");
        lines.push(`# ${mLabel}: ${nHits} stored hit(s)`);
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
    moodspy: [
      'def moodspy_hits(motifs, scope, p_cutoff=5e-5, bg="even", remove_overlaps="opposite", strand_mode="both", max_hits=None, filter_motif=None):',
      '    """Scan a pymisha interval with moodspy and return a BED-like table (0-based, half-open)."""',
      "    if not motifs:",
      '        return pd.DataFrame(columns=["chrom", "start", "end", "motif", "strand", "score"])',
      '    chrom = str(scope["chrom"].iloc[0])',
      '    start = int(scope["start"].iloc[0])',
      "    seq = str(pm.gseq_extract(scope)[0]).upper()",
      '    hits = mpy.match_motifs(motifs, [seq], bg=bg, p_cutoff=p_cutoff, out="positions")',
      "    if hits is None or len(hits) == 0:",
      '        return pd.DataFrame(columns=["chrom", "start", "end", "motif", "strand", "score"])',
      "    hits = hits.assign(",
      "        chrom=chrom,",
      '        start=hits["start"].astype(int) + start,',
      '        end=hits["end"].astype(int) + start,',
      '        motif=hits["motif"].astype(str),',
      '        strand=hits["strand"].astype(str),',
      "    )",
      '    if strand_mode == "fwd":',
      '        hits = hits[hits["strand"] == "+"]',
      '    elif strand_mode == "rev":',
      '        hits = hits[hits["strand"] == "-"]',
      '    if remove_overlaps and remove_overlaps != "none" and len(hits) > 0:',
      "        hits = mpy.remove_overlaps(hits, strands=remove_overlaps)",
      '        hits = hits.assign(motif=hits["motif"].astype(str), strand=hits["strand"].astype(str))',
      "    if max_hits and len(hits) > max_hits:",
      '        hits = hits.sort_values(["score", "start", "motif"], ascending=[False, True, True]).head(max_hits)',
      "    if filter_motif:",
      '        hits = hits[hits["motif"] == filter_motif]',
      '    return hits[["chrom", "start", "end", "motif", "strand", "score"]].reset_index(drop=True)',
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
  const PYGT_HELPER_ORDER = ["transform", "threshold", "hits", "moodspy", "colorbar", "heatmap", "vplot"];
  const PYGT_CMAPS = {
    viridis: "viridis", magma: "magma", inferno: "inferno", whiteRed: "YlOrRd",
    blues: "Blues", rdbu: "RdBu_r", fall: "afmhot_r", bwr: "bwr",
  };
  // The renderer's fixed motif-hit colours (drawPssmHitsTrack).
  const PYGT_HIT_COLORS = { "+": "#0ea5e9", "-": "#f43f5e" };
  // Fallback multi-motif palette (matches MishaMoodspy.MOTIF_HIT_PALETTE).
  const FALLBACK_MOODSPY_PALETTE = [
    "#38bdf8", "#f97316", "#22c55e", "#a855f7", "#ec4899", "#eab308",
    "#14b8a6", "#f43f5e", "#6366f1", "#84cc16", "#06b6d4", "#fb923c",
  ];

  function buildPygtSnippet(ctx) {
    const {
      state,
      R,
      sanitizeIdent,
      pyCommentText,
      isTrackInCollapsedGroup,
      getActiveEditRanges,
    } = resolveCodegenCtx(ctx);
    const opt = { signals: {}, heatmaps: {}, fragments: {}, skipCollapsed: true };
    const core = buildPymishaSnippet(ctx, opt).replace(/\n+$/, "").split("\n");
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
    const motifColVars = {};
    const ivVars = {};
    const castIvCols = new Set();

    const motifColVar = (colPath, colId) => {
      if (motifColVars[colPath]) return motifColVars[colPath];
      const v = uniq(`motifs_${sanitizeIdent(colId || "collection").toLowerCase()}`);
      data.push(`${v} = mpy.read_motifs(${q(colPath)})`);
      motifColVars[colPath] = v;
      return v;
    };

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
        const src = opt.signals[t.id];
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
      } else if (t.kind === "moodspy_hits") {
        const reg = t.region && typeof t.region === "object" ? t.region : null;
        const regChrom = reg && typeof reg.chrom === "string" && reg.chrom ? reg.chrom : null;
        const regStart = reg && Number.isFinite(Number(reg.start)) ? Math.max(0, Math.trunc(Number(reg.start))) : null;
        const regEnd = reg && Number.isFinite(Number(reg.end)) ? Math.trunc(Number(reg.end)) : null;
        const hasValidReg = Boolean(regChrom && regStart !== null && regEnd !== null && regEnd > regStart);
        if (hasValidReg && (regChrom !== state.chrom || regEnd <= state.start || regStart >= state.end)) {
          skipped.push(
            `${label}: scanned region ${regChrom}:${regStart}-${regEnd} does not overlap ${state.chrom}:${state.start}-${state.end}`
          );
          continue;
        }

        const rawHits = Array.isArray(t.hits) ? t.hits : [];
        const filtered = t.filterMotif
          ? rawHits.filter((h) => h && h.motif === t.filterMotif)
          : rawHits.filter(Boolean);
        const inView = filtered.filter((h) => {
          if (h.chrom && h.chrom !== state.chrom) return false;
          const hs = Number(h.start);
          const he = Number(h.end);
          return Number.isFinite(hs) && Number.isFinite(he) && he > state.start && hs < state.end;
        });

        const sp = t.scanParams && typeof t.scanParams === "object" ? t.scanParams : null;
        const colId = sp && typeof sp.collection_id === "string" && sp.collection_id ? sp.collection_id : null;
        const colMeta = colId
          ? (state.meta?.motif_collections || []).find(
              (c) => String(c?.id ?? c?.collection_id ?? "") === colId
            ) || null
          : null;
        const colPath =
          (colMeta && typeof colMeta.path === "string" && colMeta.path ? colMeta.path : "") ||
          (sp && typeof sp.collection_path === "string" && sp.collection_path ? sp.collection_path : "");
        const validPssmIds =
          sp && Array.isArray(sp.pssm_ids)
            ? [...new Set(sp.pssm_ids.map(String).filter((id) => {
                const p = state.pssmMap?.[id];
                return Boolean(p && Array.isArray(p.matrix) && p.matrix.length > 0);
              }))]
            : [];
        const canLiveScan = Boolean(sp && (colId ? Boolean(colPath) : validPssmIds.length > 0));

        if (!canLiveScan && inView.length === 0) {
          skipped.push(`${label}: no moodspy hits overlapping ${state.chrom}:${state.start}-${state.end}`);
          continue;
        }

        const mv = uniq(`ms_${sanitizeIdent(t.label || t.id || "hits").toLowerCase()}`);
        if (canLiveScan) {
          extraImports.add("moodspy as mpy");
          helpers.add("moodspy");

          const motifParts = [];
          if (validPssmIds.length > 0) {
            const pssmPairs = validPssmIds.map((pid) => [pid, pssmVar(pid)]).filter(([, pv]) => Boolean(pv));
            if (pssmPairs.length > 0) {
              const mPssmsVar = uniq(`motifs_${sanitizeIdent(t.label || t.id || "pssms").toLowerCase()}`);
              data.push(`${mPssmsVar} = [`);
              for (const [pid, pv] of pssmPairs) {
                data.push(
                  `    mpy.Motif.from_probabilities(${pv}[list("ACGT")].to_numpy(dtype=float).T, id=${q(pid)}, name=${q(pid)}, nsites=100),`
                );
              }
              data.push("]");
              motifParts.push(mPssmsVar);
            }
          }
          if (colId && colPath) {
            const baseColVar = motifColVar(colPath, colId);
            const totalCol = Number(colMeta?.n_motifs ?? colMeta?.count);
            const labelsList = Array.isArray(sp.motif_labels)
              ? [...new Set(sp.motif_labels.map(String).filter(Boolean))]
              : null;
            const isSubset =
              labelsList &&
              labelsList.length > 0 &&
              !(Number.isFinite(totalCol) && totalCol > 0 && labelsList.length >= totalCol);
            if (isSubset) {
              const selVar = uniq(`sel_${sanitizeIdent(colId).toLowerCase()}`);
              const subVar = uniq(`motifs_${sanitizeIdent(colId).toLowerCase()}_sel`);
              data.push(`${selVar} = {${labelsList.map((l) => q(l)).join(", ")}}`);
              data.push(
                `${subVar} = [m for m in ${baseColVar} if m.label in ${selVar} or m.id in ${selVar} or m.name in ${selVar}]`
              );
              motifParts.push(subVar);
            } else {
              motifParts.push(baseColVar);
            }
          }

          let scopeExpr = "vp";
          if (hasValidReg && (regStart > state.start || regEnd < state.end)) {
            const scopeVar = uniq(`${mv}_scope`);
            data.push(
              `${scopeVar} = pm.gintervals(${q(regChrom)}, ${regStart}, ${regEnd})  # scanned sub-region; replace with vp to scan the full plot window`
            );
            scopeExpr = scopeVar;
          }

          const pRaw = Number(sp.p_cutoff);
          const pCutoff = Number.isFinite(pRaw) && pRaw > 0 && pRaw <= 1 ? String(pRaw) : "5e-5";
          let bgArg = '"even"';
          if (Array.isArray(sp.bg) && sp.bg.length === 4) {
            bgArg = `[${sp.bg.map((x) => num(x, 0.25)).join(", ")}]`;
          } else if (sp.bg === "subject") {
            bgArg = '"subject"';
          } else if (sp.bg === "even") {
            bgArg = '"even"';
          }
          const ro = ["opposite", "any", "none"].includes(sp.remove_overlaps) ? sp.remove_overlaps : "opposite";
          const sm = sp.strand_mode === "fwd" ? "fwd" : sp.strand_mode === "rev" ? "rev" : "both";
          const maxHitsRaw = Number(sp.max_hits);
          const maxHits = Number.isFinite(maxHitsRaw) && maxHitsRaw >= 1 ? Math.trunc(maxHitsRaw) : null;

          const callArgs = [
            motifParts.join(" + "),
            scopeExpr,
            `p_cutoff=${pCutoff}`,
            `bg=${bgArg}`,
            `remove_overlaps=${q(ro)}`,
          ];
          if (sm !== "both") callArgs.push(`strand_mode=${q(sm)}`);
          if (maxHits !== null) callArgs.push(`max_hits=${maxHits}`);
          if (t.filterMotif) callArgs.push(`filter_motif=${q(t.filterMotif)}`);
          data.push(`${mv} = moodspy_hits(${callArgs.join(", ")})`);
        } else {
          if (colId && !colPath) {
            data.push(
              `# Uploaded motif collection "${pyCommentText(colMeta?.name || colId)}" has no file path on disk; embedding browser hits.`
            );
            data.push(
              `# To rescan from scratch, load the motif file with mpy.read_motifs("<path>") and call mpy.match_motifs(...).`
            );
          }
          data.push(`${mv} = pd.DataFrame([`);
          for (const h of inView) {
            const hChrom = String(h.chrom || state.chrom);
            const hStart = Math.trunc(Number(h.start));
            const hEnd = Math.trunc(Number(h.end));
            const hMotif = String(h.motif ?? "");
            const hStrand = h.strand === "-" ? "-" : "+";
            const hScore = Number.isFinite(Number(h.score)) ? String(Number(Number(h.score).toPrecision(6))) : "0.0";
            data.push(`    [${q(hChrom)}, ${hStart}, ${hEnd}, ${q(hMotif)}, ${q(hStrand)}, ${hScore}],`);
          }
          data.push(`], columns=["chrom", "start", "end", "motif", "strand", "score"])`);
        }

        const moodspyPal =
          (typeof window !== "undefined" && Array.isArray(window.MishaMoodspy?.MOTIF_HIT_PALETTE)
            ? window.MishaMoodspy.MOTIF_HIT_PALETTE
            : FALLBACK_MOODSPY_PALETTE);
        const motifMetaColors = {};
        if (Array.isArray(t.motifs)) {
          t.motifs.forEach((m, idx) => {
            if (!m || typeof m !== "object") return;
            const ml = String(m.label ?? m.name ?? m.id ?? "");
            if (ml && !Object.prototype.hasOwnProperty.call(motifMetaColors, ml)) {
              motifMetaColors[ml] = m.color || moodspyPal[idx % moodspyPal.length];
            }
          });
        }
        const cats = [...new Set(inView.map((h) => String(h.motif ?? "")))];
        const args = ['color_by="motif"'];
        if (cats.length > 0 && cats.length <= maxPaletteSize) {
          const palEntries = {};
          cats.forEach((cat, idx) => {
            const hitColor = inView.find((h) => String(h.motif ?? "") === cat && h.color)?.color;
            const rawColor = hitColor || motifMetaColors[cat] || moodspyPal[idx % moodspyPal.length];
            palEntries[cat] = JSON.parse(pyColor(rawColor, moodspyPal[idx % moodspyPal.length]));
          });
          args.push(`palette=${pyDict(palEntries)}`);
        }
        args.push('strand="strand"');
        let h = relHeight(t.height, 76);
        const allowLabels =
          t.showLabels !== false &&
          (inView.length > 0
            ? inView.length <= 160
            : (validPssmIds.length > 0 && validPssmIds.length <= 12) || Boolean(t.filterMotif));
        if (allowLabels) {
          args.push('label_by="motif"');
          if (inView.length > 0) {
            const rows = labelledRowCount(
              inView.map((it) => [Math.trunc(Number(it.start)), Math.trunc(Number(it.end)), String(it.motif ?? "")])
            );
            h = String(Math.min(4, Math.max(Number(h), Number((0.15 + 0.27 * rows).toFixed(2)))));
          }
        }
        args.push(`label=${q(label)}`);
        plots.push({
          h,
          lines: (ax) => [`pygt.intervals(${mv}, ${ax}, region, ${args.join(", ")})`],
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
        const src = opt.heatmaps[t.id];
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
        const src = opt.fragments[t.id];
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
    const importOrder = ["matplotlib as mpl", "numpy as np", "pandas as pd", "pymisha as pm", "pymisha_nn as pmnn", "pyvplot as pv", "moodspy as mpy", "pygenomic_tracks as pygt"];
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

  function create(ctx) {
    return {
      PYGT_HELPERS,
      PYGT_HELPER_ORDER,
      PYGT_CMAPS,
      PYGT_HIT_COLORS,
      buildPymishaSnippet: (opt = null) => buildPymishaSnippet(ctx, opt),
      buildPygtSnippet: () => buildPygtSnippet(ctx),
    };
  }

  const api = {
    PYGT_HELPERS,
    PYGT_HELPER_ORDER,
    PYGT_CMAPS,
    PYGT_HIT_COLORS,
    buildPymishaSnippet,
    buildPygtSnippet,
    create,
  };
  if (typeof window !== "undefined") window.MishaCodegen = api;
  if (typeof module !== "undefined" && module.exports) module.exports = api;
})();
