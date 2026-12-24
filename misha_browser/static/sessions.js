/* Sessions, URL hash share-links, presets, and YAML import/export for Misha Genome Browser */

(function () {
  "use strict";

  const MAX_DECOMPRESSED_BYTES = 4 * 1024 * 1024;

  function fallbackBytesToBase64Url(bytes) {
    let bin = "";
    const chunk = 0x8000;
    for (let i = 0; i < bytes.length; i += chunk) {
      bin += String.fromCharCode.apply(null, bytes.subarray(i, i + chunk));
    }
    return btoa(bin).replace(/\+/g, "-").replace(/\//g, "_").replace(/=+$/, "");
  }

  function fallbackBase64UrlToBytes(str) {
    const b64 = str.replace(/-/g, "+").replace(/_/g, "/") + "===".slice((str.length + 3) % 4);
    const bin = atob(b64);
    const out = new Uint8Array(bin.length);
    for (let i = 0; i < bin.length; i++) out[i] = bin.charCodeAt(i);
    return out;
  }

  function compactTrackForUrl(t, trackGroups) {
    const o = { kind: t.kind };
    if (t.groupId && trackGroups && trackGroups[t.groupId]) o.groupId = t.groupId;
    if (t.kind === "track") {
      o.track = t.track;
      if (t.label && t.label !== t.track) o.label = t.label;
      if (t.binsize !== undefined) o.binsize = t.binsize;
      if (t.func) o.func = t.func;
      if (t.style) o.style = t.style;
      if (t.color) o.color = t.color;
      if (t.height && t.height !== 86) o.height = t.height;
    } else if (t.kind === "expr") {
      o.expr = t.expr;
      if (t.label && t.label !== t.expr) o.label = t.label;
      if (t.binsize !== undefined && t.binsize !== "auto") o.binsize = t.binsize;
      if (t.style && t.style !== "area") o.style = t.style;
      if (t.color) o.color = t.color;
      if (t.height && t.height !== 92) o.height = t.height;
    } else if (t.kind === "heatmap") {
      o.tracks = t.tracks || [];
      if (t.label) o.label = t.label;
      if (t.binsize !== undefined && t.binsize !== "auto") o.binsize = t.binsize;
      if (t.func && t.func !== "auto") o.func = t.func;
      if (t.colormap) o.colormap = t.colormap;
      if (t.transform && t.transform !== "none") o.transform = t.transform;
      if (t.scaleMode && t.scaleMode !== "p98") o.scaleMode = t.scaleMode;
      if (t.scaleMode === "fixed") {
        o.yMin = t.yMin;
        o.yMax = t.yMax;
      }
      if (t.showLabels === false) o.showLabels = false;
      if (t.nanAsZero) o.nanAsZero = true;
      if (t.sshift) o.sshift = t.sshift;
      if (t.eshift) o.eshift = t.eshift;
      if (t.height) o.height = t.height;
      return o;
    } else if (t.kind === "genes") {
      if (t.collapseIsoforms === false) o.collapseIsoforms = false;
      if (t.height && t.height !== 78) o.height = t.height;
      return o;
    } else if (t.kind === "interval") {
      o.intervalName = t.intervalName;
      if (t.label && t.label !== t.intervalName) o.label = t.label;
      if (t.color) o.color = t.color;
      if (t.colorBy && t.colorBy !== "auto") o.colorBy = t.colorBy;
      if (t.height && t.height !== 54) o.height = t.height;
      return o;
    } else if (t.kind === "fragments") {
      o.fragAlias = t.fragAlias;
      if (t.feature && t.feature !== "cuts") o.feature = t.feature;
      if (t.minLen != null && t.minLen !== 20) o.minLen = t.minLen;
      if (t.maxLen != null && t.maxLen !== 300) o.maxLen = t.maxLen;
      if (t.renderMode && t.renderMode !== "auto") o.renderMode = t.renderMode;
      if (t.dotSize != null && t.dotSize !== 2.2) o.dotSize = t.dotSize;
      if (t.dotAlpha != null && t.dotAlpha !== 0.48) o.dotAlpha = t.dotAlpha;
      if (t.label) o.label = t.label;
      if (t.height && t.height !== 156) o.height = t.height;
      return o;
    } else if (t.kind === "model_2d") {
      o.modelAlias = t.modelAlias;
      if (t.feature && t.feature !== "cuts") o.feature = t.feature;
      if (t.minLen != null && t.minLen !== 20) o.minLen = t.minLen;
      if (t.maxLen != null && t.maxLen !== 300) o.maxLen = t.maxLen;
      if (t.biasFree) o.biasFree = true;
      if (t.scale && t.scale !== "expected") o.scale = t.scale;
      if (t.contrast != null && t.contrast !== 1.0) o.contrast = t.contrast;
      if (t.editId) o.editId = t.editId;
      if (t.diffMode) o.diffMode = true;
      if (t.label) o.label = t.label;
      if (t.height && t.height !== 156) o.height = t.height;
      return o;
    } else if (t.kind === "hic") {
      o.track = t.track;
      if (t.label && t.label !== t.track) o.label = t.label;
      if (t.binsize !== undefined && t.binsize !== "auto") o.binsize = t.binsize;
      if (t.func && t.func !== "auto") o.func = t.func;
      if (t.norm && t.norm !== "none") o.norm = t.norm;
      const defaultHicCmap = t.norm === "oe" ? "bwr" : "fall";
      if (t.colormap && t.colormap !== defaultHicCmap) o.colormap = t.colormap;
      if (t.displayMode && t.displayMode !== "triangle") o.displayMode = t.displayMode;
      if (t.arcTopK != null && t.arcTopK !== 80) o.arcTopK = t.arcTopK;
      if (t.arcRank && t.arcRank !== "enriched") o.arcRank = t.arcRank;
      if (t.orientation && t.orientation !== "upright") o.orientation = t.orientation;
      if (t.maxDist && t.maxDist !== "auto") o.maxDist = t.maxDist;
      if (t.transform && t.transform !== "none") o.transform = t.transform;
      if (t.scaleMode && t.scaleMode !== "p98") {
        o.scaleMode = t.scaleMode;
        if (t.scaleMode === "fixed") {
          o.yMin = t.yMin;
          o.yMax = t.yMax;
        }
      }
      if (t.contrast != null && t.contrast !== 1.0) o.contrast = t.contrast;
      if (t.height && t.height !== 170) o.height = t.height;
      return o;
    } else if (t.kind === "model_hic") {
      o.modelAlias = t.modelAlias;
      o.head = t.head;
      if (t.editId) o.editId = t.editId;
      if (t.diffMode) o.diffMode = true;
      if (t.label) o.label = t.label;
      if (t.colormap) o.colormap = t.colormap;
      if (t.displayMode && t.displayMode !== "triangle") o.displayMode = t.displayMode;
      if (t.arcTopK != null && t.arcTopK !== 80) o.arcTopK = t.arcTopK;
      if (t.arcRank && t.arcRank !== "enriched") o.arcRank = t.arcRank;
      if (t.orientation && t.orientation !== "upright") o.orientation = t.orientation;
      if (t.maxDist && t.maxDist !== "auto") o.maxDist = t.maxDist;
      if (t.transform && t.transform !== "none") o.transform = t.transform;
      if (t.scaleMode && t.scaleMode !== "p98") {
        o.scaleMode = t.scaleMode;
        if (t.scaleMode === "fixed") {
          o.yMin = t.yMin;
          o.yMax = t.yMax;
        }
      }
      if (t.contrast != null && t.contrast !== 1.0) o.contrast = t.contrast;
      if (t.height && t.height !== 170) o.height = t.height;
      return o;
    } else if (t.kind === "model") {
      o.modelAlias = t.modelAlias;
      o.head = t.head;
      if (t.editId) o.editId = t.editId;
      if (t.vtrackName) o.vtrackName = t.vtrackName;
      if (t.label) o.label = t.label;
      if (t.binsize !== undefined && t.binsize !== "auto") o.binsize = t.binsize;
      if (t.func && t.func !== "avg") o.func = t.func;
      if (t.stride != null) o.stride = t.stride;
      if (t.style && t.style !== "area") o.style = t.style;
      if (t.color) o.color = t.color;
      if (t.height && t.height !== 86) o.height = t.height;
    } else if (t.kind === "moodspy_hits") {
      // Omit hits/motifs arrays from URL hash so share links stay compact (< 32 KB).
      if (t.label) o.label = t.label;
      if (t.region && typeof t.region === "object") {
        o.region = { chrom: t.region.chrom, start: t.region.start, end: t.region.end };
      }
      if (t.filterMotif) o.filterMotif = t.filterMotif;
      if (t.showLabels === false) o.showLabels = false;
      if (t.height && t.height !== 76) o.height = t.height;
      return o;
    } else if (t.kind === "pwm" || t.kind === "pssm_hits") {
      o.pssmId = t.pssmId;
      if (t.label) o.label = t.label;
      if (t.func) o.func = t.func;
      if (t.strandMode) o.strandMode = t.strandMode;
      if (t.prior != null) o.prior = t.prior;
      if (t.relThresh != null) o.relThresh = t.relThresh;
      if (t.binsize !== undefined && t.binsize !== "auto") o.binsize = t.binsize;
      if (t.style) o.style = t.style;
      if (t.color) o.color = t.color;
      if (t.height) o.height = t.height;
    }
    if (t.scaleMode && t.scaleMode !== "auto") {
      o.scaleMode = t.scaleMode;
      if (t.scaleMode === "fixed") {
        o.yMin = t.yMin;
        o.yMax = t.yMax;
      }
    }
    if (t.logScale) o.logScale = true;
    if (t.smoothWindow > 1) o.smoothWindow = t.smoothWindow;
    if (t.zscore) o.zscore = true;
    if (t.nanAsZero) o.nanAsZero = true;
    if (t.sshift) o.sshift = t.sshift;
    if (t.eshift) o.eshift = t.eshift;
    if (Array.isArray(t.hlines) && t.hlines.length > 0) o.hlines = t.hlines;
    return o;
  }

  /* The locus of a session, autosave or share link as {chrom, start, end}, or null when the
     chromosome is unknown or a coordinate is not a number, so callers use their own default. */
  function sessionLocusOrNull(locus, chromSizes, resolveChromNameFn) {
    const sizes = chromSizes || {};
    const resolve =
      typeof resolveChromNameFn === "function"
        ? resolveChromNameFn
        : (c) => (!c || typeof c === "object" ? null : c);
    const chrom = resolve(locus?.chrom);
    if (!chrom || !Object.prototype.hasOwnProperty.call(sizes, chrom)) return null;
    // Only numbers and numeric strings: Number() would turn null, [] or true into 0 or 1.
    const num = (v) => (typeof v === "number" || (typeof v === "string" && v.trim() !== "") ? Number(v) : NaN);
    const start = num(locus.start);
    const end = num(locus.end);
    return Number.isFinite(start) && Number.isFinite(end) ? { chrom, start, end } : null;
  }

  async function decodeShareStateImpl(token, base64UrlToBytesFn) {
    if (!token || typeof token !== "string") return null;
    try {
      let jsonStr = "";
      if (token.startsWith("z.")) {
        if (typeof DecompressionStream !== "function") return null;
        const bytes = base64UrlToBytesFn(token.slice(2));
        const ds = new DecompressionStream("deflate-raw");
        const writer = ds.writable.getWriter();
        const reader = ds.readable.getReader();
        let overflow = false;
        const readChunks = async () => {
          const chunks = [];
          let total = 0;
          try {
            while (true) {
              const { value, done } = await reader.read();
              if (done) break;
              if (value) {
                total += value.byteLength;
                if (total > MAX_DECOMPRESSED_BYTES) {
                  overflow = true;
                  await reader.cancel("Decompressed share state exceeded 4 MB limit").catch(() => {});
                  await writer.abort("Decompressed share state exceeded 4 MB limit").catch(() => {});
                  return null;
                }
                chunks.push(value);
              }
            }
          } catch (err) {
            await writer.abort(err).catch(() => {});
            if (overflow) return null;
            throw err;
          }
          const out = new Uint8Array(total);
          let off = 0;
          for (const c of chunks) {
            out.set(c, off);
            off += c.byteLength;
          }
          return out;
        };
        const writeAll = () =>
          writer
            .write(bytes)
            .then(() => writer.close())
            .catch(async (err) => {
              await reader.cancel(err).catch(() => {});
              if (overflow) return null;
              throw err;
            });
        const [, decompressed] = await Promise.all([writeAll(), readChunks()]);
        if (overflow || !decompressed) return null;
        jsonStr = new TextDecoder().decode(decompressed);
      } else if (token.startsWith("j.")) {
        jsonStr = new TextDecoder().decode(base64UrlToBytesFn(token.slice(2)));
      } else {
        jsonStr = new TextDecoder().decode(base64UrlToBytesFn(token));
      }
      const parsed = JSON.parse(jsonStr);
      if (parsed && Array.isArray(parsed.tracks)) return parsed;
    } catch (_) {}
    return null;
  }

  function resolveBase64UrlToBytes(ctx) {
    if (ctx && typeof ctx.base64UrlToBytes === "function") return (s) => ctx.base64UrlToBytes(s);
    if (typeof window !== "undefined" && window.MishaUtils && typeof window.MishaUtils.base64UrlToBytes === "function") {
      return window.MishaUtils.base64UrlToBytes;
    }
    return fallbackBase64UrlToBytes;
  }

  function resolveBytesToBase64Url(ctx) {
    if (ctx && typeof ctx.bytesToBase64Url === "function") return (b) => ctx.bytesToBase64Url(b);
    if (typeof window !== "undefined" && window.MishaUtils && typeof window.MishaUtils.bytesToBase64Url === "function") {
      return window.MishaUtils.bytesToBase64Url;
    }
    return fallbackBytesToBase64Url;
  }

  async function decodeShareState(token) {
    return decodeShareStateImpl(token, resolveBase64UrlToBytes(null));
  }

  function create(ctx) {
    const { state, el } = ctx;
    let shareFlashTimer = null;

    const boundCompactTrackForUrl = (t) => compactTrackForUrl(t, state.trackGroups);
    const boundSessionLocusOrNull = (locus) =>
      sessionLocusOrNull(locus, state.chromSizes, (c) => ctx.resolveChromName(c));

    function scheduleWriteUrlHash(delayMs = 150) {
      if (state.urlHashTimer) clearTimeout(state.urlHashTimer);
      state.urlHashTimer = setTimeout(() => {
        state.urlHashTimer = null;
        writeUrlHash();
      }, delayMs);
    }

    function writeUrlHash() {
      if (state.urlHashTimer) {
        clearTimeout(state.urlHashTimer);
        state.urlHashTimer = null;
      }
      const base = `#${state.chrom}:${state.start}-${state.end}`;
      const full = state.urlStateToken ? `${base}&v=${state.urlStateToken}` : base;
      if (window.location.hash !== full) {
        try {
          history.replaceState(null, "", full);
        } catch (_) {}
      }
    }

    async function encodeShareState() {
      if (state.tracks.length === 0 && (state.meta?.vtracks || []).length === 0) return "";
      const payload = { v: 2, genome: state.meta?.genome || "", tracks: state.tracks.map(boundCompactTrackForUrl) };
      const grpList = Object.values(state.trackGroups || {});
      if (grpList.length > 0) {
        payload.trackGroups = grpList.map((g) => ({
          id: g.id,
          label: g.label,
          color: g.color,
          collapsed: !!g.collapsed,
          sharedScale: !!g.sharedScale,
        }));
      }
      const vts = state.meta?.vtracks || [];
      if (vts.length > 0) payload.vtracks = vts;
      const seqEdits = state.meta?.seq_edits || [];
      if (seqEdits.length > 0) payload.seqEdits = seqEdits;
      const mvts = ctx.collectActiveModelVtracks();
      if (mvts.length > 0) payload.modelVtracks = mvts;
      const usedPssmIds = new Set(
        state.tracks.filter((t) => t.kind === "pwm" || t.kind === "pssm_hits").map((t) => t.pssmId)
      );
      const customPssms = (state.meta?.pssms || [])
        .filter((p) => p.source === "custom" && usedPssmIds.has(p.id))
        .map((p) => ({ id: p.id, name: p.name, prior: p.prior, matrix: p.matrix }));
      if (customPssms.length > 0) payload.customPssms = customPssms;

      const bytesToBase64Url = resolveBytesToBase64Url(ctx);
      const jsonBytes = new TextEncoder().encode(JSON.stringify(payload));
      if (typeof CompressionStream === "function") {
        try {
          const cs = new CompressionStream("deflate-raw");
          const writer = cs.writable.getWriter();
          const reader = cs.readable.getReader();
          const readChunks = async () => {
            const chunks = [];
            let total = 0;
            try {
              while (true) {
                const { value, done } = await reader.read();
                if (done) break;
                if (value) {
                  chunks.push(value);
                  total += value.byteLength;
                }
              }
            } catch (err) {
              await writer.abort(err).catch(() => {});
              throw err;
            }
            const out = new Uint8Array(total);
            let off = 0;
            for (const c of chunks) {
              out.set(c, off);
              off += c.byteLength;
            }
            return out;
          };
          const writeAll = () =>
            writer
              .write(jsonBytes)
              .then(() => writer.close())
              .catch(async (err) => {
                await reader.cancel(err).catch(() => {});
                throw err;
              });
          const [, compressed] = await Promise.all([writeAll(), readChunks()]);
          if (compressed.length < jsonBytes.length) {
            return "z." + bytesToBase64Url(compressed);
          }
        } catch (_) {}
      }
      return "j." + bytesToBase64Url(jsonBytes);
    }

    async function boundDecodeShareState(token) {
      return decodeShareStateImpl(token, resolveBase64UrlToBytes(ctx));
    }

    async function syncUrlStateNow() {
      if (!state.sessionReady) return { ok: false, stale: true };
      const seq = ++state.urlSyncSeq;
      const switchGen = state.dbSwitchGen;
      const tok = await encodeShareState();
      if (seq !== state.urlSyncSeq || switchGen !== state.dbSwitchGen || !state.sessionReady) {
        return { ok: false, stale: true };
      }
      // Guard against absurdly huge URLs (> 32 KB)
      if (tok.length > 32000) {
        state.urlStateToken = "";
        writeUrlHash();
        return { ok: true, truncated: true, byteLen: tok.length };
      }
      state.urlStateToken = tok;
      writeUrlHash();
      return { ok: true, truncated: false, byteLen: tok.length };
    }

    function scheduleUrlStateSync() {
      if (!state.sessionReady || state.suppressAutoSaveUntilEdit) return;
      if (state.urlSyncTimer) clearTimeout(state.urlSyncTimer);
      state.urlSyncTimer = setTimeout(() => {
        syncUrlStateNow();
      }, 200);
    }

    async function copyShareableLink() {
      try {
        const res = await syncUrlStateNow();
        if (res?.stale) return;
        if (res?.truncated) {
          await ctx.copyTextToClipboard(
            window.location.href,
            "View too large for share URL (>32 KB) \u2014 copied locus only; use Sessions \u2192 Export JSON instead."
          );
          if (el.btnShareLink) {
            el.btnShareLink.textContent = "Locus only";
            if (shareFlashTimer) clearTimeout(shareFlashTimer);
            shareFlashTimer = setTimeout(() => {
              el.btnShareLink.textContent = "Share";
            }, 2200);
          }
          return;
        }
        await ctx.copyTextToClipboard(
          window.location.href,
          `Copied shareable link (${state.tracks.length} track${state.tracks.length === 1 ? "" : "s"})`
        );
        if (el.btnShareLink) {
          el.btnShareLink.textContent = "Copied \u2713";
          if (shareFlashTimer) clearTimeout(shareFlashTimer);
          shareFlashTimer = setTimeout(() => {
            el.btnShareLink.textContent = "Share";
          }, 1600);
        }
      } catch (err) {
        ctx.setStatus(`Share link error: ${err.message}`);
      }
    }

    function sessionStorageKey() {
      return "mb_autosave_" + (state.meta?.db_path || state.meta?.genome || "default");
    }

    function presetsStorageKey() {
      return "mb_presets_" + (state.meta?.db_path || state.meta?.genome || "default");
    }

    function serializeSession() {
      return {
        version: 1,
        genome: state.meta?.genome || "",
        db_path: state.meta?.db_path || "",
        locus: { chrom: state.chrom, start: state.start, end: state.end },
        tracks: state.tracks.map((t) => ({ ...t })),
        trackGroups: Object.values(state.trackGroups || {}).map((g) => ({ ...g })),
        vtracks: (state.meta?.vtracks || []).map((v) => ({ ...v })),
        seqEdits: (state.meta?.seq_edits || []).map((e) => ({ ...e })),
        modelVtracks: ctx.collectActiveModelVtracks(),
        customPssms: (state.meta?.pssms || [])
          .filter((p) => p.source === "custom")
          .map((p) => ({ id: p.id, name: p.name, prior: p.prior, matrix: p.matrix })),
      };
    }

    // Disarm autosave and URL-hash writes that were scheduled for a session being abandoned.
    function cancelPendingSaves() {
      for (const key of ["saveTimer", "urlSyncTimer", "urlHashTimer"]) {
        if (state[key]) {
          clearTimeout(state[key]);
          state[key] = null;
        }
      }
    }

    function scheduleAutoSave() {
      if (!state.sessionReady || state.suppressAutoSaveUntilEdit) return;
      if (state.saveTimer) clearTimeout(state.saveTimer);
      state.saveTimer = setTimeout(() => {
        try {
          localStorage.setItem(sessionStorageKey(), JSON.stringify(serializeSession()));
        } catch (_) {}
      }, 250);
      scheduleUrlStateSync();
    }

    function loadPresets() {
      try {
        const raw = localStorage.getItem(presetsStorageKey());
        return raw ? JSON.parse(raw) : [];
      } catch (_) {
        return [];
      }
    }

    function savePresets(presets) {
      try {
        localStorage.setItem(presetsStorageKey(), JSON.stringify(presets));
      } catch (_) {}
    }

    async function applySession(sess, { restoreLocus = true, allowEditOverwrite = false, fromShareHash = false, isUserImport = false } = {}) {
      if (!sess || !Array.isArray(sess.tracks)) return false;
      state.sessionReady = false;
      if (isUserImport) state.suppressAutoSaveUntilEdit = false;

      ctx.cancelViewportFetches();
      state.hicHoverAnchors = null;
      ctx.closeTrackPopover();

      const warnings = [];
      const editIdRemap = {};
      const vtNameRemap = {};
      const rewriteVtRefsInExpr = (expr) => {
        const keys = Object.keys(vtNameRemap);
        if (!expr || keys.length === 0) return expr;
        return String(expr).replace(/[A-Za-z_][A-Za-z0-9_.]*/g, (tok) => vtNameRemap[tok] || tok);
      };

      // 1. Restore custom PSSMs on backend if missing
      const pssmIdRemap = {};
      for (const cp of ctx.sessionEntries(sess.customPssms, "custom motif", warnings)) {
        // Reuse only a custom motif with this id; a builtin/DB motif sharing the id is a
        // different matrix, so re-import (the backend then assigns a non-clashing id).
        if (state.pssmMap[cp.id]?.source === "custom") {
          pssmIdRemap[cp.id] = cp.id;
          continue;
        }
        if (!Array.isArray(cp.matrix) || cp.matrix.length < 3) continue;
        try {
          const text = "A\tC\tG\tT\n" + cp.matrix.map((r) => r.join("\t")).join("\n");
          const res = await ctx.apiJson("/api/pssms", {
            method: "POST",
            headers: { "Content-Type": "application/json" },
            body: JSON.stringify({ fmt: "matrix", content: text, name: cp.name, prior: cp.prior ?? 0.01 }),
          });
          state.meta.pssms = res.pssms;
          state.pssmMap = Object.fromEntries(res.pssms.map((p) => [p.id, p]));
          if (res.created?.[0]) pssmIdRemap[cp.id] = res.created[0].id;
        } catch (err) {
          warnings.push(`PSSM "${cp.name || cp.id}": ${err.message}`);
        }
      }

      // 2. Restore session virtual tracks on backend
      for (const vt of ctx.sessionEntries(sess.vtracks, "virtual track", warnings)) {
        try {
          const res = await ctx.apiJson("/api/vtracks", {
            method: "POST",
            headers: { "Content-Type": "application/json" },
            body: JSON.stringify({
              name: vt.name,
              src: vt.src ?? null,
              func: vt.func,
              sshift: vt.sshift || 0,
              eshift: vt.eshift || 0,
              params: vt.params ?? null,
              kmer: vt.kmer ?? null,
              strand: vt.strand ?? null,
            }),
          });
          state.meta.vtracks = res.vtracks;
        } catch (err) {
          warnings.push(`VTrack "${vt.name}": ${err.message}`);
        }
      }

      // 2b. Restore in-silico sequence edits on backend if present
      const existingEdits = new Map((state.meta?.seq_edits || []).map((e) => [e.id, e]));
      for (const ed of ctx.sessionEntries(sess.seqEdits, "sequence edit", warnings)) {
        if (!Array.isArray(ed.ops) || ed.ops.length === 0) continue;
        // Applying only some of an edit's operations would change the sequence: skip it whole.
        if (!ed.ops.every((op) => ctx.isSessionEntry(op))) {
          warnings.push(`Edit "${ed.name || ed.id}": skipped (malformed operation)`);
          continue;
        }
        const payloadOps = ed.ops.map((op) => ctx.toEditPayloadOp(op));
        let targetEditId = ed.id;
        const existing = targetEditId ? existingEdits.get(targetEditId) : null;
        if (existing && !allowEditOverwrite) {
          const same =
            existing.name === ed.name &&
            (existing.anchor ?? null) === (ed.anchor ?? null) &&
            JSON.stringify((existing.ops || []).map((op) => ctx.toEditPayloadOp(op))) === JSON.stringify(payloadOps);
          if (same) {
            editIdRemap[ed.id] = ed.id;
            continue;
          }
          let n = 2;
          let cand = `${ed.id}_${n}`;
          while (existingEdits.has(cand)) {
            n++;
            cand = `${ed.id}_${n}`;
          }
          targetEditId = cand;
          editIdRemap[ed.id] = cand;
          warnings.push(`Remapped colliding edit "${ed.id}" to "${cand}"`);
        }
        try {
          const res = await ctx.apiJson("/api/edits", {
            method: "POST",
            headers: { "Content-Type": "application/json" },
            body: JSON.stringify({
              edit_id: targetEditId,
              name: ed.name,
              anchor: ed.anchor ?? "center",
              ops: payloadOps,
            }),
          });
          state.meta.seq_edits = res.seq_edits;
          if (res.edit) {
            existingEdits.set(res.edit.id, res.edit);
            if (ed.id) editIdRemap[ed.id] = res.edit.id;
          }
        } catch (err) {
          warnings.push(`Edit "${ed.name || ed.id}": ${err.message}`);
        }
      }
      // 2c. Re-register saved model vtracks for loaded models BEFORE filtering heatmaps
      for (const mv of ctx.sessionEntries(sess.modelVtracks, "model virtual track", warnings)) {
        if (!mv.model_alias || !mv.head) continue;
        if (!state.modelMap[mv.model_alias]) {
          warnings.push(`Model "${mv.model_alias}" not loaded (vtrack "${mv.name || mv.head}" skipped)`);
          continue;
        }
        const mappedEditId = mv.edit_id ? (editIdRemap[mv.edit_id] || mv.edit_id) : null;
        const editRemapped = Boolean(mv.edit_id && mappedEditId !== mv.edit_id);
        try {
          const res = await ctx.apiJson(`/api/models/${encodeURIComponent(mv.model_alias)}/vtracks`, {
            method: "POST",
            headers: { "Content-Type": "application/json" },
            body: JSON.stringify({
              head: mv.head,
              name: editRemapped ? null : (mv.name || null),
              func: mv.func || "avg",
              stride: mv.stride || null,
              edit_id: mappedEditId,
              anchor: mv.anchor ?? null,
              sshift: mv.sshift || 0,
              eshift: mv.eshift || 0,
            }),
          });
          state.meta.models = res.models;
          state.meta.model_vtracks = res.model_vtracks;
          const createdName = res.created?.[0]?.name;
          if (mv.name && createdName && createdName !== mv.name) {
            vtNameRemap[mv.name] = createdName;
          }
        } catch (err) {
          warnings.push(`Model vtrack "${mv.name || mv.head}": ${err.message}`);
        }
      }
      ctx.syncModelIndexes();

      // 3. Restore track groups + tracks that are valid in the current DB
      const restoredGroups = {};
      const groupIdRemap = {};
      for (const rawG of ctx.sessionEntries(sess.trackGroups, "track group", warnings)) {
        if (!rawG.id) continue;
        const newGid = ctx.genId("grp");
        groupIdRemap[String(rawG.id)] = newGid;
        restoredGroups[newGid] = {
          id: newGid,
          label: String(rawG.label || "Group").slice(0, 120),
          color: ctx.safeColor(rawG.color || ctx.nextColor()),
          collapsed: !!rawG.collapsed,
          sharedScale: !!rawG.sharedScale,
        };
      }

      const ivSet = new Set(state.meta?.intervals || []);
      const vtSet = new Set([
        ...(state.meta?.vtracks || []).map((v) => v.name),
        ...(state.meta?.model_vtracks || []).map((v) => v.name),
      ]);
      const restored = [];
      const trackEntries = ctx.sessionEntries(sess.tracks, "track", warnings);
      let droppedCount = sess.tracks.length - trackEntries.length;
      for (const t of trackEntries) {
        const copy = { ...t, id: ctx.genId(t.kind || "tr") };
        // A non-string scaleMode would throw later, in drawing code; drop it so the default applies.
        const hasExplicitScaleMode = typeof copy.scaleMode === "string" && copy.scaleMode.length > 0;
        if (typeof copy.scaleMode !== "string") delete copy.scaleMode;
        if (copy.kind === "track") {
          if (!state.trackMap[copy.track]) {
            droppedCount += 1;
            warnings.push(`Missing track "${copy.track}"`);
            continue;
          }
          const info = state.trackMap[copy.track];
          copy.label = copy.label || copy.track;
          copy.trackType = info.type;
          copy.nativeBin = info.bin_size ?? null;
          copy.binsize = copy.binsize ?? (info.type === "sparse" ? "1" : "auto");
          copy.func = copy.func || (info.type === "sparse" ? "sum" : "avg");
          ctx.applySignalDisplayDefaults(copy, info.type === "sparse" ? "bar" : "area");
        } else if (copy.kind === "expr") {
          if (!copy.expr || !String(copy.expr).trim()) {
            droppedCount += 1;
            warnings.push("Skipped empty expression track");
            continue;
          }
          copy.expr = rewriteVtRefsInExpr(String(copy.expr).trim());
          copy.label = copy.label || copy.expr;
          copy.description = `Live expression: ${copy.expr}`;
          copy.binsize = copy.binsize ?? "auto";
          copy.func = "expr";
          ctx.applySignalDisplayDefaults(copy);
        } else if (copy.kind === "heatmap") {
          const list = (Array.isArray(copy.tracks) ? copy.tracks : [])
            .map((n) => {
              const s = String(n || "").trim();
              return vtNameRemap[s] || s;
            })
            .filter((n) => n && (state.trackMap[n] || vtSet.has(n)))
            .slice(0, ctx.MAX_HEATMAP_TRACKS);
          if (list.length === 0) {
            droppedCount += 1;
            warnings.push(`Empty heatmap "${copy.label || "heatmap"}"`);
            continue;
          }
          copy.tracks = list;
          copy.label = copy.label || `Heatmap (${list.length} tracks)`;
          copy.description = `${list.length} tracks stacked as heatmap`;
          copy.binsize = copy.binsize ?? "auto";
          copy.func = copy.func || "auto";
          copy.colormap = copy.colormap || (state.theme === "light" ? "whiteRed" : "viridis");
          copy.transform = copy.transform || "none";
          copy.scaleMode = copy.scaleMode || "p98";
          copy.showLabels = copy.showLabels ?? list.length <= 24;
        } else if (copy.kind === "model") {
          if (copy.editId && editIdRemap[copy.editId]) {
            copy.editId = editIdRemap[copy.editId];
          }
          if (copy.vtrackName && vtNameRemap[copy.vtrackName]) {
            copy.vtrackName = vtNameRemap[copy.vtrackName];
          }
          copy.label = copy.label || `${copy.modelAlias}:${copy.head}`;
          copy.binsize = copy.binsize ?? "auto";
          copy.func = copy.func || "avg";
          ctx.applySignalDisplayDefaults(copy);
          if (state.modelMap[copy.modelAlias]) {
            const alreadyRegistered =
              copy.vtrackName && (state.meta?.model_vtracks || []).some((v) => v.name === copy.vtrackName);
            if (!alreadyRegistered) {
              try {
                const res = await ctx.apiJson(`/api/models/${encodeURIComponent(copy.modelAlias)}/vtracks`, {
                  method: "POST",
                  headers: { "Content-Type": "application/json" },
                  body: JSON.stringify({
                    head: copy.head,
                    name: copy.vtrackName || null,
                    func: copy.func,
                    stride: copy.stride || null,
                    edit_id: copy.editId || null,
                    anchor: copy.anchor ?? null,
                    sshift: copy.sshift || 0,
                    eshift: copy.eshift || 0,
                  }),
                });
                state.meta.models = res.models;
                state.meta.model_vtracks = res.model_vtracks;
                ctx.syncModelIndexes();
                if (res.created?.[0]?.name) copy.vtrackName = res.created[0].name;
              } catch (err) {
                warnings.push(`Model vtrack ${copy.modelAlias}:${copy.head}: ${err.message}`);
              }
            }
          }
        } else if (copy.kind === "fragments") {
          copy.fragAlias = String(copy.fragAlias || "");
          copy.feature = copy.feature || "cuts";
          copy.minLen = Math.max(1, Math.trunc(ctx.safeNum(copy.minLen, 20)));
          copy.maxLen = Math.max(copy.minLen + 5, Math.trunc(ctx.safeNum(copy.maxLen, 300)));
          copy.renderMode = copy.renderMode || "auto";
          copy.dotSize = Math.max(1.2, Math.min(5, ctx.safeNum(copy.dotSize, 2.2)));
          copy.dotAlpha = Math.max(0.1, Math.min(0.95, ctx.safeNum(copy.dotAlpha, 0.48)));
          copy.label = copy.label || `${copy.fragAlias} (${copy.feature})`;
        } else if (copy.kind === "model_2d") {
          if (copy.editId && editIdRemap[copy.editId]) {
            copy.editId = editIdRemap[copy.editId];
          }
          copy.modelAlias = String(copy.modelAlias || "");
          copy.feature = copy.feature || "cuts";
          copy.minLen = Math.max(1, Math.trunc(ctx.safeNum(copy.minLen, 20)));
          copy.maxLen = Math.max(copy.minLen + 8, Math.trunc(ctx.safeNum(copy.maxLen, 300)));
          copy.biasFree = !!copy.biasFree;
          copy.scale = copy.scale === "prob" ? "prob" : "expected";
          copy.contrast = Math.max(0.25, Math.min(4, ctx.safeNum(copy.contrast, 1.0)));
          copy.editId = copy.editId || null;
          copy.diffMode = !!copy.diffMode && !!copy.editId;
          copy.label = copy.label || `${copy.modelAlias} (pred 2D)`;
        } else if (copy.kind === "hic") {
          if (!state.track2dMap[copy.track] && !state.trackMap[copy.track]) {
            droppedCount += 1;
            warnings.push(`Missing 2D track "${copy.track}"`);
            continue;
          }
          copy.label = copy.label || copy.track;
          copy.binsize = copy.binsize ?? "auto";
          copy.func = copy.func || "auto";
          copy.norm = copy.norm === "oe" ? "oe" : "none";
          copy.colormap = copy.colormap || (copy.norm === "oe" ? "bwr" : "fall");
          ctx.applyHicDisplayDefaults(copy);
        } else if (copy.kind === "model_hic") {
          if (copy.editId && editIdRemap[copy.editId]) {
            copy.editId = editIdRemap[copy.editId];
          }
          copy.modelAlias = String(copy.modelAlias || "");
          copy.head = String(copy.head || "contact_maps:mean");
          copy.editId = copy.editId || null;
          copy.diffMode = !!copy.diffMode && !!copy.editId;
          copy.label = copy.label || `${copy.modelAlias} \u00b7 ${copy.head}`;
          copy.colormap = copy.colormap || (copy.diffMode ? "bwr" : "fall");
          ctx.applyHicDisplayDefaults(copy);
        } else if (copy.kind === "interval") {
          if (!ivSet.has(copy.intervalName)) {
            droppedCount += 1;
            warnings.push(`Missing interval set "${copy.intervalName}"`);
            continue;
          }
          copy.label = copy.label || copy.intervalName;
          copy.colorBy = typeof copy.colorBy === "string" && copy.colorBy ? copy.colorBy.slice(0, 128) : "auto";
        } else if (copy.kind === "genes") {
          if (!state.meta?.has_genes) {
            droppedCount += 1;
            warnings.push("Gene models unavailable in current DB");
            continue;
          }
          copy.label = copy.label || "Gene Models";
        } else if (copy.kind === "moodspy_hits") {
          const fallbackPalette =
            (typeof window !== "undefined" && Array.isArray(window.MishaMoodspy?.MOTIF_HIT_PALETTE)
              ? window.MishaMoodspy.MOTIF_HIT_PALETTE
              : [
                  "#38bdf8", "#f97316", "#22c55e", "#a855f7", "#ec4899", "#eab308",
                  "#14b8a6", "#f43f5e", "#6366f1", "#84cc16", "#06b6d4", "#fb923c",
                ]);
          if (ctx.isSessionEntry(copy.region)) {
            const rs = ctx.safeNum(copy.region.start, NaN);
            const re = ctx.safeNum(copy.region.end, NaN);
            const rChrom = typeof copy.region.chrom === "string" && copy.region.chrom ? copy.region.chrom.slice(0, 128) : "";
            if (rChrom && Number.isFinite(rs) && Number.isFinite(re) && Math.trunc(re) > Math.max(0, Math.trunc(rs))) {
              copy.region = { chrom: rChrom, start: Math.max(0, Math.trunc(rs)), end: Math.trunc(re) };
            } else {
              copy.region = null;
            }
          } else {
            copy.region = null;
          }
          if (ctx.isSessionEntry(copy.scanParams)) {
            const sp = copy.scanParams;
            const cleanSp = {};
            if (sp.p_cutoff != null) cleanSp.p_cutoff = Math.max(1e-10, Math.min(0.1, ctx.safeNum(sp.p_cutoff, 5e-5)));
            if (Array.isArray(sp.bg) && sp.bg.length === 4) {
              cleanSp.bg = sp.bg.map((x) => Math.max(0, ctx.safeNum(x, 0.25)));
            } else if (typeof sp.bg === "string" && sp.bg) {
              cleanSp.bg = sp.bg.slice(0, 32);
            }
            if (typeof sp.remove_overlaps === "string") cleanSp.remove_overlaps = sp.remove_overlaps.slice(0, 32);
            if (typeof sp.strand_mode === "string") cleanSp.strand_mode = sp.strand_mode.slice(0, 32);
            if (sp.max_hits != null) cleanSp.max_hits = Math.max(1, Math.min(5000, Math.trunc(ctx.safeNum(sp.max_hits, 2000))));
            if (typeof sp.collection_id === "string" && sp.collection_id) cleanSp.collection_id = sp.collection_id.slice(0, 200);
            if (typeof sp.collection_path === "string" && sp.collection_path) cleanSp.collection_path = sp.collection_path.slice(0, 1024);
            if (Array.isArray(sp.pssm_ids)) cleanSp.pssm_ids = sp.pssm_ids.filter((x) => typeof x === "string").slice(0, 2000);
            if (Array.isArray(sp.motif_labels)) cleanSp.motif_labels = sp.motif_labels.filter((x) => typeof x === "string").slice(0, 5000);
            else if (sp.motif_labels === null) cleanSp.motif_labels = null;
            copy.scanParams = cleanSp;
          } else {
            copy.scanParams = null;
          }
          const motifColorMap = {};
          copy.motifs = Array.isArray(copy.motifs)
            ? copy.motifs
                .filter(ctx.isSessionEntry)
                .slice(0, 5000)
                .map((m, idx) => {
                  const lbl = String(m.label ?? m.name ?? m.id ?? "").slice(0, 200);
                  const col = ctx.safeColor(m.color || fallbackPalette[idx % fallbackPalette.length]);
                  if (lbl && !Object.prototype.hasOwnProperty.call(motifColorMap, lbl)) motifColorMap[lbl] = col;
                  return { ...m, label: lbl, color: col };
                })
            : [];
          copy.hits = Array.isArray(copy.hits)
            ? copy.hits
                .filter(ctx.isSessionEntry)
                .slice(0, 5000)
                .map((h) => {
                  const rawStart = ctx.safeNum(h.start, NaN);
                  const rawEnd = ctx.safeNum(h.end, NaN);
                  if (!Number.isFinite(rawStart) || !Number.isFinite(rawEnd)) return null;
                  const hs = Math.max(0, Math.trunc(rawStart));
                  const he = Math.trunc(rawEnd);
                  if (he <= hs) return null;
                  const motif = String(h.motif ?? "").slice(0, 200);
                  const outHit = {
                    chrom: String(h.chrom || copy.region?.chrom || state.chrom).slice(0, 128),
                    start: hs,
                    end: he,
                    motif,
                    strand: h.strand === "-" ? "-" : "+",
                    score: ctx.safeNum(h.score, 0),
                    color: ctx.safeColor(h.color || motifColorMap[motif] || fallbackPalette[0]),
                  };
                  if (h.motif_name != null) outHit.motif_name = String(h.motif_name).slice(0, 200);
                  if (h.pvalue != null && Number.isFinite(Number(h.pvalue))) outHit.pvalue = Number(h.pvalue);
                  if (h.threshold != null && Number.isFinite(Number(h.threshold))) outHit.threshold = Number(h.threshold);
                  if (h.seq != null) outHit.seq = String(h.seq).slice(0, 500);
                  if (h.match_seq != null) outHit.match_seq = String(h.match_seq).slice(0, 500);
                  if (typeof h.pssm_id === "string" && h.pssm_id) outHit.pssm_id = h.pssm_id.slice(0, 200);
                  return outHit;
                })
                .filter(Boolean)
            : [];
          copy.filterMotif = typeof copy.filterMotif === "string" && copy.filterMotif ? copy.filterMotif.slice(0, 200) : null;
          copy.showLabels = copy.showLabels !== false;
          if (typeof copy.source === "string" && copy.source) copy.source = copy.source.slice(0, 200);
          copy.label =
            typeof copy.label === "string" && copy.label
              ? copy.label.slice(0, 200)
              : copy.region
                ? `Motif scan (${copy.region.chrom}:${copy.region.start}-${copy.region.end})`
                : "Motif scan";
        } else if (copy.kind === "pssm_hits" || copy.kind === "pwm") {
          const mapped = pssmIdRemap[copy.pssmId] || copy.pssmId;
          if (!state.pssmMap[mapped]) {
            droppedCount += 1;
            warnings.push(`Missing PSSM "${copy.pssmId}"`);
            continue;
          }
          copy.pssmId = mapped;
          const p = state.pssmMap[mapped];
          copy.label = copy.label || (copy.kind === "pwm" ? `${p.name} score` : `${p.name} hits`);
          if (copy.kind === "pwm") {
            copy.binsize = copy.binsize ?? "auto";
            copy.func = copy.func || "pwm.max";
            ctx.applySignalDisplayDefaults(copy);
          }
        } else {
          droppedCount += 1;
          continue;
        }
        // Coerce untrusted session fields cleanly
        copy.color = ctx.safeColor(copy.color || ctx.nextColor());
        const maxH = copy.kind === "heatmap" || copy.kind === "fragments" || copy.kind === "model_2d" || copy.kind === "hic" || copy.kind === "model_hic" ? 640 : 420;
        const DEFAULT_HEIGHTS = {
          interval: 54,
          genes: 78,
          track: 86,
          model: 86,
          expr: 92,
          pssm_hits: 52,
          moodspy_hits: 76,
          heatmap: 156,
          fragments: 156,
          model_2d: 156,
          hic: 170,
          model_hic: 170,
        };
        copy.height = Math.max(36, Math.min(maxH, ctx.safeNum(copy.height, DEFAULT_HEIGHTS[copy.kind] ?? 80)));
        if (copy.yMin !== undefined) copy.yMin = ctx.safeNum(copy.yMin, 0);
        if (copy.yMax !== undefined) copy.yMax = ctx.safeNum(copy.yMax, 10);
        if (copy.sshift !== undefined) copy.sshift = Math.trunc(ctx.safeNum(copy.sshift, 0));
        if (copy.eshift !== undefined) copy.eshift = Math.trunc(ctx.safeNum(copy.eshift, 0));
        if (copy.prior !== undefined) copy.prior = ctx.safeNum(copy.prior, 0.01);
        if (copy.relThresh !== undefined) copy.relThresh = Math.max(0, Math.min(1, ctx.safeNum(copy.relThresh, 0.85)));
        if (copy.groupId && groupIdRemap[String(copy.groupId)]) {
          const oldGid = String(copy.groupId);
          const newGid = groupIdRemap[oldGid];
          copy.groupId = newGid;
          if (copy.scaleMode === `group:${oldGid}`) {
            copy.scaleMode = `group:${newGid}`;
          } else if (
            !hasExplicitScaleMode &&
            restoredGroups[newGid]?.sharedScale &&
            (copy.kind === "track" || copy.kind === "expr" || copy.kind === "pwm" || copy.kind === "model")
          ) {
            copy.scaleMode = `group:${newGid}`;
          }
        } else if (copy.groupId) {
          delete copy.groupId;
        }
        restored.push(copy);
      }

      const foreignGenome = Boolean(sess.genome && state.meta?.genome && sess.genome !== state.meta.genome);
      const foreignDb = Boolean(sess.db_path && state.meta?.db_path && sess.db_path !== state.meta.db_path);
      const isForeignShare =
        fromShareHash && (foreignGenome || ((foreignDb || (!sess.genome && !sess.db_path)) && droppedCount > 0));
      if (isForeignShare) {
        state.suppressAutoSaveUntilEdit = true;
        warnings.unshift(
          foreignGenome
            ? `Shared link is for ${sess.genome} (loaded ${state.meta.genome}); local autosave preserved`
            : `Shared link dropped ${droppedCount} track(s) on this DB; local autosave preserved`
        );
      }

      state.tracks = restored;
      state.trackGroups = restoredGroups;
      ctx.normalizeTrackGroupContiguity();
      state.data.signals = {};
      state.data.fragments = {};
      state.data.hic = {};
      state.data.pssmHits = {};
      state.hitBoxes = {};

      if (restoreLocus && sess.locus) {
        const locus = boundSessionLocusOrNull(sess.locus);
        if (locus) {
          const c = ctx.clampRegion(locus.chrom, locus.start, locus.end);
          state.chrom = c.chrom;
          state.start = c.start;
          state.end = c.end;
          state.history = [{ ...c }];
          state.historyIdx = 0;
          ctx.fetchCytobands(c.chrom);
        } else {
          warnings.push("Ignored an unusable session locus; kept the current view");
        }
      }

      state.sessionReady = true;
      ctx.renderSidebar();
      ctx.renderTrackList();
      ctx.syncTopbar();
      if (!isForeignShare) scheduleUrlStateSync();
      ctx.scheduleFetch(0);
      if (warnings.length > 0) {
        console.warn("Session restore warnings:", warnings);
        const extra = warnings.length > 1 ? ` (+${warnings.length - 1} more)` : "";
        // Also queued as a notice: the fetch started above overwrites the status when it completes.
        state.statusNotice = `Session warning: ${warnings[0]}${extra}`;
        ctx.setStatus(state.statusNotice);
      }
      return true;
    }

    /* Apply a session over a working view (share link, preset, file import). Returns what
       applySession returns, or null after it threw: the previous view and its autosave state are
       then back in place and the failure is on the status line. */
    async function applySessionKeepingView(sess, opts, label) {
      const keys = ["tracks", "trackGroups", "chrom", "start", "end", "history", "historyIdx"];
      const before = Object.fromEntries(keys.map((k) => [k, state[k]]));
      const suppressed = state.suppressAutoSaveUntilEdit;
      const switchGen = state.dbSwitchGen;
      try {
        return await applySession(sess, opts);
      } catch (err) {
        console.warn(`Could not apply ${label}:`, err);
        // A DB switch during the apply owns the view now; the old tracks belong to the old DB.
        if (switchGen !== state.dbSwitchGen) return null;
        ctx.cancelViewportFetches();
        cancelPendingSaves(); // applySession may have armed a save before it threw
        const chromChanged = state.chrom !== before.chrom;
        // Untouched tracks mean the failure came before anything in the view was replaced.
        if (state.tracks !== before.tracks) Object.assign(state, before);
        state.suppressAutoSaveUntilEdit = suppressed;
        state.sessionReady = true;
        state.statusNotice = `Could not apply ${label} (${err.message}); kept the previous view`;
        ctx.renderSidebar();
        ctx.renderTrackList();
        ctx.syncTopbar();
        if (chromChanged) ctx.fetchCytobands(state.chrom);
        ctx.scheduleFetch(0);
        ctx.setStatus(state.statusNotice);
        return null;
      }
    }

    /* Restore a stored session at startup or after a DB switch. If that fails, show the starter
       tracks instead of a half-built view and leave the stored autosave untouched. */
    async function applySessionOrStarters(sess, opts) {
      let reason = "not a valid session";
      try {
        if (await applySession(sess, opts)) return true;
      } catch (err) {
        console.warn("Session restore failed:", err);
        reason = err.message;
      }
      ctx.cancelViewportFetches();
      cancelPendingSaves(); // applySession may have armed a save before it threw
      state.sessionReady = false; // no autosave while the starter tracks are added
      loadDefaultStarterTracks();
      state.suppressAutoSaveUntilEdit = true;
      state.sessionReady = true;
      state.statusNotice = [`Could not restore session (${reason}); showing starter tracks`, state.statusNotice]
        .filter(Boolean)
        .join(" \u2022 ");
      ctx.renderSidebar();
      ctx.renderTrackList();
      ctx.syncTopbar({ syncHash: false });
      ctx.scheduleFetch(0);
      ctx.setStatus(state.statusNotice);
      return false;
    }

    function loadDefaultStarterTracks() {
      const meta = state.meta;
      state.tracks = [];
      state.trackGroups = {};
      if (meta.has_genes) {
        state.tracks.push({
          id: ctx.genId("genes"),
          kind: "genes",
          label: "Gene Models (RefSeq)",
          height: 82,
          collapseIsoforms: true,
          color: "#60a5fa",
        });
      }
      if ((meta.intervals || []).includes("cres")) {
        state.tracks.push({
          id: ctx.genId("iv"),
          kind: "interval",
          intervalName: "cres",
          label: "cres",
          height: 48,
          color: "#14b8a6",
        });
      }
      const denseSample = (meta.tracks || []).find((t) => t.type === "dense");
      const sparseSample = (meta.tracks || []).find((t) => t.type === "sparse");
      if (denseSample) ctx.addSignalTrack(denseSample.name, { binsize: "auto" });
      if (sparseSample) ctx.addSignalTrack(sparseSample.name, { binsize: "1" });
      if (!denseSample && !sparseSample && (meta.tracks || []).length > 0) {
        // Callers start a fetch right after this, which shows the notice when it completes.
        state.statusNotice = "No starter signal tracks (track types unknown): add tracks from the explorer or the + Add menu";
      }
    }

    function renderSessionsPopover() {
      const pop = el.sessionsPopover;
      const presets = loadPresets();
      let html = `
      <div class="popover-title"><span>Sessions &amp; Configs</span><span class="gutter-sub">auto-saved</span></div>
      <button type="button" class="menu-item" id="sess-save-preset">+ Save current setup as preset...</button>
      <button type="button" class="menu-item" id="sess-import-yaml">Import misha.browser YAML...</button>
      <button type="button" class="menu-item" id="sess-export-yaml">Export misha.browser YAML</button>
      <div class="menu-sep"></div>
      <button type="button" class="menu-item" id="sess-export-json">Export session JSON</button>
      <button type="button" class="menu-item" id="sess-import-json">Import session JSON...</button>
      <button type="button" class="menu-item" id="sess-reset" style="color:var(--danger);">Reset to default tracks</button>`;

      if (presets.length > 0) {
        html += `<div class="menu-sep"></div><div class="vt-src-group">Saved Presets</div>`;
        presets.forEach((p, idx) => {
          html += `
          <div class="bookmark-row" data-pidx="${idx}">
            <div style="min-width:0;flex:1;">
              <div class="bookmark-name">${ctx.escapeHtml(p.name)}</div>
              <div class="bookmark-locus">${(p.session.tracks || []).length} tracks \u2022 ${(p.session.vtracks || []).length} vtracks</div>
            </div>
            <button class="tiny-btn close" data-del-preset="${idx}" title="Delete preset">&times;</button>
          </div>`;
        });
      }
      pop.innerHTML = html;

      pop.querySelector("#sess-save-preset").addEventListener("click", () => {
        const name = prompt("Preset name (e.g. HAND1 1bp + Motifs):");
        if (!name || !name.trim()) return;
        const list = loadPresets().filter((p) => p.name !== name.trim());
        list.unshift({ name: name.trim(), savedAt: Date.now(), session: serializeSession() });
        savePresets(list);
        renderSessionsPopover();
        ctx.setStatus(`Saved preset "${name.trim()}"`);
      });

      pop.querySelector("#sess-import-yaml").addEventListener("click", () => {
        pop.classList.add("hidden");
        el.yamlImportInput.value = "";
        el.yamlImportInput.click();
      });

      pop.querySelector("#sess-export-yaml").addEventListener("click", () => {
        pop.classList.add("hidden");
        exportMishaBrowserYaml({ copyOnly: false });
      });

      pop.querySelector("#sess-export-json").addEventListener("click", () => {
        pop.classList.add("hidden");
        const blob = new Blob([JSON.stringify(serializeSession(), null, 2)], { type: "application/json" });
        const link = document.createElement("a");
        link.download = `misha_session_${state.meta?.genome || "db"}.json`;
        link.href = URL.createObjectURL(blob);
        link.click();
        URL.revokeObjectURL(link.href);
        ctx.setStatus(`Exported ${link.download}`);
      });

      pop.querySelector("#sess-import-json").addEventListener("click", () => {
        pop.classList.add("hidden");
        el.sessionImportInput.value = "";
        el.sessionImportInput.click();
      });

      pop.querySelector("#sess-reset").addEventListener("click", () => {
        pop.classList.add("hidden");
        try {
          localStorage.removeItem(sessionStorageKey());
        } catch (_) {}
        ctx.cancelViewportFetches();
        ctx.closeTrackPopover();
        state.suppressAutoSaveUntilEdit = false;
        state.data.signals = {};
        state.data.fragments = {};
        state.data.hic = {};
        state.data.pssmHits = {};
        state.data.genes = null;
        state.data.intervals = {};
        state.hitBoxes = {};
        state.hicHoverAnchors = null;
        loadDefaultStarterTracks();
        ctx.renderSidebar();
        ctx.renderTrackList();
        ctx.scheduleFetch(0);
        ctx.setStatus("Reset to default starter tracks");
      });

      pop.querySelectorAll(".bookmark-row[data-pidx]").forEach((row) => {
        row.addEventListener("click", async (e) => {
          if (e.target.closest("[data-del-preset]")) return;
          const p = presets[Number(row.dataset.pidx)];
          if (!p) return;
          pop.classList.add("hidden");
          const ok = await applySessionKeepingView(p.session, { restoreLocus: false, isUserImport: true }, `preset "${p.name}"`);
          if (ok) ctx.setStatus(`Loaded preset "${p.name}"`);
          else if (ok === false) ctx.setStatus(`Preset "${p.name}" is not a valid session`);
        });
      });

      pop.querySelectorAll("[data-del-preset]").forEach((btn) => {
        btn.addEventListener("click", (e) => {
          e.stopPropagation();
          const list = loadPresets();
          list.splice(Number(btn.dataset.delPreset), 1);
          savePresets(list);
          renderSessionsPopover();
        });
      });
    }

    async function exportMishaBrowserYaml({ copyOnly = false } = {}) {
      ctx.setStatus("Generating misha.browser YAML...");
      try {
        const res = await ctx.apiJson("/api/config/export-yaml", {
          method: "POST",
          headers: { "Content-Type": "application/json" },
          body: JSON.stringify({ session: serializeSession() }),
        });
        if (copyOnly) {
          await ctx.copyTextToClipboard(res.yaml, "Copied misha.browser YAML config to clipboard");
        } else {
          const blob = new Blob([res.yaml], { type: "text/yaml;charset=utf-8" });
          const link = document.createElement("a");
          link.download = res.filename || `misha_browser_${state.meta?.genome || "view"}.yaml`;
          link.href = URL.createObjectURL(blob);
          link.click();
          URL.revokeObjectURL(link.href);
          ctx.setStatus(`Exported ${link.download}`);
        }
      } catch (err) {
        ctx.setStatus(`YAML export error: ${err.message}`);
      }
    }

    async function importMishaBrowserYamlText(yamlText, sourceLabel = "YAML") {
      ctx.setStatus(`Importing ${sourceLabel}...`);
      try {
        const res = await ctx.apiJson("/api/config/import-yaml", {
          method: "POST",
          headers: { "Content-Type": "application/json" },
          body: JSON.stringify({ yaml: yamlText }),
        });
        const sess = res.session;
        const ok = await applySessionKeepingView(sess, { restoreLocus: !!sess?.locus }, sourceLabel);
        if (ok === null) return; // already reported
        if (!ok) {
          ctx.setStatus(`YAML import failed: ${sourceLabel} produced no session`);
          return;
        }
        const warns = res.warnings || [];
        const nTr = state.tracks.length;
        if (warns.length > 0) {
          console.warn("misha.browser YAML import warnings:", warns);
          ctx.setStatus(`Imported ${nTr} track(s) from ${sourceLabel} (${warns.length} note${warns.length === 1 ? "" : "s"}: ${warns[0]})`);
        } else {
          ctx.setStatus(`Imported ${nTr} track(s) from ${sourceLabel}`);
        }
      } catch (err) {
        ctx.setStatus(`YAML import failed: ${err.message}`);
      }
    }

    /* Parse #chr1:1000-2000, #chr1:1000-2000&v=..., or #chr1:1000-2000&tracks=a,b */
    async function parseHashState() {
      const raw = window.location.hash.replace(/^#/, "").trim();
      if (!raw) return { locus: null, session: null };

      const parts = raw.split("&");
      let locus = null;
      const params = {};
      for (let i = 0; i < parts.length; i++) {
        const part = parts[i];
        const eq = part.indexOf("=");
        if (eq === -1) {
          if (i === 0) params.loc = ctx.safeDecodeURIComponent(part);
        } else {
          const k = ctx.safeDecodeURIComponent(part.slice(0, eq));
          const v = ctx.safeDecodeURIComponent(part.slice(eq + 1));
          params[k] = v;
        }
      }

      if (params.loc) {
        const m = params.loc.match(/^([^:]+):([\d,]+)-([\d,]+)$/);
        if (m) {
          locus = boundSessionLocusOrNull({
            chrom: m[1],
            start: parseInt(m[2].replace(/,/g, ""), 10),
            end: parseInt(m[3].replace(/,/g, ""), 10),
          });
        }
      }

      let session = null;
      if (params.v) {
        session = await boundDecodeShareState(params.v);
      } else if (params.tracks) {
        const names = params.tracks
          .split(",")
          .map((s) => s.trim())
          .filter(Boolean);
        const tracks = [];
        if (state.meta?.has_genes && params.genes !== "0") {
          tracks.push({ kind: "genes", label: "Gene Models", height: 78, collapseIsoforms: true, color: "#60a5fa" });
        }
        for (const n of names) {
          if (state.trackMap[n]) {
            tracks.push({ kind: "track", track: n });
          } else if ((state.meta?.intervals || []).includes(n)) {
            tracks.push({ kind: "interval", intervalName: n });
          }
        }
        if (tracks.length > 0) {
          session = { version: 1, tracks, vtracks: [], customPssms: [] };
        }
      }

      return { locus, session };
    }

    return {
      MAX_DECOMPRESSED_BYTES,
      compactTrackForUrl: boundCompactTrackForUrl,
      sessionStorageKey,
      presetsStorageKey,
      serializeSession,
      cancelPendingSaves,
      scheduleAutoSave,
      loadPresets,
      savePresets,
      sessionLocusOrNull: boundSessionLocusOrNull,
      writeUrlHash,
      scheduleWriteUrlHash,
      encodeShareState,
      decodeShareState: boundDecodeShareState,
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
    };
  }

  const api = {
    MAX_DECOMPRESSED_BYTES,
    compactTrackForUrl,
    sessionLocusOrNull,
    decodeShareState,
    create,
  };
  if (typeof window !== "undefined") window.MishaSessions = api;
  if (typeof module !== "undefined" && module.exports) module.exports = api;
})();
