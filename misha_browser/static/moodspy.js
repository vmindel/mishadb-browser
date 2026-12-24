/* Moodspy multi-motif region scanner modal & standalone export helpers */

(function () {
  "use strict";

  const MOTIF_HIT_PALETTE = [
    "#38bdf8",
    "#f97316",
    "#22c55e",
    "#a855f7",
    "#ec4899",
    "#eab308",
    "#14b8a6",
    "#f43f5e",
    "#6366f1",
    "#84cc16",
    "#06b6d4",
    "#fb923c",
  ];

  const LARGE_COLLECTION_THRESHOLD = 50;
  const MAX_RENDERED_MOTIFS = 250;
  const MAX_GZ_BYTES = 20 * 1024 * 1024;
  const DEFAULT_P_CUTOFF = 5e-5;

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

  function fallbackPyCommentText(raw) {
    return String(raw ?? "").replace(/\s+/g, " ").trim();
  }

  function fallbackEscapeHtml(s) {
    return String(s)
      .replace(/&/g, "&amp;")
      .replace(/</g, "&lt;")
      .replace(/>/g, "&gt;")
      .replace(/"/g, "&quot;")
      .replace(/'/g, "&#39;");
  }

  function fallbackSafeColor(c) {
    const s = String(c || "");
    return /^(#[0-9a-fA-F]{3,8}|rgba?\([\d\s.,%]+\)|hsla?\([\d\s.,%deg]+\)|[a-zA-Z]{3,20})$/.test(s) ? s : "#38bdf8";
  }

  function fallbackSanitizeIdent(raw) {
    let s = String(raw || "")
      .replace(/[^A-Za-z0-9_]+/g, "_")
      .replace(/^_+|_+$/g, "");
    if (!s) s = "motif";
    if (/^[0-9]/.test(s)) s = "m_" + s;
    return s;
  }

  function motifLabelOf(m) {
    if (typeof m === "string") return m;
    if (m && typeof m === "object") {
      return String(m.label ?? m.name ?? m.id ?? "");
    }
    return "";
  }

  function scanRegionOf(scanRes, fallbackRegion = null) {
    if (scanRes?.region && typeof scanRes.region === "object") {
      return {
        chrom: String(scanRes.region.chrom ?? "chr1"),
        start: Math.max(0, Math.trunc(Number(scanRes.region.start) || 0)),
        end: Math.trunc(Number(scanRes.region.end) || 0),
      };
    }
    if (scanRes && scanRes.chrom != null) {
      return {
        chrom: String(scanRes.chrom),
        start: Math.max(0, Math.trunc(Number(scanRes.start) || 0)),
        end: Math.trunc(Number(scanRes.end) || 0),
      };
    }
    if (fallbackRegion && typeof fallbackRegion === "object") {
      return {
        chrom: String(fallbackRegion.chrom ?? "chr1"),
        start: Math.max(0, Math.trunc(Number(fallbackRegion.start) || 0)),
        end: Math.trunc(Number(fallbackRegion.end) || 0),
      };
    }
    return { chrom: "chr1", start: 0, end: 1 };
  }

  function assignMotifColors(motifs) {
    const out = {};
    let idx = 0;
    for (const m of Array.isArray(motifs) ? motifs : []) {
      const label = motifLabelOf(m);
      if (!label || Object.prototype.hasOwnProperty.call(out, label)) continue;
      out[label] = MOTIF_HIT_PALETTE[idx % MOTIF_HIT_PALETTE.length];
      idx += 1;
    }
    return out;
  }

  function cleanTsvCell(v) {
    if (v === null || v === undefined) return "";
    return String(v).replace(/[\t\r\n]+/g, " ");
  }

  function filterScanHits(scanRes, filterMotif = null) {
    const hits = Array.isArray(scanRes?.hits) ? scanRes.hits : [];
    if (!filterMotif) return hits;
    return hits.filter((h) => h && h.motif === filterMotif);
  }

  function buildMoodspyTsv(scanRes, filterMotif = null) {
    const header = "chrom\tstart\tend\tmotif\tmotif_name\tstrand\tscore\tpvalue\tthreshold\tseq\tmatch_seq";
    const hits = filterScanHits(scanRes, filterMotif);
    const fallbackChrom = scanRes?.region?.chrom ?? scanRes?.chrom ?? "";
    const lines = [header];
    for (const h of hits) {
      if (!h) continue;
      lines.push(
        [
          cleanTsvCell(h.chrom ?? fallbackChrom),
          cleanTsvCell(h.start ?? ""),
          cleanTsvCell(h.end ?? ""),
          cleanTsvCell(h.motif ?? ""),
          cleanTsvCell(h.motif_name ?? ""),
          cleanTsvCell(h.strand ?? ""),
          cleanTsvCell(h.score ?? ""),
          cleanTsvCell(h.pvalue ?? ""),
          cleanTsvCell(h.threshold ?? ""),
          cleanTsvCell(h.seq ?? ""),
          cleanTsvCell(h.match_seq ?? ""),
        ].join("\t")
      );
    }
    return lines.join("\n") + "\n";
  }

  function buildMoodspyBed(scanRes, filterMotif = null) {
    const hits = filterScanHits(scanRes, filterMotif);
    if (hits.length === 0) return "";
    const fallbackChrom = scanRes?.region?.chrom ?? scanRes?.chrom ?? "";
    const lines = [];
    for (const h of hits) {
      if (!h) continue;
      const motifCol = String(h.motif ?? "").replace(/\s+/g, "_");
      lines.push(
        [
          String(h.chrom ?? fallbackChrom).replace(/\s+/g, "_"),
          String(h.start ?? ""),
          String(h.end ?? ""),
          motifCol,
          String(h.score ?? ""),
          String(h.strand === "-" ? "-" : "+"),
        ].join("\t")
      );
    }
    return lines.join("\n") + "\n";
  }

  function buildMoodspyPythonSnippet(scanRes, opts = {}) {
    const U = getUtils();
    const pyCommentText = opts.pyCommentText || U.pyCommentText || fallbackPyCommentText;
    const region = scanRegionOf(scanRes, opts.region);
    const chrom = region.chrom;
    const start = region.start;
    const end = region.end > start ? region.end : start + 1;

    const nestedParams = scanRes?.params && typeof scanRes.params === "object" ? scanRes.params : {};
    const optParams = opts.params && typeof opts.params === "object" ? opts.params : {};

    const pRaw = Number(
      optParams.p_cutoff ?? nestedParams.p_cutoff ?? scanRes?.p_cutoff ?? opts.pCutoff ?? DEFAULT_P_CUTOFF
    );
    const pCutoff = Number.isFinite(pRaw) && pRaw > 0 && pRaw <= 1 ? String(pRaw) : "5e-5";

    let bg = optParams.bg ?? nestedParams.bg;
    if (bg === undefined || bg === null) {
      if (scanRes?.bg_mode === "even" || scanRes?.bg_mode === "subject") {
        bg = scanRes.bg_mode;
      } else if (Array.isArray(scanRes?.background) && scanRes.background.length === 4) {
        bg = scanRes.background;
      } else {
        bg = opts.bg ?? "even";
      }
    }

    const removeOverlaps = String(
      optParams.remove_overlaps ??
        nestedParams.remove_overlaps ??
        scanRes?.remove_overlaps ??
        opts.removeOverlaps ??
        "opposite"
    );
    const strandMode = String(
      optParams.strand_mode ?? nestedParams.strand_mode ?? scanRes?.strand_mode ?? opts.strandMode ?? "both"
    );

    const dbPath = opts.dbPath ?? scanRes?.db_path ?? "db";
    const datasets = Array.isArray(opts.datasets) ? opts.datasets : [];
    const collectionPath = opts.collectionPath ? String(opts.collectionPath) : "";
    const motifLabels = Array.isArray(opts.motifLabels) ? opts.motifLabels.map((l) => String(l)) : null;
    const pssms = Array.isArray(opts.pssms)
      ? opts.pssms.filter((p) => p && Array.isArray(p.matrix) && p.matrix.length > 0)
      : [];

    const needsNp = Array.isArray(bg) || (!collectionPath && pssms.length > 0);
    const imports = [];
    if (needsNp) imports.push("import numpy as np");
    imports.push("import moodspy as mpy");
    imports.push("import pymisha as pm");

    const lines = [
      `# Reproducible moodspy scan for ${pyCommentText(chrom)}:${start}-${end}`,
      ...imports,
      "",
      `pm.gsetroot(${JSON.stringify(String(dbPath))})`,
      ...datasets.map((ds) => `pm.gdataset_load(${JSON.stringify(String(ds))})`),
      `vp = pm.gintervals(${JSON.stringify(chrom)}, ${start}, ${end})`,
      "seq = str(pm.gseq_extract(vp)[0])",
      "",
    ];

    if (collectionPath) {
      lines.push(`motifs = mpy.read_motifs(${JSON.stringify(collectionPath)})`);
      const total = Number(opts.totalCollectionMotifs);
      const isSubset =
        motifLabels &&
        motifLabels.length > 0 &&
        !(Number.isFinite(total) && total > 0 && motifLabels.length >= total);
      if (isSubset) {
        lines.push(`selected = {${motifLabels.map((l) => JSON.stringify(l)).join(", ")}}`);
        lines.push("motifs = [m for m in motifs if m.label in selected or m.id in selected or m.name in selected]");
      }
    } else if (pssms.length > 0) {
      const entry = (x) => (Number.isFinite(Number(x)) ? String(Number(x)) : "0.25");
      lines.push("motifs = [");
      for (const p of pssms) {
        const pid = String(p.id ?? p.name ?? "motif");
        const pname = String(p.name ?? p.id ?? pid);
        lines.push(`    mpy.Motif.from_probabilities(  # ${pyCommentText(pname)}`);
        lines.push("        np.array([");
        for (const row of p.matrix) {
          lines.push(`            [${[0, 1, 2, 3].map((i) => entry(row?.[i])).join(", ")}],`);
        }
        lines.push("        ], dtype=float).T,");
        lines.push(`        id=${JSON.stringify(pid)},`);
        lines.push(`        name=${JSON.stringify(pname)},`);
        lines.push("        nsites=100,");
        lines.push("    ),");
      }
      lines.push("]");
    } else {
      lines.push('# motifs = mpy.read_motifs("<your_motifs.jaspar>")');
      lines.push("motifs = []");
    }

    let bgArg;
    if (Array.isArray(bg) && bg.length === 4) {
      const bgVals = bg.map((x) => (Number.isFinite(Number(x)) ? String(Number(x)) : "0.25"));
      bgArg = `np.array([${bgVals.join(", ")}], dtype=float)`;
    } else if (bg === "subject") {
      bgArg = '"subject"';
    } else if (bg === "even") {
      bgArg = '"even"';
    } else if (typeof bg === "string" && bg.trim()) {
      bgArg = JSON.stringify(bg.trim());
    } else {
      bgArg = '"even"';
    }

    lines.push("");
    lines.push(`hits = mpy.match_motifs(motifs, [seq], bg=${bgArg}, p_cutoff=${pCutoff}, out="positions")`);
    lines.push(`hits["chrom"] = ${JSON.stringify(chrom)}`);
    lines.push(`hits["start"] += ${start}`);
    lines.push(`hits["end"] += ${start}`);

    if (strandMode === "fwd") {
      lines.push('hits = hits[hits["strand"] == "+"].reset_index(drop=True)');
    } else if (strandMode === "rev") {
      lines.push('hits = hits[hits["strand"] == "-"].reset_index(drop=True)');
    }

    if (removeOverlaps && removeOverlaps !== "none") {
      lines.push(`hits = mpy.remove_overlaps(hits, strands=${JSON.stringify(removeOverlaps)})`);
    }

    lines.push("print(hits.head(20))");
    return lines.join("\n") + "\n";
  }

  function formatPValue(pv) {
    if (pv === null || pv === undefined || pv === "") return "--";
    const n = Number(pv);
    if (!Number.isFinite(n)) return String(pv);
    if (n === 0) return "0";
    if (n < 0.001) return n.toExponential(2);
    return n.toPrecision(3);
  }

  function formatScore(sc) {
    const n = Number(sc);
    return Number.isFinite(n) ? n.toFixed(2) : "--";
  }

  function stripMotifExt(filename) {
    return String(filename || "")
      .replace(/\.gz$/i, "")
      .replace(/\.(jaspar|meme|motif|pfm|pcm|pwm|transfac|homer|txt)$/i, "");
  }

  function sortHits(hits, sortBy) {
    const arr = Array.isArray(hits) ? hits.slice() : [];
    const numOr = (v, fallback) => {
      const n = Number(v);
      return Number.isFinite(n) ? n : fallback;
    };
    arr.sort((a, b) => {
      if (sortBy === "pvalue") {
        const dp = numOr(a.pvalue, Infinity) - numOr(b.pvalue, Infinity);
        if (dp !== 0) return dp;
        return numOr(b.score, -Infinity) - numOr(a.score, -Infinity);
      }
      if (sortBy === "pos") {
        const ds = numOr(a.start, 0) - numOr(b.start, 0);
        if (ds !== 0) return ds;
        const de = numOr(a.end, 0) - numOr(b.end, 0);
        if (de !== 0) return de;
        return String(a.motif || "").localeCompare(String(b.motif || ""));
      }
      if (sortBy === "motif") {
        const dm = String(a.motif || "").localeCompare(String(b.motif || ""));
        if (dm !== 0) return dm;
        const ds = numOr(a.start, 0) - numOr(b.start, 0);
        if (ds !== 0) return ds;
        return numOr(b.score, -Infinity) - numOr(a.score, -Infinity);
      }
      // Default: score descending
      const dc = numOr(b.score, -Infinity) - numOr(a.score, -Infinity);
      if (dc !== 0) return dc;
      return numOr(a.start, 0) - numOr(b.start, 0);
    });
    return arr;
  }

  async function readUploadedMotifFile(file) {
    const isGz = /\.gz$/i.test(file.name || "");
    if (!isGz) {
      return await new Promise((resolve, reject) => {
        const reader = new FileReader();
        reader.onload = () => resolve(String(reader.result || ""));
        reader.onerror = () => reject(reader.error || new Error("Failed to read file"));
        reader.readAsText(file);
      });
    }
    if (typeof DecompressionStream !== "function") {
      throw new Error("This browser cannot decompress .gz files client-side; decompress first or load by server path.");
    }
    const buf = await file.arrayBuffer();
    const ds = new DecompressionStream("gzip");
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
            if (total > MAX_GZ_BYTES) {
              overflow = true;
              await reader.cancel("Decompressed motif file exceeded 20 MB limit").catch(() => {});
              await writer.abort("Decompressed motif file exceeded 20 MB limit").catch(() => {});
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
        .write(new Uint8Array(buf))
        .then(() => writer.close())
        .catch(async (err) => {
          await reader.cancel(err).catch(() => {});
          if (overflow) return null;
          throw err;
        });
    const [, decompressed] = await Promise.all([writeAll(), readChunks()]);
    if (overflow || !decompressed) {
      throw new Error("Decompressed motif file exceeded 20 MB limit.");
    }
    return new TextDecoder().decode(decompressed);
  }

  function create(ctx) {
    const { state } = ctx;
    const U = getUtils();
    const esc = (s) => (ctx.escapeHtml || U.escapeHtml || fallbackEscapeHtml)(s);
    const safeColor = (c) => (ctx.safeColor || U.safeColor || fallbackSafeColor)(c);
    const sanitizeIdent = (s) => (ctx.sanitizeIdent || U.sanitizeIdent || fallbackSanitizeIdent)(s);
    const byId = (id) => (typeof document !== "undefined" ? document.getElementById(id) : null);

    let editingTrackId = null;
    let lastModalTrackId = undefined;
    let activeSource = "browser";
    let userPickedSource = false;
    let cachedDbPath = null;
    let cachedColSigs = {};
    let collectionMotifCache = {};
    let selectedIds = new Set();
    let selectAllMode = false;
    let browserSelectionInit = false;
    let lastScanResult = null;
    let lastScanParams = null;
    let lastScanSource = "browser";
    let lastScanPssmIds = [];
    let lastScanMotifLabels = null;
    let lastScanSelectAll = false;
    let activeMotifFilter = null;
    let sortBy = "score";
    let listFilterText = "";
    let fetchSeq = 0;

    function getServerPathInput() {
      return (
        byId("mspy-server-path") ||
        byId("mspy-path-input") ||
        byId("mspy-dir-path") ||
        byId("mspy-server-path-row")?.querySelector('input[type="text"], input:not([type])') ||
        null
      );
    }

    function getServerAliasInput() {
      return byId("mspy-path-alias") || byId("mspy-load-alias") || null;
    }

    function setError(elId, msg) {
      const node = byId(elId);
      if (!node) return;
      if (!msg) {
        node.textContent = "";
        node.classList.add("hidden");
        return;
      }
      node.textContent = msg;
      node.classList.remove("hidden");
    }

    function collectionsList() {
      return Array.isArray(state.meta?.motif_collections) ? state.meta.motif_collections : [];
    }

    function collectionIdOf(c) {
      return String(c?.id ?? c?.collection_id ?? "");
    }

    function findCollection(cid) {
      return collectionsList().find((c) => collectionIdOf(c) === cid) || null;
    }

    function syncDelCollectionButton() {
      const delBtn = byId("btn-mspy-del-col");
      if (!delBtn) return;
      const isBrowser = activeSource === "browser";
      delBtn.disabled = isBrowser;
      delBtn.classList.toggle("hidden", isBrowser);
    }

    function updateRegionSizeLabel() {
      const input = byId("mspy-region-input");
      const sizeEl = byId("mspy-region-size");
      if (!sizeEl || !input) return;
      const parsed = ctx.parseRegionText?.(input.value, state.chrom, state.chromSizes);
      if (parsed) {
        input.classList.remove("invalid");
        sizeEl.textContent = `${(parsed.end - parsed.start).toLocaleString()} bp`;
      } else {
        input.classList.add("invalid");
        sizeEl.textContent = "Invalid region";
      }
    }

    function syncPcutoffPreset(valStr) {
      const preset = byId("mspy-pcutoff-preset");
      if (!preset) return;
      const trimmed = String(valStr ?? "").trim();
      const match = [...preset.options].find((o) => o.value !== "custom" && o.value === trimmed);
      if (match) {
        preset.value = match.value;
        return;
      }
      const numVal = Number(trimmed);
      const numMatch =
        Number.isFinite(numVal) &&
        [...preset.options].find((o) => o.value !== "custom" && Math.abs(Number(o.value) - numVal) <= 1e-12);
      preset.value = numMatch ? numMatch.value : "custom";
    }

    function renderSourceSelect() {
      const sel = byId("mspy-source-select");
      if (!sel) return;
      const browserCount = (state.meta?.pssms || []).length;
      const cols = collectionsList();
      const opts = [`<option value="browser">Browser Motifs (${browserCount})</option>`];
      for (const c of cols) {
        const cid = collectionIdOf(c);
        if (!cid) continue;
        const cname = String(c.name || c.alias || cid);
        const cnt = c.n_motifs ?? c.count ?? (collectionMotifCache[cid]?.length ?? null);
        const label = cnt !== null && cnt !== undefined ? `${cname} (${cnt})` : cname;
        opts.push(`<option value="${esc(cid)}">${esc(label)}</option>`);
      }
      sel.innerHTML = opts.join("");
      if (activeSource !== "browser" && !findCollection(activeSource)) {
        activeSource = "browser";
      }
      sel.value = activeSource;
      syncDelCollectionButton();
    }

    function currentSourceItems() {
      if (activeSource === "browser") {
        return (state.meta?.pssms || []).map((p) => ({
          key: String(p.id),
          id: String(p.id),
          name: String(p.name || p.id),
          label: String(p.name || p.id),
          length: p.length,
          consensus: p.consensus || "",
        }));
      }
      const list = collectionMotifCache[activeSource];
      return Array.isArray(list) ? list : [];
    }

    function updateSelCount() {
      const cntEl = byId("mspy-sel-count");
      if (!cntEl) return;
      const allItems = currentSourceItems();
      if (activeSource !== "browser" && selectAllMode) {
        cntEl.textContent = `All ${allItems.length.toLocaleString()} motifs`;
      } else if (allItems.length > 0) {
        cntEl.textContent = `${selectedIds.size} / ${allItems.length.toLocaleString()} selected`;
      } else {
        cntEl.textContent = "0 selected";
      }
    }

    async function ensureCollectionMotifs(cid) {
      if (!cid || cid === "browser") return [];
      if (Array.isArray(collectionMotifCache[cid])) return collectionMotifCache[cid];
      const seq = ++fetchSeq;
      const box = byId("mspy-pwm-list");
      if (box) {
        box.innerHTML = `<div class="mspy-pwm-empty">Loading motifs\u2026</div>`;
      }
      try {
        const res = await ctx.apiJson(
          `/api/moodspy/collections/${encodeURIComponent(cid)}/motifs?limit=5000`
        );
        const raw = Array.isArray(res) ? res : Array.isArray(res?.motifs) ? res.motifs : [];
        const items = raw.map((m) => {
          const label = String(m.label ?? m.name ?? m.id ?? "");
          return {
            key: label,
            id: String(m.id ?? label),
            name: String(m.name ?? m.id ?? label),
            label,
            length: m.length,
            consensus: m.consensus || "",
          };
        });
        collectionMotifCache[cid] = items;
        if (seq !== fetchSeq || activeSource !== cid) return items;
        return items;
      } catch (err) {
        if (seq === fetchSeq && activeSource === cid) {
          setError("mspy-error", `Could not load motifs for collection: ${err.message}`);
          if (box) box.innerHTML = `<div class="mspy-pwm-empty">Failed to load motif list.</div>`;
        }
        return [];
      }
    }

    function renderMotifList() {
      updateSelCount();
      const box = byId("mspy-pwm-list");
      if (!box) return;
      const allItems = currentSourceItems();
      const q = listFilterText.trim().toLowerCase();
      const filtered = q
        ? allItems.filter(
            (m) =>
              m.label.toLowerCase().includes(q) ||
              m.name.toLowerCase().includes(q) ||
              m.id.toLowerCase().includes(q) ||
              (m.consensus || "").toLowerCase().includes(q)
          )
        : allItems;

      if (allItems.length === 0) {
        box.innerHTML =
          activeSource === "browser"
            ? `<div class="mspy-pwm-empty">No browser motifs loaded. Import motifs or switch source above.</div>`
            : `<div class="mspy-pwm-empty">No motifs in this collection.</div>`;
        return;
      }

      const parts = [];
      if (activeSource !== "browser" && selectAllMode) {
        parts.push(
          `<div class="mspy-pwm-empty">Scanning all ${allItems.length.toLocaleString()} motifs. Click any motif below to narrow to a subset.</div>`
        );
      } else if (filtered.length === 0) {
        parts.push(`<div class="mspy-pwm-empty">No motifs match "${esc(listFilterText)}".</div>`);
      }

      const shown = filtered.slice(0, MAX_RENDERED_MOTIFS);
      for (const m of shown) {
        const checked = selectAllMode ? false : selectedIds.has(m.key);
        const sub = m.consensus ? `${m.consensus}` : "";
        const lenTag = m.length ? `${m.length} bp` : "";
        parts.push(`
          <label class="mspy-pwm-item${checked ? " is-selected" : ""}">
            <input type="checkbox" class="mspy-motif-cb" data-mkey="${esc(m.key)}"${checked ? " checked" : ""} />
            <span class="mspy-pwm-name" title="${esc(m.label)}">${esc(m.label)}</span>
            ${sub ? `<span class="mspy-pwm-sub">${esc(sub)}</span>` : ""}
            ${lenTag ? `<span class="mspy-pwm-meta">${esc(lenTag)}</span>` : ""}
          </label>
        `);
      }
      if (filtered.length > MAX_RENDERED_MOTIFS) {
        parts.push(
          `<div class="mspy-pwm-empty">Showing first ${MAX_RENDERED_MOTIFS} of ${filtered.length.toLocaleString()} motifs \u2014 type to filter.</div>`
        );
      }
      box.innerHTML = parts.join("");

      box.querySelectorAll(".mspy-motif-cb").forEach((cb) => {
        cb.addEventListener("change", () => {
          const key = cb.dataset.mkey;
          if (!key) return;
          if (selectAllMode) {
            selectAllMode = false;
            selectedIds = new Set();
            if (cb.checked) selectedIds.add(key);
            renderMotifList();
            return;
          }
          if (cb.checked) selectedIds.add(key);
          else selectedIds.delete(key);
          cb.closest(".mspy-pwm-item")?.classList.toggle("is-selected", cb.checked);
          updateSelCount();
        });
      });
    }

    async function switchSource(newSource, opts = {}) {
      activeSource = newSource || "browser";
      syncDelCollectionButton();
      const sel = byId("mspy-source-select");
      if (sel && sel.value !== activeSource) sel.value = activeSource;
      setError("mspy-error", "");

      if (activeSource === "browser") {
        selectAllMode = false;
        if (Array.isArray(opts.selectedKeys)) {
          selectedIds = new Set(opts.selectedKeys.map(String));
          browserSelectionInit = true;
        } else if (!browserSelectionInit) {
          selectedIds = new Set((state.meta?.pssms || []).map((p) => String(p.id)));
          browserSelectionInit = true;
        } else {
          const valid = new Set((state.meta?.pssms || []).map((p) => String(p.id)));
          selectedIds = new Set([...selectedIds].filter((id) => valid.has(id)));
          if (selectedIds.size === 0 && valid.size > 0) {
            selectedIds = valid;
          }
        }
        renderMotifList();
        return;
      }

      const items = await ensureCollectionMotifs(activeSource);
      if (activeSource !== newSource) return;
      if (opts.forceSelectAll) {
        selectAllMode = true;
        selectedIds = new Set();
      } else if (Array.isArray(opts.selectedKeys) && opts.selectedKeys.length > 0) {
        selectAllMode = false;
        selectedIds = new Set(opts.selectedKeys.map(String));
      } else if (items.length > LARGE_COLLECTION_THRESHOLD) {
        selectAllMode = true;
        selectedIds = new Set();
      } else {
        selectAllMode = false;
        selectedIds = new Set(items.map((m) => m.key));
      }
      renderMotifList();
    }

    function currentScanParams() {
      const pInput = byId("mspy-pcutoff-input");
      const rawP = Number(pInput ? pInput.value : DEFAULT_P_CUTOFF);
      const pCutoff = Number.isFinite(rawP) ? rawP : DEFAULT_P_CUTOFF;
      const bgVal = byId("mspy-bg-select")?.value || "even";
      const removeOverlaps = byId("mspy-overlap-select")?.value || "opposite";
      const strandMode = byId("mspy-strand-select")?.value || "both";
      return {
        p_cutoff: pCutoff,
        bg: bgVal,
        remove_overlaps: removeOverlaps,
        strand_mode: strandMode,
        max_hits: 2000,
      };
    }

    function applyParamsToInputs(sp) {
      if (!sp || typeof sp !== "object") return;
      const pInput = byId("mspy-pcutoff-input");
      if (pInput && sp.p_cutoff != null && Number.isFinite(Number(sp.p_cutoff))) {
        pInput.value = String(sp.p_cutoff);
        syncPcutoffPreset(pInput.value);
      }
      const bgSel = byId("mspy-bg-select");
      if (bgSel && typeof sp.bg === "string") {
        if ([...bgSel.options].some((o) => o.value === sp.bg)) bgSel.value = sp.bg;
      }
      const ovSel = byId("mspy-overlap-select");
      if (ovSel && typeof sp.remove_overlaps === "string") {
        if ([...ovSel.options].some((o) => o.value === sp.remove_overlaps)) ovSel.value = sp.remove_overlaps;
      }
      const stSel = byId("mspy-strand-select");
      if (stSel && typeof sp.strand_mode === "string") {
        if ([...stSel.options].some((o) => o.value === sp.strand_mode)) stSel.value = sp.strand_mode;
      }
    }

    function updateResultButtons() {
      const hasRes = Boolean(lastScanResult);
      byId("mspy-results")?.classList.toggle("hidden", !hasRes);
      byId("mspy-summary-bar")?.classList.toggle("hidden", !hasRes);
      const plotBtn = byId("btn-mspy-plot-track");
      if (plotBtn) {
        plotBtn.disabled = !hasRes;
        plotBtn.textContent = editingTrackId ? "Update Multi-Motif Track" : "+ Plot Multi-Motif Track";
      }
      for (const bid of ["btn-mspy-copy-tsv", "btn-mspy-copy-bed", "btn-mspy-copy-code"]) {
        const b = byId(bid);
        if (b) b.disabled = !hasRes;
      }
    }

    function renderMotifChips() {
      const box = byId("mspy-motif-chips");
      if (!box) return;
      if (!lastScanResult) {
        box.innerHTML = "";
        return;
      }
      const hits = Array.isArray(lastScanResult.hits) ? lastScanResult.hits : [];
      const counts = {};
      for (const h of hits) {
        if (!h || !h.motif) continue;
        counts[h.motif] = (counts[h.motif] || 0) + 1;
      }
      const colorMap = {};
      for (const m of Array.isArray(lastScanResult.motifs) ? lastScanResult.motifs : []) {
        const lbl = motifLabelOf(m);
        if (lbl) colorMap[lbl] = safeColor(m.color || "#38bdf8");
      }
      const labels = Object.keys(counts).sort((a, b) => counts[b] - counts[a] || a.localeCompare(b));
      const parts = [
        `<button type="button" class="mspy-chip${activeMotifFilter === null ? " active" : ""}" data-mfilter="">` +
          `All <span class="mspy-chip-count">${hits.length}</span>` +
        `</button>`,
      ];
      for (const lbl of labels) {
        const col = safeColor(colorMap[lbl] || "#38bdf8");
        const active = activeMotifFilter === lbl ? " active" : "";
        parts.push(
          `<button type="button" class="mspy-chip${active}" data-mfilter="${esc(lbl)}">` +
            `<span class="mspy-chip-dot" style="background:${col};"></span>` +
            `${esc(lbl)} <span class="mspy-chip-count">${counts[lbl]}</span>` +
          `</button>`
        );
      }
      box.innerHTML = parts.join("");
      box.querySelectorAll(".mspy-chip").forEach((btn) => {
        btn.addEventListener("click", () => {
          const val = btn.dataset.mfilter || "";
          activeMotifFilter = val || null;
          renderMotifChips();
          renderSummaryBar();
          renderHitsTable();
        });
      });
    }

    function renderSummaryBar() {
      const bar = byId("mspy-summary-bar");
      if (!bar) return;
      if (!lastScanResult) {
        bar.textContent = "";
        bar.classList.add("hidden");
        return;
      }
      bar.classList.remove("hidden");
      const allHits = Array.isArray(lastScanResult.hits) ? lastScanResult.hits : [];
      const shownHits = filterScanHits(lastScanResult, activeMotifFilter);
      const nScanned =
        lastScanResult.n_motifs_scanned ??
        (Array.isArray(lastScanResult.motifs) ? lastScanResult.motifs.length : 0);
      const nHit = lastScanResult.n_motifs_hit ?? new Set(allHits.map((h) => h?.motif).filter(Boolean)).size;
      const reg = scanRegionOf(lastScanResult);
      const span = Math.max(0, reg.end - reg.start);
      const parts = [
        `${shownHits.length}${activeMotifFilter ? ` of ${allHits.length}` : ""} hit${shownHits.length === 1 ? "" : "s"}`,
      ];
      if (activeMotifFilter) parts.push(`motif: ${activeMotifFilter}`);
      else parts.push(`${nHit}/${nScanned} motif${nScanned === 1 ? "" : "s"} hit`);
      parts.push(`${reg.chrom}:${reg.start}-${reg.end} (${span.toLocaleString()} bp)`);
      if (lastScanResult.p_cutoff != null) parts.push(`p <= ${lastScanResult.p_cutoff}`);
      if (lastScanResult.bg_mode) parts.push(`bg: ${lastScanResult.bg_mode}`);
      if (lastScanResult.truncated) {
        const total = lastScanResult.total_hits ?? allHits.length;
        parts.push(`truncated (${allHits.length} of ${total})`);
      }
      bar.textContent = parts.join(" \u2022 ");
    }

    function renderHitsTable() {
      const tbody = byId("mspy-hits-tbody");
      if (!tbody) return;
      if (!lastScanResult) {
        tbody.innerHTML = "";
        return;
      }
      const filtered = filterScanHits(lastScanResult, activeMotifFilter);
      const sorted = sortHits(filtered, sortBy);
      if (sorted.length === 0) {
        tbody.innerHTML = `<tr><td colspan="7" class="mspy-pwm-empty">No motif hits found at this cutoff.</td></tr>`;
        return;
      }
      tbody.innerHTML = sorted
        .map((h, i) => {
          const col = safeColor(h.color || "#38bdf8");
          const canTrack = Boolean((h.pssm_id && state.pssmMap?.[h.pssm_id]) || lastScanSource !== "browser");
          const strandCls = h.strand === "-" ? "mspy-hit-strand-minus" : "mspy-hit-strand-plus";
          const seqText = h.match_seq || h.seq || "";
          // Column order matches #mspy-hits-table header: Motif | Coordinates | Strand | Matched Seq | Score | p-value | Actions
          return `
            <tr data-hidx="${i}">
              <td>
                <span class="mspy-hit-motif" title="${esc(h.motif_name || h.motif)}">
                  <span class="mspy-chip-dot" style="background:${col};"></span>
                  ${esc(h.motif)}
                </span>
              </td>
              <td class="mspy-hit-seq">${esc(h.chrom)}:${esc(h.start)}-${esc(h.end)}</td>
              <td class="${strandCls}">${esc(h.strand)}</td>
              <td class="mspy-hit-seq" title="${esc(h.seq && h.match_seq && h.seq !== h.match_seq ? `genomic: ${h.seq}` : seqText)}">${esc(seqText)}</td>
              <td class="num">${esc(formatScore(h.score))}</td>
              <td class="num">${esc(formatPValue(h.pvalue))}</td>
              <td>
                <div class="mspy-hit-actions">
                  <button type="button" class="mspy-mini-btn mspy-act-jump" data-hidx="${i}">Jump</button>
                  <button type="button" class="mspy-mini-btn mspy-act-ko" data-hidx="${i}">KO</button>
                  <button type="button" class="mspy-mini-btn mspy-act-track" data-hidx="${i}"${canTrack ? "" : " disabled"}>+ Track</button>
                </div>
              </td>
            </tr>
          `;
        })
        .join("");

      tbody.querySelectorAll(".mspy-act-jump").forEach((btn) => {
        btn.addEventListener("click", () => {
          const h = sorted[Number(btn.dataset.hidx)];
          if (!h) return;
          closeMoodspyModal();
          ctx.navigateTo?.(
            h.chrom,
            Math.max(0, Math.trunc(Number(h.start)) - 250),
            Math.trunc(Number(h.end)) + 250,
            { pushHistory: true, immediate: true }
          );
        });
      });

      tbody.querySelectorAll(".mspy-act-ko").forEach((btn) => {
        btn.addEventListener("click", () => {
          const h = sorted[Number(btn.dataset.hidx)];
          if (!h) return;
          closeMoodspyModal();
          ctx.openModelModal?.("perturb", {
            chrom: h.chrom,
            start: Math.trunc(Number(h.start)),
            end: Math.trunc(Number(h.end)),
            name: `${sanitizeIdent(h.motif)}_KO_${Math.trunc(Number(h.start))}`,
          });
        });
      });

      tbody.querySelectorAll(".mspy-act-track").forEach((btn) => {
        btn.addEventListener("click", async () => {
          const h = sorted[Number(btn.dataset.hidx)];
          if (!h) return;
          setError("mspy-error", "");
          if (h.pssm_id && state.pssmMap?.[h.pssm_id]) {
            ctx.addPssmHitsTrack?.(h.pssm_id);
            ctx.setStatus?.(`Added ${h.motif} hits track`);
            return;
          }
          if (lastScanSource === "browser") {
            setError("mspy-error", `Browser motif "${h.motif}" is no longer available.`);
            return;
          }
          btn.disabled = true;
          btn.textContent = "\u2026";
          try {
            const res = await ctx.apiJson("/api/moodspy/collections/promote", {
              method: "POST",
              headers: { "Content-Type": "application/json" },
              body: JSON.stringify({ collection_id: lastScanSource, label: h.motif }),
            });
            if (Array.isArray(res?.pssms)) {
              state.meta.pssms = res.pssms;
              state.pssmMap = Object.fromEntries(res.pssms.map((p) => [p.id, p]));
            } else if (res?.pssm) {
              state.meta.pssms = [
                ...(state.meta.pssms || []).filter((p) => p.id !== res.pssm.id),
                res.pssm,
              ];
              state.pssmMap[res.pssm.id] = res.pssm;
            }
            ctx.renderSidebar?.();
            renderSourceSelect();
            if (res?.pssm?.id) {
              h.pssm_id = res.pssm.id;
              ctx.addPssmHitsTrack?.(res.pssm.id);
              ctx.setStatus?.(`Promoted ${h.motif} & added hits track`);
            }
          } catch (err) {
            setError("mspy-error", `Could not promote motif "${h.motif}": ${err.message}`);
          } finally {
            btn.disabled = false;
            btn.textContent = "+ Track";
          }
        });
      });
    }

    function applyColorsToScanResult(res) {
      const motifs = Array.isArray(res?.motifs) ? res.motifs : [];
      const hits = Array.isArray(res?.hits) ? res.hits : [];
      const colorInput = motifs.length > 0 ? motifs : hits.map((h) => h?.motif).filter(Boolean);
      const colorMap = assignMotifColors(colorInput);
      for (const m of motifs) {
        const lbl = motifLabelOf(m);
        if (lbl) m.color = m.color || colorMap[lbl] || MOTIF_HIT_PALETTE[0];
      }
      for (const h of hits) {
        if (!h) continue;
        h.color = colorMap[h.motif] || h.color || MOTIF_HIT_PALETTE[0];
      }
      return colorMap;
    }

    async function openMoodspyModal(opts = {}) {
      const modal = byId("moodspy-modal");
      if (!modal) return;
      ctx.closeTopMenus?.();
      ctx.closeTrackPopover?.();
      setError("mspy-error", "");
      setError("mspy-load-error", "");

      const caps = state.meta?.moodspy || {};
      const avail = Boolean(caps.available);
      const banner = byId("moodspy-unavail-banner");
      if (banner) {
        banner.classList.toggle("hidden", avail);
        if (!avail) {
          banner.textContent =
            caps.error ||
            "moodspy is not installed on this server. Install moodspy or pass --moodspy-dir to enable region motif scanning.";
        }
      }
      const runBtn = byId("btn-mspy-run");
      if (runBtn) runBtn.disabled = !avail;

      const allowRuntimeLoad = caps.allow_runtime_load !== false && caps.allow_runtime_motifs_load !== false;
      const pathRow = byId("mspy-server-path-row");
      if (pathRow) {
        pathRow.classList.toggle("hidden", !allowRuntimeLoad);
      }

      const curDbPath = String(state.meta?.db_path || "");
      if (cachedDbPath !== null && cachedDbPath !== curDbPath) {
        collectionMotifCache = {};
        cachedColSigs = {};
        activeSource = "browser";
        userPickedSource = false;
        lastScanResult = null;
        lastScanParams = null;
        activeMotifFilter = null;
      }
      cachedDbPath = curDbPath;
      const nextSigs = {};
      for (const c of collectionsList()) {
        const cid = collectionIdOf(c);
        if (!cid) continue;
        const sig = `${c.path || ""}|${c.n_motifs ?? ""}|${c.source || ""}`;
        nextSigs[cid] = sig;
        if (cachedColSigs[cid] && cachedColSigs[cid] !== sig) {
          delete collectionMotifCache[cid];
        }
      }
      for (const cid of Object.keys(collectionMotifCache)) {
        if (!Object.prototype.hasOwnProperty.call(nextSigs, cid)) {
          delete collectionMotifCache[cid];
        }
      }
      cachedColSigs = nextSigs;

      editingTrackId = opts.trackId || null;
      const track = editingTrackId
        ? (state.tracks || []).find((t) => t.id === editingTrackId) || null
        : null;
      if (!track) editingTrackId = null;

      if (editingTrackId !== lastModalTrackId) {
        lastScanResult = null;
        lastScanParams = null;
        activeMotifFilter = null;
        lastModalTrackId = editingTrackId;
      }

      let region = null;
      let targetSource = "browser";
      let targetKeys = null;
      let forceSelectAll = false;

      if (track) {
        region = track.region || opts.region || state.region || { chrom: state.chrom, start: state.start, end: state.end };
        const sp = track.scanParams || {};
        applyParamsToInputs(sp);
        if (sp.collection_id) {
          if (findCollection(sp.collection_id)) {
            targetSource = sp.collection_id;
            if (Array.isArray(sp.motif_labels) && sp.motif_labels.length > 0) {
              targetKeys = sp.motif_labels;
            } else {
              forceSelectAll = true;
            }
          } else {
            targetSource = "browser";
            setError("mspy-error", `Previously scanned collection "${sp.collection_id}" is no longer loaded.`);
          }
        } else {
          targetSource = "browser";
          if (Array.isArray(sp.pssm_ids) && sp.pssm_ids.length > 0) {
            targetKeys = sp.pssm_ids;
          }
        }
        if (Array.isArray(track.hits)) {
          lastScanResult = {
            chrom: region.chrom,
            start: region.start,
            end: region.end,
            region: { ...region },
            p_cutoff: sp.p_cutoff,
            bg_mode: typeof sp.bg === "string" ? sp.bg : undefined,
            background: Array.isArray(sp.bg) ? sp.bg : undefined,
            remove_overlaps: sp.remove_overlaps,
            strand_mode: sp.strand_mode,
            motifs: Array.isArray(track.motifs) ? track.motifs.map((m) => ({ ...m })) : [],
            hits: track.hits.map((h) => ({ ...h })),
          };
          applyColorsToScanResult(lastScanResult);
          lastScanParams = { ...sp };
          lastScanSource = targetSource;
          lastScanPssmIds = Array.isArray(sp.pssm_ids) ? sp.pssm_ids.slice() : [];
          lastScanMotifLabels = Array.isArray(sp.motif_labels) ? sp.motif_labels.slice() : null;
          lastScanSelectAll = Boolean(forceSelectAll);
          activeMotifFilter = track.filterMotif || null;
        }
      } else {
        region = opts.region || state.region || { chrom: state.chrom, start: state.start, end: state.end };
        const cols = collectionsList();
        if (!userPickedSource && activeSource === "browser" && cols.length > 0) {
          targetSource = collectionIdOf(cols[0]) || "browser";
        } else {
          targetSource = activeSource;
        }
      }

      const regInput = byId("mspy-region-input");
      if (regInput && region) {
        regInput.value = `${region.chrom}:${region.start}-${region.end}`;
      }
      updateRegionSizeLabel();

      const sortSel = byId("mspy-sort-select");
      if (sortSel) sortSel.value = sortBy;

      const pInput = byId("mspy-pcutoff-input");
      if (pInput) syncPcutoffPreset(pInput.value);

      renderSourceSelect();
      updateResultButtons();
      renderMotifChips();
      renderSummaryBar();
      renderHitsTable();

      modal.classList.remove("hidden");
      await switchSource(targetSource, { selectedKeys: targetKeys, forceSelectAll });
    }

    function closeMoodspyModal() {
      byId("moodspy-modal")?.classList.add("hidden");
    }

    async function runScan() {
      setError("mspy-error", "");
      if (!state.meta?.moodspy?.available) {
        setError("mspy-error", "moodspy is not available on this server.");
        return null;
      }
      const regInput = byId("mspy-region-input");
      const region = ctx.parseRegionText?.(regInput ? regInput.value : "", state.chrom, state.chromSizes);
      if (!region) {
        setError("mspy-error", "Enter a valid genomic region (e.g. chr1:1000-5000).");
        return null;
      }
      const params = currentScanParams();
      if (!Number.isFinite(params.p_cutoff) || params.p_cutoff < 1e-10 || params.p_cutoff > 0.1) {
        setError("mspy-error", "p-value cutoff must be between 1e-10 and 0.1.");
        return null;
      }

      const body = {
        chrom: region.chrom,
        start: region.start,
        end: region.end,
        p_cutoff: params.p_cutoff,
        bg: params.bg,
        remove_overlaps: params.remove_overlaps,
        strand_mode: params.strand_mode,
        max_hits: params.max_hits,
      };
      let reqPssmIds = [];
      let reqMotifLabels = null;
      let reqSelectAll = false;

      if (activeSource === "browser") {
        reqPssmIds = [...selectedIds];
        if (reqPssmIds.length === 0) {
          setError("mspy-error", "Select at least one browser motif to scan.");
          return null;
        }
        body.pssm_ids = reqPssmIds;
      } else {
        if (!selectAllMode && selectedIds.size === 0) {
          setError("mspy-error", "Select at least one motif (or click All) to scan.");
          return null;
        }
        reqSelectAll = selectAllMode;
        reqMotifLabels = selectAllMode ? null : [...selectedIds];
        body.collection_id = activeSource;
        body.motif_labels = reqMotifLabels;
      }

      const runBtn = byId("btn-mspy-run");
      if (runBtn) {
        runBtn.disabled = true;
        runBtn.textContent = "Scanning\u2026";
      }
      try {
        const res = await ctx.apiJson("/api/moodspy/scan", {
          method: "POST",
          headers: { "Content-Type": "application/json" },
          body: JSON.stringify(body),
        });
        applyColorsToScanResult(res);
        lastScanResult = res;
        lastScanParams = {
          p_cutoff: params.p_cutoff,
          bg: params.bg,
          remove_overlaps: params.remove_overlaps,
          strand_mode: params.strand_mode,
          max_hits: params.max_hits,
          collection_id: activeSource === "browser" ? null : activeSource,
          collection_path: activeSource === "browser" ? null : (findCollection(activeSource)?.path || null),
          pssm_ids: activeSource === "browser" ? reqPssmIds : [],
          motif_labels: activeSource === "browser" ? null : reqMotifLabels,
        };
        lastScanSource = activeSource;
        lastScanPssmIds = reqPssmIds;
        lastScanMotifLabels = reqMotifLabels;
        lastScanSelectAll = reqSelectAll;
        activeMotifFilter = null;

        updateResultButtons();
        renderMotifChips();
        renderSummaryBar();
        renderHitsTable();
        const nHits = Array.isArray(res?.hits) ? res.hits.length : 0;
        ctx.setStatus?.(`moodspy scan complete: ${nHits} hit${nHits === 1 ? "" : "s"} in ${region.chrom}:${region.start}-${region.end}`);
        return res;
      } catch (err) {
        setError("mspy-error", err.message || String(err));
        return null;
      } finally {
        if (runBtn) {
          runBtn.disabled = !state.meta?.moodspy?.available;
          runBtn.textContent = "Run Scan";
        }
      }
    }

    function applyCollectionsUpdate(res, fallbackSource = null) {
      if (Array.isArray(res?.collections)) {
        if (!state.meta) state.meta = {};
        state.meta.motif_collections = res.collections;
      }
      const loaded = Array.isArray(res?.loaded) ? res.loaded[0] : res?.loaded;
      const newId = loaded ? collectionIdOf(loaded) : fallbackSource;
      if (newId) delete collectionMotifCache[newId];
      renderSourceSelect();
      return newId || null;
    }

    function renderDiscoverBox(res) {
      const box = byId("mspy-discover-box");
      if (!box) return;
      const files = Array.isArray(res?.files) ? res.files : Array.isArray(res?.items) ? res.items : [];
      if (files.length === 0) {
        box.innerHTML = `<div class="mspy-pwm-empty">No motif files found in this directory.</div>`;
        box.classList.remove("hidden");
        return;
      }
      box.innerHTML =
        `<div class="db-discover-group">Motif files (${files.length}) \u2014 click to select</div>` +
        files
          .map((f, i) => {
            const name = String(f.name || f.path || "");
            const path = String(f.path || "");
            const badge = f.format || (f.size_mb != null ? `${f.size_mb} MB` : "");
            return `
              <div class="db-discover-row" data-didx="${i}">
                <div class="db-discover-main">
                  <div class="db-discover-name" title="${esc(path)}">${esc(name)}</div>
                  <div class="db-discover-sub" title="${esc(path)}">${esc(path)}</div>
                </div>
                ${badge ? `<div class="db-discover-badges"><span class="db-pill">${esc(badge)}</span></div>` : ""}
              </div>
            `;
          })
          .join("");
      box.querySelectorAll(".db-discover-row").forEach((row) => {
        row.addEventListener("click", () => {
          const f = files[Number(row.dataset.didx)];
          const pathInput = getServerPathInput();
          if (f && pathInput) pathInput.value = f.path;
          box.classList.add("hidden");
        });
      });
      box.classList.remove("hidden");
    }

    async function handleCopyPython() {
      if (!lastScanResult) return;
      const opts = {
        dbPath: state.meta?.db_path || "db",
        datasets: state.meta?.datasets || [],
        params: lastScanParams || undefined,
      };
      if (lastScanSource !== "browser") {
        const col = findCollection(lastScanSource);
        opts.collectionPath = col?.path || null;
        opts.totalCollectionMotifs = col?.n_motifs ?? col?.count ?? collectionMotifCache[lastScanSource]?.length ?? null;
        opts.motifLabels = !lastScanSelectAll && Array.isArray(lastScanMotifLabels) ? lastScanMotifLabels : null;
      } else {
        opts.pssms = lastScanPssmIds.map((id) => state.pssmMap?.[id]).filter(Boolean);
      }
      const code = buildMoodspyPythonSnippet(lastScanResult, opts);
      await ctx.copyTextToClipboard?.(code, "Copied moodspy Python snippet to clipboard");
    }

    function bindMoodspyModalEvents() {
      const modal = byId("moodspy-modal");
      if (!modal) return;

      byId("btn-close-moodspy-modal")?.addEventListener("click", closeMoodspyModal);
      byId("btn-mspy-cancel")?.addEventListener("click", closeMoodspyModal);
      modal.addEventListener("click", (e) => {
        if (e.target === modal) closeMoodspyModal();
      });

      byId("mspy-region-input")?.addEventListener("input", updateRegionSizeLabel);
      byId("btn-mspy-use-view")?.addEventListener("click", () => {
        const input = byId("mspy-region-input");
        if (input) {
          input.value = `${state.chrom}:${state.start}-${state.end}`;
          updateRegionSizeLabel();
        }
      });
      byId("btn-mspy-use-region")?.addEventListener("click", () => {
        if (!state.region) return;
        const input = byId("mspy-region-input");
        if (input) {
          input.value = `${state.region.chrom}:${state.region.start}-${state.region.end}`;
          updateRegionSizeLabel();
        }
      });

      byId("mspy-source-select")?.addEventListener("change", (e) => {
        userPickedSource = true;
        switchSource(e.target.value);
      });

      byId("mspy-pwm-filter")?.addEventListener("input", (e) => {
        listFilterText = String(e.target.value || "");
        renderMotifList();
      });

      byId("btn-mspy-sel-all")?.addEventListener("click", () => {
        const items = currentSourceItems();
        if (activeSource !== "browser" && items.length > LARGE_COLLECTION_THRESHOLD) {
          selectAllMode = true;
          selectedIds = new Set();
        } else {
          selectAllMode = false;
          selectedIds = new Set(items.map((m) => m.key));
        }
        renderMotifList();
      });

      byId("btn-mspy-sel-none")?.addEventListener("click", () => {
        selectAllMode = false;
        selectedIds = new Set();
        renderMotifList();
      });

      byId("mspy-pcutoff-preset")?.addEventListener("change", (e) => {
        const val = e.target.value;
        if (val && val !== "custom") {
          const input = byId("mspy-pcutoff-input");
          if (input) input.value = val;
        }
      });

      byId("mspy-pcutoff-input")?.addEventListener("input", (e) => {
        syncPcutoffPreset(e.target.value);
      });

      byId("btn-mspy-run")?.addEventListener("click", () => {
        runScan();
      });

      byId("mspy-sort-select")?.addEventListener("change", (e) => {
        sortBy = String(e.target.value || "score");
        renderHitsTable();
      });

      byId("btn-mspy-plot-track")?.addEventListener("click", () => {
        if (!lastScanResult) return;
        const scanParams = lastScanParams || currentScanParams();
        ctx.addMoodspyHitsTrack?.(lastScanResult, {
          trackId: editingTrackId,
          source: lastScanSource,
          scanParams,
          filterMotif: activeMotifFilter,
        });
        closeMoodspyModal();
      });

      byId("btn-mspy-copy-tsv")?.addEventListener("click", async () => {
        if (!lastScanResult) return;
        const tsv = buildMoodspyTsv(lastScanResult, activeMotifFilter);
        await ctx.copyTextToClipboard?.(tsv, "Copied moodspy hits as TSV");
      });

      byId("btn-mspy-copy-bed")?.addEventListener("click", async () => {
        if (!lastScanResult) return;
        const bed = buildMoodspyBed(lastScanResult, activeMotifFilter);
        await ctx.copyTextToClipboard?.(bed, "Copied moodspy hits as BED6");
      });

      byId("btn-mspy-copy-code")?.addEventListener("click", () => {
        handleCopyPython();
      });

      byId("btn-mspy-upload-toggle")?.addEventListener("click", () => {
        byId("mspy-load-drawer")?.classList.toggle("hidden");
      });

      // Import uploaded motif file (supports plain text and client-side .gz decompression)
      byId("mspy-file-input")?.addEventListener("change", async (e) => {
        const file = e.target.files?.[0];
        if (!file) return;
        setError("mspy-load-error", "");
        const nameInput = byId("mspy-import-name");
        const stem = stripMotifExt(file.name);
        if (nameInput && !nameInput.value.trim() && stem) nameInput.value = stem;
        const targetName = (nameInput?.value || "").trim() || stem || "uploaded_motifs";
        const fmt = byId("mspy-import-fmt")?.value || "auto";
        try {
          const content = await readUploadedMotifFile(file);
          const cleanName = String(file.name || "motifs.txt").replace(/\.gz$/i, "");
          const res = await ctx.apiJson("/api/moodspy/collections/import", {
            method: "POST",
            headers: { "Content-Type": "application/json" },
            body: JSON.stringify({
              content,
              name: targetName,
              filename: cleanName,
              fmt,
            }),
          });
          const newId = applyCollectionsUpdate(res);
          if (nameInput) nameInput.value = "";
          if (newId) await switchSource(newId);
          ctx.setStatus?.(`Imported motif collection "${targetName}"`);
        } catch (err) {
          setError("mspy-load-error", `Upload failed: ${err.message}`);
        } finally {
          e.target.value = "";
        }
      });

      // Import pasted motif text
      byId("btn-mspy-import-text")?.addEventListener("click", async () => {
        setError("mspy-load-error", "");
        const pasteEl = byId("mspy-paste-input");
        const content = String(pasteEl?.value || "").trim();
        if (!content) {
          setError("mspy-load-error", "Paste motif text (JASPAR, MEME, HOMER, PFM, TRANSFAC) first.");
          return;
        }
        const nameInput = byId("mspy-import-name");
        const name = (nameInput?.value || "").trim() || "pasted_motifs";
        const fmt = byId("mspy-import-fmt")?.value || "auto";
        const btn = byId("btn-mspy-import-text");
        if (btn) btn.disabled = true;
        try {
          const res = await ctx.apiJson("/api/moodspy/collections/import", {
            method: "POST",
            headers: { "Content-Type": "application/json" },
            body: JSON.stringify({ content, name, fmt }),
          });
          const newId = applyCollectionsUpdate(res);
          if (pasteEl) pasteEl.value = "";
          if (nameInput) nameInput.value = "";
          if (newId) await switchSource(newId);
          ctx.setStatus?.(`Imported motif collection "${name}"`);
        } catch (err) {
          setError("mspy-load-error", `Import failed: ${err.message}`);
        } finally {
          if (btn) btn.disabled = false;
        }
      });

      // Discover motif files on server
      byId("btn-mspy-scan-dir")?.addEventListener("click", async () => {
        setError("mspy-load-error", "");
        const pathVal = String(getServerPathInput()?.value || "").trim();
        if (!pathVal) {
          setError("mspy-load-error", "Enter a server directory path to scan.");
          return;
        }
        try {
          const res = await ctx.apiJson("/api/moodspy/collections/discover", {
            method: "POST",
            headers: { "Content-Type": "application/json" },
            body: JSON.stringify({ path: pathVal }),
          });
          renderDiscoverBox(res);
        } catch (err) {
          setError("mspy-load-error", err.message);
        }
      });

      // Load motif file/collection by server path
      byId("btn-mspy-load-path")?.addEventListener("click", async () => {
        setError("mspy-load-error", "");
        const pathVal = String(getServerPathInput()?.value || "").trim();
        const aliasVal = String(getServerAliasInput()?.value || "").trim() || null;
        if (!pathVal) {
          setError("mspy-load-error", "Enter a server motif file or directory path.");
          return;
        }
        const btn = byId("btn-mspy-load-path");
        if (btn) btn.disabled = true;
        try {
          const res = await ctx.apiJson("/api/moodspy/collections/load", {
            method: "POST",
            headers: { "Content-Type": "application/json" },
            body: JSON.stringify({ path: pathVal, alias: aliasVal }),
          });
          const newId = applyCollectionsUpdate(res);
          byId("mspy-discover-box")?.classList.add("hidden");
          if (newId) await switchSource(newId);
          ctx.setStatus?.(`Loaded motif collection from ${pathVal}`);
        } catch (err) {
          setError("mspy-load-error", err.message);
        } finally {
          if (btn) btn.disabled = false;
        }
      });

      // Delete currently selected external motif collection
      byId("btn-mspy-del-col")?.addEventListener("click", async () => {
        if (activeSource === "browser") return;
        const cid = activeSource;
        setError("mspy-load-error", "");
        setError("mspy-error", "");
        try {
          const res = await ctx.apiJson(`/api/moodspy/collections/${encodeURIComponent(cid)}`, {
            method: "DELETE",
          });
          delete collectionMotifCache[cid];
          if (Array.isArray(res?.collections)) {
            if (!state.meta) state.meta = {};
            state.meta.motif_collections = res.collections;
          } else {
            state.meta.motif_collections = collectionsList().filter((c) => collectionIdOf(c) !== cid);
          }
          activeSource = "browser";
          renderSourceSelect();
          await switchSource("browser");
          ctx.setStatus?.(`Deleted motif collection "${cid}"`);
        } catch (err) {
          setError("mspy-error", `Delete failed: ${err.message}`);
        }
      });
    }

    return {
      openMoodspyModal,
      closeMoodspyModal,
      runScan,
      bindMoodspyModalEvents,
    };
  }

  const api = {
    MOTIF_HIT_PALETTE,
    assignMotifColors,
    buildMoodspyTsv,
    buildMoodspyBed,
    buildMoodspyPythonSnippet,
    create,
  };
  if (typeof window !== "undefined") window.MishaMoodspy = api;
  if (typeof module !== "undefined" && module.exports) module.exports = api;
})();
