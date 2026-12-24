/* Pure utility constants and helpers for Misha Genome Browser */

(function () {
  "use strict";

  const PALETTE = [
    "#38bdf8",
    "#a855f7",
    "#22c55e",
    "#f97316",
    "#ec4899",
    "#14b8a6",
    "#eab308",
    "#6366f1",
    "#fb7185",
    "#84cc16",
  ];

  const BIN_OPTIONS = [
    { value: "auto", label: "Auto" },
    { value: "native", label: "Native" },
    { value: "1", label: "1 bp" },
    { value: "5", label: "5 bp" },
    { value: "10", label: "10 bp" },
    { value: "20", label: "20 bp" },
    { value: "50", label: "50 bp" },
    { value: "100", label: "100 bp" },
    { value: "250", label: "250 bp" },
    { value: "500", label: "500 bp" },
    { value: "1000", label: "1 kb" },
    { value: "5000", label: "5 kb" },
    { value: "10000", label: "10 kb" },
    { value: "__custom__", label: "Custom..." },
  ];

  const FUNC_OPTIONS = ["sum", "max", "avg", "min", "stdev", "lse"];
  const MODEL_FUNC_OPTIONS = ["avg", "max", "min", "sum", "stddev", "lse"];
  const HIC_BIN_OPTIONS = [
    { value: "auto", label: "Auto" },
    { value: "500", label: "500 bp" },
    { value: "1000", label: "1 kb" },
    { value: "2000", label: "2 kb" },
    { value: "5000", label: "5 kb" },
    { value: "10000", label: "10 kb" },
    { value: "20000", label: "20 kb" },
    { value: "50000", label: "50 kb" },
    { value: "100000", label: "100 kb" },
    { value: "250000", label: "250 kb" },
    { value: "500000", label: "500 kb" },
    { value: "__custom__", label: "Custom..." },
  ];
  const HIC_FUNC_OPTIONS = ["auto", "avg", "weighted.sum", "sum", "area", "max", "min"];
  const HM_SWATCH_GRADIENTS = {
    viridis: "linear-gradient(90deg, #440154, #21918c, #fde725)",
    magma: "linear-gradient(90deg, #000004, #b73779, #fcfdbf)",
    inferno: "linear-gradient(90deg, #000004, #bc3754, #fcffa4)",
    whiteRed: "linear-gradient(90deg, #f8fafc, #fed976, #800026)",
    blues: "linear-gradient(90deg, #f7fbff, #3182bd, #08306b)",
    rdbu: "linear-gradient(90deg, #2166ac, #f7f7f7, #b2182b)",
    fall: "linear-gradient(90deg, #fff4cc, #fdae61, #d73027, #4a0714)",
    bwr: "linear-gradient(90deg, #185abd, #f5f7fa, #b91c1c)",
  };
  const SIDEBAR_LEAF_CHUNK = 200;
  const SIDEBAR_FILTER_CAP = 1000;
  const SELECT_TRACK_CAP = 300;
  const MAX_HEATMAP_TRACKS = 200;
  const MAX_GROUP_TRACKS = 60;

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

  /* Virtual Track Builder State & Helpers */
  const VT_MODES = {
    signal: {
      srcLabel: "Source Track",
      searchPlaceholder: "Filter DB tracks...",
      showWindow: true,
      funcs: [
        { val: "sum", label: "sum \u2014 total counts (best for ChEC / ATAC)" },
        { val: "avg", label: "avg \u2014 mean continuous signal" },
        { val: "max", label: "max \u2014 peak value in window" },
        { val: "min", label: "min \u2014 minimum value in window" },
        { val: "stdev", label: "stdev \u2014 standard deviation" },
        { val: "lse", label: "lse \u2014 log-sum-exp (for PWM tracks)" },
      ],
    },
    distance: {
      srcLabel: "Target Interval Set",
      searchPlaceholder: "Filter interval sets (e.g. tss, cres, cgi)...",
      showWindow: false,
      funcs: [
        { val: "distance", label: "distance \u2014 signed center-to-edge" },
        { val: "distance.edge", label: "distance.edge \u2014 edge-to-edge (0 if overlap)" },
        { val: "distance.center", label: "distance.center \u2014 offset inside interval" },
      ],
    },
    interval: {
      srcLabel: "Target Interval Set",
      searchPlaceholder: "Filter interval sets (e.g. cres, exons, rmsk)...",
      showWindow: true,
      funcs: [
        { val: "coverage", label: "coverage \u2014 fraction covered (0..1)" },
        { val: "exists", label: "exists \u2014 binary overlap indicator (0/1)" },
      ],
    },
    kmer: {
      srcLabel: "",
      searchPlaceholder: "",
      showWindow: true,
      funcs: [
        { val: "kmer.frac", label: "kmer.frac \u2014 fraction of positions matching k-mer" },
        { val: "kmer.count", label: "kmer.count \u2014 count of k-mer occurrences" },
      ],
    },
  };

  /* Natural numeric string sort (mc_2 before mc_10) */
  const naturalCollator = new Intl.Collator(undefined, { numeric: true, sensitivity: "base" });
  function naturalTrackCompare(a, b) {
    return naturalCollator.compare(a, b);
  }

  function formatBinShort(b) {
    if (b === "auto") return "auto";
    if (b === "native") return "native";
    const n = Number(b);
    if (Number.isNaN(n)) return String(b);
    if (n >= 1000 && n % 1000 === 0) return `${n / 1000}kb`;
    return `${n}bp`;
  }

  function escapeHtml(s) {
    return String(s)
      .replace(/&/g, "&amp;")
      .replace(/</g, "&lt;")
      .replace(/>/g, "&gt;")
      .replace(/"/g, "&quot;")
      .replace(/'/g, "&#39;");
  }

  /* Only allow plain colour values into style attributes (session files are untrusted). */
  function safeColor(c) {
    const s = String(c || "");
    return /^(#[0-9a-fA-F]{3,8}|rgba?\([\d\s.,%]+\)|hsla?\([\d\s.,%deg]+\)|[a-zA-Z]{3,20})$/.test(s) ? s : "#888888";
  }

  function safeNum(v, fallback = 0) {
    const n = Number(v);
    return Number.isFinite(n) ? n : fallback;
  }

  function bytesToBase64Url(bytes) {
    let bin = "";
    const chunk = 0x8000;
    for (let i = 0; i < bytes.length; i += chunk) {
      bin += String.fromCharCode.apply(null, bytes.subarray(i, i + chunk));
    }
    return btoa(bin).replace(/\+/g, "-").replace(/\//g, "_").replace(/=+$/, "");
  }

  function base64UrlToBytes(str) {
    const b64 = str.replace(/-/g, "+").replace(/_/g, "/") + "===".slice((str.length + 3) % 4);
    const bin = atob(b64);
    const out = new Uint8Array(bin.length);
    for (let i = 0; i < bin.length; i++) out[i] = bin.charCodeAt(i);
    return out;
  }

  function formatModelStatsText(st) {
    const fwd = st.n_forward_passes || 0;
    const win = st.n_windows_scored || 0;
    const hits = st.n_emb_cache_hits || 0;
    return hits > 0 ? `${fwd} fwd / ${win} win (${hits} emb-hit)` : `${fwd} fwd / ${win} win`;
  }

  /* Sidebar: Hierarchical Namespace Tree for Misha Tracks (Lazy-Rendered for 160k+ tracks) */
  function buildTrackTree(tracks) {
    const root = { name: "", children: Object.create(null), leaves: [], total: 0 };
    for (const t of tracks) {
      const parts = t.name.split(".");
      let node = root;
      for (let i = 0; i < parts.length - 1; i++) {
        const p = parts[i];
        if (!node.children[p]) node.children[p] = { name: p, children: Object.create(null), leaves: [], total: 0 };
        node = node.children[p];
      }
      node.leaves.push({ shortName: parts[parts.length - 1], ...t });
    }
    const computeTotals = (node) => {
      let n = node.leaves.length;
      for (const c of Object.values(node.children)) n += computeTotals(c);
      node.total = n;
      return n;
    };
    computeTotals(root);
    return root;
  }

  function collectNodeLeaves(node, out = []) {
    for (const l of node.leaves) out.push(l);
    for (const c of Object.values(node.children)) collectNodeLeaves(c, out);
    return out;
  }

  function buildStrideChoices(outSpan, binSize) {
    const out = [];
    for (const div of [1, 2, 4, 5, 10]) {
      if (outSpan % div === 0) {
        const s = Math.floor(outSpan / div);
        if (s >= binSize && s % binSize === 0 && !out.includes(s)) out.push(s);
      }
    }
    if (!out.includes(outSpan)) out.unshift(outSpan);
    return out;
  }

  function formatCoordFallback(bp) {
    return Math.round(bp).toLocaleString("en-US");
  }

  function formatEditOpCoord(op, formatCoordFn) {
    if (!op || !op.chrom) return "";
    const fmt =
      formatCoordFn ||
      (typeof window !== "undefined" && window.MishaRenderer && window.MishaRenderer.formatCoord) ||
      formatCoordFallback;
    if (op.op === "insert") return `${op.chrom}:${fmt(op.start)}`;
    return `${op.chrom}:${fmt(op.start)}-${fmt(op.end)}`;
  }

  function formatEditOpPreview(op) {
    if (!op) return "";
    if (op.op === "delete") {
      const n = Math.abs(op.length_delta || ((op.end || 0) - (op.start || 0)) || 0);
      return `${op.ref_seq || ""} \u2192 [deleted ${n} bp]`;
    }
    if (op.op === "insert") {
      const seqShown = op.alt_seq || op.seq || "";
      const n = op.length_delta || (op.seq || seqShown).length;
      return `[insert +${n} bp] ${seqShown}`;
    }
    return `${op.ref_seq || ""} \u2192 ${op.alt_seq || op.seq || ""}`;
  }

  function toEditPayloadOp(op) {
    const out = { op: op.op, chrom: op.chrom, start: op.start };
    if (op.op !== "insert") out.end = op.end;
    if (op.op === "shuffle") {
      const kVal = op.k == null || op.k === "" ? NaN : Number(op.k);
      const seedVal = op.seed == null || op.seed === "" ? NaN : Number(op.seed);
      out.k = Number.isFinite(kVal) ? Math.trunc(kVal) : 2;
      out.seed = Number.isFinite(seedVal) ? Math.trunc(seedVal) : 60427;
    } else if (op.op === "implant" || op.op === "insert") {
      out.seq = op.seq ?? op.alt_seq ?? "";
    }
    return out;
  }

  function sanitizeIdent(raw) {
    let s = String(raw || "")
      .replace(/[^A-Za-z0-9_]+/g, "_")
      .replace(/^_+|_+$/g, "");
    if (!s) s = "vt";
    if (/^[0-9]/.test(s)) s = "v_" + s;
    return s;
  }

  // Text for a `# comment` in generated Python: kept on one line, so it cannot start a statement.
  function pyCommentText(raw) {
    return String(raw ?? "").replace(/\s+/g, " ").trim();
  }

  function matchHeatmapFilter(names, rawQuery) {
    const q = (rawQuery || "").trim();
    if (!q) return names;
    if (q.startsWith("/") && q.length > 2 && q.lastIndexOf("/") > 0) {
      const lastSlash = q.lastIndexOf("/");
      const pat = q.slice(1, lastSlash);
      const flags = q.slice(lastSlash + 1) || "i";
      try {
        const re = new RegExp(pat, flags);
        return names.filter((n) => re.test(n));
      } catch (_) {}
    }
    const ql = q.toLowerCase();
    return names.filter((n) => n.toLowerCase().includes(ql));
  }

  /* Session files, share links and autosaves are untrusted input. */
  function isSessionEntry(v) {
    return v !== null && typeof v === "object" && !Array.isArray(v);
  }

  function sessionEntries(list, what, warnings) {
    if (list === undefined || list === null) return [];
    if (!Array.isArray(list)) {
      warnings.push(`Ignored malformed ${what} list`);
      return [];
    }
    const out = list.filter(isSessionEntry);
    const bad = list.length - out.length;
    if (bad > 0) warnings.push(`Skipped ${bad} malformed ${what} ${bad === 1 ? "entry" : "entries"}`);
    return out;
  }

  // Display defaults shared by restored line/area signal tracks.
  function applySignalDisplayDefaults(t, style = "area") {
    t.style = t.style || style;
    t.scaleMode = t.scaleMode || "auto";
    t.smoothWindow = Math.max(0, Math.min(500, Math.trunc(safeNum(t.smoothWindow, 0))));
    t.zscore = !!t.zscore;
    t.hlines = Array.isArray(t.hlines) ? t.hlines.filter(isSessionEntry) : [];
  }

  // Display defaults shared by restored experimental and predicted Hi-C tracks.
  function applyHicDisplayDefaults(t) {
    t.displayMode = ["triangle", "arcs", "both"].includes(t.displayMode) ? t.displayMode : "triangle";
    t.arcTopK = Math.max(10, Math.min(500, Math.trunc(safeNum(t.arcTopK, 80))));
    t.arcRank = t.arcRank === "raw" ? "raw" : "enriched";
    t.orientation = t.orientation === "inverted" ? "inverted" : "upright";
    t.maxDist = t.maxDist ?? "auto";
    t.transform = t.transform === "log1p" ? "log1p" : "none";
    t.scaleMode = t.scaleMode || "p98";
    t.contrast = Math.max(0.25, Math.min(4, safeNum(t.contrast, 1.0)));
  }

  function resolveChromNameInSizes(chrom, chromSizes) {
    if (!chrom || typeof chrom === "object" || !chromSizes) return null;
    const has = (k) => Object.prototype.hasOwnProperty.call(chromSizes, k) && chromSizes[k];
    if (has(chrom)) return chrom;
    const altAdd = `chr${chrom}`;
    if (has(altAdd)) return altAdd;
    if (/^chr/i.test(chrom)) {
      const stripped = chrom.slice(3);
      if (has(stripped)) return stripped;
    }
    const low = String(chrom).toLowerCase();
    const lowAdd = `chr${low}`;
    const lowStrip = low.startsWith("chr") ? low.slice(3) : null;
    const keys = Object.keys(chromSizes);
    const found =
      keys.find((k) => k.toLowerCase() === low && chromSizes[k]) ||
      keys.find((k) => {
        const kl = k.toLowerCase();
        return chromSizes[k] && (kl === lowAdd || (lowStrip !== null && kl === lowStrip));
      });
    return found || null;
  }

  function parseBedOrLociText(text, chromSizes, resolveChromNameFn) {
    const resolve =
      typeof resolveChromNameFn === "function"
        ? resolveChromNameFn
        : (c) => resolveChromNameInSizes(c, chromSizes);
    const regions = [];
    for (const rawLine of text.split(/\r?\n/)) {
      const line = rawLine.trim();
      if (!line || line.startsWith("#") || line.startsWith("track ") || line.startsWith("browser ")) continue;
      // Try chr:start-end format first
      const m = line.match(/^([A-Za-z0-9_.-]+):([\d,]+)[-–]([\d,]+)(?:\s+(.+))?$/);
      let chrom, s, e, name = null, score = null;
      if (m) {
        chrom = m[1];
        s = parseInt(m[2].replace(/,/g, ""), 10);
        e = parseInt(m[3].replace(/,/g, ""), 10);
        if (m[4]) name = m[4].trim();
      } else {
        const hasWs = /[\t\s]/.test(line);
        let toks;
        if (hasWs) {
          toks = line.split(/[\t\s]+/);
        } else {
          const csvMatch = line.match(
            /^([^,\s]+),(\d{1,3}(?:,\d{3})+|\d+),(\d{1,3}(?:,\d{3})+|\d+)(?:,(.*))?$/
          );
          if (csvMatch) {
            toks = [csvMatch[1], csvMatch[2], csvMatch[3]];
            if (csvMatch[4]) toks.push(...csvMatch[4].split(","));
          } else {
            toks = line.split(",");
          }
        }
        toks = toks.map((t) => t.trim()).filter(Boolean);
        if (toks.length < 3) continue;
        chrom = toks[0];
        s = parseInt(toks[1].replace(/,/g, ""), 10);
        e = parseInt(toks[2].replace(/,/g, ""), 10);
        if (toks[3] && Number.isNaN(Number(toks[3]))) name = toks[3];
        const scTok = toks[4] ?? (toks[3] && !Number.isNaN(Number(toks[3])) ? toks[3] : null);
        if (scTok !== null && Number.isFinite(Number(scTok))) score = Number(scTok);
      }
      if (!Number.isFinite(s) || !Number.isFinite(e)) continue;
      chrom = resolve(chrom);
      if (!chrom) continue;
      if (e < s) [s, e] = [e, s];
      if (e === s) e = s + 1;
      regions.push({ chrom, start: s, end: e, name, score });
    }
    return regions;
  }

  function safeDecodeURIComponent(s) {
    try {
      return decodeURIComponent(s);
    } catch (_) {
      return s;
    }
  }

  function dbParentDir(p) {
    if (!p) return "";
    const trimmed = String(p).replace(/\/+$/, "");
    const idx = trimmed.lastIndexOf("/");
    return idx > 0 ? trimmed.slice(0, idx) : trimmed;
  }

  function parseDatasetListInput(raw) {
    return String(raw || "")
      .split(/[\n,]+/)
      .map((s) => s.trim())
      .filter(Boolean);
  }

  const api = {
    PALETTE,
    BIN_OPTIONS,
    FUNC_OPTIONS,
    MODEL_FUNC_OPTIONS,
    HIC_BIN_OPTIONS,
    HIC_FUNC_OPTIONS,
    HM_SWATCH_GRADIENTS,
    SIDEBAR_LEAF_CHUNK,
    SIDEBAR_FILTER_CAP,
    SELECT_TRACK_CAP,
    MAX_HEATMAP_TRACKS,
    MAX_GROUP_TRACKS,
    CLIENT_IUPAC,
    VT_MODES,
    naturalTrackCompare,
    formatBinShort,
    escapeHtml,
    safeColor,
    safeNum,
    bytesToBase64Url,
    base64UrlToBytes,
    formatModelStatsText,
    buildTrackTree,
    collectNodeLeaves,
    buildStrideChoices,
    formatEditOpCoord,
    formatEditOpPreview,
    toEditPayloadOp,
    sanitizeIdent,
    pyCommentText,
    matchHeatmapFilter,
    isSessionEntry,
    sessionEntries,
    applySignalDisplayDefaults,
    applyHicDisplayDefaults,
    parseBedOrLociText,
    safeDecodeURIComponent,
    dbParentDir,
    parseDatasetListInput,
  };
  if (typeof window !== "undefined") window.MishaUtils = api;
  if (typeof module !== "undefined" && module.exports) module.exports = api;
})();
