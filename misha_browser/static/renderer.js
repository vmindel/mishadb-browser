/* High-DPI HTML5 Canvas renderers for Misha Genome Browser */

window.MishaRenderer = (function () {
  "use strict";

  const BASE_COLORS = {
    A: "#22c55e",
    C: "#3b82f6",
    G: "#f59e0b",
    T: "#ef4444",
    N: "#64748b",
  };

  const CCRE_COLORS = {
    PLS: "#ef4444",
    pELS: "#f97316",
    dELS: "#eab308",
    "CA-CTCF": "#06b6d4",
    "CA-H3K4me3": "#ec4899",
    "CA-TF": "#a855f7",
    CA: "#14b8a6",
    TF: "#8b5cf6",
    "DNase-H3K4me3": "#ec4899",
    "CTCF-only": "#06b6d4",
  };

  /* Categorical palette for "colour intervals by column" (values without a known cCRE colour) */
  const IV_CAT_PALETTE = [
    "#38bdf8", "#f97316", "#22c55e", "#a855f7", "#eab308", "#ec4899",
    "#14b8a6", "#ef4444", "#6366f1", "#84cc16", "#f59e0b", "#06b6d4",
  ];
  /* Column names that "Auto" picks up as a category when present */
  const IV_AUTO_COLUMNS = ["class", "type", "category", "group", "cluster", "state", "annotation", "label", "color_by"];

  /* Which column (if any) colours this interval track: explicit choice, or a sensible auto pick. */
  function resolveIntervalColorBy(ivData, trackCfg) {
    const mode = trackCfg?.colorBy || "auto";
    if (mode === "none") return null;
    const cols = (ivData && ivData.columns) || [];
    if (mode !== "auto") return cols.find((c) => c.name === mode) || null;
    for (const name of IV_AUTO_COLUMNS) {
      const c = cols.find((x) => x.kind === "cat" && x.name.toLowerCase() === name);
      if (c) return c;
    }
    return null;
  }

  function intervalCategoryColor(colMeta, value) {
    const key = String(value);
    if (CCRE_COLORS[key]) return CCRE_COLORS[key];
    let idx = colMeta.values ? colMeta.values.indexOf(key) : -1;
    if (idx < 0) {
      let hsh = 0;
      for (let i = 0; i < key.length; i++) hsh = (hsh * 31 + key.charCodeAt(i)) >>> 0;
      idx = hsh;
    }
    return IV_CAT_PALETTE[idx % IV_CAT_PALETTE.length];
  }

  function intervalNumericColor(colMeta, value) {
    const lo = Number(colMeta.lo);
    const hi = Number(colMeta.hi);
    const v = Number(value);
    if (!Number.isFinite(v)) return null;
    const f = hi > lo ? Math.max(0, Math.min(1, (v - lo) / (hi - lo))) : 0.5;
    const lut = getColormapLut("viridis");
    const i = Math.round(f * 255) * 3;
    return `rgb(${lut[i]},${lut[i + 1]},${lut[i + 2]})`;
  }

  /* One-line legend along the top of an interval track; categories are those currently in view. */
  function drawIntervalLegend(ctx, w, pal, colMeta, items) {
    ctx.save();
    ctx.font = "10px -apple-system, BlinkMacSystemFont, sans-serif";
    ctx.textBaseline = "middle";
    const y = 7;
    let x = 6;
    ctx.fillStyle = pal.textMuted;
    ctx.fillText(colMeta.name + ":", x, y);
    x += ctx.measureText(colMeta.name + ":").width + 6;
    if (colMeta.kind === "num") {
      const lut = getColormapLut("viridis");
      const loTxt = formatVal(Number(colMeta.lo));
      const hiTxt = formatVal(Number(colMeta.hi));
      ctx.fillText(loTxt, x, y);
      x += ctx.measureText(loTxt).width + 4;
      for (let i = 0; i < 60; i++) {
        const k = Math.round((i / 59) * 255) * 3;
        ctx.fillStyle = `rgb(${lut[k]},${lut[k + 1]},${lut[k + 2]})`;
        ctx.fillRect(x + i, y - 3, 1, 6);
      }
      x += 64;
      ctx.fillStyle = pal.textMuted;
      ctx.fillText(hiTxt, x, y);
    } else {
      const present = new Set();
      for (const it of items) {
        const v = it[colMeta.name];
        if (v !== undefined && v !== null) present.add(String(v));
      }
      const ordered = (colMeta.values || []).filter((v) => present.has(v));
      for (const v of present) if (!ordered.includes(v)) ordered.push(v);
      let shown = 0;
      for (const v of ordered) {
        const tw = ctx.measureText(v).width;
        if (x + 12 + tw > w - 40 && shown < ordered.length - 1) break;
        ctx.fillStyle = intervalCategoryColor(colMeta, v);
        ctx.fillRect(x, y - 3, 8, 6);
        ctx.fillStyle = pal.textMuted;
        ctx.fillText(v, x + 11, y);
        x += 11 + tw + 10;
        shown++;
      }
      if (shown < ordered.length) ctx.fillText(`+${ordered.length - shown}`, x, y);
    }
    ctx.restore();
  }

  const STAIN_COLORS_DARK = {
    gneg: "#cbd5e1",
    gpos25: "#94a3b8",
    gpos50: "#64748b",
    gpos75: "#475569",
    gpos100: "#1e293b",
    acen: "#dc2626",
    gvar: "#6366f1",
    stalk: "#0ea5e9",
  };

  const STAIN_COLORS_LIGHT = {
    gneg: "#f8fafc",
    gpos25: "#cbd5e1",
    gpos50: "#94a3b8",
    gpos75: "#64748b",
    gpos100: "#334155",
    acen: "#dc2626",
    gvar: "#818cf8",
    stalk: "#38bdf8",
  };

  function getThemePalette(theme) {
    if (theme === "light") {
      return {
        bg: "#ffffff",
        bgHeader: "#f8fafc",
        grid: "#e5ebf3",
        zeroLine: "#94a3b8",
        text: "#111827",
        textMuted: "#4b5563",
        hairline: "rgba(2, 132, 199, 0.55)",
        selectFill: "rgba(2, 132, 199, 0.16)",
        selectStroke: "#0284c7",
        genePlus: "#2563eb",
        geneMinus: "#dc2626",
        geneNeutral: "#475569",
        negSignal: "#e11d48",
        stains: STAIN_COLORS_LIGHT,
      };
    }
    return {
      bg: "#0d121a",
      bgHeader: "#141c27",
      grid: "#1c2636",
      zeroLine: "#475569",
      text: "#e6edf7",
      textMuted: "#8b9bb4",
      hairline: "rgba(56, 189, 248, 0.5)",
      selectFill: "rgba(56, 189, 248, 0.16)",
      selectStroke: "#38bdf8",
      genePlus: "#60a5fa",
      geneMinus: "#f87171",
      geneNeutral: "#94a3b8",
      negSignal: "#fb7185",
      stains: STAIN_COLORS_DARK,
    };
  }

  function setupCanvas(canvas) {
    const dpr = window.devicePixelRatio || 1;
    const rect = canvas.getBoundingClientRect();
    const w = Math.max(1, Math.floor(rect.width));
    const h = Math.max(1, Math.floor(rect.height));
    const targetW = Math.max(1, Math.round(w * dpr));
    const targetH = Math.max(1, Math.round(h * dpr));
    if (canvas.width !== targetW || canvas.height !== targetH) {
      canvas.width = targetW;
      canvas.height = targetH;
    }
    const ctx = canvas.getContext("2d");
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    return { ctx, w, h };
  }

  function formatBp(bp) {
    const abs = Math.abs(bp);
    if (abs >= 1e6) return (bp / 1e6).toFixed(abs >= 1e7 ? 2 : 3).replace(/\.?0+$/, "") + " Mb";
    if (abs >= 1e3) return (bp / 1e3).toFixed(abs >= 1e4 ? 1 : 2).replace(/\.?0+$/, "") + " kb";
    return Math.round(bp) + " bp";
  }

  function formatCoord(bp) {
    return Math.round(bp).toLocaleString("en-US");
  }

  function formatRulerCoord(bp, step, viewEnd) {
    const val = Math.round(bp);
    if (val === 0) return "0";
    const s = Math.max(1, Math.round(step || 1));
    const maxCoord = Math.max(Math.abs(val), Math.abs(Math.round(viewEnd || 0)));
    if (s >= 1e6 || (s >= 1e3 && maxCoord >= 1e6)) {
      const decimals = s >= 1e6 ? 0 : s >= 1e5 ? 1 : s >= 1e4 ? 2 : 3;
      const mb = (val / 1e6).toFixed(decimals).replace(/(\.\d*?[1-9])0+$|\.0+$/, "$1");
      return mb + " Mb";
    }
    if (s >= 1e3) {
      const kb = (val / 1e3).toFixed(val % 1000 === 0 ? 0 : 1).replace(/\.0+$/, "");
      return kb + " kb";
    }
    return formatCoord(val);
  }

  function formatVal(v) {
    if (v === null || v === undefined || Number.isNaN(v)) return "NaN";
    const abs = Math.abs(v);
    if (abs === 0) return "0";
    if (abs >= 1000) return v.toFixed(0);
    if (abs >= 10) return v.toFixed(1);
    if (abs >= 0.1) return v.toFixed(2);
    return v.toExponential(2);
  }

  function transformValue(v, logScale) {
    if (v === null || v === undefined || Number.isNaN(v)) return null;
    if (!logScale) return v;
    return Math.sign(v) * Math.log2(Math.abs(v) + 1);
  }

  /* Apply signal transforms in order: rolling smooth -> log2(|x|+1) -> zscore */
  function computeTransformedValues(rawValues, trackCfg) {
    const n = rawValues ? rawValues.length : 0;
    if (n === 0) return [];
    const smoothW = Math.max(0, Math.floor(Number(trackCfg?.smoothWindow) || 0));
    const logScale = !!trackCfg?.logScale;
    const zscore = !!trackCfg?.zscore;

    let vals;
    if (smoothW > 1) {
      // O(N) prefix-sum centered rolling mean ignoring null/NaN
      const prefSum = new Float64Array(n + 1);
      const prefCnt = new Int32Array(n + 1);
      for (let i = 0; i < n; i++) {
        const v = rawValues[i];
        if (v !== null && v !== undefined && Number.isFinite(v)) {
          prefSum[i + 1] = prefSum[i] + v;
          prefCnt[i + 1] = prefCnt[i] + 1;
        } else {
          prefSum[i + 1] = prefSum[i];
          prefCnt[i + 1] = prefCnt[i];
        }
      }
      const halfL = Math.floor((smoothW - 1) / 2);
      const halfR = smoothW - 1 - halfL;
      vals = new Array(n);
      for (let i = 0; i < n; i++) {
        const v = rawValues[i];
        if (v === null || v === undefined || !Number.isFinite(v)) {
          vals[i] = null;
          continue;
        }
        const a = Math.max(0, i - halfL);
        const b = Math.min(n - 1, i + halfR);
        const cnt = prefCnt[b + 1] - prefCnt[a];
        vals[i] = cnt > 0 ? (prefSum[b + 1] - prefSum[a]) / cnt : null;
      }
    } else {
      vals = rawValues;
    }

    if (logScale) {
      const out = new Array(n);
      for (let i = 0; i < n; i++) {
        const v = vals[i];
        out[i] = v === null || v === undefined || !Number.isFinite(v)
          ? null
          : Math.sign(v) * Math.log2(Math.abs(v) + 1);
      }
      vals = out;
    }

    if (zscore) {
      let sum = 0;
      let cnt = 0;
      for (let i = 0; i < n; i++) {
        const v = vals[i];
        if (v !== null && v !== undefined && Number.isFinite(v)) {
          sum += v;
          cnt++;
        }
      }
      if (cnt >= 1) {
        const mean = sum / cnt;
        let sq = 0;
        if (cnt > 1) {
          for (let i = 0; i < n; i++) {
            const v = vals[i];
            if (v !== null && v !== undefined && Number.isFinite(v)) {
              const d = v - mean;
              sq += d * d;
            }
          }
        }
        const sd = cnt > 1 ? Math.sqrt(sq / cnt) : 0;
        const out = new Array(n);
        for (let i = 0; i < n; i++) {
          const v = vals[i];
          if (v === null || v === undefined || !Number.isFinite(v)) out[i] = null;
          else out[i] = sd > 1e-12 ? (v - mean) / sd : 0;
        }
        vals = out;
      }
    }

    return vals;
  }

  /* Colormap LUTs (256 * 3 RGB bytes) */
  const COLORMAP_STOPS = {
    viridis: [
      [0.0, [68, 1, 84]],
      [0.25, [59, 82, 139]],
      [0.5, [33, 145, 140]],
      [0.75, [94, 201, 98]],
      [1.0, [253, 231, 37]],
    ],
    magma: [
      [0.0, [0, 0, 4]],
      [0.25, [81, 18, 124]],
      [0.5, [183, 55, 121]],
      [0.75, [252, 137, 97]],
      [1.0, [252, 253, 191]],
    ],
    inferno: [
      [0.0, [0, 0, 4]],
      [0.25, [87, 16, 110]],
      [0.5, [188, 55, 84]],
      [0.75, [249, 142, 9]],
      [1.0, [252, 255, 164]],
    ],
    whiteRed: [
      [0.0, [248, 250, 252]],
      [0.3, [254, 217, 118]],
      [0.65, [240, 59, 32]],
      [1.0, [128, 0, 38]],
    ],
    blues: [
      [0.0, [247, 251, 255]],
      [0.33, [158, 202, 225]],
      [0.67, [49, 130, 189]],
      [1.0, [8, 48, 107]],
    ],
    rdbu: [
      [0.0, [33, 102, 172]],
      [0.25, [146, 197, 222]],
      [0.5, [247, 247, 247]],
      [0.75, [244, 165, 130]],
      [1.0, [178, 24, 43]],
    ],
    fall: [
      [0.0, [255, 255, 255]],
      [0.18, [255, 244, 204]],
      [0.42, [253, 174, 97]],
      [0.70, [215, 48, 39]],
      [0.88, [140, 12, 26]],
      [1.0, [38, 4, 14]],
    ],
    bwr: [
      [0.0, [24, 90, 189]],
      [0.25, [116, 173, 229]],
      [0.5, [245, 247, 250]],
      [0.75, [244, 132, 110]],
      [1.0, [185, 28, 28]],
    ],
  };

  const COLORMAP_LUTS = {};
  function getColormapLut(name) {
    const key = COLORMAP_STOPS[name] ? name : "viridis";
    if (COLORMAP_LUTS[key]) return COLORMAP_LUTS[key];
    const stops = COLORMAP_STOPS[key];
    const lut = new Uint8Array(256 * 3);
    for (let i = 0; i < 256; i++) {
      const t = i / 255;
      let s0 = stops[0];
      let s1 = stops[stops.length - 1];
      for (let k = 0; k < stops.length - 1; k++) {
        if (t >= stops[k][0] && t <= stops[k + 1][0]) {
          s0 = stops[k];
          s1 = stops[k + 1];
          break;
        }
      }
      const f = s1[0] > s0[0] ? (t - s0[0]) / (s1[0] - s0[0]) : 0;
      lut[i * 3] = Math.round(s0[1][0] + f * (s1[1][0] - s0[1][0]));
      lut[i * 3 + 1] = Math.round(s0[1][1] + f * (s1[1][1] - s0[1][1]));
      lut[i * 3 + 2] = Math.round(s0[1][2] + f * (s1[1][2] - s0[1][2]));
    }
    COLORMAP_LUTS[key] = lut;
    return lut;
  }

  function finiteNum(val, fallback) {
    if (val === "" || val === null || val === undefined) return fallback;
    const n = Number(val);
    return Number.isFinite(n) ? n : fallback;
  }

  function hexToRgb(hex) {
    const m = String(hex || "").match(/^#([0-9a-f]{6})$/i);
    if (!m) return [13, 18, 26];
    const n = parseInt(m[1], 16);
    return [(n >> 16) & 255, (n >> 8) & 255, n & 255];
  }

  function drawEditMarkers(ctx, w, h, start, end, editRanges, theme) {
    if (!Array.isArray(editRanges) || editRanges.length === 0) return;
    const span = Math.max(1, end - start);
    ctx.save();
    const fill = theme === "light" ? "rgba(147, 51, 234, 0.14)" : "rgba(192, 132, 252, 0.16)";
    const stroke = theme === "light" ? "rgba(147, 51, 234, 0.72)" : "rgba(192, 132, 252, 0.78)";
    for (const ed of editRanges) {
      const isInsert = ed.start === ed.end;
      if (isInsert ? (ed.start < start || ed.start >= end) : (ed.end <= start || ed.start >= end)) {
        continue;
      }
      const x0 = ((ed.start - start) / span) * w;
      const x1 = ((ed.end - start) / span) * w;
      const cx0 = Math.max(0, Math.min(w - 2, x0));
      const cx1 = Math.max(cx0 + 2, Math.min(w, x1));
      const bw = Math.min(w - cx0, cx1 - cx0);
      if (bw <= 0) continue;
      ctx.fillStyle = fill;
      ctx.fillRect(cx0, 0, bw, h);
      ctx.strokeStyle = stroke;
      ctx.lineWidth = 1;
      ctx.setLineDash([3, 2]);
      ctx.beginPath();
      if (x0 >= 0 && x0 <= w) {
        ctx.moveTo(Math.round(cx0) + 0.5, 0);
        ctx.lineTo(Math.round(cx0) + 0.5, h);
      }
      if (x1 >= 0 && x1 <= w && cx1 - cx0 > 4) {
        ctx.moveTo(Math.round(cx1) + 0.5, 0);
        ctx.lineTo(Math.round(cx1) + 0.5, h);
      }
      ctx.stroke();
    }
    ctx.restore();
  }

  function drawZoomNotice(ctx, w, h, message, theme) {
    const txt = message || "Zoom in to run live ML model";
    const sub = "Click here to zoom in";
    ctx.save();
    ctx.font = '11px ui-monospace, "SF Mono", Menlo, monospace';
    const tw = Math.max(ctx.measureText(txt).width, ctx.measureText(sub).width);
    const pw = Math.min(w - 16, tw + 24);
    const ph = Math.min(h - 10, 36);
    const px = Math.max(8, (w - pw) / 2);
    const py = Math.max(4, (h - ph) / 2);
    ctx.fillStyle = theme === "light" ? "rgba(245, 158, 11, 0.13)" : "rgba(245, 158, 11, 0.15)";
    ctx.strokeStyle = theme === "light" ? "rgba(217, 119, 6, 0.5)" : "rgba(251, 191, 36, 0.45)";
    ctx.lineWidth = 1;
    ctx.fillRect(px, py, pw, ph);
    ctx.strokeRect(px + 0.5, py + 0.5, pw - 1, ph - 1);
    ctx.fillStyle = theme === "light" ? "#b45309" : "#fbbf24";
    ctx.textAlign = "center";
    ctx.textBaseline = "middle";
    if (ph >= 30) {
      ctx.fillText(txt, w / 2, py + ph * 0.36, pw - 12);
      ctx.font = "10px -apple-system, BlinkMacSystemFont, sans-serif";
      ctx.fillStyle = theme === "light" ? "#92400e" : "#fcd34d";
      ctx.fillText(sub, w / 2, py + ph * 0.74, pw - 12);
    } else {
      ctx.fillText(txt, w / 2, py + ph / 2, pw - 12);
    }
    ctx.restore();
  }

  function drawPendingBadge(ctx, w, theme) {
    const lbl = "Running ML\u2026";
    ctx.save();
    ctx.font = '600 10px ui-monospace, "SF Mono", Menlo, monospace';
    const tw = ctx.measureText(lbl).width;
    const pw = tw + 12;
    const px = Math.max(4, w - pw - 6);
    ctx.fillStyle = theme === "light" ? "rgba(147, 51, 234, 0.15)" : "rgba(168, 85, 247, 0.24)";
    ctx.fillRect(px, 3, pw, 15);
    ctx.fillStyle = theme === "light" ? "#7e22ce" : "#d8b4fe";
    ctx.textBaseline = "top";
    ctx.fillText(lbl, px + 6, 5);
    ctx.restore();
  }

  function drawOverlay(ctx, w, h, pal, hoverX, selection) {
    if (selection && Math.abs(selection.x1 - selection.x0) > 2) {
      const sx = Math.min(selection.x0, selection.x1);
      const sw = Math.abs(selection.x1 - selection.x0);
      ctx.fillStyle = pal.selectFill;
      ctx.fillRect(sx, 0, sw, h);
      ctx.strokeStyle = pal.selectStroke;
      ctx.lineWidth = 1;
      ctx.strokeRect(sx + 0.5, 0.5, sw - 1, h - 1);
    }
    if (hoverX !== null && hoverX >= 0 && hoverX <= w) {
      ctx.save();
      ctx.strokeStyle = pal.hairline;
      ctx.lineWidth = 1;
      ctx.setLineDash([3, 3]);
      ctx.beginPath();
      ctx.moveTo(Math.round(hoverX) + 0.5, 0);
      ctx.lineTo(Math.round(hoverX) + 0.5, h);
      ctx.stroke();
      ctx.restore();
    }
  }

  /* Twin vertical anchor hairlines projected from a hovered Hi-C contact pixel */
  function drawAnchorGuides(canvas, start, end, anchorCoords, theme) {
    if (!canvas || !anchorCoords || anchorCoords.bp1 == null || anchorCoords.bp2 == null) return;
    const dpr = window.devicePixelRatio || 1;
    const rect = canvas.getBoundingClientRect();
    const w = Math.max(1, Math.floor(rect.width));
    const h = Math.max(1, Math.floor(rect.height));
    const span = Math.max(1, end - start);
    const ctx = canvas.getContext("2d");
    ctx.save();
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    ctx.strokeStyle = theme === "light" ? "rgba(217, 70, 239, 0.72)" : "rgba(244, 114, 182, 0.78)";
    ctx.lineWidth = 1.25;
    ctx.setLineDash([4, 3]);
    ctx.beginPath();
    for (const bp of [anchorCoords.bp1, anchorCoords.bp2]) {
      const x = ((bp - start) / span) * w;
      if (x >= 0 && x <= w) {
        const xr = Math.round(x) + 0.5;
        ctx.moveTo(xr, 0);
        ctx.lineTo(xr, h);
      }
    }
    ctx.stroke();
    ctx.restore();
  }

  /* 1. Ideogram */
  function drawIdeogram(canvas, cytoData, viewStart, viewEnd, theme) {
    const { ctx, w, h } = setupCanvas(canvas);
    const pal = getThemePalette(theme);
    ctx.fillStyle = pal.bgHeader;
    ctx.fillRect(0, 0, w, h);

    if (!cytoData || !cytoData.size) return;
    const padX = 8;
    const barW = Math.max(10, w - padX * 2);
    const barH = 12;
    const barY = Math.floor((h - barH) / 2);
    const chromSize = cytoData.size;
    const bands = cytoData.bands || [];

    // Draw rounded capsule clip
    ctx.save();
    ctx.beginPath();
    const r = barH / 2;
    ctx.roundRect(padX, barY, barW, barH, r);
    ctx.clip();

    if (bands.length === 0) {
      ctx.fillStyle = pal.stains.gpos25;
      ctx.fillRect(padX, barY, barW, barH);
    } else {
      for (const b of bands) {
        const x0 = padX + (b.start / chromSize) * barW;
        const x1 = padX + (b.end / chromSize) * barW;
        ctx.fillStyle = pal.stains[b.stain] || pal.stains.gneg;
        ctx.fillRect(x0, barY, Math.max(1, x1 - x0), barH);
      }
    }
    ctx.restore();

    // Capsule border
    ctx.strokeStyle = pal.zeroLine;
    ctx.lineWidth = 1;
    ctx.beginPath();
    ctx.roundRect(padX + 0.5, barY + 0.5, barW - 1, barH - 1, r);
    ctx.stroke();

    // Red viewport indicator
    const vx0 = padX + (viewStart / chromSize) * barW;
    const vx1 = padX + (viewEnd / chromSize) * barW;
    const vw = Math.max(4, vx1 - vx0);
    const cx = vx1 - vx0 < 4 ? (vx0 + vx1) / 2 - 2 : vx0;
    ctx.fillStyle = "rgba(239, 68, 68, 0.28)";
    ctx.fillRect(cx, barY - 4, vw, barH + 8);
    ctx.strokeStyle = "#ef4444";
    ctx.lineWidth = 1.6;
    ctx.strokeRect(cx + 0.5, barY - 3.5, vw - 1, barH + 7);
  }

  /* 2. Ruler */
  function drawRuler(canvas, start, end, theme, hoverX, selection, editRanges = null) {
    const { ctx, w, h } = setupCanvas(canvas);
    const pal = getThemePalette(theme);
    ctx.fillStyle = pal.bgHeader;
    ctx.fillRect(0, 0, w, h);

    const span = Math.max(1, end - start);
    ctx.font = '10.5px ui-monospace, "SF Mono", Menlo, monospace';
    ctx.textBaseline = "top";

    // Choose the smallest 1/2/5 * 10^k tick step whose formatted labels fit cleanly without colliding.
    const approxStep = span / Math.max(2, Math.floor(w / 76));
    const exp = Math.floor(Math.log10(Math.max(1, approxStep)));
    const mults = [1, 2, 5];
    let step = 1;
    let foundStep = false;
    for (let e = Math.max(0, exp - 1); e <= exp + 5 && !foundStep; e++) {
      const mag = Math.pow(10, e);
      for (const m of mults) {
        const cand = Math.max(1, Math.round(m * mag));
        const basePos = Math.max(cand, Math.ceil(end / cand) * cand);
        const wA = ctx.measureText(formatRulerCoord(basePos, cand, end)).width;
        const wB = ctx.measureText(formatRulerCoord(basePos + cand, cand, end)).width;
        const minPx = Math.max(76, Math.ceil(Math.max(wA, wB)) + 28);
        if ((cand / span) * w >= minPx) {
          step = cand;
          foundStep = true;
          break;
        }
      }
    }
    if (!foundStep) {
      const mag = Math.pow(10, Math.floor(Math.log10(Math.max(1, span))));
      step = Math.max(1, Math.round(mag));
    }

    const firstTick = Math.ceil(start / step) * step;

    ctx.strokeStyle = pal.zeroLine;
    ctx.fillStyle = pal.textMuted;

    // Minor ticks
    const minorStep = step >= 10 ? step / 5 : 1;
    if (minorStep >= 1) {
      const firstMinor = Math.ceil(start / minorStep) * minorStep;
      ctx.beginPath();
      for (let pos = firstMinor; pos <= end; pos += minorStep) {
        const x = Math.round(((pos - start) / span) * w) + 0.5;
        ctx.moveTo(x, h - 4);
        ctx.lineTo(x, h);
      }
      ctx.strokeStyle = pal.grid;
      ctx.stroke();
    }

    // Major ticks + non-overlapping labels (compact kb/Mb on zoom-outs)
    ctx.strokeStyle = pal.zeroLine;
    ctx.beginPath();
    let lastLabelRight = -Infinity;
    for (let pos = firstTick; pos <= end; pos += step) {
      const x = Math.round(((pos - start) / span) * w) + 0.5;
      ctx.moveTo(x, h - 9);
      ctx.lineTo(x, h);
      const label = formatRulerCoord(pos, step, end);
      const labelW = ctx.measureText(label).width;
      const lx = x + 3;
      if (lx > 4 && lx >= lastLabelRight + 10 && lx + labelW <= w - 4) {
        ctx.fillText(label, lx, 4);
        lastLabelRight = lx + labelW;
      }
    }
    ctx.stroke();

    drawEditMarkers(ctx, w, h, start, end, editRanges, theme);
    drawOverlay(ctx, w, h, pal, hoverX, selection);
  }

  /* 3. Reference DNA Sequence */
  function drawSequence(canvas, start, end, seqData, theme, hoverX, selection, editRanges = null) {
    const { ctx, w, h } = setupCanvas(canvas);
    const pal = getThemePalette(theme);
    ctx.fillStyle = pal.bgHeader;
    ctx.fillRect(0, 0, w, h);

    const span = Math.max(1, end - start);
    if (!seqData || seqData.too_wide || !seqData.sequence || span > 400) {
      ctx.fillStyle = pal.textMuted;
      ctx.font = "11px -apple-system, BlinkMacSystemFont, sans-serif";
      ctx.textBaseline = "middle";
      ctx.fillText("Zoom in to \u2264 400 bp to inspect reference DNA bases", 10, h / 2);
      drawOverlay(ctx, w, h, pal, hoverX, selection);
      return;
    }

    const seq = seqData.sequence;
    const seqStart = seqData.start;
    const pxPerBp = w / span;
    const showLetters = pxPerBp >= 7.5;

    ctx.font = 'bold 11px ui-monospace, "SF Mono", Menlo, monospace';
    ctx.textAlign = "center";
    ctx.textBaseline = "middle";

    for (let i = 0; i < seq.length; i++) {
      const pos = seqStart + i;
      if (pos + 1 < start || pos > end) continue;
      const x0 = ((pos - start) / span) * w;
      const bw = Math.max(1, pxPerBp);
      const rawCh = seq[i];
      const upper = rawCh.toUpperCase();
      const isSoftMasked = rawCh !== upper;

      ctx.fillStyle = BASE_COLORS[upper] || BASE_COLORS.N;
      ctx.globalAlpha = isSoftMasked ? 0.48 : 0.92;
      ctx.fillRect(x0, 3, Math.max(0.8, bw - (pxPerBp >= 4 ? 0.5 : 0)), h - 6);

      if (showLetters) {
        ctx.globalAlpha = 1;
        ctx.fillStyle = isSoftMasked && theme === "light" ? "#0f172a" : "#ffffff";
        ctx.fillText(rawCh, x0 + bw / 2, h / 2 + 0.5);
      }
    }
    ctx.globalAlpha = 1;
    ctx.textAlign = "left";
    drawEditMarkers(ctx, w, h, start, end, editRanges, theme);
    drawOverlay(ctx, w, h, pal, hoverX, selection);
  }

  /* 4. Signal Track */
  function computeSignalBounds(trackCfg, trackData) {
    if (!trackData || trackData.error || trackData.mode === "zoom_in" || trackData.zoom_required) {
      return { min: 0, max: 1, empty: true };
    }
    const vals = computeTransformedValues(trackData.values || [], trackCfg);
    let lo = Infinity;
    let hi = -Infinity;
    for (let i = 0; i < vals.length; i++) {
      const tv = vals[i];
      if (tv === null || tv === undefined || !Number.isFinite(tv)) continue;
      if (tv < lo) lo = tv;
      if (tv > hi) hi = tv;
    }
    if (!Number.isFinite(lo) || !Number.isFinite(hi)) {
      return { min: 0, max: 1, empty: true };
    }
    if (lo > 0) lo = 0;
    if (hi < 0) hi = 0;
    if (hi === lo) hi = lo + 1;
    return { min: lo, max: hi, empty: false };
  }

  function drawSignalTrack(canvas, start, end, trackCfg, trackData, yBounds, theme, hoverX, selection, opts = null) {
    const { ctx, w, h } = setupCanvas(canvas);
    const pal = getThemePalette(theme);
    ctx.fillStyle = pal.bg;
    ctx.fillRect(0, 0, w, h);

    const editRanges = opts?.editRanges || null;
    const isPending = !!opts?.isPending;

    if (!trackData) {
      drawEditMarkers(ctx, w, h, start, end, editRanges, theme);
      if (isPending) drawPendingBadge(ctx, w, theme);
      drawOverlay(ctx, w, h, pal, hoverX, selection);
      return;
    }

    if (trackData.mode === "zoom_in" || trackData.zoom_required) {
      drawZoomNotice(ctx, w, h, trackData.message, theme);
      drawOverlay(ctx, w, h, pal, hoverX, selection);
      return;
    }

    if (trackData.error) {
      ctx.fillStyle = "#f43f5e";
      ctx.font = '11.5px ui-monospace, "SF Mono", Menlo, monospace';
      ctx.textBaseline = "middle";
      ctx.fillText("Error: " + trackData.error, 10, h / 2);
      drawOverlay(ctx, w, h, pal, hoverX, selection);
      return;
    }

    const padTop = 10;
    const padBottom = 5;
    const plotH = Math.max(10, h - padTop - padBottom);
    const yMin = yBounds.min;
    const yMax = yBounds.max > yBounds.min ? yBounds.max : yBounds.min + 1;
    const yRange = yMax - yMin;
    const toY = (v) => padTop + (1 - (v - yMin) / yRange) * plotH;
    const zeroY = Math.max(padTop, Math.min(padTop + plotH, toY(0)));

    // Subtle horizontal gridlines
    ctx.strokeStyle = pal.grid;
    ctx.lineWidth = 1;
    ctx.beginPath();
    const midY = Math.round(padTop + plotH / 2) + 0.5;
    ctx.moveTo(0, midY);
    ctx.lineTo(w, midY);
    ctx.stroke();

    // Zero baseline
    ctx.strokeStyle = pal.zeroLine;
    ctx.beginPath();
    ctx.moveTo(0, Math.round(zeroY) + 0.5);
    ctx.lineTo(w, Math.round(zeroY) + 0.5);
    ctx.stroke();

    const starts = trackData.starts || [];
    const ends = trackData.ends || [];
    const values = computeTransformedValues(trackData.values || [], trackCfg);
    const n = values.length;
    const span = Math.max(1, end - start);
    const logScale = !!trackCfg.logScale;
    const smoothW = Math.max(0, Math.floor(Number(trackCfg.smoothWindow) || 0));
    const zscore = !!trackCfg.zscore;
    const style = trackCfg.style || "bar";
    const posColor = trackCfg.color || "#38bdf8";
    const negColor = pal.negSignal;

    if (n > 0) {
      // Clip plotted signal geometry strictly to the plot region so fixed scales
      // and edge bins never bleed onto the Y-scale pill or margins.
      ctx.save();
      ctx.beginPath();
      ctx.rect(0, padTop, w, plotH);
      ctx.clip();

      // Pixel-envelope aggregation when there are many bins (> width),
      // so 1bp ChEC-seq spikes are NEVER lost to sub-pixel aliasing!
      const useEnvelope = n > w * 1.15 && style !== "points";

      if (useEnvelope) {
        const colMax = new Float64Array(w);
        const colMin = new Float64Array(w);
        const colHas = new Uint8Array(w);
        colMax.fill(-Infinity);
        colMin.fill(Infinity);

        for (let i = 0; i < n; i++) {
          const tv = values[i];
          if (tv === null || tv === undefined || !Number.isFinite(tv)) continue;
          if (ends[i] <= start || starts[i] >= end) continue;
          const x0 = Math.floor(((starts[i] - start) / span) * w);
          const x1 = Math.ceil(((ends[i] - start) / span) * w);
          const pxStart = Math.max(0, Math.min(w - 1, x0));
          const pxEnd = Math.min(w, Math.max(pxStart + 1, x1));
          for (let px = pxStart; px < pxEnd; px++) {
            colHas[px] = 1;
            if (tv > colMax[px]) colMax[px] = tv;
            if (tv < colMin[px]) colMin[px] = tv;
          }
        }

        if (style === "line") {
          ctx.strokeStyle = posColor;
          ctx.lineWidth = 1.3;
          ctx.beginPath();
          let started = false;
          for (let px = 0; px < w; px++) {
            if (!colHas[px]) {
              started = false;
              continue;
            }
            const yTop = toY(colMax[px]);
            const yBot = toY(colMin[px]);
            if (!started) {
              ctx.moveTo(px + 0.5, yTop);
              started = true;
            } else {
              ctx.lineTo(px + 0.5, yTop);
            }
            if (Math.abs(yBot - yTop) > 1) {
              ctx.lineTo(px + 0.5, yBot);
            }
          }
          ctx.stroke();
        } else {
          // Bar / Area envelope
          for (let px = 0; px < w; px++) {
            if (!colHas[px]) continue;
            const hi = colMax[px];
            const lo = colMin[px];
            if (hi > 0) {
              const y = Math.max(padTop, toY(hi));
              ctx.fillStyle = posColor;
              ctx.fillRect(px, y, 1, Math.max(1, zeroY - y));
            }
            if (lo < 0) {
              const y = Math.min(padTop + plotH, toY(lo));
              ctx.fillStyle = negColor;
              ctx.fillRect(px, zeroY, 1, Math.max(1, y - zeroY));
            }
          }
        }
      } else if (style === "bar") {
        for (let i = 0; i < n; i++) {
          const tv = values[i];
          if (tv === null || tv === undefined || !Number.isFinite(tv)) continue;
          if (ends[i] <= start || starts[i] >= end) continue;
          const x0 = ((starts[i] - start) / span) * w;
          const x1 = ((ends[i] - start) / span) * w;
          const bw = Math.max(1.2, x1 - x0 - (x1 - x0 > 3 ? 0.4 : 0));
          const y = Math.max(padTop, Math.min(padTop + plotH, toY(tv)));
          ctx.fillStyle = tv >= 0 ? posColor : negColor;
          if (tv >= 0) {
            ctx.fillRect(x0, y, bw, Math.max(1, zeroY - y));
          } else {
            ctx.fillRect(x0, zeroY, bw, Math.max(1, y - zeroY));
          }
        }
      } else if (style === "area") {
        // Draw filled polygon segments broken on NaN, split-colored above/below zero
        let seg = [];
        let segHasPos = false;
        let segHasNeg = false;
        const drawAreaHalf = (color, clipY, clipH) => {
          ctx.save();
          if (clipH !== null) {
            ctx.beginPath();
            ctx.rect(0, clipY, w, Math.max(0, clipH));
            ctx.clip();
          }
          ctx.fillStyle = color;
          ctx.globalAlpha = 0.28;
          ctx.beginPath();
          ctx.moveTo(seg[0][0], zeroY);
          for (let k = 0; k < seg.length; k++) ctx.lineTo(seg[k][0], seg[k][1]);
          ctx.lineTo(seg[seg.length - 1][0], zeroY);
          ctx.closePath();
          ctx.fill();

          ctx.globalAlpha = 0.95;
          ctx.strokeStyle = color;
          ctx.lineWidth = 1.4;
          ctx.beginPath();
          for (let k = 0; k < seg.length; k++) {
            if (k === 0) ctx.moveTo(seg[k][0], seg[k][1]);
            else ctx.lineTo(seg[k][0], seg[k][1]);
          }
          ctx.stroke();
          ctx.restore();
        };
        const flushSeg = () => {
          if (seg.length === 0) return;
          if (!segHasNeg) {
            drawAreaHalf(posColor, 0, null);
          } else if (!segHasPos) {
            drawAreaHalf(negColor, 0, null);
          } else {
            if (zeroY > padTop) drawAreaHalf(posColor, padTop, zeroY - padTop);
            if (zeroY < padTop + plotH) drawAreaHalf(negColor, zeroY, padTop + plotH - zeroY);
          }
          seg = [];
          segHasPos = false;
          segHasNeg = false;
        };

        for (let i = 0; i < n; i++) {
          const tv = values[i];
          if (tv === null || tv === undefined || !Number.isFinite(tv)) {
            flushSeg();
            continue;
          }
          const mid = (starts[i] + ends[i]) / 2;
          const x = ((mid - start) / span) * w;
          const y = toY(tv);
          if (tv >= 0) segHasPos = true;
          else segHasNeg = true;
          seg.push([x, y]);
        }
        flushSeg();
      } else if (style === "line") {
        ctx.strokeStyle = posColor;
        ctx.lineWidth = 1.5;
        ctx.beginPath();
        let penDown = false;
        for (let i = 0; i < n; i++) {
          const tv = values[i];
          if (tv === null || tv === undefined || !Number.isFinite(tv)) {
            penDown = false;
            continue;
          }
          const mid = (starts[i] + ends[i]) / 2;
          const x = ((mid - start) / span) * w;
          const y = toY(tv);
          if (!penDown) {
            ctx.moveTo(x, y);
            penDown = true;
          } else {
            ctx.lineTo(x, y);
          }
        }
        ctx.stroke();
      } else if (style === "points") {
        for (let i = 0; i < n; i++) {
          const tv = values[i];
          if (tv === null || tv === undefined || !Number.isFinite(tv)) continue;
          const mid = (starts[i] + ends[i]) / 2;
          const x = ((mid - start) / span) * w;
          if (x < -3 || x > w + 3) continue;
          const y = Math.max(padTop, Math.min(padTop + plotH, toY(tv)));
          ctx.fillStyle = tv >= 0 ? posColor : negColor;
          ctx.beginPath();
          ctx.arc(x, y, 2.2, 0, Math.PI * 2);
          ctx.fill();
        }
      }

      ctx.restore();
    }

    // Horizontal reference lines (misha.browser hlines)
    const hlines = trackCfg.hlines;
    if (Array.isArray(hlines) && hlines.length > 0) {
      let finiteSorted = null;
      let zStats = null;
      const getFinite = () => {
        if (finiteSorted !== null) return finiteSorted;
        const arr = [];
        for (let i = 0; i < n; i++) {
          const v = values[i];
          if (v !== null && v !== undefined && Number.isFinite(v)) arr.push(v);
        }
        arr.sort((a, b) => a - b);
        finiteSorted = arr;
        return arr;
      };
      const getZStats = () => {
        if (zStats !== null) return zStats;
        const preZ = computeTransformedValues(trackData.values || [], Object.assign({}, trackCfg, { zscore: false }));
        let sum = 0;
        let cnt = 0;
        for (let i = 0; i < preZ.length; i++) {
          const v = preZ[i];
          if (v !== null && v !== undefined && Number.isFinite(v)) {
            sum += v;
            cnt++;
          }
        }
        if (cnt === 0) {
          zStats = { valid: false, mean: 0, sd: 0 };
          return zStats;
        }
        const mean = sum / cnt;
        let sq = 0;
        if (cnt > 1) {
          for (let i = 0; i < preZ.length; i++) {
            const v = preZ[i];
            if (v !== null && v !== undefined && Number.isFinite(v)) {
              const d = v - mean;
              sq += d * d;
            }
          }
        }
        const sd = cnt > 1 ? Math.sqrt(sq / cnt) : 0;
        zStats = { valid: true, mean, sd };
        return zStats;
      };
      ctx.save();
      ctx.font = '9.5px ui-monospace, "SF Mono", Menlo, monospace';
      for (const hl of hlines) {
        let yVal = null;
        if (hl.y !== "" && hl.y !== undefined && hl.y !== null && Number.isFinite(Number(hl.y))) {
          yVal = Number(hl.y);
          if (logScale) yVal = transformValue(yVal, true);
          if (zscore) {
            const st = getZStats();
            if (!st.valid) {
              yVal = null;
            } else if (st.sd > 1e-12) {
              yVal = (yVal - st.mean) / st.sd;
            } else {
              yVal = Math.abs(yVal - st.mean) <= 1e-12 ? 0 : null;
            }
          }
        } else if (hl.stat) {
          const fin = getFinite();
          if (fin.length > 0) {
            if (hl.stat === "mean") {
              yVal = fin.reduce((a, b) => a + b, 0) / fin.length;
            } else if (hl.stat === "median") {
              yVal = fin[Math.floor(fin.length / 2)];
            } else if (hl.stat === "quantile" || hl.stat === "quantile_global") {
              const q = Math.max(0, Math.min(1, Number(hl.q ?? 0.95)));
              yVal = fin[Math.min(fin.length - 1, Math.floor(q * (fin.length - 1)))];
            }
          }
        }
        if (yVal === null || yVal < yMin || yVal > yMax) continue;
        const py = Math.round(toY(yVal)) + 0.5;
        ctx.strokeStyle = hl.color || pal.textMuted;
        ctx.lineWidth = 1.1;
        const lt = hl.linetype || "dashed";
        ctx.setLineDash(lt === "solid" ? [] : lt === "dotted" ? [2, 3] : [5, 4]);
        ctx.beginPath();
        ctx.moveTo(0, py);
        ctx.lineTo(w, py);
        ctx.stroke();

        const lbl = hl.label ? `${hl.label} (${formatVal(yVal)})` : formatVal(yVal);
        const lw = ctx.measureText(lbl).width;
        const ly = Math.max(2, Math.min(h - 14, py - 12));
        ctx.setLineDash([]);
        ctx.fillStyle = theme === "light" ? "rgba(255,255,255,0.84)" : "rgba(13,18,26,0.82)";
        ctx.fillRect(w - lw - 10, ly, lw + 6, 12);
        ctx.fillStyle = hl.color || pal.textMuted;
        ctx.textBaseline = "top";
        ctx.fillText(lbl, w - lw - 7, ly + 1);
      }
      ctx.restore();
    }

    // Y-axis range label (top-left of canvas, classic IGV)
    const tags = [];
    if (smoothW > 1) tags.push(`sm${smoothW}`);
    if (logScale) tags.push("log2");
    if (zscore) tags.push("z");
    const scaleStr = `[${formatVal(yMin)} – ${formatVal(yMax)}]${tags.length ? " " + tags.join(" ") : ""}`;
    ctx.font = '10px ui-monospace, "SF Mono", Menlo, monospace';
    const tw = ctx.measureText(scaleStr).width;
    ctx.fillStyle = theme === "light" ? "rgba(255,255,255,0.82)" : "rgba(13,18,26,0.78)";
    ctx.fillRect(4, 2, tw + 8, 14);
    ctx.fillStyle = pal.textMuted;
    ctx.textBaseline = "top";
    ctx.fillText(scaleStr, 8, 4);

    drawEditMarkers(ctx, w, h, start, end, editRanges, theme);
    if (isPending) drawPendingBadge(ctx, w, theme);
    drawOverlay(ctx, w, h, pal, hoverX, selection);
  }

  function hitTestSignal(trackData, coord) {
    if (!trackData || !trackData.starts || trackData.starts.length === 0) return null;
    const starts = trackData.starts;
    const ends = trackData.ends;
    const values = trackData.values;
    // Binary search for last index with starts[i] <= coord
    let lo = 0;
    let hi = starts.length - 1;
    let ans = -1;
    while (lo <= hi) {
      const mid = (lo + hi) >> 1;
      if (starts[mid] <= coord) {
        ans = mid;
        lo = mid + 1;
      } else {
        hi = mid - 1;
      }
    }
    if (ans >= 0 && coord < ends[ans]) {
      return { start: starts[ans], end: ends[ans], value: values[ans] };
    }
    return null;
  }

  /* 5. Composite Gene Track */
  function packLanes(items, start, span, w, labelFn) {
    const laneEnds = [];
    const placed = [];
    for (const item of items) {
      const x0 = ((item.start - start) / span) * w;
      const x1 = ((item.end - start) / span) * w;
      const label = labelFn ? labelFn(item) : "";
      const estLabelW = label ? label.length * 6.5 + 8 : 0;
      const visEnd = Math.max(x1 + 6, x0 + estLabelW);
      let lane = 0;
      while (lane < laneEnds.length && laneEnds[lane] > x0 - 4) {
        lane++;
      }
      if (lane === laneEnds.length) laneEnds.push(visEnd);
      else laneEnds[lane] = visEnd;
      placed.push({ item, x0, x1, lane, label });
    }
    return { placed, numLanes: Math.max(1, laneEnds.length) };
  }

  function computeLaneLabelSlots(visible, w, ctx) {
    const byLane = new Map();
    for (const p of visible) {
      let arr = byLane.get(p.lane);
      if (!arr) {
        arr = [];
        byLane.set(p.lane, arr);
      }
      arr.push(p);
    }
    const slots = new Map();
    for (const arr of byLane.values()) {
      arr.sort((a, b) => a.x0 - b.x0);
      let prevRight = -Infinity;
      for (let i = 0; i < arr.length; i++) {
        const p = arr[i];
        const curEnd = Math.min(w, Math.max(p.x0 + 2, p.x1));
        if (!p.label) {
          prevRight = Math.max(prevRight, curEnd);
          continue;
        }
        const nextLeft = i + 1 < arr.length ? Math.max(0, arr[i + 1].x0) : w;
        const lw = ctx.measureText(p.label).width;
        const minLeft = Math.max(2, prevRight + 4);
        const maxRight = Math.min(w - 2, nextLeft - 4);
        let lx = Math.max(minLeft, p.x0);
        if (lx + lw > maxRight) lx = Math.max(minLeft, maxRight - lw);
        const avail = maxRight - lx;
        if (avail >= 14 && lx < maxRight) {
          slots.set(p, { x: lx, maxW: avail });
          prevRight = Math.max(prevRight, curEnd, lx + Math.min(lw, avail));
        } else {
          prevRight = Math.max(prevRight, curEnd);
        }
      }
    }
    return slots;
  }

  function drawGeneTrack(canvas, start, end, geneData, theme, hoverX, selection) {
    const { ctx, w, h } = setupCanvas(canvas);
    const pal = getThemePalette(theme);
    ctx.fillStyle = pal.bg;
    ctx.fillRect(0, 0, w, h);

    const genes = (geneData && geneData.genes) || [];
    if (geneData && geneData.error) {
      ctx.fillStyle = "#f43f5e";
      ctx.font = '11.5px ui-monospace, "SF Mono", Menlo, monospace';
      ctx.textBaseline = "middle";
      ctx.fillText("Error: " + geneData.error, 10, h / 2);
      drawOverlay(ctx, w, h, pal, hoverX, selection);
      return [];
    }
    const span = Math.max(1, end - start);
    const showLabels = genes.length <= 220;
    const { placed } = packLanes(genes, start, span, w, showLabels ? (g) => g.geneName : null);

    const laneH = showLabels ? 24 : 14;
    const padTop = 6;
    const hitBoxes = [];

    ctx.font = "600 10.5px -apple-system, BlinkMacSystemFont, sans-serif";
    ctx.textBaseline = "top";

    const visible = [];
    for (const p of placed) {
      const yBase = padTop + p.lane * laneH;
      if (yBase > h) continue;
      if (p.x1 <= 0 || p.x0 >= w) continue;
      visible.push(p);
    }
    const labelSlots = showLabels ? computeLaneLabelSlots(visible, w, ctx) : null;

    for (const p of visible) {
      const yBase = padTop + p.lane * laneH;
      const g = p.item;
      const color = g.strand > 0 ? pal.genePlus : g.strand < 0 ? pal.geneMinus : pal.geneNeutral;
      const cx0 = Math.max(0, p.x0);
      const cx1 = Math.min(w, Math.max(p.x0 + 2, p.x1));
      const midY = yBase + 5;

      // Intron backbone
      ctx.strokeStyle = color;
      ctx.lineWidth = 1.4;
      ctx.beginPath();
      ctx.moveTo(cx0, midY);
      ctx.lineTo(cx1, midY);
      ctx.stroke();

      // Directional chevrons along introns
      if (g.strand !== 0 && cx1 - cx0 > 18) {
        const dir = g.strand > 0 ? 1 : -1;
        ctx.beginPath();
        for (let cx = cx0 + 10; cx < cx1 - 8; cx += 22) {
          ctx.moveTo(cx - dir * 3, midY - 3);
          ctx.lineTo(cx + dir * 2, midY);
          ctx.lineTo(cx - dir * 3, midY + 3);
        }
        ctx.stroke();
      }

      // Exon blocks
      ctx.fillStyle = color;
      for (const ex of g.exons) {
        const ex0 = ((ex[0] - start) / span) * w;
        const ex1 = ((ex[1] - start) / span) * w;
        if (ex1 <= 0 || ex0 >= w) continue;
        const bx = Math.max(0, ex0);
        const bw = Math.max(2, Math.min(w, ex1) - bx);
        ctx.fillRect(bx, yBase + 1, bw, 9);
      }

      // Gene symbol label (clipped to lane bounds to avoid colliding with neighbors)
      const slot = labelSlots ? labelSlots.get(p) : null;
      if (slot) {
        ctx.save();
        ctx.beginPath();
        ctx.rect(slot.x, yBase + 10, slot.maxW, 13);
        ctx.clip();
        ctx.fillStyle = pal.text;
        ctx.fillText(p.label, slot.x, yBase + 11);
        ctx.restore();
      }

      hitBoxes.push({
        x0: cx0,
        x1: Math.min(w, Math.max(cx1, slot ? slot.x + Math.min(ctx.measureText(p.label).width, slot.maxW) : cx0 + 8)),
        y0: yBase,
        y1: yBase + laneH - 2,
        gene: g,
      });
    }

    drawOverlay(ctx, w, h, pal, hoverX, selection);
    return hitBoxes;
  }

  /* 6. Interval Set Track */
  function drawIntervalTrack(canvas, start, end, ivData, trackCfg, theme, hoverX, selection) {
    const { ctx, w, h } = setupCanvas(canvas);
    const pal = getThemePalette(theme);
    ctx.fillStyle = pal.bg;
    ctx.fillRect(0, 0, w, h);

    if (!ivData) {
      drawOverlay(ctx, w, h, pal, hoverX, selection);
      return [];
    }
    if (ivData.error) {
      ctx.fillStyle = "#f43f5e";
      ctx.font = '11.5px ui-monospace, "SF Mono", Menlo, monospace';
      ctx.textBaseline = "middle";
      ctx.fillText("Error: " + ivData.error, 10, h / 2);
      drawOverlay(ctx, w, h, pal, hoverX, selection);
      return [];
    }

    const span = Math.max(1, end - start);
    const baseColor = trackCfg.color || "#f59e0b";

    // Density histogram mode when zoomed way out
    if (ivData.mode === "density") {
      const bStarts = ivData.bin_starts || [];
      const bEnds = ivData.bin_ends || [];
      const counts = ivData.counts || [];
      const maxC = Math.max(1, ivData.max_count || 1);
      const padTop = 14;
      const plotH = Math.max(8, h - padTop - 4);
      ctx.fillStyle = baseColor;
      ctx.globalAlpha = 0.78;
      for (let i = 0; i < counts.length; i++) {
        if (!counts[i]) continue;
        const x0 = ((bStarts[i] - start) / span) * w;
        const x1 = ((bEnds[i] - start) / span) * w;
        if (x1 <= 0 || x0 >= w) continue;
        const bh = (counts[i] / maxC) * plotH;
        ctx.fillRect(x0, padTop + plotH - bh, Math.max(1, x1 - x0), bh);
      }
      ctx.globalAlpha = 1;
      ctx.font = '10px ui-monospace, "SF Mono", Menlo, monospace';
      ctx.fillStyle = pal.textMuted;
      ctx.textBaseline = "top";
      ctx.fillText(`Density (${ivData.total.toLocaleString()} intervals; zoom in for items)`, 6, 3);
      drawOverlay(ctx, w, h, pal, hoverX, selection);
      return [];
    }

    const items = ivData.items || [];
    const showLabels = items.length <= 160;
    const labelOf = (it) => it.geneName || it.geneSymbol || it.name || it.kgID || it.class || it.accession || "";
    const { placed } = packLanes(items, start, span, w, showLabels ? labelOf : null);

    const colorCol = resolveIntervalColorBy(ivData, trackCfg);
    const colorMode = trackCfg.colorBy || "auto";
    const laneH = showLabels ? 20 : 12;
    const padTop = colorCol ? 17 : 5;
    const hitBoxes = [];

    ctx.font = "10px -apple-system, BlinkMacSystemFont, sans-serif";
    ctx.textBaseline = "top";

    const visible = [];
    for (const p of placed) {
      const y = padTop + p.lane * laneH;
      if (y > h) continue;
      if (p.x1 <= 0 || p.x0 >= w) continue;
      visible.push(p);
    }
    const labelSlots = showLabels ? computeLaneLabelSlots(visible, w, ctx) : null;

    for (const p of visible) {
      const y = padTop + p.lane * laneH;
      const it = p.item;
      let color = baseColor;
      if (colorCol) {
        const v = it[colorCol.name];
        if (v !== undefined && v !== null) {
          color =
            (colorCol.kind === "num" ? intervalNumericColor(colorCol, v) : intervalCategoryColor(colorCol, v)) ||
            baseColor;
        } else {
          color = pal.textMuted;
        }
      } else if (colorMode === "auto") {
        if (it.class && CCRE_COLORS[it.class]) {
          color = CCRE_COLORS[it.class];
        } else if (it.strand === 1) {
          color = pal.genePlus;
        } else if (it.strand === -1) {
          color = pal.geneMinus;
        }
      }

      const bx = Math.max(0, p.x0);
      const bx1 = Math.min(w, Math.max(p.x0 + 2, p.x1));
      const bw = Math.max(2, bx1 - bx);

      ctx.fillStyle = color;
      ctx.fillRect(bx, y, bw, 8);

      const slot = labelSlots ? labelSlots.get(p) : null;
      if (slot) {
        ctx.save();
        ctx.beginPath();
        ctx.rect(slot.x, y + 8, slot.maxW, 12);
        ctx.clip();
        ctx.fillStyle = pal.textMuted;
        ctx.fillText(p.label, slot.x, y + 9);
        ctx.restore();
      }

      hitBoxes.push({
        x0: bx,
        x1: Math.min(w, Math.max(bx1, slot ? slot.x + Math.min(ctx.measureText(p.label).width, slot.maxW) : bx + 4)),
        y0: y,
        y1: y + laneH - 2,
        item: it,
      });
    }

    if (colorCol) drawIntervalLegend(ctx, w, pal, colorCol, items);
    drawOverlay(ctx, w, h, pal, hoverX, selection);
    return hitBoxes;
  }

  /* 7. PSSM Oriented Motif Hits Track */
  function drawPssmHitsTrack(canvas, start, end, hitData, trackCfg, theme, hoverX, selection) {
    const { ctx, w, h } = setupCanvas(canvas);
    const pal = getThemePalette(theme);
    ctx.fillStyle = pal.bg;
    ctx.fillRect(0, 0, w, h);

    if (!hitData) {
      drawOverlay(ctx, w, h, pal, hoverX, selection);
      return [];
    }

    if (hitData.error) {
      ctx.fillStyle = "#f43f5e";
      ctx.font = '11.5px ui-monospace, "SF Mono", Menlo, monospace';
      ctx.textBaseline = "middle";
      ctx.fillText("Error: " + hitData.error, 10, h / 2);
      drawOverlay(ctx, w, h, pal, hoverX, selection);
      return [];
    }

    const span = Math.max(1, end - start);

    // Zoomed-out C++ pwm.count density mode
    if (hitData.mode === "density") {
      const bStarts = hitData.bin_starts || [];
      const bEnds = hitData.bin_ends || [];
      const counts = hitData.counts || [];
      const maxC = Math.max(1, hitData.max_count || 1);
      const padTop = 14;
      const plotH = Math.max(8, h - padTop - 4);
      ctx.fillStyle = trackCfg.color || "#38bdf8";
      ctx.globalAlpha = 0.82;
      for (let i = 0; i < counts.length; i++) {
        if (!counts[i]) continue;
        const x0 = ((bStarts[i] - start) / span) * w;
        const x1 = ((bEnds[i] - start) / span) * w;
        const bh = (counts[i] / maxC) * plotH;
        ctx.fillRect(x0, padTop + plotH - bh, Math.max(1.2, x1 - x0), bh);
      }
      ctx.globalAlpha = 1;
      ctx.font = '10px ui-monospace, "SF Mono", Menlo, monospace';
      ctx.fillStyle = pal.textMuted;
      ctx.textBaseline = "top";
      ctx.fillText(
        `Motif density (${hitData.total.toLocaleString()} hits \u2265 ${Math.round(hitData.rel_thresh * 100)}%; zoom \u2264 250 kb for oriented sites)`,
        6,
        3
      );
      drawOverlay(ctx, w, h, pal, hoverX, selection);
      return [];
    }

    const hits = hitData.hits || [];
    if (hits.length === 0) {
      ctx.font = '10.5px ui-monospace, "SF Mono", Menlo, monospace';
      ctx.fillStyle = pal.textMuted;
      ctx.textBaseline = "middle";
      ctx.fillText(
        `No hits \u2265 ${Math.round(hitData.rel_thresh * 100)}% (score \u2265 ${hitData.abs_thresh})`,
        10,
        h / 2
      );
      drawOverlay(ctx, w, h, pal, hoverX, selection);
      return [];
    }

    const { placed } = packLanes(hits, start, span, w, null);
    const laneH = 15;
    const padTop = 6;
    const hitBoxes = [];
    const pxPerBp = w / span;
    const showSeq = pxPerBp >= 6.5;

    ctx.font = 'bold 9.5px ui-monospace, "SF Mono", Menlo, monospace';
    ctx.textBaseline = "middle";

    for (const p of placed) {
      const y = padTop + p.lane * laneH;
      if (y + 11 > h) continue;
      if (p.x1 <= 0 || p.x0 >= w) continue;
      const it = p.item;
      const bx0 = Math.max(0, p.x0);
      const bx1 = Math.min(w, Math.max(p.x0 + 4, p.x1));
      const bw = Math.max(4, bx1 - bx0);
      const bh = 11;
      const tip = Math.min(5, bw * 0.35);

      const isPlus = it.strand >= 0;
      const fillCol = isPlus ? "#0ea5e9" : "#f43f5e";
      const alpha = 0.42 + 0.58 * Math.max(0, Math.min(1, it.rel_score ?? 0.8));

      ctx.save();
      ctx.fillStyle = fillCol;
      ctx.globalAlpha = alpha;
      ctx.beginPath();
      if (isPlus) {
        ctx.moveTo(bx0, y);
        ctx.lineTo(bx0 + bw - tip, y);
        ctx.lineTo(bx0 + bw, y + bh / 2);
        ctx.lineTo(bx0 + bw - tip, y + bh);
        ctx.lineTo(bx0, y + bh);
      } else {
        ctx.moveTo(bx0 + tip, y);
        ctx.lineTo(bx0 + bw, y);
        ctx.lineTo(bx0 + bw, y + bh);
        ctx.lineTo(bx0 + tip, y + bh);
        ctx.lineTo(bx0, y + bh / 2);
      }
      ctx.closePath();
      ctx.fill();
      ctx.restore();

      if (showSeq && it.seq && bw >= it.seq.length * 5.8) {
        ctx.fillStyle = "#ffffff";
        ctx.textAlign = "center";
        ctx.fillText(it.seq, bx0 + bw / 2, y + bh / 2 + 0.5);
        ctx.textAlign = "left";
      }

      hitBoxes.push({
        x0: bx0,
        x1: bx0 + bw,
        y0: y,
        y1: y + bh,
        hit: it,
      });
    }

    drawOverlay(ctx, w, h, pal, hoverX, selection);
    return hitBoxes;
  }

  /* 7b. moodspy Multi-Motif Region Scan Hits Track */
  const MOODSPY_MOTIF_PALETTE = [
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

  function fitCanvasText(ctx, text, maxW) {
    if (!text || maxW <= 0) return "";
    if (ctx.measureText(text).width <= maxW) return text;
    const ell = "\u2026";
    const ellW = ctx.measureText(ell).width;
    if (ellW >= maxW) return "";
    let lo = 0;
    let hi = text.length;
    while (lo < hi) {
      const mid = (lo + hi + 1) >> 1;
      if (ctx.measureText(text.slice(0, mid)).width + ellW <= maxW) {
        lo = mid;
      } else {
        hi = mid - 1;
      }
    }
    return lo > 0 ? text.slice(0, lo) + ell : "";
  }

  function moodspyLabelContrast(color) {
    if (typeof color === "string" && /^#[0-9a-f]{6}$/i.test(color)) {
      const [r, g, b] = hexToRgb(color);
      const lum = 0.299 * r + 0.587 * g + 0.114 * b;
      return lum > 165 ? "#0f172a" : "#ffffff";
    }
    return "#ffffff";
  }

  function drawMoodspyHitsTrack(canvas, start, end, track, theme, hoverX, selection, opts = {}) {
    const { ctx, w, h } = setupCanvas(canvas);
    const pal = getThemePalette(theme);
    const editRanges = opts?.editRanges || null;
    const viewChrom = opts?.chrom || null;
    ctx.fillStyle = pal.bg;
    ctx.fillRect(0, 0, w, h);

    if (!track) {
      drawEditMarkers(ctx, w, h, start, end, editRanges, theme);
      drawOverlay(ctx, w, h, pal, hoverX, selection);
      return [];
    }

    if (track.error) {
      ctx.fillStyle = "#f43f5e";
      ctx.font = '11.5px ui-monospace, "SF Mono", Menlo, monospace';
      ctx.textBaseline = "middle";
      ctx.fillText("Error: " + track.error, 10, h / 2);
      drawEditMarkers(ctx, w, h, start, end, editRanges, theme);
      drawOverlay(ctx, w, h, pal, hoverX, selection);
      return [];
    }

    const span = Math.max(1, end - start);
    const region = track.region || null;
    const hasRegion =
      region && Number.isFinite(Number(region.start)) && Number.isFinite(Number(region.end)) && Number(region.end) > Number(region.start);
    const regionOtherChrom = Boolean(hasRegion && viewChrom && region.chrom && region.chrom !== viewChrom);

    // Subtle tinted band + dashed vertical edges for the scanned region
    if (hasRegion && !regionOtherChrom) {
      const rStart = Number(region.start);
      const rEnd = Number(region.end);
      if (rEnd > start && rStart < end) {
        const rx0 = ((rStart - start) / span) * w;
        const rx1 = ((rEnd - start) / span) * w;
        const bx0 = Math.max(0, rx0);
        const bx1 = Math.min(w, rx1);
        ctx.save();
        ctx.fillStyle = theme === "light" ? "rgba(2, 132, 199, 0.06)" : "rgba(56, 189, 248, 0.06)";
        if (bx1 > bx0) ctx.fillRect(bx0, 0, bx1 - bx0, h);
        ctx.strokeStyle = theme === "light" ? "rgba(2, 132, 199, 0.42)" : "rgba(56, 189, 248, 0.42)";
        ctx.lineWidth = 1;
        ctx.setLineDash([4, 3]);
        ctx.beginPath();
        if (rx0 >= 0 && rx0 <= w) {
          const sx = Math.round(rx0) + 0.5;
          ctx.moveTo(sx, 0);
          ctx.lineTo(sx, h);
        }
        if (rx1 >= 0 && rx1 <= w && rx1 - rx0 > 2) {
          const ex = Math.round(rx1) + 0.5;
          ctx.moveTo(ex, 0);
          ctx.lineTo(ex, h);
        }
        ctx.stroke();
        ctx.restore();
      }
    }

    const allHits = Array.isArray(track.hits) ? track.hits : [];
    const presetColors = track.motifColors || track.motif_colors || {};
    const motifColorMap = {};
    const motifIdxMap = {};
    let nextMotifIdx = 0;
    for (const key of Object.keys(presetColors)) {
      motifColorMap[key] = presetColors[key];
    }
    for (const it of allHits) {
      if (!it) continue;
      const mKey = String(it.motif || it.motif_name || "motif");
      if (!(mKey in motifIdxMap)) {
        motifIdxMap[mKey] = nextMotifIdx++;
      }
      if (!motifColorMap[mKey]) {
        motifColorMap[mKey] = it.color || MOODSPY_MOTIF_PALETTE[motifIdxMap[mKey] % MOODSPY_MOTIF_PALETTE.length];
      }
    }

    const filterMotif = track.filterMotif || null;
    const visibleHits = [];
    for (const it of allHits) {
      if (!it) continue;
      if (viewChrom && it.chrom && it.chrom !== viewChrom) continue;
      if (!(it.end > start && it.start < end)) continue;
      if (filterMotif && it.motif !== filterMotif) continue;
      visibleHits.push(it);
    }

    if (visibleHits.length === 0) {
      let msg = "No moodspy hits in view";
      if (regionOtherChrom) {
        msg = `Scanned region is on ${region.chrom}`;
      } else if (filterMotif) {
        msg = `No ${filterMotif} hits in view`;
      }
      ctx.save();
      ctx.font = '10.5px ui-monospace, "SF Mono", Menlo, monospace';
      ctx.fillStyle = pal.textMuted;
      ctx.textAlign = "center";
      ctx.textBaseline = "middle";
      ctx.fillText(msg, w / 2, h / 2, Math.max(20, w - 16));
      ctx.restore();
      drawEditMarkers(ctx, w, h, start, end, editRanges, theme);
      drawOverlay(ctx, w, h, pal, hoverX, selection);
      return [];
    }

    // Sort by start ascending, then score descending for clean lane packing
    visibleHits.sort((a, b) => {
      const ds = (Number(a.start) || 0) - (Number(b.start) || 0);
      if (ds !== 0) return ds;
      const sa = Number.isFinite(Number(a.score)) ? Number(a.score) : 0;
      const sb = Number.isFinite(Number(b.score)) ? Number(b.score) : 0;
      return sb - sa;
    });

    const laneH = 17;
    const pillH = 12;
    const padTop = h < 22 ? Math.max(1, (h - pillH) / 2) : 6;
    const padBottom = 4;
    const maxLanes = Math.max(1, Math.floor((h - padTop - padBottom) / laneH));
    const minW = 5;
    const showLabels = track.showLabels !== false;

    const rowEnds = [];
    const lanes = [];

    for (const it of visibleHits) {
      const rawX0 = ((it.start - start) / span) * w;
      const rawX1 = ((it.end - start) / span) * w;
      let bx0 = Math.max(0, rawX0);
      let bx1 = Math.min(w, rawX1);
      if (bx1 - bx0 < minW) {
        if (bx0 + minW <= w) {
          bx1 = bx0 + minW;
        } else {
          bx1 = w;
          bx0 = Math.max(0, w - minW);
        }
      }

      let lane = -1;
      for (let r = 0; r < rowEnds.length; r++) {
        if (rowEnds[r] <= bx0) {
          lane = r;
          break;
        }
      }
      if (lane === -1) {
        if (rowEnds.length >= maxLanes) continue;
        lane = rowEnds.length;
        rowEnds.push(0);
        lanes.push([]);
      }
      rowEnds[lane] = bx1 + 3;
      const rec = { hit: it, bx0, bx1, bw: bx1 - bx0, lane };
      lanes[lane].push(rec);
    }

    // Collect distinct visible motifs (preserving order of appearance) for legend
    const legendMotifs = [];
    const seenLegend = new Set();
    for (const it of visibleHits) {
      const mKey = String(it.motif || it.motif_name || "motif");
      if (seenLegend.has(mKey)) continue;
      seenLegend.add(mKey);
      const idx = motifIdxMap[mKey] ?? legendMotifs.length;
      const color = it.color || motifColorMap[mKey] || MOODSPY_MOTIF_PALETTE[idx % MOODSPY_MOTIF_PALETTE.length];
      legendMotifs.push({
        key: mKey,
        name: String(it.motif_name || it.motif || mKey),
        color,
      });
    }

    // Precompute legend width so lane-0 side labels do not collide with it
    ctx.font = '600 9.5px ui-monospace, "SF Mono", Menlo, monospace';
    const maxLegendShown = 6;
    const shownLegend = legendMotifs.slice(0, maxLegendShown);
    const extraLegendCount = Math.max(0, legendMotifs.length - shownLegend.length);
    const legendItems = shownLegend.map((m) => {
      const lbl = fitCanvasText(ctx, m.name, 78) || m.name;
      return { name: lbl, color: m.color, tw: ctx.measureText(lbl).width };
    });
    const extraText = extraLegendCount > 0 ? `+${extraLegendCount}` : "";
    const extraW = extraText ? ctx.measureText(extraText).width + 6 : 0;
    let legendInnerW = 0;
    for (let i = 0; i < legendItems.length; i++) {
      legendInnerW += 9 + legendItems[i].tw + (i < legendItems.length - 1 ? 8 : 0);
    }
    if (extraText) legendInnerW += extraW;
    const legendBoxW = legendItems.length > 0 ? Math.min(Math.max(0, w - 8), legendInnerW + 12) : 0;
    const legendBoxX = legendBoxW > 0 ? Math.max(4, w - legendBoxW - 6) : w;
    const legendBoxY = 3;
    const legendBoxH = 16;

    // Draw hit chevron pills + labels
    const hitBoxes = [];
    const pillFillAlpha = theme === "light" ? 0.88 : 0.84;
    const pillBorder = theme === "light" ? "rgba(15, 23, 42, 0.38)" : "rgba(255, 255, 255, 0.32)";

    ctx.font = '600 9.5px ui-monospace, "SF Mono", Menlo, monospace';
    ctx.textBaseline = "middle";

    for (let r = 0; r < lanes.length; r++) {
      const row = lanes[r];
      const y = padTop + r * laneH;
      if (y + pillH > h) continue;
      for (let i = 0; i < row.length; i++) {
        const rec = row[i];
        const it = rec.hit;
        const mKey = String(it.motif || it.motif_name || "motif");
        const mIdx = motifIdxMap[mKey] ?? 0;
        const fillCol = it.color || motifColorMap[mKey] || MOODSPY_MOTIF_PALETTE[mIdx % MOODSPY_MOTIF_PALETTE.length];
        const isMinus = it.strand === -1 || it.strand === "-";
        const isPlus = !isMinus;
        const tip = Math.min(5, rec.bw * 0.35);

        ctx.save();
        ctx.beginPath();
        if (isPlus) {
          ctx.moveTo(rec.bx0, y);
          ctx.lineTo(rec.bx0 + rec.bw - tip, y);
          ctx.lineTo(rec.bx0 + rec.bw, y + pillH / 2);
          ctx.lineTo(rec.bx0 + rec.bw - tip, y + pillH);
          ctx.lineTo(rec.bx0, y + pillH);
        } else {
          ctx.moveTo(rec.bx0 + tip, y);
          ctx.lineTo(rec.bx0 + rec.bw, y);
          ctx.lineTo(rec.bx0 + rec.bw, y + pillH);
          ctx.lineTo(rec.bx0 + tip, y + pillH);
          ctx.lineTo(rec.bx0, y + pillH / 2);
        }
        ctx.closePath();
        ctx.globalAlpha = pillFillAlpha;
        ctx.fillStyle = fillCol;
        ctx.fill();
        ctx.globalAlpha = 1;
        ctx.strokeStyle = pillBorder;
        ctx.lineWidth = 0.8;
        ctx.stroke();
        ctx.restore();

        if (showLabels) {
          const rawLabel = String(it.motif_name || it.motif || "");
          if (rawLabel) {
            if (rec.bw >= 28) {
              const padL = isPlus ? 4 : tip + 3;
              const padR = isPlus ? tip + 3 : 4;
              const availW = rec.bw - padL - padR;
              if (availW >= 12) {
                const lbl = fitCanvasText(ctx, rawLabel, availW);
                if (lbl) {
                  ctx.fillStyle = moodspyLabelContrast(fillCol);
                  ctx.textAlign = "center";
                  ctx.fillText(lbl, rec.bx0 + padL + availW / 2, y + pillH / 2 + 0.5);
                  ctx.textAlign = "left";
                }
              }
            } else {
              const nextX = i + 1 < row.length ? row[i + 1].bx0 - 4 : w - 4;
              const edgeLimit = y < legendBoxY + legendBoxH + 2 ? Math.min(nextX, legendBoxX - 6) : nextX;
              const lblX = rec.bx1 + 3;
              const availW = edgeLimit - lblX;
              if (availW >= 24) {
                const lbl = fitCanvasText(ctx, rawLabel, availW);
                if (lbl) {
                  ctx.fillStyle = pal.text;
                  ctx.textAlign = "left";
                  ctx.fillText(lbl, lblX, y + pillH / 2 + 0.5);
                }
              }
            }
          }
        }

        hitBoxes.push({
          x0: rec.bx0,
          y0: y,
          x1: rec.bx1,
          y1: y + pillH,
          hit: it,
        });
      }
    }

    // Compact inline motif legend strip at top-right
    if (legendItems.length > 0 && legendBoxW > 20) {
      ctx.save();
      ctx.fillStyle = theme === "light" ? "rgba(255, 255, 255, 0.88)" : "rgba(13, 18, 26, 0.84)";
      ctx.strokeStyle = theme === "light" ? "rgba(15, 23, 42, 0.14)" : "rgba(148, 163, 184, 0.22)";
      ctx.lineWidth = 1;
      ctx.fillRect(legendBoxX, legendBoxY, legendBoxW, legendBoxH);
      ctx.strokeRect(legendBoxX + 0.5, legendBoxY + 0.5, legendBoxW - 1, legendBoxH - 1);

      ctx.beginPath();
      ctx.rect(legendBoxX + 2, legendBoxY, Math.max(0, legendBoxW - 4), legendBoxH);
      ctx.clip();

      ctx.font = '600 9.5px ui-monospace, "SF Mono", Menlo, monospace';
      ctx.textBaseline = "middle";
      ctx.textAlign = "left";
      let lx = legendBoxX + 6;
      const ly = legendBoxY + legendBoxH / 2 + 0.5;
      for (const item of legendItems) {
        ctx.fillStyle = item.color;
        ctx.beginPath();
        ctx.arc(lx + 3, ly - 0.5, 3, 0, Math.PI * 2);
        ctx.fill();
        lx += 9;
        ctx.fillStyle = pal.text;
        ctx.fillText(item.name, lx, ly);
        lx += item.tw + 8;
      }
      if (extraText) {
        ctx.fillStyle = pal.textMuted;
        ctx.fillText(extraText, lx - 2, ly);
      }
      ctx.restore();
    }

    drawEditMarkers(ctx, w, h, start, end, editRanges, theme);
    drawOverlay(ctx, w, h, pal, hoverX, selection);
    return hitBoxes;
  }

  /* 8. Information-Content DNA Sequence Logo */
  function drawSequenceLogo(canvas, matrix, theme) {
    const { ctx, w, h } = setupCanvas(canvas);
    const pal = getThemePalette(theme);
    ctx.fillStyle = theme === "light" ? "#ffffff" : "#0a0f16";
    ctx.fillRect(0, 0, w, h);

    if (!matrix || matrix.length === 0) {
      ctx.fillStyle = pal.textMuted;
      ctx.font = "11px -apple-system, BlinkMacSystemFont, sans-serif";
      ctx.textBaseline = "middle";
      ctx.fillText("Enter a motif to preview its sequence logo", 10, h / 2);
      return;
    }

    const padL = 24;
    const padR = 8;
    const padT = 6;
    const padB = 14;
    const plotW = Math.max(20, w - padL - padR);
    const plotH = Math.max(16, h - padT - padB);
    const L = matrix.length;
    const colW = Math.min(34, plotW / L);
    const startX = padL + Math.max(0, (plotW - colW * L) / 2);

    // Y-axis (0 - 2 bits)
    ctx.strokeStyle = pal.grid;
    ctx.lineWidth = 1;
    ctx.beginPath();
    ctx.moveTo(padL - 2, padT);
    ctx.lineTo(padL - 2, padT + plotH);
    ctx.lineTo(w - padR, padT + plotH);
    ctx.stroke();

    ctx.fillStyle = pal.textMuted;
    ctx.font = '9px ui-monospace, "SF Mono", Menlo, monospace';
    ctx.textAlign = "right";
    ctx.textBaseline = "top";
    ctx.fillText("2b", padL - 5, padT);
    ctx.textBaseline = "bottom";
    ctx.fillText("0", padL - 5, padT + plotH);

    const bases = ["A", "C", "G", "T"];
    for (let i = 0; i < L; i++) {
      const row = matrix[i];
      let entropy = 0;
      for (let b = 0; b < 4; b++) {
        const p = Math.max(1e-9, row[b]);
        entropy -= p * Math.log2(p);
      }
      const ic = Math.max(0, 2 - entropy);
      const items = bases
        .map((base, bi) => ({ base, h: (row[bi] * ic) / 2 * plotH }))
        .sort((a, b) => a.h - b.h);

      let curY = padT + plotH;
      const x = startX + i * colW;
      for (const it of items) {
        if (it.h < 1.5) continue;
        ctx.save();
        ctx.translate(x + colW / 2, curY);
        ctx.scale(Math.min(1.15, (colW * 0.9) / 14), it.h / 18);
        ctx.fillStyle = BASE_COLORS[it.base];
        ctx.font = '900 22px "Arial Black", Impact, -apple-system, sans-serif';
        ctx.textAlign = "center";
        ctx.textBaseline = "alphabetic";
        ctx.fillText(it.base, 0, -1);
        ctx.restore();
        curY -= it.h;
      }

      // Position tick
      if (L <= 24 || i % 2 === 0) {
        ctx.fillStyle = pal.textMuted;
        ctx.font = '8.5px ui-monospace, "SF Mono", Menlo, monospace';
        ctx.textAlign = "center";
        ctx.textBaseline = "top";
        ctx.fillText(String(i + 1), x + colW / 2, padT + plotH + 2);
      }
    }
    ctx.textAlign = "left";
  }

  /* 9. Multi-Track Heatmap Row */
  const HM_PAD_TOP = 3;
  const HM_PAD_BOT = 3;

  function transformHeatmapRows(rows, mode) {
    const nRows = rows.length;
    if (mode !== "log2" && mode !== "zscore") return rows;
    const out = new Array(nRows);
    for (let r = 0; r < nRows; r++) {
      const src = rows[r] || [];
      const n = src.length;
      if (mode === "log2") {
        const dst = new Array(n);
        for (let i = 0; i < n; i++) {
          const v = src[i];
          dst[i] = v === null || v === undefined || !Number.isFinite(v)
            ? null
            : Math.sign(v) * Math.log2(Math.abs(v) + 1);
        }
        out[r] = dst;
      } else {
        // Per-row z-score across viewport
        let sum = 0;
        let cnt = 0;
        for (let i = 0; i < n; i++) {
          const v = src[i];
          if (v !== null && v !== undefined && Number.isFinite(v)) {
            sum += v;
            cnt++;
          }
        }
        const mean = cnt > 0 ? sum / cnt : 0;
        let sq = 0;
        for (let i = 0; i < n; i++) {
          const v = src[i];
          if (v !== null && v !== undefined && Number.isFinite(v)) {
            const d = v - mean;
            sq += d * d;
          }
        }
        const sd = cnt > 1 ? Math.sqrt(sq / cnt) : 0;
        const dst = new Array(n);
        for (let i = 0; i < n; i++) {
          const v = src[i];
          if (v === null || v === undefined || !Number.isFinite(v)) dst[i] = null;
          else dst[i] = sd > 1e-12 ? (v - mean) / sd : 0;
        }
        out[r] = dst;
      }
    }
    return out;
  }

  function drawHeatmapTrack(canvas, start, end, trackCfg, trackData, theme, hoverX, hoverY, selection, opts = null) {
    const { ctx, w, h } = setupCanvas(canvas);
    const pal = getThemePalette(theme);
    ctx.fillStyle = pal.bg;
    ctx.fillRect(0, 0, w, h);

    const editRanges = opts?.editRanges || null;
    const isPending = !!opts?.isPending;

    if (!trackData) {
      drawEditMarkers(ctx, w, h, start, end, editRanges, theme);
      if (isPending) drawPendingBadge(ctx, w, theme);
      drawOverlay(ctx, w, h, pal, hoverX, selection);
      return;
    }

    if (trackData.mode === "zoom_in" || trackData.zoom_required) {
      drawZoomNotice(ctx, w, h, trackData.message, theme);
      drawOverlay(ctx, w, h, pal, hoverX, selection);
      return;
    }

    if (trackData.error) {
      ctx.fillStyle = "#f43f5e";
      ctx.font = '11.5px ui-monospace, "SF Mono", Menlo, monospace';
      ctx.textBaseline = "middle";
      ctx.fillText("Error: " + trackData.error, 10, h / 2);
      drawOverlay(ctx, w, h, pal, hoverX, selection);
      return;
    }

    const rawRows = trackData.rows || [];
    const rowNames = trackData.row_names || trackData.row_tracks || [];
    const starts = trackData.starts || [];
    const ends = trackData.ends || [];
    const nRows = rawRows.length;
    const nBins = starts.length;

    if (nRows === 0 || nBins === 0) {
      ctx.fillStyle = pal.textMuted;
      ctx.font = '11px ui-monospace, "SF Mono", Menlo, monospace';
      ctx.textBaseline = "middle";
      ctx.fillText(nRows === 0 ? "No tracks in heatmap" : "No bins in viewport", 10, h / 2);
      drawOverlay(ctx, w, h, pal, hoverX, selection);
      return;
    }

    const transform = trackCfg.transform || "none";
    const rows = transformHeatmapRows(rawRows, transform);
    const scaleMode = trackCfg.scaleMode || "p98";
    const cmapName = trackCfg.colormap || (transform === "zscore" ? "rdbu" : theme === "light" ? "whiteRed" : "viridis");
    const lut = getColormapLut(cmapName);
    const isDiverging = cmapName === "rdbu" || transform === "zscore";

    // Compute bounds (global or per-row)
    let globalLo = 0;
    let globalHi = 1;
    let rowBounds = null;

    if (scaleMode === "fixed") {
      globalLo = finiteNum(trackCfg.yMin, 0);
      globalHi = finiteNum(trackCfg.yMax, 10);
      if (globalHi <= globalLo) globalHi = globalLo + 1;
    } else if (scaleMode === "row") {
      rowBounds = new Array(nRows);
      for (let r = 0; r < nRows; r++) {
        let lo = Infinity;
        let hi = -Infinity;
        const row = rows[r];
        for (let i = 0; i < row.length; i++) {
          const v = row[i];
          if (v === null || v === undefined || !Number.isFinite(v)) continue;
          if (v < lo) lo = v;
          if (v > hi) hi = v;
        }
        if (!Number.isFinite(lo)) {
          lo = 0;
          hi = 1;
        } else if (isDiverging) {
          const m = Math.max(Math.abs(lo), Math.abs(hi), 1e-6);
          lo = -m;
          hi = m;
        } else {
          if (lo > 0) lo = 0;
          if (hi <= lo) hi = lo + 1;
        }
        rowBounds[r] = [lo, hi];
      }
    } else {
      // "p98" (robust) or "auto" (min-max)
      const all = [];
      let lo = Infinity;
      let hi = -Infinity;
      for (let r = 0; r < nRows; r++) {
        const row = rows[r];
        for (let i = 0; i < row.length; i++) {
          const v = row[i];
          if (v === null || v === undefined || !Number.isFinite(v)) continue;
          if (v < lo) lo = v;
          if (v > hi) hi = v;
          if (scaleMode === "p98") all.push(v);
        }
      }
      if (!Number.isFinite(lo)) {
        globalLo = 0;
        globalHi = 1;
      } else if (scaleMode === "p98" && all.length >= 10) {
        all.sort((a, b) => a - b);
        const p02 = all[Math.floor(all.length * 0.02)];
        const p98 = all[Math.min(all.length - 1, Math.floor(all.length * 0.98))];
        if (isDiverging) {
          const m = Math.max(Math.abs(p02), Math.abs(p98), 1e-6);
          globalLo = -m;
          globalHi = m;
        } else {
          globalLo = p02 > 0 ? 0 : p02;
          globalHi = p98 > globalLo ? p98 : (hi > globalLo ? hi : globalLo + 1);
        }
      } else {
        if (isDiverging) {
          const m = Math.max(Math.abs(lo), Math.abs(hi), 1e-6);
          globalLo = -m;
          globalHi = m;
        } else {
          globalLo = lo > 0 ? 0 : lo;
          globalHi = hi > globalLo ? hi : globalLo + 1;
        }
      }
    }

    const padTop = HM_PAD_TOP;
    const padBot = HM_PAD_BOT;
    const plotH = Math.max(10, h - padTop - padBot);
    const span = Math.max(1, end - start);
    const imgW = Math.max(1, Math.floor(w));

    // Precompute pixel-x span for each bin once across all rows (culling off-screen bins)
    const binX0 = new Int32Array(nBins);
    const binX1 = new Int32Array(nBins);
    for (let i = 0; i < nBins; i++) {
      if (ends[i] <= start || starts[i] >= end) {
        binX0[i] = 0;
        binX1[i] = 0;
        continue;
      }
      const a = Math.floor(((starts[i] - start) / span) * imgW);
      const b = Math.ceil(((ends[i] - start) / span) * imgW);
      if (b <= 0 || a >= imgW) {
        binX0[i] = 0;
        binX1[i] = 0;
        continue;
      }
      binX0[i] = Math.max(0, Math.min(imgW - 1, a));
      binX1[i] = Math.max(binX0[i] + 1, Math.min(imgW, b));
    }

    // Rasterize (imgW x nRows) into ImageData and blit crisp scaled onto main canvas
    const off = document.createElement("canvas");
    off.width = imgW;
    off.height = nRows;
    const octx = off.getContext("2d");
    const img = octx.createImageData(imgW, nRows);
    const data = img.data;
    const [bgR, bgG, bgB] = hexToRgb(pal.bg);
    const colVal = new Float64Array(imgW);
    const colHas = new Uint8Array(imgW);

    for (let r = 0; r < nRows; r++) {
      const row = rows[r];
      const lo = rowBounds ? rowBounds[r][0] : globalLo;
      const hi = rowBounds ? rowBounds[r][1] : globalHi;
      const invRange = 1 / Math.max(1e-12, hi - lo);
      colHas.fill(0);

      for (let i = 0; i < nBins; i++) {
        const x0 = binX0[i];
        const x1 = binX1[i];
        if (x1 <= x0) continue;
        const v = row[i];
        if (v === null || v === undefined || !Number.isFinite(v)) continue;
        for (let px = x0; px < x1; px++) {
          if (!colHas[px] || (isDiverging ? Math.abs(v) > Math.abs(colVal[px]) : v > colVal[px])) {
            colVal[px] = v;
            colHas[px] = 1;
          }
        }
      }

      const rowOff = r * imgW * 4;
      for (let px = 0; px < imgW; px++) {
        const p = rowOff + px * 4;
        if (!colHas[px]) {
          data[p] = bgR;
          data[p + 1] = bgG;
          data[p + 2] = bgB;
          data[p + 3] = 255;
        } else {
          const norm = Math.max(0, Math.min(1, (colVal[px] - lo) * invRange));
          const li = Math.round(norm * 255) * 3;
          data[p] = lut[li];
          data[p + 1] = lut[li + 1];
          data[p + 2] = lut[li + 2];
          data[p + 3] = 255;
        }
      }
    }
    octx.putImageData(img, 0, 0);

    ctx.save();
    ctx.imageSmoothingEnabled = false;
    ctx.drawImage(off, 0, 0, imgW, nRows, 0, padTop, w, plotH);
    ctx.restore();

    const rowH = plotH / nRows;

    // Subtle row dividers when rows are tall enough
    if (rowH >= 10) {
      ctx.strokeStyle = theme === "light" ? "rgba(0,0,0,0.08)" : "rgba(255,255,255,0.07)";
      ctx.lineWidth = 1;
      ctx.beginPath();
      for (let r = 1; r < nRows; r++) {
        const y = Math.round(padTop + r * rowH) + 0.5;
        ctx.moveTo(0, y);
        ctx.lineTo(w, y);
      }
      ctx.stroke();
    }

    // Highlight hovered row subtly
    if (hoverY !== null && hoverY >= padTop && hoverY <= padTop + plotH) {
      const hr = Math.min(nRows - 1, Math.max(0, Math.floor((hoverY - padTop) / rowH)));
      const ry = padTop + hr * rowH;
      ctx.strokeStyle = theme === "light" ? "rgba(15,23,42,0.7)" : "rgba(255,255,255,0.75)";
      ctx.lineWidth = 1;
      ctx.strokeRect(0.5, ry + 0.5, w - 1, Math.max(1, rowH - 1));
    }

    // Compact row labels along left edge when enabled and legible
    const showLabels = trackCfg.showLabels !== false && rowH >= 9.5;
    if (showLabels) {
      const fontSize = Math.min(10.5, Math.max(8, Math.floor(rowH - 2)));
      ctx.font = `600 ${fontSize}px ui-monospace, "SF Mono", Menlo, monospace`;
      ctx.textBaseline = "middle";
      const bgFill = theme === "light" ? "rgba(255,255,255,0.76)" : "rgba(13,18,26,0.72)";
      for (let r = 0; r < nRows; r++) {
        const lbl = String(rowNames[r] || "");
        const shortLbl = lbl.length > 26 ? lbl.slice(0, 25) + "\u2026" : lbl;
        const lw = ctx.measureText(shortLbl).width;
        const ry = padTop + r * rowH;
        ctx.fillStyle = bgFill;
        ctx.fillRect(2, ry + 1, lw + 6, Math.max(8, rowH - 2));
        ctx.fillStyle = pal.text;
        ctx.fillText(shortLbl, 5, ry + rowH / 2);
      }
    }

    // Colorbar legend pill in top-right corner
    const barW = 54;
    const barH = 7;
    const tag = transform !== "none" ? ` ${transform}` : "";
    const scaleTxt = scaleMode === "row"
      ? `per-row${tag}`
      : `[${formatVal(globalLo)}–${formatVal(globalHi)}]${tag}`;
    ctx.font = '9.5px ui-monospace, "SF Mono", Menlo, monospace';
    const tw = ctx.measureText(scaleTxt).width;
    const pillW = barW + tw + 16;
    const px0 = Math.max(4, w - pillW - 5);
    const py0 = 3;
    ctx.fillStyle = theme === "light" ? "rgba(255,255,255,0.86)" : "rgba(13,18,26,0.82)";
    ctx.fillRect(px0, py0, pillW, 15);
    // Gradient bar
    for (let gx = 0; gx < barW; gx++) {
      const li = Math.round((gx / Math.max(1, barW - 1)) * 255) * 3;
      ctx.fillStyle = `rgb(${lut[li]},${lut[li + 1]},${lut[li + 2]})`;
      ctx.fillRect(px0 + 5 + gx, py0 + 4, 1, barH);
    }
    ctx.fillStyle = pal.textMuted;
    ctx.textBaseline = "top";
    ctx.fillText(scaleTxt, px0 + 10 + barW, py0 + 3);

    drawEditMarkers(ctx, w, h, start, end, editRanges, theme);
    if (isPending) drawPendingBadge(ctx, w, theme);
    drawOverlay(ctx, w, h, pal, hoverX, selection);
  }

  function hitTestHeatmap(trackData, coord, y, canvasH) {
    if (!trackData || !trackData.starts || trackData.starts.length === 0) return null;
    const rows = trackData.rows || [];
    const nRows = rows.length;
    if (nRows === 0) return null;
    const plotH = Math.max(10, canvasH - HM_PAD_TOP - HM_PAD_BOT);
    if (y < HM_PAD_TOP || y > HM_PAD_TOP + plotH) return null;
    const rowIdx = Math.min(nRows - 1, Math.max(0, Math.floor(((y - HM_PAD_TOP) / plotH) * nRows)));

    const starts = trackData.starts;
    const ends = trackData.ends;
    let lo = 0;
    let hi = starts.length - 1;
    let ans = -1;
    while (lo <= hi) {
      const mid = (lo + hi) >> 1;
      if (starts[mid] <= coord) {
        ans = mid;
        lo = mid + 1;
      } else {
        hi = mid - 1;
      }
    }
    if (ans < 0 || coord >= ends[ans]) return null;
    const rowNames = trackData.row_names || trackData.row_tracks || [];
    const rowTracks = trackData.row_tracks || rowNames;
    return {
      rowIndex: rowIdx,
      nRows,
      rowName: rowNames[rowIdx] || `row_${rowIdx + 1}`,
      trackName: rowTracks[rowIdx] || "",
      start: starts[ans],
      end: ends[ans],
      value: rows[rowIdx]?.[ans] ?? null,
    };
  }

  /* ------------------------------------------------------------------
   * 10. 2D Fragment Cut-End / V-Plot Track (pyvplot FragmentStore)
   * ------------------------------------------------------------------ */
  const FRAG_PAD_TOP = 6;
  const FRAG_PAD_BOT = 6;

  function drawFragmentsTrack(canvas, fragData, start, end, trackCfg, opts) {
    const {
      theme = "dark",
      hoverX = null,
      hoverY = null,
      selection = null,
      editRanges = null,
      isPending = false,
    } = opts || {};
    const { ctx, w, h } = setupCanvas(canvas);
    const pal = getThemePalette(theme);

    ctx.fillStyle = pal.bg;
    ctx.fillRect(0, 0, w, h);

    if (!fragData) {
      drawEditMarkers(ctx, w, h, start, end, editRanges, theme);
      if (isPending) {
        drawPendingBadge(ctx, w, theme);
      } else {
        ctx.font = "11px -apple-system, BlinkMacSystemFont, sans-serif";
        ctx.fillStyle = pal.textMuted;
        ctx.textBaseline = "middle";
        ctx.fillText(trackCfg?.kind === "model_2d" ? "Predicting 2D fragments..." : "Loading 2D fragments...", 10, h / 2);
      }
      drawOverlay(ctx, w, h, pal, hoverX, selection);
      return;
    }

    if (fragData.mode === "zoom_in" || fragData.zoom_required) {
      drawZoomNotice(ctx, w, h, fragData.message, theme);
      drawOverlay(ctx, w, h, pal, hoverX, selection);
      return;
    }

    if (fragData.error) {
      ctx.font = "11px -apple-system, BlinkMacSystemFont, sans-serif";
      ctx.fillStyle = "#f87171";
      ctx.textBaseline = "middle";
      ctx.fillText(`2D Frags error: ${fragData.error}`, 10, h / 2);
      drawOverlay(ctx, w, h, pal, hoverX, selection);
      return;
    }

    const padTop = FRAG_PAD_TOP;
    const padBot = FRAG_PAD_BOT;
    const plotH = Math.max(16, h - padTop - padBot);
    const span = Math.max(1, end - start);
    const minLen = fragData.min_len ?? trackCfg.minLen ?? 20;
    const maxLen = fragData.max_len ?? trackCfg.maxLen ?? 300;
    const lenSpan = Math.max(1, maxLen - minLen);

    const yForLen = (fl) => padTop + plotH - ((fl - minLen) / lenSpan) * plotH;

    // Horizontal fragment-length grid lines
    const niceSteps = [25, 50, 100, 200, 250, 500];
    let step = 50;
    const maxTicks = Math.max(2, Math.floor(plotH / 26));
    for (const st of niceSteps) {
      if (lenSpan / st <= maxTicks + 1) {
        step = st;
        break;
      }
    }
    const ticks = [];
    const firstTick = Math.ceil(minLen / step) * step;
    for (let v = firstTick; v <= maxLen; v += step) ticks.push(v);

    ctx.save();
    ctx.strokeStyle = theme === "light" ? "rgba(15,23,42,0.08)" : "rgba(148,163,184,0.10)";
    ctx.lineWidth = 1;
    ctx.beginPath();
    for (const tv of ticks) {
      const y = Math.round(yForLen(tv)) + 0.5;
      ctx.moveTo(0, y);
      ctx.lineTo(w, y);
    }
    ctx.stroke();
    ctx.restore();

    const leftCol = theme === "light" ? "#d73027" : "#ef4444";
    const rightCol = theme === "light" ? "#4575b4" : "#60a5fa";
    const midCol = theme === "light" ? "#2c3e50" : "#38bdf8";
    const diffGainRgb = theme === "light" ? [215, 48, 39] : [248, 113, 113];
    const diffLossRgb = theme === "light" ? [43, 131, 186] : [56, 189, 248];
    const diffGainCol = `rgb(${diffGainRgb[0]}, ${diffGainRgb[1]}, ${diffGainRgb[2]})`;
    const diffLossCol = `rgb(${diffLossRgb[0]}, ${diffLossRgb[1]}, ${diffLossRgb[2]})`;

    if (fragData.mode === "density_diff") {
      const posBins = fragData.pos_bins || 0;
      const lenBins = fragData.len_bins || 0;
      const dgrid = fragData.diff_grid;
      if (posBins > 0 && lenBins > 0 && Array.isArray(dgrid)) {
        const off = document.createElement("canvas");
        off.width = posBins;
        off.height = lenBins;
        const octx = off.getContext("2d");
        const img = octx.createImageData(posBins, lenBins);
        const px = img.data;
        const absRef = Math.max(1e-12, fragData.abs_p99 || fragData.max_abs || 1);
        const gain = Math.max(0.25, Math.min(4.0, finiteNum(trackCfg.contrast, 1.0)));
        const kLog = 6.0 * gain;
        const logDenom = Math.log1p(kLog);
        const eps = absRef * 0.01;
        for (let r = 0; r < lenBins; r++) {
          const dstRow = lenBins - 1 - r;
          for (let c = 0; c < posBins; c++) {
            const dv = dgrid[r * posBins + c] || 0;
            const av = Math.abs(dv);
            const offIdx = (dstRow * posBins + c) * 4;
            if (av <= eps) {
              px[offIdx + 3] = 0;
              continue;
            }
            const t = Math.min(1, Math.log1p((av / absRef) * kLog) / logDenom);
            const rgb = dv > 0 ? diffGainRgb : diffLossRgb;
            px[offIdx] = rgb[0];
            px[offIdx + 1] = rgb[1];
            px[offIdx + 2] = rgb[2];
            px[offIdx + 3] = Math.round(35 + 220 * t);
          }
        }
        octx.putImageData(img, 0, 0);
        ctx.save();
        ctx.imageSmoothingEnabled = false;
        ctx.drawImage(off, 0, 0, posBins, lenBins, 0, padTop, w, plotH);
        ctx.restore();
      }
    } else if (fragData.mode === "density") {
      const posBins = fragData.pos_bins || 0;
      const lenBins = fragData.len_bins || 0;
      if (posBins > 0 && lenBins > 0) {
        const off = document.createElement("canvas");
        off.width = posBins;
        off.height = lenBins;
        const octx = off.getContext("2d");
        const img = octx.createImageData(posBins, lenBins);
        const px = img.data;
        const isCont = !!fragData.is_continuous;
        const gain = Math.max(0.25, Math.min(4.0, finiteNum(trackCfg.contrast, 1.0)));
        const refCont = Math.max(1e-12, fragData.p99 || fragData.p98 || fragData.max_val || 1);
        const kLog = 8.0 * gain;
        const logDenomCont = Math.log1p(kLog);
        const denomInt = Math.log1p(Math.max(1, (fragData.p98 || 1) * 1.5));
        const normVal = isCont
          ? (v) => (v <= 0 ? 0 : Math.min(1, Math.log1p((v / refCont) * kLog) / logDenomCont))
          : (v) => (v <= 0 ? 0 : Math.min(1, Math.log1p(v) / denomInt));

        if (fragData.feature === "midpoint" && Array.isArray(fragData.grid)) {
          const lut = getColormapLut(theme === "light" ? "whiteRed" : "inferno");
          const grid = fragData.grid;
          for (let r = 0; r < lenBins; r++) {
            const dstRow = lenBins - 1 - r;
            for (let c = 0; c < posBins; c++) {
              const val = grid[r * posBins + c] || 0;
              const offIdx = (dstRow * posBins + c) * 4;
              const t = normVal(val);
              if (t <= 0.004) {
                px[offIdx + 3] = 0;
              } else {
                const li = Math.round(t * 255) * 3;
                px[offIdx] = lut[li];
                px[offIdx + 1] = lut[li + 1];
                px[offIdx + 2] = lut[li + 2];
                px[offIdx + 3] = Math.round((isCont ? 18 : 60) + (isCont ? 237 : 195) * t);
              }
            }
          }
        } else {
          const gl = fragData.left_grid;
          const gr = fragData.right_grid;
          const isLight = theme === "light";
          for (let r = 0; r < lenBins; r++) {
            const dstRow = lenBins - 1 - r;
            for (let c = 0; c < posBins; c++) {
              const idx = r * posBins + c;
              const vl = gl ? gl[idx] || 0 : 0;
              const vr = gr ? gr[idx] || 0 : 0;
              const offIdx = (dstRow * posBins + c) * 4;
              if (vl <= 0 && vr <= 0) {
                px[offIdx + 3] = 0;
                continue;
              }
              const tl = normVal(vl);
              const tr = normVal(vr);
              const tmax = Math.max(tl, tr);
              if (tmax <= 0.004) {
                px[offIdx + 3] = 0;
                continue;
              }
              const denomSum = tl + tr + 1e-6;
              if (isLight) {
                // Blend red (#d73027) and blue (#4575b4) on white cleanly
                const R = (215 * tl + 69 * tr) / denomSum;
                const G = (48 * tl + 117 * tr) / denomSum;
                const B = (39 * tl + 180 * tr) / denomSum;
                px[offIdx] = Math.round(R);
                px[offIdx + 1] = Math.round(G);
                px[offIdx + 2] = Math.round(B);
                px[offIdx + 3] = Math.round((isCont ? 12 : 45) + (isCont ? 243 : 210) * tmax);
              } else {
                const R = (239 * tl + 96 * tr) / denomSum;
                const G = (68 * tl + 165 * tr) / denomSum;
                const B = (68 * tl + 250 * tr) / denomSum;
                px[offIdx] = Math.round(R);
                px[offIdx + 1] = Math.round(G);
                px[offIdx + 2] = Math.round(B);
                px[offIdx + 3] = Math.round((isCont ? 15 : 50) + (isCont ? 240 : 205) * tmax);
              }
            }
          }
        }
        octx.putImageData(img, 0, 0);
        ctx.save();
        ctx.imageSmoothingEnabled = false;
        ctx.drawImage(off, 0, 0, posBins, lenBins, 0, padTop, w, plotH);
        ctx.restore();
      }
    } else {
      // Exact / deduplicated scatter mode
      const dotSize = Math.max(1.2, Math.min(5, finiteNum(trackCfg.dotSize, 2.2)));
      const half = dotSize / 2;
      const baseAlpha = Math.max(0.1, Math.min(0.95, finiteNum(trackCfg.dotAlpha, 0.48)));

      const drawSeriesPass = (series, color, minCount, maxCount) => {
        if (!series || !series.x || series.x.length === 0) return;
        const xs = series.x;
        const ys = series.y;
        const cs = series.c;
        ctx.fillStyle = color;
        let lastAlphaKey = -1;
        for (let i = 0; i < xs.length; i++) {
          const cnt = cs[i] || 1;
          if (cnt < minCount || cnt > maxCount) continue;
          const px = ((xs[i] - start) / span) * w;
          if (px < -dotSize || px > w + dotSize) continue;
          const py = yForLen(ys[i]);
          if (py < padTop - dotSize || py > padTop + plotH + dotSize) continue;
          const a = cnt === 1 ? baseAlpha : Math.min(0.95, 1 - Math.pow(1 - baseAlpha, cnt));
          const aKey = Math.round(a * 20);
          if (aKey !== lastAlphaKey) {
            ctx.globalAlpha = aKey / 20;
            lastAlphaKey = aKey;
          }
          ctx.fillRect(px - half, py - half, dotSize, dotSize);
        }
      };

      ctx.save();
      if (fragData.feature === "midpoint") {
        drawSeriesPass(fragData.mid, midCol, 1, 1);
        drawSeriesPass(fragData.mid, midCol, 2, 1e9);
      } else {
        // Pass 1: single-count background dots; Pass 2: multi-count pillars on top
        drawSeriesPass(fragData.left, leftCol, 1, 1);
        drawSeriesPass(fragData.right, rightCol, 1, 1);
        drawSeriesPass(fragData.left, leftCol, 2, 1e9);
        drawSeriesPass(fragData.right, rightCol, 2, 1e9);
      }
      ctx.restore();
    }

    // Subtle trained-length range bounds for predicted 2D tracks when viewing wider than model support
    if (fragData.predicted && fragData.model_len_min != null && fragData.model_len_max != null) {
      ctx.save();
      ctx.strokeStyle = theme === "light" ? "rgba(147,51,234,0.22)" : "rgba(192,132,252,0.24)";
      ctx.setLineDash([4, 4]);
      ctx.lineWidth = 1;
      ctx.beginPath();
      if (fragData.model_len_min > minLen && fragData.model_len_min < maxLen) {
        const y0 = Math.round(yForLen(fragData.model_len_min)) + 0.5;
        ctx.moveTo(0, y0);
        ctx.lineTo(w, y0);
      }
      if (fragData.model_len_max > minLen && fragData.model_len_max < maxLen) {
        const y1 = Math.round(yForLen(fragData.model_len_max)) + 0.5;
        ctx.moveTo(0, y1);
        ctx.lineTo(w, y1);
      }
      ctx.stroke();
      ctx.restore();
    }

    if (!fragData.predicted && (fragData.n_fragments || 0) === 0) {
      ctx.font = '10.5px ui-monospace, "SF Mono", Menlo, monospace';
      ctx.fillStyle = pal.textMuted;
      ctx.textBaseline = "middle";
      ctx.fillText(
        fragData.note || `No fragments in ${minLen}\u2013${maxLen} bp`,
        48,
        h / 2
      );
    }

    // Left-edge Y-axis tick labels
    ctx.save();
    ctx.font = '9px ui-monospace, "SF Mono", Menlo, monospace';
    ctx.textBaseline = "middle";
    const tickBg = theme === "light" ? "rgba(255,255,255,0.80)" : "rgba(13,18,26,0.72)";
    for (const tv of ticks) {
      const y = yForLen(tv);
      if (y < padTop + 5 || y > padTop + plotH - 4) continue;
      const lbl = `${tv}`;
      const lw = ctx.measureText(lbl).width;
      ctx.fillStyle = tickBg;
      ctx.fillRect(2, y - 6, lw + 5, 12);
      ctx.fillStyle = pal.textMuted;
      ctx.fillText(lbl, 4, y);
    }
    ctx.restore();

    // Compact top-right legend pill (matching pyvplot cut-end legend)
    ctx.save();
    ctx.font = '9.5px ui-monospace, "SF Mono", Menlo, monospace';
    ctx.textBaseline = "middle";
    const items = [];
    if (fragData.mode === "density_diff") {
      items.push({ col: diffGainCol, label: "+gain" });
      items.push({ col: diffLossCol, label: "\u2212loss" });
    } else if (fragData.feature === "midpoint") {
      items.push({ col: midCol, label: "mid" });
    } else {
      if (fragData.feature !== "cuts_right") items.push({ col: leftCol, label: "left" });
      if (fragData.feature !== "cuts_left") items.push({ col: rightCol, label: "right" });
    }
    const modeTag =
      fragData.mode === "density_diff"
        ? "\u0394 2D"
        : fragData.predicted
        ? fragData.bias_free
          ? "pred (no-bias)"
          : "pred 2D"
        : fragData.mode === "density"
        ? "2D dens"
        : "";
    let pillW = 8;
    for (const it of items) pillW += 12 + ctx.measureText(it.label).width + 6;
    if (modeTag) pillW += ctx.measureText(modeTag).width + 6;
    const px0 = Math.max(4, w - pillW - 5);
    const py0 = 3;
    ctx.fillStyle = theme === "light" ? "rgba(255,255,255,0.86)" : "rgba(13,18,26,0.80)";
    ctx.fillRect(px0, py0, pillW, 15);
    let cx = px0 + 6;
    for (const it of items) {
      ctx.fillStyle = it.col;
      ctx.beginPath();
      ctx.arc(cx + 3, py0 + 7.5, 3, 0, Math.PI * 2);
      ctx.fill();
      cx += 9;
      ctx.fillStyle = pal.text;
      ctx.fillText(it.label, cx, py0 + 7.5);
      cx += ctx.measureText(it.label).width + 8;
    }
    if (modeTag) {
      ctx.fillStyle = fragData.predicted ? (theme === "light" ? "#7e22ce" : "#d8b4fe") : pal.textMuted;
      ctx.fillText(modeTag, cx, py0 + 7.5);
    }
    ctx.restore();

    // Subtle horizontal crosshair line at hoverY so user can read fragment length across the plot
    if (hoverY !== null && hoverY >= padTop && hoverY <= padTop + plotH) {
      ctx.save();
      ctx.strokeStyle = theme === "light" ? "rgba(15,23,42,0.22)" : "rgba(226,232,240,0.20)";
      ctx.setLineDash([3, 3]);
      ctx.lineWidth = 1;
      ctx.beginPath();
      ctx.moveTo(0, Math.round(hoverY) + 0.5);
      ctx.lineTo(w, Math.round(hoverY) + 0.5);
      ctx.stroke();
      ctx.restore();
    }

    drawEditMarkers(ctx, w, h, start, end, editRanges, theme);
    if (isPending) drawPendingBadge(ctx, w, theme);
    drawOverlay(ctx, w, h, pal, hoverX, selection);
  }

  function hitTestFragments(fragData, coord, y, canvasH, start, end, widthPx) {
    if (!fragData || fragData.mode === "zoom_in" || fragData.zoom_required || fragData.error) return null;
    const plotH = Math.max(16, canvasH - FRAG_PAD_TOP - FRAG_PAD_BOT);
    if (y < FRAG_PAD_TOP || y > FRAG_PAD_TOP + plotH) return null;
    const minLen = fragData.min_len ?? 20;
    const maxLen = fragData.max_len ?? 300;
    const frac = 1 - (y - FRAG_PAD_TOP) / plotH;
    const fragLen = Math.round(minLen + frac * (maxLen - minLen));
    const span = Math.max(1, end - start);

    if (fragData.mode === "density_diff") {
      const pb = fragData.pos_bins || 0;
      const lb = fragData.len_bins || 0;
      if (pb <= 0 || lb <= 0 || !Array.isArray(fragData.diff_grid)) {
        return { fragLen, diffVal: 0, isContinuous: true, predicted: true };
      }
      const ci = Math.min(pb - 1, Math.max(0, Math.floor(((coord - start) / span) * pb)));
      const ri = Math.min(lb - 1, Math.max(0, Math.floor(frac * lb)));
      return {
        fragLen,
        diffVal: fragData.diff_grid[ri * pb + ci] || 0,
        isContinuous: true,
        predicted: true,
      };
    }

    if (fragData.mode === "density") {
      const pb = fragData.pos_bins || 0;
      const lb = fragData.len_bins || 0;
      if (pb <= 0 || lb <= 0) {
        return { fragLen, leftCount: 0, rightCount: 0, midCount: 0, isContinuous: !!fragData.is_continuous, predicted: !!fragData.predicted };
      }
      const ci = Math.min(pb - 1, Math.max(0, Math.floor(((coord - start) / span) * pb)));
      const ri = Math.min(lb - 1, Math.max(0, Math.floor(frac * lb)));
      const idx = ri * pb + ci;
      return {
        fragLen,
        leftCount: fragData.left_grid ? fragData.left_grid[idx] || 0 : 0,
        rightCount: fragData.right_grid ? fragData.right_grid[idx] || 0 : 0,
        midCount: fragData.grid ? fragData.grid[idx] || 0 : 0,
        isContinuous: !!fragData.is_continuous,
        predicted: !!fragData.predicted,
      };
    }

    const tolBp = Math.max(2, (span / Math.max(200, widthPx || 1000)) * 3);
    const tolLen = Math.max(3, Math.round((maxLen - minLen) * (5 / plotH)));
    const sumNear = (series) => {
      if (!series || !series.x || series.x.length === 0) return 0;
      let acc = 0;
      const xs = series.x;
      const ys = series.y;
      const cs = series.c;
      for (let i = 0; i < xs.length; i++) {
        if (Math.abs(xs[i] - coord) <= tolBp && Math.abs(ys[i] - fragLen) <= tolLen) {
          acc += cs[i] || 1;
        }
      }
      return acc;
    };
    return {
      fragLen,
      leftCount: sumNear(fragData.left),
      rightCount: sumNear(fragData.right),
      midCount: sumNear(fragData.mid),
      isContinuous: false,
      predicted: false,
    };
  }

  /* 9. 2D Hi-C / Contact Map Track (45-deg rotated triangle, upright or inverted mirror) */
  const HIC_PAD_TOP = 6;
  const HIC_PAD_BOT = 6;

  function resolveHicMaxDist(hicData, trackCfg, span) {
    const raw = trackCfg?.maxDist;
    if (raw === "full") return Math.max(1, span);
    if (raw !== undefined && raw !== null && raw !== "" && raw !== "auto") {
      const n = Number(raw);
      if (Number.isFinite(n) && n > 0) return n;
    }
    if (hicData && hicData.predicted && hicData.window_span > 0) {
      return Math.max(1, Math.min(span, Number(hicData.window_span)));
    }
    return Math.max(1, span);
  }

  /* 95th percentile of |value| over the non-zero bins: the population and linear interpolation
     behind the server's abs_p98, which has no p95 counterpart. Null when every bin is zero or
     empty. Cached because the track is redrawn on every hover. */
  function hicAbsP95(hicData) {
    if (hicData._absP95 !== undefined) return hicData._absP95;
    const mags = [];
    for (const raw of hicData.tri_values || []) {
      if (raw === null || raw === undefined) continue;
      const a = Math.abs(Number(raw));
      if (Number.isFinite(a) && a > 1e-12) mags.push(a);
    }
    mags.sort((a, b) => a - b);
    let q = null;
    if (mags.length > 0) {
      const pos = 0.95 * (mags.length - 1);
      const lo = Math.floor(pos);
      q = mags[lo] + (mags[Math.min(mags.length - 1, lo + 1)] - mags[lo]) * (pos - lo);
    }
    hicData._absP95 = q;
    return q;
  }

  function extractHicArcs(hicData, trackCfg, start, end, maxDist) {
    if (!hicData || hicData.error || !Array.isArray(hicData.tri_values)) return [];
    const nBins = Number(hicData.n_bins || 0);
    const binSize = Number(hicData.bin_size || 0);
    const gridStart = Number(hicData.grid_start || 0);
    if (nBins < 2 || binSize <= 0) return [];

    const topK = Math.max(10, Math.min(500, Math.trunc(finiteNum(trackCfg?.arcTopK, 80))));
    const arcRank = trackCfg?.arcRank || "enriched"; // "enriched" | "raw"
    const cacheKey = `${maxDist}|${topK}|${arcRank}|${start}|${end}`;
    if (hicData._arcCacheKey === cacheKey && Array.isArray(hicData._arcCache)) {
      return hicData._arcCache;
    }

    const tri = hicData.tri_values;
    const isDiff = !!hicData.is_diff;
    const isSymNorm = !!hicData.is_symmetric_norm;
    const useEnriched = !isDiff && !isSymNorm && arcRank !== "raw";
    const minSep = nBins >= 20 ? 2 : 1;
    const span = Math.max(1, end - start);
    const visLo = start - span * 0.5;
    const visHi = end + span * 0.5;

    // Precompute per-diagonal mean for distance-enriched loop ranking so long-range loops pop out
    // instead of getting drowned by near-diagonal decay.
    let diagMean = null;
    if (useEnriched) {
      diagMean = new Float64Array(nBins);
      for (let d = minSep; d < nBins; d++) {
        let sum = 0;
        let cnt = 0;
        for (let i = 0; i + d < nBins; i++) {
          const idx = i * nBins - ((i * (i - 1)) >> 1) + d;
          const v = tri[idx];
          if (v !== null && v !== undefined && Number.isFinite(v)) {
            sum += Number(v);
            cnt++;
          }
        }
        diagMean[d] = cnt > 0 ? sum / cnt : 0;
      }
    }

    const cands = [];
    const fallbackCands = [];
    for (let i = 0; i < nBins; i++) {
      const bp1 = gridStart + (i + 0.5) * binSize;
      if (bp1 > visHi) break;
      const rowOff = i * nBins - ((i * (i - 1)) >> 1);
      for (let d = minSep; i + d < nBins; d++) {
        const dist = d * binSize;
        if (dist > maxDist) break;
        const j = i + d;
        const bp2 = gridStart + (j + 0.5) * binSize;
        if (bp2 < visLo || bp1 > end || bp2 < start) continue;
        const rawV = tri[rowOff + d];
        if (rawV === null || rawV === undefined) continue;
        const v = Number(rawV);
        if (!Number.isFinite(v)) continue;

        let rankScore;
        if (isDiff) {
          rankScore = Math.abs(v);
          if (rankScore <= 1e-9) continue;
        } else if (isSymNorm) {
          rankScore = v;
          if (rankScore <= 0) continue;
        } else if (useEnriched) {
          const exc = v - diagMean[d];
          if (exc > 1e-9) {
            rankScore = exc;
          } else {
            if (v > 0 && fallbackCands.length < topK * 4) {
              fallbackCands.push({ i, j, bp1, bp2, dist, value: v, rankScore: v });
            }
            continue;
          }
        } else {
          rankScore = v;
        }
        cands.push({ i, j, bp1, bp2, dist, value: v, rankScore });
      }
    }

    const pool = cands.length > 0 ? cands : fallbackCands;
    pool.sort((a, b) => b.rankScore - a.rankScore);
    // Keep topK, then sort ascending so the strongest loops paint on top.
    const picked = pool.slice(0, topK).reverse();
    hicData._arcCacheKey = cacheKey;
    hicData._arcCache = picked;
    return picked;
  }

  function hitTestHic(hicData, trackCfg, xPx, yPx, widthPx, canvasH, start, end) {
    if (!hicData || hicData.error || !Array.isArray(hicData.tri_values)) return null;
    const nBins = Number(hicData.n_bins || 0);
    const binSize = Number(hicData.bin_size || 0);
    const gridStart = Number(hicData.grid_start || 0);
    if (nBins <= 0 || binSize <= 0) return null;

    const plotH = Math.max(20, canvasH - HIC_PAD_TOP - HIC_PAD_BOT);
    const ry = yPx - HIC_PAD_TOP;
    if (ry < 0 || ry > plotH || xPx < 0 || xPx > widthPx) return null;

    const span = Math.max(1, end - start);
    const maxDist = resolveHicMaxDist(hicData, trackCfg, span);
    const inverted = trackCfg?.orientation === "inverted";
    const displayMode = trackCfg?.displayMode || "triangle";

    if (displayMode === "arcs") {
      const arcs = extractHicArcs(hicData, trackCfg, start, end, maxDist);
      const diagY = inverted ? HIC_PAD_TOP : HIC_PAD_TOP + plotH;
      let best = null;
      let bestDistPx = 9.0;
      for (let k = arcs.length - 1; k >= 0; k--) {
        const a = arcs[k];
        const x1 = ((a.bp1 - start) / span) * widthPx;
        const x2 = ((a.bp2 - start) / span) * widthPx;
        if (xPx < x1 - 4 || xPx > x2 + 4 || x2 - x1 < 1) continue;
        const frac = Math.min(1, a.dist / maxDist);
        const apexY = inverted ? HIC_PAD_TOP + frac * plotH : HIC_PAD_TOP + (1 - frac) * plotH;
        const ctrlY = 2 * apexY - diagY;
        const u = Math.max(0, Math.min(1, (xPx - x1) / (x2 - x1)));
        const oneMinusU = 1 - u;
        const curveY = oneMinusU * oneMinusU * diagY + 2 * oneMinusU * u * ctrlY + u * u * diagY;
        const dy = Math.abs(yPx - curveY);
        if (dy < bestDistPx) {
          bestDistPx = dy;
          best = a;
        }
      }
      if (!best) return null;
      return {
        bp1: Math.round(best.bp1),
        bp2: Math.round(best.bp2),
        dist: Math.round(best.dist),
        bin1Start: gridStart + best.i * binSize,
        bin1End: gridStart + (best.i + 1) * binSize,
        bin2Start: gridStart + best.j * binSize,
        bin2End: gridStart + (best.j + 1) * binSize,
        i: best.i,
        j: best.j,
        value: best.value,
        isDiff: !!hicData.is_diff,
        predicted: !!hicData.predicted,
        isArc: true,
      };
    }

    const fracDist = inverted
      ? Math.max(0, Math.min(1, ry / plotH))
      : Math.max(0, Math.min(1, (plotH - ry) / plotH));
    const dist = fracDist * maxDist;
    const midBp = start + (xPx / Math.max(1, widthPx)) * span;
    const bp1 = midBp - 0.5 * dist;
    const bp2 = midBp + 0.5 * dist;

    const i = Math.floor((bp1 - gridStart) / binSize);
    const j = Math.floor((bp2 - gridStart) / binSize);
    if (i < 0 || j < i || j >= nBins) return null;

    const triIdx = i * nBins - ((i * (i - 1)) >> 1) + (j - i);
    const val = hicData.tri_values[triIdx];
    return {
      bp1: Math.round(bp1),
      bp2: Math.round(bp2),
      dist: Math.round(dist),
      bin1Start: gridStart + i * binSize,
      bin1End: gridStart + (i + 1) * binSize,
      bin2Start: gridStart + j * binSize,
      bin2End: gridStart + (j + 1) * binSize,
      i,
      j,
      value: val === null || val === undefined || !Number.isFinite(val) ? null : Number(val),
      isDiff: !!hicData.is_diff,
      predicted: !!hicData.predicted,
    };
  }

  function drawHicTrack(canvas, start, end, trackCfg, hicData, theme, hoverX, hoverY, selection, opts = {}) {
    const { ctx, w, h } = setupCanvas(canvas);
    const pal = getThemePalette(theme);
    const editRanges = opts?.editRanges || null;
    const isPending = !!opts?.isPending;
    ctx.fillStyle = pal.bg;
    ctx.fillRect(0, 0, w, h);

    if (!hicData) {
      ctx.font = '11px ui-monospace, "SF Mono", Menlo, monospace';
      ctx.fillStyle = pal.textMuted;
      ctx.textBaseline = "middle";
      ctx.fillText(isPending ? "Computing contact map\u2026" : "Loading contact map\u2026", 12, h / 2);
      drawEditMarkers(ctx, w, h, start, end, editRanges, theme);
      if (isPending) drawPendingBadge(ctx, w, theme);
      drawOverlay(ctx, w, h, pal, hoverX, selection);
      return;
    }

    if (hicData.error) {
      ctx.fillStyle = "#f43f5e";
      ctx.font = "11px -apple-system, BlinkMacSystemFont, sans-serif";
      ctx.textBaseline = "middle";
      ctx.fillText(`Error: ${hicData.error}`, 12, h / 2);
      drawOverlay(ctx, w, h, pal, hoverX, selection);
      return;
    }

    const nBins = Number(hicData.n_bins || 0);
    const binSize = Number(hicData.bin_size || 0);
    const gridStart = Number(hicData.grid_start || 0);
    const tri = hicData.tri_values;
    const plotH = Math.max(20, h - HIC_PAD_TOP - HIC_PAD_BOT);
    const span = Math.max(1, end - start);
    const maxDist = resolveHicMaxDist(hicData, trackCfg, span);
    const inverted = trackCfg?.orientation === "inverted";
    const displayMode = trackCfg?.displayMode || "triangle"; // "triangle" | "arcs" | "both"
    const showTri = displayMode !== "arcs";
    const showArcs = displayMode === "arcs" || displayMode === "both";

    const isDiverging = Boolean(
      hicData.is_diff ||
      hicData.is_symmetric_norm ||
      trackCfg?.colormap === "bwr" ||
      trackCfg?.colormap === "rdbu"
    );
    const cmapName = trackCfg?.colormap || (isDiverging ? "bwr" : "fall");
    const lut = getColormapLut(cmapName);
    const contrast = Math.max(0.25, Math.min(4.0, finiteNum(trackCfg?.contrast, 1.0)));
    const scaleMode = trackCfg?.scaleMode || "p98";
    const useLog = !isDiverging && trackCfg?.transform === "log1p";
    const xf = (v) => (useLog ? Math.log1p(Math.max(0, v)) : v);

    let vLo = 0;
    let vHi = 1;
    let symAbs = 1;
    if (isDiverging) {
      if (scaleMode === "fixed") {
        const fLo = finiteNum(trackCfg?.yMin, -1);
        const fHi = finiteNum(trackCfg?.yMax, 1);
        symAbs = Math.max(1e-6, Math.abs(fLo), Math.abs(fHi));
      } else {
        let refA = finiteNum(hicData.max_abs, 1);
        if (scaleMode !== "minmax") {
          refA = finiteNum(hicData.abs_p98, refA);
          // The min() covers values the server rounded to zero after it computed abs_p98.
          if (scaleMode === "p95") refA = Math.min(refA, hicAbsP95(hicData) ?? refA);
        }
        symAbs = Math.max(1e-6, refA) / contrast;
      }
      vLo = -symAbs;
      vHi = symAbs;
    } else if (scaleMode === "fixed") {
      vLo = xf(finiteNum(trackCfg?.yMin, 0));
      vHi = xf(finiteNum(trackCfg?.yMax, 5));
      if (vHi <= vLo) vHi = vLo + 1;
    } else {
      const rawMin = finiteNum(hicData.min, 0);
      const rawRef =
        scaleMode === "minmax"
          ? finiteNum(hicData.max, 1)
          : scaleMode === "p95"
          ? finiteNum(hicData.p95, finiteNum(hicData.max, 1))
          : finiteNum(hicData.p98, finiteNum(hicData.max, 1));
      if (rawMin >= 0) {
        vLo = xf(0);
        vHi = Math.max(1e-6, xf(Math.max(rawRef, 1e-6))) / contrast;
      } else {
        vLo = xf(rawMin);
        vHi = vLo + Math.max(1e-6, xf(rawRef) - vLo) / contrast;
      }
      if (vHi <= vLo) vHi = vLo + 1;
    }
    const invRange = 1.0 / Math.max(1e-9, vHi - vLo);

    // Subtle baseline along the genomic diagonal edge
    const diagY = inverted ? HIC_PAD_TOP : HIC_PAD_TOP + plotH;
    ctx.strokeStyle = pal.grid;
    ctx.lineWidth = 1;
    ctx.beginPath();
    ctx.moveTo(0, Math.round(diagY) + 0.5);
    ctx.lineTo(w, Math.round(diagY) + 0.5);
    ctx.stroke();

    // 1. Triangular contact heatmap (pixel-exact inverse-mapped ImageData, cached on canvas for hover redraws)
    if (showTri && nBins > 0 && binSize > 0 && Array.isArray(tri) && tri.length > 0) {
      const rw = Math.max(1, Math.min(w, 1600));
      const rh = Math.max(1, Math.min(plotH, 600));
      const triKey = [
        start, end, rw, rh, inverted ? 1 : 0, maxDist, cmapName, contrast,
        trackCfg?.transform || "none", scaleMode, trackCfg?.yMin ?? "", trackCfg?.yMax ?? "",
        theme, isDiverging ? 1 : 0,
      ].join("|");
      const cached = canvas._hicTriCache;
      let off;
      if (cached && cached.data === hicData && cached.key === triKey && cached.off) {
        off = cached.off;
      } else {
        off = document.createElement("canvas");
        off.width = rw;
        off.height = rh;
        const octx = off.getContext("2d");
        const img = octx.createImageData(rw, rh);
        const px = img.data;
        const invBin = 1.0 / binSize;
        const bpPerPx = span / rw;
        const isDiff = !!hicData.is_diff;
        const diffEps = symAbs * 0.015;

        for (let py = 0; py < rh; py++) {
          const fracDist = inverted
            ? (py + 0.5) / rh
            : (rh - 0.5 - py) / rh;
          const halfDist = 0.5 * fracDist * maxDist;
          const rowOff = py * rw * 4;

          for (let x = 0; x < rw; x++) {
            const midBp = start + (x + 0.5) * bpPerPx;
            const i = Math.floor((midBp - halfDist - gridStart) * invBin);
            if (i < 0 || i >= nBins) continue;
            const j = Math.floor((midBp + halfDist - gridStart) * invBin);
            if (j < i || j >= nBins) continue;

            const triIdx = i * nBins - ((i * (i - 1)) >> 1) + (j - i);
            const rawV = tri[triIdx];
            if (rawV === null || rawV === undefined) continue;

            const offIdx = rowOff + x * 4;
            if (isDiverging) {
              const v = Number(rawV);
              if (!Number.isFinite(v)) continue;
              if (isDiff && Math.abs(v) <= diffEps) continue;
              const t = Math.max(0, Math.min(1, (v - vLo) * invRange));
              const li = Math.round(t * 255) * 3;
              px[offIdx] = lut[li];
              px[offIdx + 1] = lut[li + 1];
              px[offIdx + 2] = lut[li + 2];
              px[offIdx + 3] = isDiff ? Math.round(45 + 210 * Math.min(1, Math.abs(v) / Math.max(1e-9, symAbs))) : 255;
            } else {
              const v = xf(Number(rawV));
              if (!Number.isFinite(v)) continue;
              const t = Math.max(0, Math.min(1, (v - vLo) * invRange));
              const li = Math.round(t * 255) * 3;
              px[offIdx] = lut[li];
              px[offIdx + 1] = lut[li + 1];
              px[offIdx + 2] = lut[li + 2];
              px[offIdx + 3] = 255;
            }
          }
        }
        octx.putImageData(img, 0, 0);
        canvas._hicTriCache = { data: hicData, key: triKey, off };
      }
      ctx.save();
      ctx.imageSmoothingEnabled = false;
      ctx.drawImage(off, 0, 0, rw, rh, 0, HIC_PAD_TOP, w, plotH);
      ctx.restore();
    }

    // 2. Curved Bezier contact arcs (standalone or overlaid on triangle)
    const isArcsOnlyNonDiv = displayMode === "arcs" && !hicData.is_diff && !isDiverging;
    const isArcsEnriched = isArcsOnlyNonDiv && (trackCfg?.arcRank || "enriched") !== "raw";
    let arcLegend = null;
    if (showArcs && nBins >= 2 && binSize > 0) {
      const arcs = extractHicArcs(hicData, trackCfg, start, end, maxDist);
      if (arcs.length > 0) {
        const minRank = arcs[0].rankScore;
        const maxRank = arcs[arcs.length - 1].rankScore;
        const rankSpan = Math.max(1e-9, maxRank - minRank);
        const overlayOnTri = displayMode === "both";
        const gainCol = theme === "light" ? "rgb(215,48,39)" : "rgb(248,113,113)";
        const lossCol = theme === "light" ? "rgb(37,99,235)" : "rgb(56,189,248)";
        if (isArcsEnriched) {
          arcLegend = { lo: minRank, hi: maxRank };
        }

        ctx.save();
        ctx.beginPath();
        ctx.rect(0, HIC_PAD_TOP, w, plotH);
        ctx.clip();
        ctx.lineCap = "round";

        for (const a of arcs) {
          const x1 = ((a.bp1 - start) / span) * w;
          const x2 = ((a.bp2 - start) / span) * w;
          const xm = 0.5 * (x1 + x2);
          const frac = Math.min(1, a.dist / maxDist);
          const apexY = inverted ? HIC_PAD_TOP + frac * plotH : HIC_PAD_TOP + (1 - frac) * plotH;
          const ctrlY = 2 * apexY - diagY;

          const rel = arcs.length === 1 ? 1.0 : Math.max(0, Math.min(1, (a.rankScore - minRank) / rankSpan));
          const strength = Math.min(1, Math.pow(rel, 0.75) * Math.min(1.6, Math.sqrt(contrast)));

          let strokeCol;
          if (hicData.is_diff) {
            strokeCol = a.value >= 0 ? gainCol : lossCol;
          } else if (overlayOnTri) {
            strokeCol = theme === "light" ? "rgb(14,116,144)" : "rgb(56,189,248)";
          } else if (isDiverging) {
            const t = Math.max(0, Math.min(1, (a.value - vLo) * invRange));
            const li = Math.round(t * 255) * 3;
            strokeCol = `rgb(${lut[li]},${lut[li + 1]},${lut[li + 2]})`;
          } else if (isArcsOnlyNonDiv && !isArcsEnriched) {
            // Raw arcs share the matrix [vLo, vHi] scale and full colormap directly.
            const t = Math.max(0, Math.min(1, (xf(a.value) - vLo) * invRange));
            const li = Math.round(t * 255) * 3;
            strokeCol = `rgb(${lut[li]},${lut[li + 1]},${lut[li + 2]})`;
          } else {
            // Map rank strength into the upper 75% of the colormap so weak arcs remain visible on bg.
            const tCol = 0.25 + 0.75 * strength;
            const li = Math.round(Math.max(0, Math.min(1, tCol)) * 255) * 3;
            strokeCol = `rgb(${lut[li]},${lut[li + 1]},${lut[li + 2]})`;
          }

          ctx.strokeStyle = strokeCol;
          ctx.globalAlpha = overlayOnTri ? (0.30 + 0.55 * strength) : (0.28 + 0.67 * strength);
          ctx.lineWidth = (overlayOnTri ? 0.9 : 1.1) + 2.2 * strength;
          ctx.beginPath();
          ctx.moveTo(x1, diagY);
          ctx.quadraticCurveTo(xm, ctrlY, x2, diagY);
          ctx.stroke();
        }
        ctx.restore();
      }
    }

    // Subtle dashed model-window bounds if zoomed wider than AlphaGenome context
    if (hicData.predicted && hicData.window_start != null && hicData.window_end != null) {
      const ws = Number(hicData.window_start);
      const we = Number(hicData.window_end);
      if (ws > start || we < end) {
        ctx.save();
        ctx.strokeStyle = theme === "light" ? "rgba(147,51,234,0.38)" : "rgba(192,132,252,0.42)";
        ctx.setLineDash([4, 4]);
        ctx.lineWidth = 1;
        ctx.beginPath();
        for (const b of [ws, we]) {
          const xb = ((b - start) / span) * w;
          if (xb > 1 && xb < w - 1) {
            ctx.moveTo(Math.round(xb) + 0.5, HIC_PAD_TOP);
            ctx.lineTo(Math.round(xb) + 0.5, HIC_PAD_TOP + plotH);
          }
        }
        ctx.stroke();
        ctx.restore();
      }
    }

    if ((hicData.count || 0) === 0) {
      ctx.font = '10.5px ui-monospace, "SF Mono", Menlo, monospace';
      ctx.fillStyle = pal.textMuted;
      ctx.textBaseline = "middle";
      ctx.fillText("No 2D contacts in viewport", 56, h / 2);
    }

    // Left-edge genomic distance Y-axis ticks (0 .. maxDist)
    ctx.save();
    ctx.font = '9px ui-monospace, "SF Mono", Menlo, monospace';
    ctx.textBaseline = "middle";
    const tickBg = theme === "light" ? "rgba(255,255,255,0.82)" : "rgba(13,18,26,0.74)";
    const distFracs = [0, 0.5, 1.0];
    for (const df of distFracs) {
      const dBp = df * maxDist;
      const ty = inverted ? HIC_PAD_TOP + df * plotH : HIC_PAD_TOP + (1 - df) * plotH;
      const lbl = df === 0 ? "0" : formatBp(dBp);
      const lw = ctx.measureText(lbl).width;
      const cy = Math.max(HIC_PAD_TOP + 6, Math.min(HIC_PAD_TOP + plotH - 6, ty));
      ctx.fillStyle = tickBg;
      ctx.fillRect(2, cy - 6, lw + 5, 12);
      ctx.fillStyle = pal.textMuted;
      ctx.fillText(lbl, 4, cy);
    }
    ctx.restore();

    // Compact top-right colorbar legend pill
    ctx.save();
    ctx.font = '9px ui-monospace, "SF Mono", Menlo, monospace';
    ctx.textBaseline = "middle";
    const loLbl = arcLegend ? formatVal(arcLegend.lo) : isArcsEnriched ? "low" : formatVal(useLog ? Math.expm1(vLo) : vLo);
    const hiLbl = arcLegend ? formatVal(arcLegend.hi) : isArcsEnriched ? "high" : formatVal(useLog ? Math.expm1(vHi) : vHi);
    const baseTag = hicData.is_diff
      ? "\u0394 Hi-C"
      : hicData.predicted
      ? "AG Hi-C"
      : hicData.norm === "oe"
      ? "O/E"
      : "Hi-C";
    const tag = displayMode === "arcs"
      ? (isArcsEnriched ? `${baseTag} arcs (enrich)` : `${baseTag} arcs`)
      : displayMode === "both"
      ? `${baseTag}+arcs`
      : baseTag;
    const barW = 54;
    const loW = ctx.measureText(loLbl).width;
    const hiW = ctx.measureText(hiLbl).width;
    const tagW = ctx.measureText(tag).width;
    const pillW = loW + barW + hiW + tagW + 24;
    const px0 = Math.max(4, w - pillW - 5);
    const py0 = inverted ? Math.max(3, h - 18) : 3;
    ctx.fillStyle = theme === "light" ? "rgba(255,255,255,0.86)" : "rgba(13,18,26,0.80)";
    ctx.fillRect(px0, py0, pillW, 15);
    let cx = px0 + 5;
    ctx.fillStyle = hicData.predicted ? (theme === "light" ? "#7e22ce" : "#d8b4fe") : pal.textMuted;
    ctx.fillText(tag, cx, py0 + 7.5);
    cx += tagW + 6;
    ctx.fillStyle = pal.textMuted;
    ctx.fillText(loLbl, cx, py0 + 7.5);
    cx += loW + 4;
    const barT0 = isArcsEnriched ? 0.25 : 0.0;
    const barSpan = 1.0 - barT0;
    for (let k = 0; k < barW; k++) {
      const tBar = barT0 + (k / (barW - 1)) * barSpan;
      const li = Math.round(Math.max(0, Math.min(1, tBar)) * 255) * 3;
      ctx.fillStyle = `rgb(${lut[li]},${lut[li + 1]},${lut[li + 2]})`;
      ctx.fillRect(cx + k, py0 + 4, 1, 7);
    }
    cx += barW + 4;
    ctx.fillStyle = pal.textMuted;
    ctx.fillText(hiLbl, cx, py0 + 7.5);
    ctx.restore();

    // Hover highlight: bold Bezier arch in arcs mode, or twin 45-deg anchor projection rays in triangle mode
    if (hoverX !== null && hoverY !== null && hoverY >= HIC_PAD_TOP && hoverY <= HIC_PAD_TOP + plotH) {
      const hit = hitTestHic(hicData, trackCfg, hoverX, hoverY, w, h, start, end);
      if (hit) {
        const x1 = ((hit.bp1 - start) / span) * w;
        const x2 = ((hit.bp2 - start) / span) * w;
        const hiCol = theme === "light" ? "rgba(217, 70, 239, 0.9)" : "rgba(244, 114, 182, 0.95)";
        ctx.save();
        if (hit.isArc) {
          const xm = 0.5 * (x1 + x2);
          const frac = Math.min(1, hit.dist / maxDist);
          const apexY = inverted ? HIC_PAD_TOP + frac * plotH : HIC_PAD_TOP + (1 - frac) * plotH;
          const ctrlY = 2 * apexY - diagY;
          ctx.strokeStyle = hiCol;
          ctx.lineWidth = 2.8;
          ctx.beginPath();
          ctx.moveTo(x1, diagY);
          ctx.quadraticCurveTo(xm, ctrlY, x2, diagY);
          ctx.stroke();
          ctx.fillStyle = hiCol;
          for (const ax of [x1, x2]) {
            ctx.beginPath();
            ctx.arc(ax, diagY, 3.2, 0, Math.PI * 2);
            ctx.fill();
          }
        } else {
          ctx.strokeStyle = theme === "light" ? "rgba(217, 70, 239, 0.78)" : "rgba(244, 114, 182, 0.85)";
          ctx.lineWidth = 1.25;
          ctx.setLineDash([4, 3]);
          ctx.beginPath();
          ctx.moveTo(hoverX, hoverY);
          ctx.lineTo(x1, diagY);
          ctx.moveTo(hoverX, hoverY);
          ctx.lineTo(x2, diagY);
          ctx.stroke();
          ctx.setLineDash([]);
          ctx.fillStyle = theme === "light" ? "#d946ef" : "#f472b6";
          ctx.beginPath();
          ctx.arc(hoverX, hoverY, 3, 0, Math.PI * 2);
          ctx.fill();
        }
        ctx.restore();
      }
    }

    drawEditMarkers(ctx, w, h, start, end, editRanges, theme);
    if (isPending) drawPendingBadge(ctx, w, theme);
    drawOverlay(ctx, w, h, pal, hoverX, selection);
  }

  return {
    formatBp,
    formatCoord,
    formatRulerCoord,
    formatVal,
    transformValue,
    computeTransformedValues,
    computeSignalBounds,
    drawAnchorGuides,
    drawIdeogram,
    drawRuler,
    drawSequence,
    drawSignalTrack,
    hitTestSignal,
    drawHeatmapTrack,
    hitTestHeatmap,
    drawFragmentsTrack,
    hitTestFragments,
    extractHicArcs,
    drawHicTrack,
    hitTestHic,
    drawGeneTrack,
    drawIntervalTrack,
    resolveIntervalColorBy,
    intervalCategoryColor,
    drawPssmHitsTrack,
    MOODSPY_MOTIF_PALETTE,
    drawMoodspyHitsTrack,
    drawSequenceLogo,
    getThemePalette,
  };
})();
