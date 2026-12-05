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
    const targetW = Math.floor(w * dpr);
    const targetH = Math.floor(h * dpr);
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
  function drawRuler(canvas, start, end, theme, hoverX, selection) {
    const { ctx, w, h } = setupCanvas(canvas);
    const pal = getThemePalette(theme);
    ctx.fillStyle = pal.bgHeader;
    ctx.fillRect(0, 0, w, h);

    const span = Math.max(1, end - start);
    const approxTicks = Math.max(3, Math.floor(w / 120));
    const rawStep = span / approxTicks;
    const mag = Math.pow(10, Math.floor(Math.log10(rawStep)));
    const norm = rawStep / mag;
    let step = mag;
    if (norm >= 5) step = 5 * mag;
    else if (norm >= 2) step = 2 * mag;
    step = Math.max(1, Math.round(step));

    const firstTick = Math.ceil(start / step) * step;

    ctx.strokeStyle = pal.zeroLine;
    ctx.fillStyle = pal.textMuted;
    ctx.font = '10.5px ui-monospace, "SF Mono", Menlo, monospace';
    ctx.textBaseline = "top";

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

    // Major ticks + labels
    ctx.strokeStyle = pal.zeroLine;
    ctx.beginPath();
    for (let pos = firstTick; pos <= end; pos += step) {
      const x = Math.round(((pos - start) / span) * w) + 0.5;
      ctx.moveTo(x, h - 9);
      ctx.lineTo(x, h);
      const label = formatCoord(pos);
      if (x > 4 && x < w - 55) {
        ctx.fillText(label, x + 3, 4);
      }
    }
    ctx.stroke();

    drawOverlay(ctx, w, h, pal, hoverX, selection);
  }

  /* 3. Reference DNA Sequence */
  function drawSequence(canvas, start, end, seqData, theme, hoverX, selection) {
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
        ctx.fillStyle = "#ffffff";
        ctx.fillText(rawCh, x0 + bw / 2, h / 2 + 0.5);
      }
    }
    ctx.globalAlpha = 1;
    ctx.textAlign = "left";
    drawOverlay(ctx, w, h, pal, hoverX, selection);
  }

  /* 4. Signal Track */
  function computeSignalBounds(trackCfg, trackData) {
    if (!trackData || trackData.error) return { min: 0, max: 1 };
    const logScale = !!trackCfg.logScale;
    const vals = trackData.values || [];
    let lo = Infinity;
    let hi = -Infinity;
    for (let i = 0; i < vals.length; i++) {
      const tv = transformValue(vals[i], logScale);
      if (tv === null) continue;
      if (tv < lo) lo = tv;
      if (tv > hi) hi = tv;
    }
    if (!Number.isFinite(lo) || !Number.isFinite(hi)) return { min: 0, max: 1 };
    if (lo > 0) lo = 0;
    if (hi < 0) hi = 0;
    if (hi === lo) hi = lo + 1;
    return { min: lo, max: hi };
  }

  function drawSignalTrack(canvas, start, end, trackCfg, trackData, yBounds, theme, hoverX, selection) {
    const { ctx, w, h } = setupCanvas(canvas);
    const pal = getThemePalette(theme);
    ctx.fillStyle = pal.bg;
    ctx.fillRect(0, 0, w, h);

    if (!trackData) {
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
    const values = trackData.values || [];
    const n = values.length;
    const span = Math.max(1, end - start);
    const logScale = !!trackCfg.logScale;
    const style = trackCfg.style || "bar";
    const posColor = trackCfg.color || "#38bdf8";
    const negColor = pal.negSignal;

    if (n > 0) {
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
          const tv = transformValue(values[i], logScale);
          if (tv === null) continue;
          const x0 = Math.floor(((starts[i] - start) / span) * w);
          const x1 = Math.floor(((ends[i] - start) / span) * w);
          const pxStart = Math.max(0, Math.min(w - 1, x0));
          const pxEnd = Math.max(pxStart, Math.min(w - 1, x1));
          for (let px = pxStart; px <= pxEnd; px++) {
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
          ctx.fillStyle = posColor;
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
          const tv = transformValue(values[i], logScale);
          if (tv === null) continue;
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
        // Draw filled polygon segments broken on NaN
        ctx.save();
        ctx.fillStyle = posColor;
        ctx.globalAlpha = 0.28;
        let seg = [];
        const flushSeg = () => {
          if (seg.length === 0) return;
          ctx.beginPath();
          ctx.moveTo(seg[0][0], zeroY);
          for (let k = 0; k < seg.length; k++) ctx.lineTo(seg[k][0], seg[k][1]);
          ctx.lineTo(seg[seg.length - 1][0], zeroY);
          ctx.closePath();
          ctx.fill();

          ctx.globalAlpha = 0.95;
          ctx.strokeStyle = posColor;
          ctx.lineWidth = 1.4;
          ctx.beginPath();
          for (let k = 0; k < seg.length; k++) {
            if (k === 0) ctx.moveTo(seg[k][0], seg[k][1]);
            else ctx.lineTo(seg[k][0], seg[k][1]);
          }
          ctx.stroke();
          ctx.globalAlpha = 0.28;
          seg = [];
        };

        for (let i = 0; i < n; i++) {
          const tv = transformValue(values[i], logScale);
          if (tv === null) {
            flushSeg();
            continue;
          }
          const mid = (starts[i] + ends[i]) / 2;
          const x = ((mid - start) / span) * w;
          const y = Math.max(padTop, Math.min(padTop + plotH, toY(tv)));
          seg.push([x, y]);
        }
        flushSeg();
        ctx.restore();
      } else if (style === "line") {
        ctx.strokeStyle = posColor;
        ctx.lineWidth = 1.5;
        ctx.beginPath();
        let penDown = false;
        for (let i = 0; i < n; i++) {
          const tv = transformValue(values[i], logScale);
          if (tv === null) {
            penDown = false;
            continue;
          }
          const mid = (starts[i] + ends[i]) / 2;
          const x = ((mid - start) / span) * w;
          const y = Math.max(padTop, Math.min(padTop + plotH, toY(tv)));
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
          const tv = transformValue(values[i], logScale);
          if (tv === null) continue;
          const mid = (starts[i] + ends[i]) / 2;
          const x = ((mid - start) / span) * w;
          const y = Math.max(padTop, Math.min(padTop + plotH, toY(tv)));
          ctx.fillStyle = tv >= 0 ? posColor : negColor;
          ctx.beginPath();
          ctx.arc(x, y, 2.2, 0, Math.PI * 2);
          ctx.fill();
        }
      }
    }

    // Y-axis range label (top-left of canvas, classic IGV)
    const scaleStr = `[${formatVal(yMin)} – ${formatVal(yMax)}]${logScale ? " log2" : ""}`;
    ctx.font = '10px ui-monospace, "SF Mono", Menlo, monospace';
    const tw = ctx.measureText(scaleStr).width;
    ctx.fillStyle = theme === "light" ? "rgba(255,255,255,0.82)" : "rgba(13,18,26,0.78)";
    ctx.fillRect(4, 2, tw + 8, 14);
    ctx.fillStyle = pal.textMuted;
    ctx.textBaseline = "top";
    ctx.fillText(scaleStr, 8, 4);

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
    if (ans >= 0 && coord <= ends[ans]) {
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

  function drawGeneTrack(canvas, start, end, geneData, theme, hoverX, selection) {
    const { ctx, w, h } = setupCanvas(canvas);
    const pal = getThemePalette(theme);
    ctx.fillStyle = pal.bg;
    ctx.fillRect(0, 0, w, h);

    const genes = (geneData && geneData.genes) || [];
    const span = Math.max(1, end - start);
    const showLabels = genes.length <= 220;
    const { placed } = packLanes(genes, start, span, w, showLabels ? (g) => g.geneName : null);

    const laneH = showLabels ? 24 : 14;
    const padTop = 6;
    const hitBoxes = [];

    ctx.font = "600 10.5px -apple-system, BlinkMacSystemFont, sans-serif";
    ctx.textBaseline = "top";

    for (const p of placed) {
      const yBase = padTop + p.lane * laneH;
      if (yBase > h) continue;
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
        if (ex1 < 0 || ex0 > w) continue;
        const bx = Math.max(0, ex0);
        const bw = Math.max(2, Math.min(w, ex1) - bx);
        ctx.fillRect(bx, yBase + 1, bw, 9);
      }

      // Gene symbol label
      if (showLabels && p.label) {
        ctx.fillStyle = pal.text;
        const lx = Math.max(2, Math.min(w - 50, p.x0));
        ctx.fillText(p.label, lx, yBase + 11);
      }

      hitBoxes.push({
        x0: cx0,
        x1: Math.max(cx1, cx0 + (p.label ? p.label.length * 6.5 : 8)),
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
    const labelOf = (it) => it.geneName || it.name || it.class || it.accession || "";
    const { placed } = packLanes(items, start, span, w, showLabels ? labelOf : null);

    const laneH = showLabels ? 20 : 12;
    const padTop = 5;
    const hitBoxes = [];

    ctx.font = "10px -apple-system, BlinkMacSystemFont, sans-serif";
    ctx.textBaseline = "top";

    for (const p of placed) {
      const y = padTop + p.lane * laneH;
      if (y > h) continue;
      const it = p.item;
      let color = baseColor;
      if (it.class && CCRE_COLORS[it.class]) {
        color = CCRE_COLORS[it.class];
      } else if (it.strand === 1) {
        color = pal.genePlus;
      } else if (it.strand === -1) {
        color = pal.geneMinus;
      }

      const bx = Math.max(0, p.x0);
      const bx1 = Math.min(w, Math.max(p.x0 + 2, p.x1));
      const bw = Math.max(2, bx1 - bx);

      ctx.fillStyle = color;
      ctx.fillRect(bx, y, bw, 8);

      if (showLabels && p.label) {
        ctx.fillStyle = pal.textMuted;
        const lx = Math.max(2, Math.min(w - 50, p.x0));
        ctx.fillText(p.label, lx, y + 9);
      }

      hitBoxes.push({
        x0: bx,
        x1: Math.max(bx1, bx + (showLabels && p.label ? p.label.length * 5.8 : 4)),
        y0: y,
        y1: y + laneH - 2,
        item: it,
      });
    }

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
      const it = p.item;
      const bx0 = Math.max(0, p.x0);
      const bx1 = Math.min(w, Math.max(p.x0 + 4, p.x1));
      const bw = Math.max(4, bx1 - bx0);
      const bh = 11;
      const tip = Math.min(5, bw * 0.35);

      const isPlus = it.strand >= 0;
      const fillCol = isPlus ? "#0ea5e9" : "#f43f5e";
      const alpha = 0.42 + 0.58 * Math.max(0, Math.min(1, it.rel_score || 0.8));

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

  return {
    formatBp,
    formatCoord,
    formatVal,
    transformValue,
    computeSignalBounds,
    drawIdeogram,
    drawRuler,
    drawSequence,
    drawSignalTrack,
    hitTestSignal,
    drawGeneTrack,
    drawIntervalTrack,
    drawPssmHitsTrack,
    drawSequenceLogo,
    getThemePalette,
  };
})();
