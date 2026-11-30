/* Hand-written SVG charts for the result cards.
   Every value drawn here is handed over by results.js, which reads it from the output of
   the mcmaster-epg package (its printed text, its --json record or its report). This file
   only maps those values to positions; it computes no statistics. */
(function () {
  "use strict";

  const NS = "http://www.w3.org/2000/svg";
  let uid = 0;

  function el(tag, attrs, text) {
    const node = document.createElementNS(NS, tag);
    if (attrs) {
      for (const [key, value] of Object.entries(attrs)) {
        if (value === null || value === undefined || value === false) continue;
        node.setAttribute(key, String(value));
      }
    }
    if (text !== undefined && text !== null) node.textContent = String(text);
    return node;
  }

  function svgRoot(width, height, title) {
    const svg = el("svg", { width: width, height: height, viewBox: "0 0 " + width + " " + height,
                            role: "img", "aria-label": title || null, focusable: "false" });
    if (title) svg.appendChild(el("title", null, title));
    return svg;
  }

  /* Width of a short label in pixels (IBM Plex Sans, tabular figures). */
  function textWidth(text, size) {
    return String(text).length * size * 0.56 + 2;
  }

  function round(v) {
    return Number(v.toPrecision(12));
  }

  function fmtTick(v, percent) {
    const s = String(round(v));
    return percent ? s + "%" : s;
  }

  // ---------------------------------------------------------------- scales
  function niceStep(span, count) {
    const raw = span / Math.max(1, count);
    const mag = Math.pow(10, Math.floor(Math.log10(raw)));
    const n = raw / mag;
    const f = n <= 1 ? 1 : n <= 2 ? 2 : n <= 2.5 ? 2.5 : n <= 5 ? 5 : 10;
    return f * mag;
  }

  function linearScale(maxValue, count, fixedMax) {
    let top;
    let step;
    if (fixedMax) {
      top = fixedMax;
      step = fixedMax / 4;
    } else {
      const max = maxValue > 0 && Number.isFinite(maxValue) ? maxValue : 1;
      step = niceStep(max, count);
      top = Math.ceil(max / step - 1e-9) * step;
      if (top <= 0) top = step;
    }
    const ticks = [];
    for (let v = 0; v <= top + step / 2; v += step) ticks.push(round(v));
    return {
      ticks: ticks,
      map: function (v, a, b) { return a + (Math.min(Math.max(v, 0), top) / top) * (b - a); }
    };
  }

  function logScale(minValue, maxValue) {
    const steps = [1, 2, 5];
    let lo = Math.pow(10, Math.floor(Math.log10(minValue)));
    for (const s of steps) if (s * Math.pow(10, Math.floor(Math.log10(minValue))) <= minValue) lo = s * Math.pow(10, Math.floor(Math.log10(minValue)));
    let hi = Math.pow(10, Math.ceil(Math.log10(maxValue)));
    for (const s of [5, 2, 1]) {
      const cand = s * Math.pow(10, Math.floor(Math.log10(maxValue)));
      if (cand >= maxValue) hi = cand;
    }
    if (hi <= lo) hi = lo * 10;
    const ticks = [];
    for (let d = Math.floor(Math.log10(lo)); d <= Math.ceil(Math.log10(hi)); d++) {
      for (const s of steps) {
        const v = round(s * Math.pow(10, d));
        if (v >= lo * 0.999 && v <= hi * 1.001) ticks.push(v);
      }
    }
    const span = Math.log10(hi) - Math.log10(lo);
    // Keep the tick labels apart: drop the 2s and 5s when there are many decades.
    const shown = span > 2.5 ? ticks.filter(function (v) {
      return Math.abs(Math.log10(v) - Math.round(Math.log10(v))) < 1e-9;
    }) : ticks;
    return {
      ticks: shown,
      map: function (v, a, b) {
        const t = (Math.log10(Math.min(Math.max(v, lo), hi)) - Math.log10(lo)) / span;
        return a + t * (b - a);
      }
    };
  }

  /* Place a text centred at x but inside [left, right]. */
  function placeText(x, width, left, right) {
    if (x - width / 2 < left) return { x: left, anchor: "start" };
    if (x + width / 2 > right) return { x: right, anchor: "end" };
    return { x: x, anchor: "middle" };
  }

  function hatchPattern(svg) {
    const id = "hatch-" + (++uid);
    const defs = el("defs");
    const pat = el("pattern", { id: id, width: 6, height: 6, patternUnits: "userSpaceOnUse",
                                patternTransform: "rotate(45)" });
    pat.appendChild(el("rect", { width: 6, height: 6, class: "c-band-bg" }));
    pat.appendChild(el("line", { x1: 0, y1: 0, x2: 0, y2: 6, class: "c-hatch" }));
    defs.appendChild(pat);
    svg.appendChild(defs);
    return "url(#" + id + ")";
  }

  function xAxis(svg, scale, plotL, plotR, top, axisY, opts) {
    const percent = opts && opts.percent;
    let lastRight = -Infinity;
    for (const t of scale.ticks) {
      const x = scale.map(t, plotL, plotR);
      for (const b of (opts && opts.bands) || [[top, axisY]]) {
        svg.appendChild(el("line", { x1: x, x2: x, y1: b[0], y2: b[1], class: "c-grid" }));
      }
      const label = fmtTick(t, percent);
      const w = textWidth(label, 12);
      if (x - w / 2 < lastRight + 6) continue;
      const pos = placeText(x, w, plotL - 6, plotR + 12);
      svg.appendChild(el("text", { x: pos.x, y: axisY + 16, "text-anchor": pos.anchor,
                                   class: "c-tick" }, label));
      lastRight = pos.anchor === "start" ? pos.x + w : pos.anchor === "end" ? pos.x : pos.x + w / 2;
    }
    svg.appendChild(el("line", { x1: plotL, x2: plotR, y1: axisY, y2: axisY, class: "c-axis" }));
    if (opts && opts.label) {
      svg.appendChild(el("text", { x: (plotL + plotR) / 2, y: axisY + 34, "text-anchor": "middle",
                                   class: "c-axis-label" }, opts.label));
    }
  }

  // ---------------------------------------------------------------- rows chart
  /* Horizontal rows on one value axis. Each row is an interval
     {kind: "ci", est, lo, hi, estText, loText, hiText, openHigh, openText} or a range
     {kind: "band", lo, hi, loText, hiText, open, openText}; label and sub name it.
     opts: {width, rows, markers: [{x, label}], axisLabel, scale: "linear"|"log"|"percent",
            title}. Markers are dashed reference lines (one dash pattern each); their labels
     are also given in the legend, so a label without a free place is left out. On narrow
     widths the name of each row sits in a band above the row, clear of grid and marker
     lines. */
  function rowsChart(opts) {
    const W = Math.max(260, Math.round(opts.width || 600));
    const rows = opts.rows || [];
    const markers = (opts.markers || []).filter(function (m) { return Number.isFinite(m.x); });
    const wide = W >= 520;
    const percent = opts.scale === "percent";

    let labelW = 0;
    if (wide) {
      for (const r of rows) {
        labelW = Math.max(labelW, textWidth(r.label || "", 13), textWidth(r.sub || "", 12));
      }
      labelW = Math.min(Math.max(labelW + 14, 90), Math.round(W * 0.34));
    }
    const plotL = wide ? labelW + 10 : 12;
    const plotR = W - 16;
    const top = markers.length && wide ? 44 : 10;
    const labelBand = wide ? 0 : 22;
    const rowH = wide ? 52 : 72;
    const axisY = top + rows.length * rowH + 4;
    const H = axisY + (opts.axisLabel ? 44 : 26);

    const svg = svgRoot(W, H, opts.title);
    const values = [];
    for (const r of rows) {
      for (const k of ["lo", "hi", "est"]) {
        if (Number.isFinite(r[k])) values.push(r[k]);
      }
    }
    for (const m of markers) values.push(m.x);

    let scale;
    if (percent) {
      scale = linearScale(100, 4, 100);
    } else if (opts.scale === "log" && values.length && values.every(function (v) { return v > 0; })) {
      scale = logScale(Math.min.apply(null, values), Math.max.apply(null, values));
    } else {
      scale = linearScale(values.length ? Math.max.apply(null, values) : 1, wide ? 6 : 4);
    }
    const X = function (v) { return scale.map(v, plotL, plotR); };

    // On narrow widths vertical lines run through the rows only, not through the name bands.
    const bands = rows.map(function (r, i) {
      return [top + i * rowH + labelBand, top + (i + 1) * rowH];
    });
    bands.push([top + rows.length * rowH, axisY]);
    xAxis(svg, scale, plotL, plotR, top - 4, axisY, { label: opts.axisLabel, percent: percent,
                                                       bands: wide ? null : bands });

    const markerX = markers.map(function (m) { return X(m.x); });
    const levelsRight = [-Infinity, -Infinity];
    markers.forEach(function (m, i) {
      const x = markerX[i];
      const cls = "c-marker c-marker-" + (i % 2 + 1);
      if (wide) {
        svg.appendChild(el("line", { x1: x, x2: x, y1: top - 6, y2: axisY, class: cls }));
        const w = textWidth(m.label, 12);
        const pos = placeText(x, w, plotL - 4, plotR + 8);
        const left = pos.anchor === "start" ? pos.x : pos.anchor === "end" ? pos.x - w : pos.x - w / 2;
        const level = left > levelsRight[0] + 6 ? 0 : (left > levelsRight[1] + 6 ? 1 : -1);
        if (level >= 0) {
          levelsRight[level] = left + w;
          svg.appendChild(el("text", { x: pos.x, y: level === 0 ? 14 : 30, "text-anchor": pos.anchor,
                                       class: "c-marker-label" }, m.label));
        }
      } else {
        for (const b of bands) {
          svg.appendChild(el("line", { x1: x, x2: x, y1: b[0], y2: b[1], class: cls }));
        }
      }
    });

    let fill = null;
    rows.forEach(function (r, i) {
      const y0 = top + i * rowH;
      const yBar = wide ? y0 + rowH / 2 + 2 : y0 + 46;
      const g = el("g", { class: "c-row" });
      if (wide) {
        if (r.label) {
          g.appendChild(el("text", { x: 0, y: r.sub ? yBar - 3 : yBar + 4, class: "c-row-label" },
                           r.label));
        }
        if (r.sub) {
          g.appendChild(el("text", { x: 0, y: r.label ? yBar + 13 : yBar + 4, class: "c-end" },
                           r.sub));
        }
      } else {
        g.appendChild(el("text", { x: 0, y: y0 + 15, class: r.label ? "c-row-label" : "c-end" },
                         r.label || r.sub || ""));
      }

      const lo = r.lo;
      const hi = r.hi;
      const xLo = Number.isFinite(lo) ? X(lo) : plotL;
      const xHi = r.openHigh || r.open || !Number.isFinite(hi) ? plotR : X(hi);
      const yLab = yBar + 19;

      if (r.kind === "band") {
        if (!fill) fill = hatchPattern(svg);
        const bandH = 14;
        g.appendChild(el("rect", { x: xLo, y: yBar - bandH / 2, width: Math.max(2, xHi - xLo),
                                   height: bandH, fill: fill, class: "c-band-area" }));
        const outline = r.open
          ? "M" + (xHi + 4) + " " + (yBar - bandH / 2) + "H" + xLo + "V" + (yBar + bandH / 2) + "H" + (xHi + 4)
          : "M" + xLo + " " + (yBar - bandH / 2) + "H" + xHi + "V" + (yBar + bandH / 2) + "H" + xLo + "Z";
        g.appendChild(el("path", { d: outline, class: "c-band" }));
        if (r.open) {
          g.appendChild(el("path", { d: "M" + (plotR + 2) + " " + (yBar - 5) + "L" + (plotR + 9) + " " +
                                        yBar + "L" + (plotR + 2) + " " + (yBar + 5) + "Z",
                                     class: "c-open" }));
        }
        endLabels(g, xLo, xHi, yLab, r.loText, r.open ? r.openText : r.hiText, plotL, plotR, markerX);
      } else {
        g.appendChild(el("line", { x1: xLo, x2: xHi, y1: yBar, y2: yBar, class: "c-ci" }));
        g.appendChild(el("line", { x1: xLo, x2: xLo, y1: yBar - 6, y2: yBar + 6, class: "c-cap" }));
        if (r.openHigh) {
          g.appendChild(el("path", { d: "M" + (plotR + 1) + " " + (yBar - 6) + "L" + (plotR + 9) + " " +
                                        yBar + "L" + (plotR + 1) + " " + (yBar + 6) + "Z",
                                     class: "c-open" }));
        } else {
          g.appendChild(el("line", { x1: xHi, x2: xHi, y1: yBar - 6, y2: yBar + 6, class: "c-cap" }));
        }
        if (Number.isFinite(r.est)) {
          const xe = X(r.est);
          g.appendChild(el("circle", { cx: xe, cy: yBar, r: r.emph ? 6.5 : 5.5,
                                       class: r.emph ? "c-pt-hi" : "c-pt" }));
          if (r.estText) {
            const w = textWidth(r.estText, 13);
            const c = avoidX(xe, w, markerX, plotL - 2, plotR + 6);
            const pos = placeText(c, w, plotL - 2, plotR + 6);
            g.appendChild(el("text", { x: pos.x, y: yBar - 11, "text-anchor": pos.anchor,
                                       class: "c-est" }, r.estText));
          }
        }
        endLabels(g, xLo, xHi, yLab, r.loText, r.openHigh ? r.openText : r.hiText, plotL, plotR, markerX);
      }
      svg.appendChild(g);
    });
    return svg;
  }

  /* Centre for a label of width w near c that keeps clear of the vertical lines at xs. */
  function avoidX(c, w, xs, left, right) {
    const gap = 4;
    const clear = function (x) {
      return xs.every(function (o) { return Math.abs(x - o) >= w / 2 + gap; }) &&
             x - w / 2 >= left && x + w / 2 <= right;
    };
    if (!xs.length || clear(c)) return c;
    const cands = [];
    for (const o of xs) cands.push(o + w / 2 + gap, o - w / 2 - gap);
    cands.sort(function (a, b) { return Math.abs(a - c) - Math.abs(b - c); });
    for (const x of cands) if (clear(x) && Math.abs(x - c) <= w + 24) return x;
    return c;
  }

  function endLabels(g, xLo, xHi, y, loText, hiText, plotL, plotR, xs) {
    if (!loText && !hiText) return;
    xs = xs || [];
    const L = plotL - 2;
    const R = plotR + 8;
    const wl = loText ? textWidth(loText, 12) : 0;
    const wh = hiText ? textWidth(hiText, 12) : 0;
    const clamp = function (c, w) { return Math.min(Math.max(c, L + w / 2), R - w / 2); };
    const place = function (c, w) { return clamp(avoidX(clamp(c, w), w, xs, L, R), w); };
    const cl = loText ? place(xLo, wl) : null;
    const ch = hiText ? place(xHi, wh) : null;
    if (loText && hiText && (ch - wh / 2) - (cl + wl / 2) < 8) {
      const both = loText + " to " + hiText;
      const wb = textWidth(both, 12);
      g.appendChild(el("text", { x: place((xLo + xHi) / 2, wb), y: y, "text-anchor": "middle",
                                 class: "c-end" }, both));
      return;
    }
    if (loText) g.appendChild(el("text", { x: cl, y: y, "text-anchor": "middle", class: "c-end" }, loText));
    if (hiText) g.appendChild(el("text", { x: ch, y: y, "text-anchor": "middle", class: "c-end" }, hiText));
  }

  // ---------------------------------------------------------------- detection curve
  /* points: [{p, est, lo, hi, chosen}] with est, lo, hi in EPG and p in (0, 1). */
  function curveChart(opts) {
    const W = Math.max(260, Math.round(opts.width || 600));
    const pts = (opts.points || []).filter(function (q) { return Number.isFinite(q.est); })
      .sort(function (a, b) { return a.p - b.p; });
    const wide = W >= 520;
    const plotL = wide ? 58 : 46;
    const plotR = W - 18;
    const top = 16;
    const plotH = wide ? 250 : 210;
    const axisY = top + plotH;
    const H = axisY + 46;
    const svg = svgRoot(W, H, opts.title);
    const values = [];
    for (const q of pts) {
      for (const k of ["est", "lo", "hi"]) if (Number.isFinite(q[k])) values.push(q[k]);
    }
    const positive = values.length && values.every(function (v) { return v > 0; });
    const scale = positive ? logScale(Math.min.apply(null, values), Math.max.apply(null, values))
                           : linearScale(values.length ? Math.max.apply(null, values) : 1, 5);
    const X = function (v) { return scale.map(v, plotL, plotR); };
    const Y = function (p) { return axisY - p * plotH; };

    xAxis(svg, scale, plotL, plotR, top, axisY, { label: opts.axisLabel });
    for (const p of [0, 0.25, 0.5, 0.75, 1]) {
      const y = Y(p);
      if (p > 0) svg.appendChild(el("line", { x1: plotL, x2: plotR, y1: y, y2: y, class: "c-grid" }));
      svg.appendChild(el("text", { x: plotL - 8, y: y + 4, "text-anchor": "end", class: "c-tick" },
                         String(p)));
    }
    const yLabel = el("text", { x: 12, y: top + plotH / 2, "text-anchor": "middle",
                                class: "c-axis-label",
                                transform: "rotate(-90 12 " + (top + plotH / 2) + ")" },
                      opts.yLabel || "Probability of detection");
    svg.appendChild(yLabel);

    const g = el("g", { class: "c-curve" });
    for (const q of pts) {
      if (Number.isFinite(q.lo) && Number.isFinite(q.hi)) {
        const y = Y(q.p);
        g.appendChild(el("line", { x1: X(q.lo), x2: X(q.hi), y1: y, y2: y, class: "c-ci" }));
        g.appendChild(el("line", { x1: X(q.lo), x2: X(q.lo), y1: y - 4, y2: y + 4, class: "c-cap" }));
        g.appendChild(el("line", { x1: X(q.hi), x2: X(q.hi), y1: y - 4, y2: y + 4, class: "c-cap" }));
      }
    }
    if (pts.length > 1) {
      g.appendChild(el("polyline", { points: pts.map(function (q) { return X(q.est) + "," + Y(q.p); }).join(" "),
                                     class: "c-line" }));
    }
    for (const q of pts) {
      g.appendChild(el("circle", { cx: X(q.est), cy: Y(q.p), r: q.chosen ? 6.5 : 4.5,
                                   class: q.chosen ? "c-pt-hi" : "c-pt" }));
    }
    const chosen = pts.find(function (q) { return q.chosen; });
    if (chosen && chosen.label) {
      const w = textWidth(chosen.label, 13);
      const x = X(chosen.est) + 12;
      const pos = x + w > plotR ? { x: X(chosen.est) - 12, anchor: "end" } : { x: x, anchor: "start" };
      g.appendChild(el("text", { x: pos.x, y: Y(chosen.p) - 10, "text-anchor": pos.anchor,
                                 class: "c-est" }, chosen.label));
    }
    svg.appendChild(g);
    return svg;
  }

  // ---------------------------------------------------------------- stacked shares
  /* rows: [{label, parts: [{value, text, cls}]}], values are shares summing to about 1. */
  function stackedChart(opts) {
    const W = Math.max(260, Math.round(opts.width || 600));
    const rows = opts.rows || [];
    const wide = W >= 520;
    let labelW = 0;
    if (wide) for (const r of rows) labelW = Math.max(labelW, textWidth(r.label, 13));
    labelW = wide ? Math.min(labelW + 16, W * 0.3) : 0;
    const plotL = wide ? labelW : 0;
    const plotR = W - 2;
    const rowH = wide ? 44 : 58;
    const barH = 24;
    const H = rows.length * rowH + 22;
    const svg = svgRoot(W, H, opts.title);
    rows.forEach(function (r, i) {
      const y0 = i * rowH;
      const yBar = wide ? y0 + (rowH - barH) / 2 : y0 + 24;
      if (wide) {
        svg.appendChild(el("text", { x: 0, y: yBar + barH / 2 + 4, class: "c-row-label" }, r.label));
      } else {
        svg.appendChild(el("text", { x: 0, y: y0 + 16, class: "c-row-label" }, r.label));
      }
      let x = plotL;
      const total = plotR - plotL;
      for (const part of r.parts) {
        const w = Math.max(0, part.value) * total;
        if (w <= 0) continue;
        svg.appendChild(el("rect", { x: x, y: yBar, width: w, height: barH,
                                     class: "c-seg " + part.cls }));
        if (part.text && w > textWidth(part.text, 12) + 8) {
          svg.appendChild(el("text", { x: x + w / 2, y: yBar + barH / 2 + 4, "text-anchor": "middle",
                                       class: "c-seg-label " + part.cls.replace("c-s", "c-t").replace("c-neg", "c-tn") },
                             part.text));
        }
        x += w;
      }
    });
    const axisY = rows.length * rowH + 2;
    for (const t of [0, 0.5, 1]) {
      const x = plotL + t * (plotR - plotL);
      svg.appendChild(el("text", { x: x, y: axisY + 14, "text-anchor": t === 0 ? "start" : t === 1 ? "end" : "middle",
                                   class: "c-tick" }, String(t)));
    }
    return svg;
  }

  // ---------------------------------------------------------------- bars on 0..1
  /* rows: [{label, value, text}] with value in [0, 1]. */
  function barsChart(opts) {
    const W = Math.max(260, Math.round(opts.width || 600));
    const rows = opts.rows || [];
    const rowH = 46;
    const H = rows.length * rowH + 6;
    const svg = svgRoot(W, H, opts.title);
    rows.forEach(function (r, i) {
      const y0 = i * rowH;
      svg.appendChild(el("text", { x: 0, y: y0 + 15, class: "c-row-label" }, r.label));
      const yBar = y0 + 22;
      const wText = r.text ? textWidth(r.text, 13) + 12 : 0;
      const total = W - wText;
      svg.appendChild(el("rect", { x: 0, y: yBar, width: total, height: 14, rx: 3, class: "c-bar-track" }));
      svg.appendChild(el("rect", { x: 0, y: yBar, width: Math.max(2, Math.min(1, r.value) * total),
                                   height: 14, rx: 3, class: "c-bar" }));
      if (r.text) {
        svg.appendChild(el("text", { x: W, y: yBar + 12, "text-anchor": "end", class: "c-est" }, r.text));
      }
    });
    return svg;
  }

  // ---------------------------------------------------------------- levels (calibration)
  /* points: [{label, observed, predicted}] with shares in percent, one per spiking level. */
  function levelsChart(opts) {
    const W = Math.max(260, Math.round(opts.width || 600));
    const pts = opts.points || [];
    const plotL = 46;
    const plotR = W - 14;
    const top = 14;
    const plotH = 190;
    const axisY = top + plotH;
    const H = axisY + 46;
    const svg = svgRoot(W, H, opts.title);
    const Y = function (v) { return axisY - (Math.min(Math.max(v, 0), 100) / 100) * plotH; };
    for (const t of [0, 25, 50, 75, 100]) {
      const y = Y(t);
      svg.appendChild(el("line", { x1: plotL, x2: plotR, y1: y, y2: y, class: t ? "c-grid" : "c-axis" }));
      svg.appendChild(el("text", { x: plotL - 8, y: y + 4, "text-anchor": "end", class: "c-tick" }, t + "%"));
    }
    const n = pts.length;
    const X = function (i) { return plotL + (i + 0.5) * (plotR - plotL) / Math.max(1, n); };
    pts.forEach(function (q, i) {
      svg.appendChild(el("text", { x: X(i), y: axisY + 16, "text-anchor": "middle", class: "c-tick" }, q.label));
    });
    svg.appendChild(el("text", { x: (plotL + plotR) / 2, y: axisY + 34, "text-anchor": "middle",
                                 class: "c-axis-label" }, opts.axisLabel || ""));
    const pred = pts.filter(function (q) { return Number.isFinite(q.predicted); });
    if (pred.length > 1) {
      svg.appendChild(el("polyline", {
        points: pts.map(function (q, i) { return Number.isFinite(q.predicted) ? X(i) + "," + Y(q.predicted) : null; })
          .filter(Boolean).join(" "),
        class: "c-line" }));
    }
    pts.forEach(function (q, i) {
      if (Number.isFinite(q.predicted)) {
        svg.appendChild(el("circle", { cx: X(i), cy: Y(q.predicted), r: 3.5, class: "c-pt" }));
      }
      if (Number.isFinite(q.observed)) {
        svg.appendChild(el("circle", { cx: X(i), cy: Y(q.observed), r: 5.5, class: "c-obs" }));
      }
    });
    return svg;
  }

  // ---------------------------------------------------------------- unit grid
  /* n small squares, one per replicate count or animal. */
  function unitGrid(opts) {
    const W = Math.max(200, Math.round(opts.width || 600));
    const n = Math.max(0, Math.min(opts.n || 0, opts.max || 400));
    const size = 13;
    const gap = 5;
    const perRow = Math.max(1, Math.floor((W + gap) / (size + gap)));
    const rowsN = Math.ceil(n / perRow);
    const H = Math.max(1, rowsN) * (size + gap);
    const svg = svgRoot(W, H, opts.title);
    for (let i = 0; i < n; i++) {
      const r = Math.floor(i / perRow);
      const c = i % perRow;
      svg.appendChild(el("rect", { x: c * (size + gap), y: r * (size + gap), width: size, height: size,
                                   rx: opts.round ? size / 2 : 2.5, class: "c-unit c-seg" }));
    }
    return svg;
  }

  window.MCMASTER_CHARTS = {
    rows: rowsChart,
    curve: curveChart,
    stacked: stackedChart,
    bars: barsChart,
    levels: levelsChart,
    units: unitGrid
  };
})();
