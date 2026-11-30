/* Result cards and the printable report.
   The figures, notes and charts are read from what the mcmaster-epg package printed (its
   text output, its --json record, the files it wrote) and nothing is recomputed here: text
   values are shown exactly as printed, and charts place those same values on an axis. When
   a line of output is not recognised, the card simply leaves it to the program output. */
(function () {
  "use strict";

  const C = window.MCMASTER_CHARTS;

  // ------------------------------------------------------------ small helpers
  function h(tag, attrs, children) {
    const el = document.createElement(tag);
    if (attrs) {
      for (const [key, value] of Object.entries(attrs)) {
        if (value === null || value === undefined || value === false) continue;
        if (key === "text") el.textContent = value;
        else if (key === "className") el.className = value;
        else if (value === true) el.setAttribute(key, "");
        else el.setAttribute(key, String(value));
      }
    }
    for (const child of [].concat(children || [])) {
      if (child === null || child === undefined || child === false) continue;
      el.appendChild(typeof child === "string" ? document.createTextNode(child) : child);
    }
    return el;
  }

  function num(text) {
    if (text === null || text === undefined) return NaN;
    const t = String(text).trim().replace(/%$/, "");
    if (t === "inf") return Infinity;
    if (t === "-inf") return -Infinity;
    return t === "" ? NaN : Number(t);
  }

  function lines(text) {
    return String(text || "").replace(/\r\n/g, "\n").split("\n").filter(function (l) {
      return l.trim() !== "";
    });
  }

  // Formats of the command line, used when a value comes from a JSON record or a CSV
  // instead of printed text. They follow Python's format codes, including rounding half
  // to even on exact ties (JavaScript's toFixed rounds those up), so 22.5 prints as 22.
  function isNum(x) { return typeof x === "number"; }

  function special(x) {
    return Number.isNaN(x) ? "nan" : (x > 0 ? "inf" : "-inf");
  }

  /* Python f"{x:.{d}f}". */
  function pyFixed(x, d) {
    if (!isNum(x)) return String(x);
    if (!Number.isFinite(x)) return special(x);
    const sign = x < 0 || Object.is(x, -0) ? "-" : "";
    const a = Math.abs(x);
    let out = a.toFixed(d);
    if (a < 1e21) {
      const full = a.toFixed(100);              // exact decimal expansion of the double
      const dot = full.indexOf(".");
      const cut = d === 0 ? dot : dot + 1 + d;
      if (/^50*$/.test(full.slice(cut).replace(".", ""))) {
        const kept = full.slice(0, cut);
        if (Number(kept.charAt(kept.length - 1)) % 2 === 0) out = kept;
      }
    }
    return sign + out;
  }

  /* Python f"{x:.{p}g}" (p = 6 for plain :g). */
  function pyG(x, p) {
    p = p || 6;
    if (!isNum(x)) return String(x);
    if (!Number.isFinite(x)) return special(x);
    if (x === 0) return Object.is(x, -0) ? "-0" : "0";
    const exp = Number(Math.abs(x).toExponential(p - 1).split("e")[1]);
    if (exp < -4 || exp >= p) {
      const parts = x.toExponential(p - 1).split("e");
      const mant = parts[0].indexOf(".") >= 0 ? parts[0].replace(/0+$/, "").replace(/\.$/, "") : parts[0];
      const e = Number(parts[1]);
      return mant + "e" + (e < 0 ? "-" : "+") + String(Math.abs(e)).padStart(2, "0");
    }
    const fixed = pyFixed(x, Math.max(0, p - 1 - exp));
    return fixed.indexOf(".") >= 0 ? fixed.replace(/0+$/, "").replace(/\.$/, "") : fixed;
  }

  /* Python f"{x:.{d}%}" without the sign: the value is multiplied by 100 first. */
  function pyPct(x, d) {
    return isNum(x) && Number.isFinite(x) ? pyFixed(x * 100, d === undefined ? 1 : d) : pyG(x);
  }

  const fmtG = pyG;
  const fmtF = pyFixed;
  const fmtPct = pyPct;

  /* 0.95 -> "95%", 0.975 -> "97.5%": the decimal point is moved in the text, so the
     level is shown exactly as given. */
  function confText(conf) {
    const m = /^0?\.(\d+)$/.exec(String(conf));
    if (!m) return "95%";
    const digits = m[1].length < 2 ? m[1] + "0" : m[1];
    const whole = digits.slice(0, 2).replace(/^0(?=\d)/, "");
    const rest = digits.slice(2);
    return whole + (rest ? "." + rest : "") + "%";
  }

  function figure(label, value, unit, ci, sub, secondary) {
    return { label: label, value: value, unit: unit || null, ci: ci || null, sub: sub || null,
             secondary: !!secondary };
  }

  function ci(level, lo, hi) {
    return { level: level, lo: lo, hi: hi };
  }

  const CI_CAPTION = "Point: estimate. Bar: confidence interval. All values as printed by the program.";

  // ------------------------------------------------------------ epg
  function epgParts(stdout, rec) {
    const parts = { nominal: null, corrected: null, lod: null, notes: [] };
    if (stdout.trim().charAt(0) === "{") {
      if (!rec) return null;
      const lvl = confText(rec.conf);
      if (isNum(rec.epg_nominal) && Array.isArray(rec.epg_nominal_ci)) {
        parts.nominal = { value: fmtG(rec.epg_nominal), level: lvl,
                          lo: fmtF(rec.epg_nominal_ci[0], 1), hi: fmtF(rec.epg_nominal_ci[1], 1),
                          readings: rec.readings > 1 ? String(rec.readings) : null };
      }
      if (isNum(rec.epg_corrected) && Array.isArray(rec.epg_corrected_ci)) {
        parts.corrected = { value: fmtF(rec.epg_corrected, 0), level: lvl,
                            lo: fmtF(rec.epg_corrected_ci[0], 0), hi: fmtF(rec.epg_corrected_ci[1], 0),
                            factor: pyG(rec.factor_corrected, 3),
                            source: rec.correction_source };
      }
      if (isNum(rec.lod50) && isNum(rec.lod95)) {
        parts.lod = { l50: fmtF(rec.lod50, 0), l95: fmtF(rec.lod95, 0) };
      }
      if (rec.note) parts.notes.push({ text: rec.note });
      return parts;
    }
    for (const line of lines(stdout)) {
      let x;
      if ((x = /^EPG (\S+) \((\d+(?:\.\d+)?)% CI (\S+) to (\S+)\)(?:, mean of (\d+) readings)?$/.exec(line))) {
        parts.nominal = { value: x[1], level: x[2] + "%", lo: x[3], hi: x[4], readings: x[5] || null };
      } else if ((x = /^Corrected EPG (\S+) \((\d+(?:\.\d+)?)% CI (\S+) to (\S+)\), factor (\S+) \((.*)\)$/.exec(line))) {
        parts.corrected = { value: x[1], level: x[2] + "%", lo: x[3], hi: x[4], factor: x[5], source: x[6] };
      } else if ((x = /^LOD50 (\S+) EPG \((\S+) to (\S+)\), LOD95 (\S+) EPG \((\S+) to (\S+)\)/.exec(line))) {
        parts.lod = { l50: x[1], l95: x[4] };
        parts.notes.push({ text: line });
      } else {
        const t = line.trim();
        parts.notes.push({ text: t, warn: /too narrow|outside .* range|missed in more than/.test(t) });
      }
    }
    return parts;
  }

  function modelEpg(d) {
    const rec = d.json;
    const p = epgParts(d.stdout, rec);
    if (!p || !p.nominal) return null;
    const m = { figures: [], notes: p.notes, charts: [] };
    const nominalSub = p.nominal.readings ? "mean of " + p.nominal.readings + " readings"
      : (rec && isNum(rec.factor_nominal) ? "eggs counted × factor " + fmtG(rec.factor_nominal) : null);
    m.figures.push(figure(p.corrected ? "Nominal EPG" : "EPG", p.nominal.value, "EPG",
                          ci(p.nominal.level, p.nominal.lo, p.nominal.hi), nominalSub));
    if (p.corrected) {
      m.figures.push(figure("Corrected for egg loss", p.corrected.value, "EPG",
                            ci(p.corrected.level, p.corrected.lo, p.corrected.hi),
                            "factor " + p.corrected.factor + " (" + p.corrected.source + ")"));
    }
    const rows = [];
    const nomCi = rec && Array.isArray(rec.epg_nominal_ci) ? rec.epg_nominal_ci : null;
    rows.push({ kind: "ci", label: p.corrected ? "Nominal" : "EPG",
                est: rec && isNum(rec.epg_nominal) ? rec.epg_nominal : num(p.nominal.value),
                lo: nomCi ? nomCi[0] : num(p.nominal.lo), hi: nomCi ? nomCi[1] : num(p.nominal.hi),
                estText: p.nominal.value, loText: p.nominal.lo, hiText: p.nominal.hi });
    if (p.corrected) {
      const corCi = rec && Array.isArray(rec.epg_corrected_ci) ? rec.epg_corrected_ci : null;
      rows.push({ kind: "ci", label: "Corrected", sub: "for egg loss", emph: true,
                  est: rec && isNum(rec.epg_corrected) ? rec.epg_corrected : num(p.corrected.value),
                  lo: corCi ? corCi[0] : num(p.corrected.lo), hi: corCi ? corCi[1] : num(p.corrected.hi),
                  estText: p.corrected.value, loText: p.corrected.lo, hiText: p.corrected.hi });
    }
    const markers = [];
    if (p.lod) {
      markers.push({ x: rec && isNum(rec.lod50) ? rec.lod50 : num(p.lod.l50), label: "LOD50 " + p.lod.l50 });
      markers.push({ x: rec && isNum(rec.lod95) ? rec.lod95 : num(p.lod.l95), label: "LOD95 " + p.lod.l95 });
    }
    const level = p.nominal.level;
    const legend = [{ cls: "sw-point", text: "estimate" }, { cls: "sw-ci", text: level + " CI" }];
    if (p.lod) {
      legend.push({ cls: "sw-m1", text: "LOD50 " + p.lod.l50 + " EPG" },
                  { cls: "sw-m2", text: "LOD95 " + p.lod.l95 + " EPG" });
    }
    m.charts.push({
      title: "Estimate and " + level + " confidence interval",
      build: function (width) {
        return C.rows({ width: width, rows: rows, markers: markers, axisLabel: "Eggs per gram (EPG)",
                        title: "Interval plot of the EPG with its " + level + " confidence interval" });
      },
      caption: CI_CAPTION + (markers.length ? " Dashed lines: detection limits LOD50 and LOD95." : ""),
      legend: legend
    });
    return m;
  }

  // ------------------------------------------------------------ herd
  function herdParts(stdout, rec) {
    const p = { animals: null, positive: null, prev: null, mean: null, infectedLo: null,
                thresholds: [], agg: null, notes: [] };
    if (stdout.trim().charAt(0) === "{") {
      if (!rec) return null;
      const lvl = confText(rec.conf);
      p.animals = String(rec.animals);
      p.positive = String(rec.positive);
      if (Array.isArray(rec.apparent_prevalence_ci)) {
        p.prev = { v: fmtPct(rec.apparent_prevalence), level: lvl,
                   lo: fmtPct(rec.apparent_prevalence_ci[0]), hi: fmtPct(rec.apparent_prevalence_ci[1]) };
        p.infectedLo = fmtPct(rec.apparent_prevalence_ci[0]);
      }
      const mm = rec.mean;
      if (mm && Array.isArray(mm.ci)) {
        p.mean = { v: fmtF(mm.mean_epg, 0), level: lvl, lo: fmtF(mm.ci[0], 0),
                   hi: mm.ci[1] === Infinity ? null : fmtF(mm.ci[1], 0), factor: fmtF(mm.factor, 1),
                   k: mm.aggregation_k === Infinity ? "none detected" : fmtF(mm.aggregation_k, 2) };
      }
      for (const a of rec.above || []) {
        p.thresholds.push({ t: fmtG(a.threshold), lower: fmtPct(a.lower), upper: fmtPct(a.upper),
                            detection: fmtF(a.detection_at_threshold, 2), extrapolated: !!a.extrapolated,
                            inconsistent: a.consistent === false });
      }
      const g = rec.aggregation;
      if (g && typeof g === "object" && Array.isArray(g.prevalence_ci)) {
        p.agg = { v: fmtPct(g.prevalence), lo: fmtPct(g.prevalence_ci[0]), hi: fmtPct(g.prevalence_ci[1]),
                  meanInf: fmtF(g.mean_infected_epg, 0), shape: fmtF(g.shape, 2), above: [] };
        for (const a of g.above || []) {
          p.agg.above.push({ t: fmtG(a.threshold), v: fmtPct(a.estimate), lo: fmtPct(a.ci[0]),
                             hi: fmtPct(a.ci[1]) });
        }
      }
      return p;
    }
    let section = "head";
    for (const line of lines(stdout)) {
      let x;
      if ((x = /^(\d+) animals, (\d+) positive \((\S+)%, (\d+)% CI (\S+)% to (\S+)%\)$/.exec(line))) {
        p.animals = x[1];
        p.positive = x[2];
        p.prev = { v: x[3], level: x[4] + "%", lo: x[5], hi: x[6] };
      } else if ((x = /^Mean EPG (\S+) \((\d+)% CI (\S+) to (no upper limit|\S+)\), factor (\S+); aggregation between animals k (none detected|\S+)$/.exec(line))) {
        p.mean = { v: x[1], level: x[2] + "%", lo: x[3], hi: x[4] === "no upper limit" ? null : x[4],
                   factor: x[5], k: x[6] };
      } else if (/^Without assumptions about the distribution/.test(line)) {
        section = "free";
      } else if ((x = /^ {2}infected \(any eggs\): at least (\S+)%/.exec(line))) {
        p.infectedLo = x[1];
      } else if (section === "free" && (x = /^ {2}true EPG >= (\S+): (\S+)% to (\S+)% of animals \(\d+% CI; detection at \S+ EPG (\S+)\)( \(threshold above the tested range\))?$/.exec(line))) {
        p.thresholds.push({ t: x[1], lower: x[2], upper: x[3], detection: x[4], extrapolated: !!x[5],
                            inconsistent: false });
      } else if (/^ {4}the counts do not fit the count model/.test(line)) {
        if (p.thresholds.length) p.thresholds[p.thresholds.length - 1].inconsistent = true;
        p.notes.push({ text: line.trim(), warn: true });
      } else if ((x = /^Gamma aggregation model \((.*)\):$/.exec(line))) {
        section = "agg";
        p.agg = { how: x[1], above: [] };
        p.notes.push({ text: "Gamma aggregation model: " + x[1] + "." });
      } else if (/^ {2}WARNING: /.test(line)) {
        p.notes.push({ text: line.trim().replace(/^WARNING: /, ""), warn: true });
      } else if (section === "agg" && (x = /^ {2}infected (\S+)% \((\S+)% to (\S+)%\); mean EPG of infected (\S+), shape (\S+)$/.exec(line))) {
        Object.assign(p.agg, { v: x[1], lo: x[2], hi: x[3], meanInf: x[4], shape: x[5] });
      } else if (section === "agg" && (x = /^ {2}true EPG >= (\S+): (\S+)% \((\S+)% to (\S+)%\)$/.exec(line))) {
        p.agg.above.push({ t: x[1], v: x[2], lo: x[3], hi: x[4] });
      } else if (!/^ {2}/.test(line)) {
        p.notes.push({ text: line.trim(), warn: /^Nominal method/.test(line) });
      }
    }
    return p;
  }

  function modelHerd(d) {
    const p = herdParts(d.stdout, d.json);
    if (!p || !p.mean || !p.prev) return null;
    const m = { figures: [], notes: p.notes, charts: [] };
    m.figures.push(figure("Mean EPG", p.mean.v, "EPG",
                          ci(p.mean.level, p.mean.lo, p.mean.hi === null ? "no upper limit" : p.mean.hi),
                          "factor " + p.mean.factor + "; aggregation between animals k " + p.mean.k));
    m.figures.push(figure("Positive animals", p.prev.v + "%", null, ci(p.prev.level, p.prev.lo + "%", p.prev.hi + "%"),
                          p.positive + " of " + p.animals + " animals", true));
    if (p.agg && p.agg.v !== undefined) {
      m.figures.push(figure("Infected, gamma model", p.agg.v + "%", null, ci(p.prev.level, p.agg.lo + "%", p.agg.hi + "%"),
                            "mean EPG of infected " + p.agg.meanInf + ", shape " + p.agg.shape, true));
    }
    const rows = [];
    rows.push({ kind: "ci", label: "Positive in the sample", sub: "apparent prevalence",
                est: num(p.prev.v), lo: num(p.prev.lo), hi: num(p.prev.hi),
                estText: p.prev.v + "%", loText: p.prev.lo + "%", hiText: p.prev.hi + "%" });
    if (p.infectedLo !== null) {
      rows.push({ kind: "band", label: "Infected (any eggs)", sub: "without assumptions",
                  lo: num(p.infectedLo), open: true, loText: p.infectedLo + "%", openText: "no upper limit" });
    }
    if (p.agg && p.agg.v !== undefined) {
      rows.push({ kind: "ci", label: p.infectedLo !== null ? "" : "Infected", sub: "gamma model",
                  est: num(p.agg.v), lo: num(p.agg.lo), hi: num(p.agg.hi),
                  estText: p.agg.v + "%", loText: p.agg.lo + "%", hiText: p.agg.hi + "%" });
    }
    for (const t of p.thresholds) {
      rows.push({ kind: "band", label: "True EPG ≥ " + t.t, sub: "without assumptions",
                  lo: num(t.lower), hi: num(t.upper), loText: t.lower + "%", hiText: t.upper + "%" });
      const a = p.agg ? p.agg.above.find(function (z) { return z.t === t.t; }) : null;
      if (a) {
        rows.push({ kind: "ci", label: "", sub: "gamma model", est: num(a.v), lo: num(a.lo), hi: num(a.hi),
                    estText: a.v + "%", loText: a.lo + "%", hiText: a.hi + "%" });
      }
      if (t.extrapolated) m.notes.push({ text: "Threshold " + t.t + " EPG is above the tested range." });
    }
    const level = p.prev.level;
    const legend = [{ cls: "sw-band", text: "range without assumptions (" + level + ")" },
                    { cls: "sw-point", text: "estimate" }, { cls: "sw-ci", text: level + " CI" }];
    m.charts.push({
      title: "Share of animals",
      build: function (width) {
        return C.rows({ width: width, rows: rows, scale: "percent", axisLabel: "Share of animals",
                        title: "Share of animals positive, infected and at or above the EPG thresholds" });
      },
      caption: "Hatched ranges need no assumption about how EPG is spread among animals; points with bars come from the counts in the sample or the gamma aggregation model. Values as printed by the program.",
      legend: legend
    });
    return m;
  }

  // ------------------------------------------------------------ lod
  function lodLine(line) {
    const x = /^(\S+) EPG detected with probability (\S+)(.*)$/.exec(line || "");
    if (!x) return null;
    const rest = x[3];
    const out = { est: x[1], p: x[2], level: null, lo: null, hi: null, extrapolated: /\(extrapolated\)/.test(rest),
                  source: null, published: null };
    const c = /\((\d+(?:\.\d+)?)% CI (\S+) to (\S+)\)/.exec(rest);
    if (c) {
      out.level = c[1] + "%";
      out.lo = c[2];
      out.hi = c[3];
    }
    const pub = /published LOD (\S+) EPG/.exec(rest);
    if (pub) out.published = pub[1];
    const cm = /^ \((count model, .*)\)$/.exec(rest);
    if (cm) out.source = cm[1];
    else {
      const s = /\), ([^;]+)/.exec(rest);
      if (s) out.source = s[1];
    }
    return out;
  }

  function modelLod(d) {
    const first = lodLine(lines(d.stdout)[0]);
    if (!first) return null;
    const m = { figures: [], notes: [], charts: [] };
    const sub = [first.source, first.published ? "published LOD " + first.published + " EPG" : null]
      .filter(Boolean).join("; ");
    m.figures.push(figure("Detected with probability " + first.p, first.est, "EPG",
                          first.level ? ci(first.level, first.lo, first.hi) : null, sub || null));
    if (first.extrapolated) m.notes.push({ text: "Extrapolated beyond the levels of the spiked samples.", warn: true });
    const curve = (d.curve || []).map(function (c) {
      const q = lodLine(lines(c.stdout)[0]);
      return q ? { p: num(q.p), est: num(q.est), lo: num(q.lo), hi: num(q.hi), chosen: c.chosen,
                   label: c.chosen ? first.est + " EPG at " + first.p : null } : null;
    }).filter(Boolean);
    if (curve.length >= 2) {
      m.charts.push({
        title: "Detection curve",
        build: function (width) {
          return C.curve({ width: width, points: curve, axisLabel: "Eggs per gram (EPG), log scale",
                           title: "Detection curve: EPG detected at each probability, with confidence intervals" });
        },
        caption: "Each point is the output of the command above with another --probability; lines join the points. Bars: " +
                 (first.level || "") + " confidence intervals where the method gives them.",
        legend: [{ cls: "sw-point", text: "EPG detected at the probability" },
                 { cls: "sw-ci", text: (first.level ? first.level + " CI" : "CI") }]
      });
      m.curveRows = (d.curve || []).map(function (c) { return { argv: c.display, text: lines(c.stdout)[0] || "" }; });
    } else if (first.level) {
      const rows = [{ kind: "ci", label: "p = " + first.p, est: num(first.est), lo: num(first.lo), hi: num(first.hi),
                      estText: first.est, loText: first.lo, hiText: first.hi, emph: true }];
      m.charts.push({
        title: "Estimate and " + first.level + " confidence interval",
        build: function (width) {
          return C.rows({ width: width, rows: rows, axisLabel: "Eggs per gram (EPG)",
                          title: "Interval plot of the detection limit" });
        },
        caption: CI_CAPTION
      });
    }
    return m;
  }

  // ------------------------------------------------------------ plan and survey
  function modelPlan(d) {
    const x = /^(\d+) replicate count\(s\) for CV (\S+) at (\S+) EPG(?: \((.*)\))?$/.exec(lines(d.stdout)[0] || "");
    if (!x) return null;
    const n = Number(x[1]);
    const m = { figures: [], notes: [], charts: [] };
    m.figures.push(figure("Replicate counts needed", x[1], n === 1 ? "count" : "counts", null,
                          "for a CV of " + x[2] + " at " + x[3] + " EPG" + (x[4] ? "; " + x[4] : "")));
    m.charts.push({
      title: "One square per replicate count",
      build: function (width) {
        return C.units({ width: Math.min(width, 520), n: n, max: 400,
                         title: x[1] + " replicate counts" });
      },
      caption: n > 400 ? "The first 400 of " + x[1] + " are drawn." : null
    });
    return m;
  }

  function modelSurvey(d) {
    const L = lines(d.stdout);
    const x = /^(\d+) animals: a positive is found with probability (\S+) if at least (\S+)% of the herd has (\S+) EPG or more \(detection at \S+ EPG at least (\S+)\)$/.exec(L[0] || "");
    if (!x) return null;
    const n = Number(x[1]);
    const m = { figures: [], notes: [], charts: [] };
    m.figures.push(figure("Animals to examine", x[1], n === 1 ? "animal" : "animals", null,
                          "a positive is found with probability " + x[2] + " if at least " + x[3] +
                          "% of the herd has " + x[4] + " EPG or more"));
    m.figures.push(figure("Detection at " + x[4] + " EPG", x[5], null, null, "at least", true));
    for (const line of L.slice(1)) m.notes.push({ text: line.trim(), warn: /overestimated/.test(line) });
    m.charts.push({
      title: "One dot per animal to examine",
      build: function (width) {
        return C.units({ width: Math.min(width, 520), n: n, max: 400, round: true, title: x[1] + " animals" });
      },
      caption: n > 400 ? "The first 400 of " + x[1] + " are drawn." : null
    });
    return m;
  }

  // ------------------------------------------------------------ profile and calibrate
  function describeLine(line) {
    const x = /^(.*): factor (\S+), recovery (\S+)(?: \(95% range (\S+) to (\S+)\))?, dispersion k (none \(Poisson\)|\S+)(?: \(95% range (\S+) to (\S+)\))?$/.exec(line || "");
    if (!x) return null;
    return { name: x[1], factor: x[2], recovery: x[3], rlo: x[4] || null, rhi: x[5] || null,
             k: x[6], klo: x[7] || null, khi: x[8] || null };
  }

  function lodRows(l50, l95) {
    return [
      { kind: "ci", label: "LOD50", est: num(l50[0]), lo: num(l50[1]), hi: num(l50[2]),
        estText: l50[0], loText: l50[1], hiText: l50[2] },
      { kind: "ci", label: "LOD95", est: num(l95[0]), lo: num(l95[1]), hi: num(l95[2]),
        estText: l95[0], loText: l95[1], hiText: l95[2] }
    ];
  }

  function profileFigures(m, dsc) {
    m.figures.push(figure("Recovery", dsc.recovery, null, dsc.rlo ? ci("95% range", dsc.rlo, dsc.rhi) : null,
                          dsc.name + "; factor " + dsc.factor));
    m.figures.push(figure("Dispersion k", dsc.k, null, dsc.klo ? ci("95% range", dsc.klo, dsc.khi) : null,
                          "between samples (negative binomial)", true));
  }

  function modelProfile(d) {
    const L = lines(d.stdout);
    const dsc = describeLine(L[0]);
    if (!dsc) return null;
    const m = { figures: [], notes: [], charts: [] };
    profileFigures(m, dsc);
    for (const line of L.slice(1)) {
      const x = /^LOD50 (\S+) EPG \((\S+) to (\S+)\), LOD95 (\S+) EPG \((\S+) to (\S+)\)$/.exec(line);
      if (x) {
        const rows = lodRows([x[1], x[2], x[3]], [x[4], x[5], x[6]]);
        m.charts.push({
          title: "Detection limits",
          build: function (width) {
            return C.rows({ width: width, rows: rows, axisLabel: "Eggs per gram (EPG)",
                            title: "Detection limits LOD50 and LOD95 with their intervals" });
          },
          caption: CI_CAPTION
        });
      } else {
        m.notes.push({ text: line.trim() });
      }
    }
    return m;
  }

  function reportTables(md) {
    const est = {};
    const levels = [];
    const checks = [];
    let section = "";
    for (const line of lines(md)) {
      let x;
      if ((x = /^## (.*)$/.exec(line))) {
        section = x[1];
      } else if (section === "Estimates" && (x = /^\| (.+?) \| (\S+) \| (\S+) to (\S+?)(?: \((.*)\))? \|$/.exec(line))) {
        est[x[1]] = { v: x[2], lo: x[3], hi: x[4], how: x[5] || null };
      } else if (section === "Levels" && (x = /^\| (\S+) \| (\d+) \| (\S+) \| (\S+) \| (\S+)% \| (\S+) \| (\S+)% \|$/.exec(line))) {
        levels.push({ level: x[1], samples: x[2], mean: x[3], positive: x[5], predicted: x[7] });
      } else if (section === "Checks" && /^- /.test(line)) {
        checks.push(line.slice(2));
      }
    }
    return { est: est, levels: levels, checks: checks };
  }

  function modelCalibrate(d) {
    const L = lines(d.stdout);
    const dscLine = L.find(function (l) { return describeLine(l) !== null; });
    const dsc = describeLine(dscLine);
    if (!dsc) return null;
    const report = (d.files && d.files["report.md"]) || d.stdout;
    const t = reportTables(report);
    const m = { figures: [], notes: [], charts: [] };
    profileFigures(m, dsc);
    const cf = t.est["Corrected factor (factor / recovery)"];
    if (cf) m.figures.push(figure("Corrected factor", cf.v, null, ci("95% interval", cf.lo, cf.hi), "factor / recovery", true));
    for (const c of t.checks) m.notes.push({ text: c });
    if (t.levels.length) {
      const pts = t.levels.map(function (q) {
        return { label: q.level, observed: num(q.positive), predicted: num(q.predicted) };
      });
      m.charts.push({
        title: "Positive samples by spiking level",
        build: function (width) {
          return C.levels({ width: width, points: pts, axisLabel: "Spiking level (eggs per gram)",
                            title: "Share of positive samples at each spiking level, observed and predicted" });
        },
        caption: "From the Levels table of the calibration report.",
        legend: [{ cls: "sw-obs", text: "observed share positive" },
                 { cls: "sw-line", text: "predicted by the count model" }]
      });
    }
    const l50 = t.est["LOD50 (eggs/g)"];
    const l95 = t.est["LOD95 (eggs/g)"];
    if (l50 && l95) {
      const rows = lodRows([l50.v, l50.lo, l50.hi], [l95.v, l95.lo, l95.hi]);
      m.charts.push({
        title: "Detection limits",
        build: function (width) {
          return C.rows({ width: width, rows: rows, axisLabel: "Eggs per gram (EPG)",
                          title: "Detection limits LOD50 and LOD95 with their 95% intervals" });
        },
        caption: "From the Estimates table of the calibration report: estimate and 95% interval."
      });
    }
    return m;
  }

  // ------------------------------------------------------------ batch
  function parseCsv(text) {
    const rows = [];
    let row = [];
    let field = "";
    let quoted = false;
    for (let i = 0; i < text.length; i++) {
      const ch = text.charAt(i);
      if (quoted) {
        if (ch === '"') {
          if (text.charAt(i + 1) === '"') { field += '"'; i++; } else quoted = false;
        } else field += ch;
      } else if (ch === '"') {
        quoted = true;
      } else if (ch === ",") {
        row.push(field); field = "";
      } else if (ch === "\n" || ch === "\r") {
        if (ch === "\r" && text.charAt(i + 1) === "\n") i++;
        row.push(field); field = "";
        rows.push(row); row = [];
      } else field += ch;
    }
    if (field !== "" || row.length) { row.push(field); rows.push(row); }
    return rows.filter(function (r) { return !(r.length === 1 && r[0] === ""); });
  }

  function modelBatch(d) {
    const rows = parseCsv(d.stdout);
    if (rows.length < 2) return null;
    const head = rows[0];
    const col = function (name) { return head.indexOf(name); };
    const iId = col("sample_id");
    const iN = col("epg_nominal");
    const iNl = col("epg_nominal_ci_low");
    const iNh = col("epg_nominal_ci_high");
    const iC = col("epg_corrected");
    const iCl = col("epg_corrected_ci_low");
    const iCh = col("epg_corrected_ci_high");
    const iConf = col("conf");
    if (iN < 0 || iNl < 0 || iNh < 0) return null;
    const data = rows.slice(1);
    const m = { figures: [], notes: [], charts: [] };
    const level = iConf >= 0 ? confText(num(data[0][iConf])) : "95%";
    m.figures.push(figure("Samples", String(data.length), data.length === 1 ? "sample" : "samples", null,
                          "one row each in the results below"));
    const LIMIT = 40;
    const chartRows = [];
    for (const r of data.slice(0, LIMIT)) {
      const id = iId >= 0 ? r[iId] : "";
      const n = num(r[iN]);
      if (Number.isFinite(n)) {
        // Same formats as the epg command: EPG :g, nominal interval one decimal.
        chartRows.push({ kind: "ci", label: id, sub: iC >= 0 && r[iC] !== "" ? "nominal" : null,
                         est: n, lo: num(r[iNl]), hi: num(r[iNh]), estText: fmtG(n),
                         loText: fmtF(num(r[iNl]), 1), hiText: fmtF(num(r[iNh]), 1) });
      }
      if (iC >= 0 && r[iC] !== "" && Number.isFinite(num(r[iC]))) {
        chartRows.push({ kind: "ci", label: "", sub: "corrected", emph: true, est: num(r[iC]),
                         lo: num(r[iCl]), hi: num(r[iCh]), estText: fmtF(num(r[iC]), 0),
                         loText: fmtF(num(r[iCl]), 0), hiText: fmtF(num(r[iCh]), 0) });
      }
    }
    m.charts.push({
      title: "EPG of each sample with its " + level + " confidence interval",
      build: function (width) {
        return C.rows({ width: width, rows: chartRows, axisLabel: "Eggs per gram (EPG)",
                        title: "Interval plot of the EPG of each sample" });
      },
      caption: "Values from the CSV printed by the program" +
               (data.length > LIMIT ? "; the first " + LIMIT + " samples are drawn." : "."),
      legend: [{ cls: "sw-point", text: "estimate" }, { cls: "sw-ci", text: level + " CI" }]
    });
    return m;
  }

  // ------------------------------------------------------------ sequential
  function modelSequential(d) {
    const L = lines(d.stdout);
    if (!L.length) return null;
    const mode = d.mode;
    const m = { figures: [], notes: [], charts: [] };
    const proto = L[0].replace(/^sequential protocol: /, "");
    let x;
    if (mode === "record") {
      const rec = /^Record: (.*); stored count x factor (\S+) EPG$/.exec(L[1] || "");
      const e = /^EPG (\S+) \((\d+)% CI (\S+) to (\S+)\)$/.exec(L[2] || "");
      if (!rec || !e) return null;
      m.figures.push(figure("EPG", e[1], "EPG", ci(e[2] + "%", e[3], e[4]), "record: " + rec[1]));
      m.figures.push(figure("Stored count × factor", rec[2], "EPG", null, "the value a plain count would give", true));
      for (const line of L.slice(3)) m.notes.push({ text: line.trim() });
      const rows = [{ kind: "ci", label: "EPG", sub: "sequential protocol", emph: true, est: num(e[1]),
                      lo: num(e[3]), hi: num(e[4]), estText: e[1], loText: e[3], hiText: e[4] }];
      const markers = [{ x: num(rec[2]), label: "count × factor " + rec[2] }];
      m.charts.push({
        title: "Estimate and " + e[2] + "% confidence interval",
        build: function (width) {
          return C.rows({ width: width, rows: rows, markers: markers, axisLabel: "Eggs per gram (EPG)",
                          title: "Interval plot of the EPG from the sequential record" });
        },
        caption: CI_CAPTION + " Dashed line: the stored count × factor.",
        legend: [{ cls: "sw-point", text: "estimate" }, { cls: "sw-ci", text: e[2] + "% CI" },
                 { cls: "sw-m1", text: "stored count × factor " + rec[2] + " EPG" }]
      });
    } else if (mode === "lod") {
      const v = {};
      for (const line of L.slice(1)) {
        if ((x = /^(LOD50|LOD95) (\S+) EPG \((\S+) to (\S+)\)$/.exec(line))) v[x[1]] = [x[2], x[3], x[4]];
      }
      if (!v.LOD50 || !v.LOD95) return null;
      const lvl = d.conf ? confText(d.conf) : "95%";
      m.figures.push(figure("LOD50", v.LOD50[0], "EPG", ci(lvl + " CI", v.LOD50[1], v.LOD50[2]), "detected with probability 0.5"));
      m.figures.push(figure("LOD95", v.LOD95[0], "EPG", ci(lvl + " CI", v.LOD95[1], v.LOD95[2]), "detected with probability 0.95"));
      const rows = lodRows(v.LOD50, v.LOD95);
      m.charts.push({
        title: "Detection limits of the protocol",
        build: function (width) {
          return C.rows({ width: width, rows: rows, axisLabel: "Eggs per gram (EPG)",
                          title: "Detection limits of the sequential protocol" });
        },
        caption: CI_CAPTION
      });
    } else if (mode === "detection") {
      const rows = [];
      for (const line of L.slice(1)) {
        if ((x = /^(\S+) EPG: detected (\S+); stops at stage 1 (\S+), stage 2 (\S+), stage 3 (\S+), negative (\S+)$/.exec(line))) {
          rows.push({ epg: x[1], detected: x[2], s: [x[3], x[4], x[5], x[6]] });
        }
      }
      if (!rows.length) return null;
      m.figures.push(figure("Detected at " + rows[0].epg + " EPG", rows[0].detected, null, null,
                            "probability that the protocol finds at least one egg"));
      m.charts.push({
        title: "Where the reading stops",
        build: function (width) {
          return C.stacked({ width: width, title: "Probability of stopping at each stage",
            rows: rows.map(function (r) {
              return { label: r.epg + " EPG", parts: [
                { value: num(r.s[0]), text: r.s[0], cls: "c-s1" },
                { value: num(r.s[1]), text: r.s[1], cls: "c-s2" },
                { value: num(r.s[2]), text: r.s[2], cls: "c-s3" },
                { value: num(r.s[3]), text: r.s[3], cls: "c-neg" }] };
            }) });
        },
        caption: "Probabilities as printed by the library function stage_probabilities.",
        legend: [{ cls: "sw-s1", text: "stage 1 (grids)" }, { cls: "sw-s2", text: "stage 2 (whole chamber)" },
                 { cls: "sw-s3", text: "stage 3 (slide)" }, { cls: "sw-neg", text: "negative" }]
      });
    } else if (mode === "check") {
      const head = /^Stored value (\S+): flags (.*)$/.exec(L[1] || "");
      if (!head) return null;
      const cands = [];
      for (const line of L.slice(2)) {
        if ((x = /^ {2}stage (\d) \((\S+)\), (\d+) egg\(s\): weight (\S+), EPG (\S+)$/.exec(line))) {
          cands.push({ stage: x[1], label: x[2], count: x[3], weight: x[4], epg: x[5] });
        } else {
          m.notes.push({ text: line.trim() });
        }
      }
      const best = cands.slice().sort(function (a, b) { return num(b.weight) - num(a.weight); })[0];
      m.figures.push(figure("Flags", head[2], null, null, "stored value " + head[1]));
      if (best) {
        m.figures.push(figure("Most likely record", best.epg, "EPG", null,
                              "stage " + best.stage + " (" + best.label + "), " + best.count + " egg(s), weight " + best.weight, true));
      }
      if (cands.length) {
        m.charts.push({
          title: "Possible records behind the stored value",
          build: function (width) {
            return C.bars({ width: width, title: "Weights of the possible records",
              rows: cands.map(function (c) {
                return { label: "stage " + c.stage + " (" + c.label + "), " + c.count + " egg(s): EPG " + c.epg,
                         value: num(c.weight), text: c.weight };
              }) });
          },
          caption: "Weights as printed by the library function check_record."
        });
      }
    } else {
      return null;
    }
    m.notes.unshift({ text: "Protocol: " + proto });
    return m;
  }

  const MODELS = {
    epg: modelEpg, herd: modelHerd, lod: modelLod, plan: modelPlan, survey: modelSurvey,
    profile: modelProfile, calibrate: modelCalibrate, batch: modelBatch, sequential: modelSequential
  };

  function model(tool, data) {
    const f = MODELS[tool];
    if (!f || !data || !data.stdout) return null;
    try {
      return f(data);
    } catch (e) {
      return null;
    }
  }

  // ------------------------------------------------------------ rendering
  const SPECIES_RE = /(Toxocara canis|Ascaris suum|Trichuris|Toxocara|Ascaris)/;

  /* Text with the binomial names of the parasites in italics (page text only, never the
     program output). */
  function speciesText(text) {
    return String(text).split(SPECIES_RE).filter(function (s) { return s !== ""; }).map(function (s) {
      return SPECIES_RE.test(s) && s.match(SPECIES_RE)[0] === s ? h("i", { text: s }) : s;
    });
  }

  function figureEl(f) {
    const parts = [h("p", { className: "fig-label", text: f.label })];
    parts.push(h("p", { className: "fig-value" }, [f.value, f.unit ? h("span", { className: "fig-unit", text: f.unit }) : null]));
    if (f.ci) {
      parts.push(h("p", { className: "fig-ci" }, [h("span", { className: "ci-level", text: f.ci.level.indexOf(" ") === -1 ? f.ci.level + " CI" : f.ci.level }),
                                               f.ci.lo + " to " + f.ci.hi]));
    }
    if (f.sub) parts.push(h("p", { className: "fig-sub", text: f.sub }));
    return h("div", { className: "figure" + (f.secondary ? " secondary" : "") }, parts);
  }

  function chartEl(c, width) {
    const holder = h("div", { className: "chart-svg" });
    holder.appendChild(c.build(width));
    const fig = h("figure", { className: "chart" }, [h("p", { className: "chart-title", text: c.title }), holder]);
    if (c.legend && c.legend.length) {
      fig.appendChild(h("ul", { className: "legend", "aria-hidden": "true" }, c.legend.map(function (l) {
        return h("li", null, [h("span", { className: "sw " + l.cls }), l.text]);
      })));
    }
    if (c.caption) fig.appendChild(h("figcaption", { text: c.caption }));
    return fig;
  }

  /* Fill `box` (the result card) from `m`; `width` is the width available for charts. */
  function renderCard(box, m, width) {
    box.textContent = "";
    if (m.context) box.appendChild(h("p", { className: "card-context" }, speciesText(m.context)));
    box.appendChild(h("div", { className: "figures" }, m.figures.map(figureEl)));
    if (m.notes && m.notes.length) {
      box.appendChild(h("ul", { className: "card-notes" }, m.notes.map(function (n) {
        return h("li", { className: n.warn ? "warn" : null, text: n.text });
      })));
    }
    const charts = h("div", { className: "charts" });
    for (const c of m.charts || []) charts.appendChild(chartEl(c, width));
    box.appendChild(charts);
  }

  function redrawCharts(box, m, width) {
    const holders = box.querySelectorAll(".chart-svg");
    (m.charts || []).forEach(function (c, i) {
      if (!holders[i]) return;
      holders[i].textContent = "";
      holders[i].appendChild(c.build(width));
    });
  }

  // ------------------------------------------------------------ printable report
  const BRAND_SVG = '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 24 24" aria-hidden="true"><rect x="1.5" y="1.5" width="21" height="21" rx="4.5" fill="#0b5d5b"/><path d="M8.5 4.5v15M15.5 4.5v15" stroke="#d9eae6" stroke-width="1.2"/><ellipse cx="12" cy="12.5" rx="2.6" ry="1.8" fill="#f3e3c4" stroke="#a9670f" stroke-width="0.9"/></svg>';

  function svgFromString(markup) {
    const doc = new DOMParser().parseFromString(markup, "image/svg+xml");
    return document.importNode(doc.documentElement, true);
  }

  function pad(n) { return String(n).padStart(2, "0"); }

  function stamp(date) {
    const off = -date.getTimezoneOffset();
    const sign = off >= 0 ? "+" : "-";
    return date.getFullYear() + "-" + pad(date.getMonth() + 1) + "-" + pad(date.getDate()) + " " +
           pad(date.getHours()) + ":" + pad(date.getMinutes()) + " (UTC" + sign +
           pad(Math.floor(Math.abs(off) / 60)) + ":" + pad(Math.abs(off) % 60) + ")";
  }

  function kvTable(rows) {
    return h("table", null, [h("tbody", null, rows.map(function (r) {
      return h("tr", null, [h("th", { scope: "row", text: r[0] }), h("td", null, speciesText(r[1]))]);
    }))]);
  }

  /* info: {toolName, command, commandLabel, inputs: [[label, value]], model, stdout, warnings,
            engine: {version, python, pyodide, fallback}, doi, pageUrl} */
  function renderSheet(sheet, info) {
    sheet.textContent = "";
    const now = new Date();
    const head = h("div", { className: "sheet-head" }, [
      h("div", null, [
        h("p", { className: "sheet-brand" }, [svgFromString(BRAND_SVG), "mcmaster-epg"]),
        h("h2", { id: "report-title", text: "Calculation record: " + info.toolName })
      ]),
      h("p", { className: "sheet-date" }, ["Calculated ", h("br"), stamp(info.when || now)])
    ]);
    sheet.appendChild(head);

    const fields = h("div", { className: "sheet-fields" });
    [["report-sample", "Sample or herd", ""], ["report-analyst", "Analyst", ""],
     ["report-lab", "Laboratory", ""], ["report-notes", "Notes", "wide"]].forEach(function (f) {
      fields.appendChild(h("div", { className: f[2] || null }, [
        h("label", { for: f[0], text: f[1] }),
        h("input", { type: "text", id: f[0], autocomplete: "off" })
      ]));
    });
    sheet.appendChild(fields);

    sheet.appendChild(h("h3", { text: "Inputs" }));
    sheet.appendChild(kvTable(info.inputs.length ? info.inputs : [["(none)", ""]]));
    sheet.appendChild(h("h3", { text: info.commandLabel }));
    sheet.appendChild(h("pre", { text: info.command }));

    sheet.appendChild(h("h3", { text: "Result" }));
    if (info.model) {
      const box = h("div", { className: "sheet-card" });
      renderCard(box, info.model, 640);
      sheet.appendChild(box);
    }
    sheet.appendChild(h("h3", { text: "Program output" }));
    sheet.appendChild(h("pre", { text: info.stdout }));
    if (info.curve && info.curve.length) {
      sheet.appendChild(h("h3", { text: "Commands behind the detection curve" }));
      sheet.appendChild(h("table", null, [
        h("thead", null, [h("tr", null, ["Probability", "Program output", "Command"].map(function (c) {
          return h("th", { scope: "col", text: c });
        }))]),
        h("tbody", null, info.curve.map(function (row) {
          return h("tr", null, row.map(function (c) { return h("td", { text: c }); }));
        }))
      ]));
    }
    if (info.warnings) {
      sheet.appendChild(h("h3", { text: "Messages from the package" }));
      sheet.appendChild(h("pre", { text: info.warnings }));
    }

    const e = info.engine || {};
    sheet.appendChild(h("h3", { text: "Software" }));
    sheet.appendChild(kvTable([
      ["mcmaster-epg", (e.version || "unknown") + (e.fallback ? " (PyPI release)" : " (built from the repository)")],
      ["Pyodide", e.pyodide || "unknown"],
      ["Python", e.python || "unknown"],
      ["Computed", "in the browser on this device; no data was sent to a server"]
    ]));

    sheet.appendChild(h("div", { className: "sheet-foot" }, [
      h("p", null, ["Cite: Kochanowski M, Dąbrowska J. mcmaster-epg, version " + (e.version || "") +
                    ". Zenodo; 2026. https://doi.org/" + info.doi + " (concept DOI, resolves to the latest version)."]),
      h("p", { text: "Page: " + info.pageUrl }),
      h("p", { text: "Research and teaching tool; results are only as good as the method profile and the counts." })
    ]));
  }

  window.MCMASTER_RESULTS = {
    fmt: { fixed: pyFixed, g: pyG, pct: pyPct },
    speciesText: speciesText,
    model: model,
    renderCard: renderCard,
    redrawCharts: redrawCharts,
    renderSheet: renderSheet
  };
})();
