"use strict";

const threshold = document.getElementById("threshold");
const method = document.getElementById("method-select");
const budget = document.getElementById("budget-select");
const readout = document.getElementById("readout");
const out = document.getElementById("output-record");
const chart = document.getElementById("chart");
const boundChart = document.getElementById("bound-chart");
const rows = typeof DEMO_ROWS === "undefined" ? [] : DEMO_ROWS;
const endpointDigits = 12;

document.getElementById("own-test").addEventListener("submit", (event) => {
  event.preventDefault();
  const form = new FormData(event.currentTarget);
  const result = document.getElementById("own-result");
  delete result.dataset.value;
  try {
    const statistic = form.get("statistic").trim();
    const grouped = /^[+\-]?[1-9]\d{0,2}(,\d{3})+(\.\d*)?([eE][+\-]?\d+)?$/;
    const q = inputNumber(grouped.test(statistic) ? statistic.replaceAll(",", "") : statistic);
    const weights = form.get("weights").split(",").map(inputNumber);
    const df = form.get("df").split(",").map(inputNumber);
    const minNormal = 2 ** -1022;
    if (!Number.isFinite(q) || q < 0 || (q > 0 && q < minNormal)) {
      throw new Error("Enter a finite nonnegative statistic. Use a dot for the decimal point.");
    }
    if (weights.length > 2 || weights.some((w) => !Number.isFinite(w) || w < minNormal)) {
      throw new Error("Enter one or two positive weights, separated by a comma.");
    }
    if (df.length !== weights.length || df.some((v) => !Number.isInteger(v) || v < 1 || v > 200)) {
      throw new Error("Enter one whole number from 1 to 200 per weight.");
    }
    const smaller = Math.min(...weights);
    const larger = Math.max(...weights);
    if (smaller !== larger && df.some((v) => v !== 2)) {
      throw new Error("For two different weights, enter 2, 2 for degrees of freedom.");
    }
    const scaled = halfScaled(q, smaller);
    if (q > 0 && (scaled < minNormal || scaled >= 2 ** 26)) {
      throw new Error("The statistic relative to the weights is outside the numerical range. Check their scale or use R.");
    }
    const logP = smaller === larger ? chiSquareLogTail(scaled, df.reduce((a, b) => a + b)) :
      closedFormLogTail(q, [smaller, larger]);
    if (!Number.isFinite(logP)) {
      throw new Error("The calculation did not converge. Use R to check this input.");
    }
    const p = logP >= -30 ? String(Number(Math.exp(logP).toPrecision(6))) : probabilityText(logP);
    result.dataset.value = String(logP);
    result.textContent = "Upper-tail p-value " + p + ". Natural log " + Number(logP.toPrecision(10)) + ".";
  } catch (error) {
    result.textContent = error.message;
  }
});

if (rows.length > 0) {
  document.getElementById("demo-version").textContent = " · version " + DEMO_VERSION;
  const thresholds = [...new Set(rows.map((row) => row.q))].sort((a, b) => a - b);
  const start = thresholds.indexOf(600);
  threshold.max = String(thresholds.length - 1);
  threshold.value = String(start);
  const spotlight = rows.filter((row) => row.q === 600 && row.method === "joint");
  const full = spotlight.find((row) => row.tolerance_met);
  document.getElementById("intro-reference").textContent = probabilityText(full.log_reference);
  if (Number.isFinite(full.farebrother_log)) {
    document.getElementById("intro-baseline").textContent =
      ". Farebrother returned " + probabilityText(full.farebrother_log) +
      " with an absolute tolerance of 1e-12";
  }
  const comparisons = [
    ["native gx2", full.default_ray_log], ["BACH", full.bach_log]
  ].filter(([, estimate]) => Number.isFinite(estimate)).map(([name, estimate]) =>
    name + " " + scientificText(Math.abs(Math.expm1(estimate - full.log_reference))).replace("e-", "e−"));
  const capped = spotlight.find((row) => !row.tolerance_met);
  const accuracy = "The joint stopping rule reaches a relative truncation bound of " +
    probabilityText(full.log_relative_bound) + " after " + full.terms + " terms." +
    (capped ? " Stopped at " + capped.terms + " terms, the bound is " +
      (capped.log_relative_bound >= 0 ? Math.exp(capped.log_relative_bound).toPrecision(3)
        : probabilityText(capped.log_relative_bound)) +
      " and the record is marked as term-limited." : "");
  document.getElementById("intro-accuracy").textContent = comparisons.length
    ? accuracy + " Relative errors against the closed form were " + comparisons.join(" and ") + "."
    : accuracy;
  document.getElementById("spotlight-records").replaceChildren(
    ...spotlight.map((row) => spotlightRow(row))
  );
  for (const input of [threshold, method, budget]) {
    input.disabled = false;
    input.addEventListener("input", update);
  }
  update();
  let width = chart.clientWidth;
  new ResizeObserver(() => {
    if (width !== chart.clientWidth) {
      width = chart.clientWidth;
      update();
    }
  }).observe(chart);

  function update() {
    const wanted = thresholds[Number(threshold.value)];
    const series = rows.filter((row) =>
      row.method === method.value && row.max_terms === Number(budget.value));
    const record = series.find((row) => row.q === wanted);
    // The axis covers every rule and budget at this threshold, so the target
    // line stays in place when the rule or the budget changes.
    const choices = rows.filter((row) => row.q === wanted);
    document.getElementById("threshold-output").textContent = String(wanted);
    threshold.setAttribute("aria-valuetext", String(wanted));
    const message = record.tolerance_met ? "meeting" : "missing";
    const suffix = record.terms === 1 ? "included term" : "included terms";
    const lower = endpointText(record.log_lower, false);
    const upper = endpointText(record.log_upper, true);
    const width = record.log_upper - record.log_lower;
    const widthText = width === 0 ? "The binary endpoints coincide." :
      "Returned log width " + scientificText(width) + ".";
    readout.textContent = "At q = " + wanted + ", QuadTail uses " + record.terms + " " +
      suffix + ", " + message + " the " + scientificText(record.rel_tol) +
      " truncation target. Natural-log endpoints [" + lower + ", " + upper + "]. " + widthText;
    out.replaceChildren(
      resultRow("Log lower endpoint", lower, "log_lower", record.log_lower),
      resultRow("Log upper endpoint", upper, "log_upper", record.log_upper),
      resultRow("Returned log width", scientificText(width), "log_width", width),
      resultRow("Log omitted-tail bound", logText(record.log_remainder_bound),
        "log_remainder_bound", record.log_remainder_bound),
      resultRow("Log relative truncation bound", logText(record.log_relative_bound),
        "log_relative_bound", record.log_relative_bound),
      resultRow("Log analytic reference", logText(record.log_reference), "log_reference",
        record.log_reference),
      resultRow("Log Farebrother estimate", logText(record.farebrother_log), "farebrother_log",
        record.farebrother_log),
      resultRow("Log gx2 sampled ray estimate", logText(record.sampled_ray_log),
        "sampled_ray_log", record.sampled_ray_log),
      resultRow("Log gx2 default ray estimate", logText(record.default_ray_log),
        "default_ray_log", record.default_ray_log),
      resultRow("Log BACH estimate", logText(record.bach_log), "bach_log", record.bach_log),
      resultRow("Included mixture terms", record.terms, "terms", record.terms),
      resultRow("Tolerance met", record.tolerance_met ? "Yes" : "No", "tolerance_met",
        record.tolerance_met),
      resultRow("Package status", record.status, "status", record.status)
    );
    document.getElementById("r-call").textContent =
      "quadTail::quad_tail(" + wanted + ", c(" + DEMO_WEIGHTS.join(", ") + "), df = c(2, 2),\n" +
      '                    rel_tol = 1e-8, max_terms = ' + record.max_terms +
      'L, method = "' + record.method + '")';
    draw(series, record);
    drawBound(choices, record);
  }
} else {
  readout.textContent = "Package records are unavailable. Rebuild the presentation data to enable the controls.";
}

function scientificText(value) {
  return Number(value).toExponential(2).replace(/\.00e/, "e");
}

function probabilityText(naturalLog) {
  const log10 = naturalLog / Math.LN10;
  const power = Math.floor(log10);
  const mantissa = 10 ** (log10 - power);
  return mantissa.toFixed(3).replace(/\.?0+$/, "") + " × 10" + superscript(power);
}

function superscript(number) {
  const digits = { "-": "⁻", 0: "⁰", 1: "¹", 2: "²", 3: "³", 4: "⁴",
    5: "⁵", 6: "⁶", 7: "⁷", 8: "⁸", 9: "⁹" };
  return [...String(number)].map((digit) => digits[digit]).join("");
}

function logText(value, digits = 12) {
  if (value === "-Inf") return "−∞";
  if (value === "Inf") return "∞";
  if (!Number.isFinite(value)) return "Unavailable";
  return value.toFixed(digits);
}

function endpointText(value, upward) {
  if (!Number.isFinite(value)) return logText(value);
  const view = new DataView(new ArrayBuffer(8));
  view.setFloat64(0, Math.abs(value));
  const bits = view.getBigUint64(0);
  const exponent = Number((bits >> 52n) & 0x7ffn);
  const fraction = bits & ((1n << 52n) - 1n);
  const significand = exponent === 0 ? fraction : (1n << 52n) + fraction;
  const shift = exponent === 0 ? -1074 : exponent - 1075;
  const scaled = significand * 10n ** BigInt(endpointDigits);
  // Exact binary64 scaling and division avoid an extra binary rounding before
  // choosing the outward decimal grid point.
  let units = shift < 0 ? scaled >> BigInt(-shift) : scaled << BigInt(shift);
  const negative = value < 0;
  if (shift < 0 && scaled !== (units << BigInt(-shift)) && upward !== negative) {
    units += 1n;
  }
  const digits = units.toString().padStart(endpointDigits + 1, "0");
  const sign = negative && units > 0n ? "-" : "";
  return sign + digits.slice(0, -endpointDigits) + "." + digits.slice(-endpointDigits);
}

function tableRow(cells, header = false) {
  const tr = document.createElement("tr");
  for (const [i, cell] of cells.entries()) {
    const td = document.createElement(header && i === 0 ? "th" : "td");
    if (td.tagName === "TH") td.scope = "row";
    td.textContent = cell;
    tr.append(td);
  }
  return tr;
}

function resultRow(label, value, field, raw) {
  const tr = tableRow([label, value], true);
  tr.lastElementChild.dataset.field = field;
  tr.lastElementChild.dataset.value = String(raw);
  tr.lastElementChild.title = String(raw);
  return tr;
}

function spotlightRow(row) {
  const trial = row.tolerance_met ? "Met" : "Unmet";
  const tr = tableRow([row.max_terms, "", trial + " (" + row.terms + " terms)"], true);
  const interval = tr.children[1];
  for (const endpoint of ["[" + endpointText(row.log_lower, false) + ",",
    endpointText(row.log_upper, true) + "]"]) {
    const cell = document.createElement("span");
    cell.className = "interval-endpoint";
    cell.textContent = endpoint;
    interval.append(cell, " ");
  }
  return tr;
}

function inputNumber(field) {
  const text = field.trim();
  if (!/^[+\-]?(\d+(\.\d*)?|\.\d+)([eE][+\-]?\d+)?$/.test(text)) return NaN;
  const value = Number(text);
  return value === 0 && /[1-9]/.test(text.split(/[eE]/)[0]) ? NaN : value;
}

function halfScaled(q, weight) {
  return weight <= Number.MAX_VALUE / 2 ? q / (2 * weight) : (q / weight) / 2;
}

function closedFormLogTail(q, weights = DEMO_WEIGHTS) {
  const [a, b] = weights;
  const x = halfScaled(q, b);
  const gap = halfScaled(q, a) * ((b - a) / b);
  const added = gap === 0 ? x : x * (-Math.expm1(-gap) / gap);
  if (x < 1e-4) {
    // Recover the leading terms after cancellation when the tail is near one.
    const difference = gap < 1e-4 ? x * gap * (-0.5 + gap * (1 / 6 - gap / 24)) : added - x;
    const rest = added ** 2 * (-0.5 + added * (1 / 3 - added / 4));
    return difference + rest;
  }
  return Math.log1p(added) - x;
}

function chiSquareLogTail(x, df) {
  if (x === 0 || df === 2) return -x;
  const shape = df / 2;
  const first = df % 2 === 0 ? 1 : 0.5;
  let logGamma = first === 1 ? 0 : 0.5 * Math.log(Math.PI);
  for (let s = first; s < shape; s++) logGamma += Math.log(s);
  const logScale = shape * Math.log(x) - x - logGamma;
  const tolerance = 2 * Number.EPSILON;
  // See the series and continued fraction for normalized incomplete gamma
  // functions in https://dlmf.nist.gov/8.25.
  if (x < shape + 1) {
    let term = 1 / shape;
    let sum = term;
    for (let n = 1; n <= 1000; n++) {
      term *= x / (shape + n);
      sum += term;
      if (term <= tolerance * sum) return Math.log1p(-Math.exp(logScale + Math.log(sum)));
    }
  } else {
    let b = x + 1 - shape;
    let d = 1 / b;
    let c = 1e300;
    let reciprocal = d;
    for (let n = 1; n <= 1000; n++) {
      const a = n * (shape - n);
      b += 2;
      d = 1 / (b + a * d);
      c = b + a / c;
      const change = c * d;
      reciprocal *= change;
      if (Math.abs(change - 1) <= tolerance) return logScale + Math.log(reciprocal);
    }
  }
  return NaN;
}

function drawBound(choices, selected) {
  const observed = selected.log_relative_bound / Math.LN10;
  const target = Math.log10(selected.rel_tol);
  const values = choices.map((row) => row.log_relative_bound / Math.LN10);
  const lower = Math.floor(Math.min(target, ...values)) - 1;
  const upper = Math.ceil(Math.max(target, ...values)) + 1;
  const width = boundChart.clientWidth;
  const left = 30;
  const right = width - 30;
  const x = (value) => left + (value - lower) / (upper - lower) * (right - left);
  boundChart.setAttribute("viewBox", "0 0 " + width + " 42");
  set("bound-track", { x1: left, x2: right });
  set("bound-target", { x1: x(target), x2: x(target) });
  set("bound-dot", { cx: x(observed) });
  const lowLabel = set("bound-scale-low", { x: left });
  const highLabel = set("bound-scale-high", { x: right });
  const targetLabel = document.getElementById("bound-scale-target");
  lowLabel.textContent = "10" + superscript(lower);
  highLabel.textContent = "10" + superscript(upper);
  targetLabel.textContent = "Target " + scientificText(selected.rel_tol);
  const labelGap = 8;
  const lowBox = lowLabel.getBBox();
  const targetHalfWidth = targetLabel.getBBox().width / 2;
  const minLabelX = lowBox.x + lowBox.width + labelGap + targetHalfWidth;
  const maxLabelX = highLabel.getBBox().x - labelGap - targetHalfWidth;
  set("bound-scale-target", { x: Math.max(minLabelX, Math.min(maxLabelX, x(target))) });
  document.getElementById("bound-readout").textContent =
    "Relative truncation bound " + probabilityText(selected.log_relative_bound);

  function set(id, attributes) {
    const element = document.getElementById(id);
    for (const [key, value] of Object.entries(attributes)) element.setAttribute(key, value);
    return element;
  }
}

function draw(series, selected) {
  const group = document.getElementById("chart-series");
  group.replaceChildren();
  const NS = "http://www.w3.org/2000/svg";
  const width = chart.clientWidth;
  const narrow = width < 600;
  const height = narrow ? 275 : 355;
  chart.setAttribute("viewBox", "0 0 " + width + " " + height);
  const left = narrow ? 41 : 62;
  const right = width - 17;
  const top = 33;
  const bottom = height - 46;
  const blue = "#006699";
  const ink = "#2a2a2a";
  const gray = "#737373";
  const axisTop = 0;
  const raw = series.flatMap((row) => [row.log_reference, row.log_lower, row.farebrother_log]);
  const floor = Math.min(...raw.filter(Number.isFinite)) / Math.LN10;
  const axisBottom = 100 * Math.floor(floor / 100);
  const logMin = Math.log(series[0].q);
  const logMax = Math.log(series[series.length - 1].q);
  const x = (q) => left + (Math.log(q) - logMin) / (logMax - logMin) * (right - left);
  const y = (p) => top + (axisTop - p / Math.LN10) / (axisTop - axisBottom) * (bottom - top);

  for (let tick = axisBottom; tick <= axisTop; tick += 100) {
    add("line", { x1: left, y1: y(tick * Math.LN10), x2: right, y2: y(tick * Math.LN10),
      stroke: "#e5e5e5", "data-log10-tick": tick });
    add("text", { x: left - 10, y: y(tick * Math.LN10) + 4, "text-anchor": "end" }, tick);
  }
  add("text", { x: left, y: 23, class: "label-y-title" },
    narrow ? "Log₁₀ P(Q > q)" : "Log₁₀ upper-tail probability");
  const thresholdTicks = narrow ? [15, 240, 900, 6000] : [15, 60, 240, 900, 3000, 6000];
  for (const tick of thresholdTicks) {
    const edge = tick === series.at(-1).q;
    add("text", { x: x(tick), y: bottom + 22, "text-anchor": edge ? "end" : "middle" }, tick);
  }
  add("text", { x: (left + right) / 2, y: height - 8, "text-anchor": "middle" },
    "Threshold q (log scale)");

  const exact = Array.from({ length: DEMO_CURVE_SEGMENTS + 1 }, (_, j) => {
    const fraction = j / DEMO_CURVE_SEGMENTS;
    const q = Math.exp(logMin + fraction * (logMax - logMin));
    return (left + fraction * (right - left)) + "," + y(closedFormLogTail(q));
  }).join(" ");
  add("polyline", { points: exact, fill: "none", stroke: ink, "stroke-width": 1.65,
    "data-series": "reference" });
  for (const row of series) {
    if (Number.isFinite(row.farebrother_log)) {
      add("circle", { cx: x(row.q), cy: y(row.farebrother_log), r: 3,
        "data-series": "farebrother", "data-q": row.q,
        stroke: gray, fill: "white", "stroke-width": 1.25 });
    }
    if (Number.isFinite(row.log_lower)) {
      add("circle", { cx: x(row.q), cy: y(row.log_lower), r: 2.8, fill: blue,
        "data-series": "quadtail", "data-q": row.q });
    }
  }
  const cx = x(selected.q);
  add("line", { x1: cx, x2: cx, y1: top, y2: bottom, stroke: "#aaa", "stroke-dasharray": "4 4" });
  if (Number.isFinite(selected.log_lower) && Number.isFinite(selected.log_upper)) {
    const low = y(selected.log_lower);
    const high = y(selected.log_upper);
    add("line", { x1: cx, x2: cx, y1: low, y2: high, stroke: blue, "stroke-width": 2.25 });
    add("circle", { cx, cy: low, r: 5.2, fill: blue, stroke: "white", "stroke-width": 1.2 });
    if (low - high > 5) {
      add("line", { x1: cx - 5, x2: cx + 5, y1: high, y2: high, stroke: blue, "stroke-width": 2.25 });
    }
    const labelOnLeft = cx > (left + right) / 2;
    add("text", { x: cx + (labelOnLeft ? -10 : 10), y: Math.min(low + 20, bottom - 6),
      "text-anchor": labelOnLeft ? "end" : "start", "font-weight": "600",
      "class": "label-quadtail" },
      "QuadTail " + (selected.log_lower / Math.LN10).toFixed(2));
  }
  const referenceQ = selected.q >= 3000 ? 1800 : 4500;
  add("text", { x: x(referenceQ) - 7, y: y(closedFormLogTail(referenceQ)) + 18,
    "text-anchor": "end" }, "Closed form");
  add("text", { x: right, y: 23, "text-anchor": "end", "class": "label-farebrother" },
    "Farebrother");
  chart.dataset.selectedThreshold = String(selected.q);

  function add(tag, attributes, label) {
    const mark = document.createElementNS(NS, tag);
    for (const [key, value] of Object.entries(attributes)) mark.setAttribute(key, value);
    if (label !== undefined) mark.textContent = label;
    group.append(mark);
  }
}
