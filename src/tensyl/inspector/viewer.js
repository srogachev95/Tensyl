const $ = (id) => document.getElementById(id);
const source = JSON.parse($("data").textContent);
const si = source.units === "SI";
const length = si ? "m" : "in";
const mass = si ? "kg" : "lbm";
const unitScales = {
  line: si ? [1e-3, "kN/m"] : [1, "lbf/in"],
  moment: [1, si ? "N·m/m" : "lbf·in/in"],
  stress: si ? [1e-6, "MPa"] : [1e-3, "ksi"],
  pressure: si ? [1e-3, "kPa"] : [1, "psi"],
  force: [1, si ? "N" : "lbf"],
  couple: [1, si ? "N·m" : "lbf·in"],
  displacement: si ? [1e3, "mm"] : [1, "in"],
  strain: [1e6, "µε"],
  curvature: [1, "1/" + length],
  relative: [1, "relative"],
};
const number = (v, d = 5) => (Number.isFinite(v) ? String(Number(v.toPrecision(d))) : "—");
const degrees = (t) => number((t * 360) / TAU, 5) + "°";
const words = (text) => text.replaceAll("_", " ");
function modeOrder(view, short = false) {
  if (view.phaseIndex != null) return "Phase " + view.phaseIndex;
  if (view.order == null) return "Edge-only mode";
  if (short) return (view.coupled ? "dominant " : "") + "n = " + view.order;
  return (view.coupled ? "Dominant order " : "Order ") + view.order;
}
function node(tag, text, parent) {
  const el = document.createElement(tag);
  el.textContent = text;
  parent.appendChild(el);
  return el;
}
function detail(label, value) {
  node("dt", label, $("details"));
  node("dd", value, $("details"));
}
function table(where, names, rows) {
  const t = node("table", "", where);
  const tr = node("tr", "", node("thead", "", t));
  for (const label of names) node("th", label, tr);
  const body = node("tbody", "", t);
  for (const row of rows) {
    const tr = node("tr", "", body);
    for (const value of row) node("td", value ?? "—", tr);
  }
}
function save(text, filename, type) {
  const url = URL.createObjectURL(new Blob([text], { type }));
  const a = document.createElement("a");
  a.href = url;
  a.download = filename;
  a.click();
  setTimeout(() => URL.revokeObjectURL(url), 1000);
}

function capabilityValue(job) {
  const f = job.fixture;
  const value = job.critical ?? job.prediction ?? job.bound;
  if (value == null || !f) return "—";
  if (f.areas) return "Δp " + number(value * unitScales.pressure[0], 7) + " " + unitScales.pressure[1];
  if (f.amplitudes.filter(Boolean).length !== 1) return "Factor " + number(value, 7);
  const unit = f.amplitudes[3] ? unitScales.couple[1] : unitScales.force[1];
  return number(value, 7) + " " + unit;
}

function readView(view) {
  const mode = view.kind === "mode";
  const rows = [];
  const n = view.angles;
  const segments = n === 1 ? 96 : n * view.repeats;
  const motion = new Float64Array(3 * n * view.parts.reduce((t, p) => t + p.u.length, 0));
  const count = view.columns ?? 2 * view.orders.length - 1;
  let maxRadius = 0,
    maxMagnitude = 0;
  const basis = [];
  if (mode && view.basis) {
    const evaluated = unpack(view.basis);
    for (let j = 0; j < n; j++) basis.push(evaluated.subarray(j * count, (j + 1) * count));
  } else if (mode) {
    for (let j = 0; j < n; j++) {
      const theta = (j * TAU) / n;
      const values = [1];
      for (const order of view.orders.slice(1))
        values.push(Math.cos(order * theta), Math.sin(order * theta));
      basis.push(values);
    }
  }
  $("part").replaceChildren();
  for (const [part, p] of view.parts.entries()) {
    node("option", p.name, $("part")).value = part;
    const channels = mode ? [] : [p.values.axial, p.values.radial, p.values.circumferential].map(unpack);
    const q = mode ? unpack(p.coefficients) : null;
    const countAngles = p.angles ?? n;
    const azimuths = p.theta ? unpack(p.theta) : null;
    for (let i = 0; i < p.u.length; i++) {
      const start = rows.length * n;
      for (let j = 0; j < countAngles; j++) {
        let mag = 0;
        for (let c = 0; c < 3; c++) {
          let u = 0;
          if (mode) {
            for (let k = 0; k < count; k++) u += q[(i * 3 + c) * count + k] * basis[j][k];
          } else u = channels[c][i * countAngles + j];
          motion[(start + j) * 3 + c] = u;
          mag += u * u;
        }
        maxMagnitude = Math.max(maxMagnitude, Math.sqrt(mag));
      }
      maxRadius = Math.max(maxRadius, p.r[i]);
      const end = mode ? i === p.u.length - 1 : (i + 1) % view.samples === 0;
      rows.push({
        part,
        local: i,
        n: countAngles,
        segments: countAngles === 1 ? 96 : countAngles * view.repeats,
        theta: azimuths?.subarray(i * countAngles, (i + 1) * countAngles),
        regions: p.regions,
        period: TAU / view.repeats,
        x: p.x[i],
        r: p.r[i],
        u: p.u[i],
        end,
        side: mode ? "node" : end ? "left" : "right",
      });
    }
  }
  if (mode && maxMagnitude > 0) {
    for (let i = 0; i < motion.length; i++) motion[i] /= maxMagnitude;
    maxMagnitude = 1;
  }
  return {
    view,
    mode,
    rows,
    n,
    segments,
    motion,
    maxRadius,
    maxMagnitude,
    zoom: 1,
    panX: 0,
    panY: 0,
    yaw: view.yaw ?? 0.54,
    pitch: 0.26,
    wire: $("wire").checked,
    ring: view.parts.some((p) => p.regions),
    row: 0,
    angle: 0,
  };
}

let s;
function selectField(key, first = false) {
  const { rows, view, motion, n } = s;
  const field = view.fields[key];
  const [factor, unit] = unitScales[field.unit];
  $("field").value = key;
  s.field = field;
  s.factor = factor;
  s.unit = unit;
  let min = Infinity,
    max = -Infinity;
  let values;
  for (let i = 0; i < rows.length; i++) {
    const row = rows[i];
    if (s.mode) {
      const c = ["axial", "radial", "circumferential", "magnitude"].indexOf(key);
      row.values = new Float64Array(n);
      for (let j = 0; j < n; j++) {
        const k = (i * n + j) * 3;
        if (key === "normal") {
          const [nx, nr] = view.parts[row.part].normal[row.local];
          row.values[j] = nx * motion[k] + nr * motion[k + 1];
        } else {
          row.values[j] = c === 3 ? Math.hypot(motion[k], motion[k + 1], motion[k + 2]) : motion[k + c];
        }
      }
    } else {
      if (row.local === 0) {
        const text = view.parts[row.part].values[key];
        values = text ? unpack(text) : null;
      }
      row.values = values?.subarray(row.local * row.n, (row.local + 1) * row.n);
      if (row.values && row.regions) {
        const support = view.parts[row.part].region_fields;
        for (let j = 0; j < row.n; j++) if (!support[row.regions[j]].includes(key)) row.values[j] = NaN;
      }
    }
    if (!row.values) continue;
    for (let j = 0; j < row.n; j++) {
      const val = row.values[j];
      if (val < min) {
        min = val;
        s.min = [i, j];
      }
      if (val > max) {
        max = val;
        s.max = [i, j];
      }
    }
  }
  s.palette = colourScale(min, max);
  s.range = [min, max];
  $("key").style.background = "linear-gradient(to right," + s.palette.stops.join(",") + ")";
  $("low").textContent = number(s.palette.low * factor, 4);
  $("mid").textContent = number(((s.palette.low + s.palette.high) * factor) / 2, 4);
  $("high").textContent = number(s.palette.high * factor, 4) + " " + unit;
  $("identity").textContent = field.label;
  if (first || !Number.isFinite(rows[s.row].values?.[s.angle % rows[s.row].n])) {
    const hit = Math.abs(max) >= Math.abs(min) ? s.max : s.min;
    s.row = hit[0];
    s.angle = hit[1];
  }
  update();
  project(s, false);
}

function choose(index) {
  const view = source.views[index];
  s = readView(view);
  $("flip").hidden = !s.mode;
  $("flip").setAttribute("aria-pressed", "false");
  $("solo").hidden = view.parts.length < 2;
  $("cutaway").hidden = view.parts.length < 2;
  s.cutaway = Boolean(view.cutaway);
  $("cutaway").setAttribute("aria-pressed", String(s.cutaway));
  s.solo = false;
  $("solo").setAttribute("aria-pressed", "false");
  for (const [i, button] of [...$("cases").children].entries())
    button.setAttribute("aria-pressed", String(i === index));
  $("field").replaceChildren();
  const groups = new Map();
  let initial,
    peak = -Infinity;
  for (const [key, spec] of Object.entries(view.fields)) {
    if (!groups.has(spec.group)) {
      const group = node("optgroup", "", $("field"));
      group.label = spec.group;
      groups.set(spec.group, group);
    }
    node("option", spec.label, groups.get(spec.group)).value = key;
    if (spec.key === "von_mises") {
      for (const part of view.parts) {
        if (!part.values[key]) continue;
        for (const v of unpack(part.values[key])) {
          if (v > peak) {
            peak = v;
            initial = key;
          }
        }
      }
    }
  }
  const { mode } = s;
  $("station").max = s.rows.length - 1;
  $("angular").hidden = s.n === 1;
  $("axis").hidden = s.n === 1;
  $("scaleLabel").textContent = mode ? "Relative shape" : "Displacement scale";
  $("amplify").value = view.amplification ?? (mode ? 48 : 0);
  amplify();
  let label;
  const c = view.case;
  if (mode) {
    label = modeOrder(view) + " · " + words(view.search);
    $("sub").textContent =
      (view.method === "frozen"
        ? "Frozen prestress"
        : view.method === "path"
          ? "Path stability"
          : "Updated tangent") + " · relative shape and arbitrary phase";
  } else {
    label = (view.at ?? c.name) + " · " + view.geometry + " equilibrium";
    const info = [];
    if (view.search) info.push(words(view.search) + " · last lower sample");
    if (c.pressure || c.pressure_gradient)
      info.push(
        number(c.pressure * (si ? 1e-3 : 1)) +
          (si ? " kPa" : " psi") +
          (c.pressure_gradient ? " at x = 0" : ""),
      );
    if (c.pressure_gradient)
      info.push(number(c.pressure_gradient * (si ? 1e-3 : 1)) + (si ? " kPa/m" : " psi/in"));
    if (c.axial_force) info.push(number(c.axial_force * (si ? 1e-3 : 1)) + (si ? " kN" : " lbf"));
    if (c.delta_temperature) info.push("ΔT " + number(c.delta_temperature) + (si ? " K" : " °F"));
    info.push(view.discretization ?? (view.orders.length === 1 ? "Axisymmetric" : "Orders " + view.orders.join(", ")));
    $("sub").textContent = info.join("  ·  ");
  }
  const job = source.report?.jobs[view.name];
  if (job?.outcome) {
    label = (mode ? label : words(job.outcome)) + " · " + capabilityValue(job);
    if (!mode) {
      const state = job.event ? "event" : job.prediction != null ? "preload" : "last stable";
      $("sub").textContent = words(job.preload ?? "unloaded") + " · " + state + " equilibrium";
    }
  }
  $("caption").textContent = view.caption ?? label;
  if (view.subtitle) $("sub").textContent = view.subtitle;
  review();
  if (s.ring) {
    const index = view.parts.findIndex((p) => p.regions);
    s.row = s.rows.findIndex((r) => r.part === index) + Math.floor(view.parts[index].u.length / 2);
    const r = s.rows[s.row];
    const end = r.regions.findIndex((key) => key !== r.regions[0]);
    s.angle = end < 0 ? 0 : Math.floor(end / 2);
    selectField("N11");
  } else selectField(view.initialField ?? (mode ? "radial" : (initial ?? "N22")), true);
}

function amplify() {
  const f = Number($("amplify").value) / 100;
  s.scale = s.maxMagnitude ? (f * s.maxRadius * 0.38) / s.maxMagnitude : 0;
  $("scale").textContent = s.mode ? number(f * 38, 3) + "% of radius" : number(s.scale, 4) + "×";
}

function moveStation(index) {
  const from = s.rows[s.row];
  const theta = angleAt(from, s.angle),
    region = from.regions?.[s.angle % from.n];
  s.row = index;
  s.angle = nearest(s.rows[index], theta, region);
}

function lineSamples() {
  const current = s.rows[s.row];
  const j = s.angle % current.n;
  const az = angleAt(current, s.angle);
  if (!s.ring) {
    return s.rows.map((r, i) => {
      const k = i === s.row ? s.angle : nearest(r, az, current.regions?.[j]);
      return {
        i,
        k,
        x: r.x,
        value: r.values?.[k % r.n],
        end: r.end,
        part: r.part,
        region: r.regions?.[k % r.n],
      };
    });
  }
  const offset = s.angle - j;
  const list = [];
  // Put the seam inside a bay, so a plot shows both faces of every land.
  const first = current.regions
    ? Math.floor((current.n + current.regions.lastIndexOf(current.regions[0]) + 1) / 2)
    : 0;
  for (let q = 0; q < current.n; q++) {
    const index = (first + q) % current.n;
    const k = offset + index;
    const x = angleAt(current, k) - (index >= first && first > 0 ? current.period : 0);
    list.push({
      i: s.row,
      k,
      profileAngle: x,
      x: (x * 360) / TAU,
      value: current.values?.[index],
      region: current.regions?.[index],
    });
  }
  return list;
}

// Chart each side of a common node at its own sampled value.
function profile() {
  const canvas = $("plot");
  const ctx = canvas.getContext("2d");
  const w = canvas.clientWidth,
    h = canvas.clientHeight;
  const dpi = 2;
  canvas.width = w * dpi;
  canvas.height = h * dpi;
  ctx.scale(dpi, dpi);
  ctx.font = "12px -apple-system,system-ui,sans-serif";
  const { range, factor } = s;
  const rows = (s.profile = lineSamples());
  const current = rows.find((p) => p.i === s.row && p.k === s.angle);
  const start = rows[0].x,
    lengthX = s.ring ? 360 / s.view.repeats : rows.at(-1).x - start;
  const [min, max] = range;
  const span = max - min || Math.max(1, Math.abs(min));
  const left = Math.max(
    42,
    ...[min, max, (min + max) / 2].map((x) => ctx.measureText(number(x * factor, 4)).width + 12),
  );
  const right = w - 18;
  const bottom = h - 28,
    top = 16;
  const x = (v) => left + ((v - start) / lengthX) * (right - left);
  const y = (v) => top + (bottom - top) * (0.5 + ((min + max) / 2 - v) / span);
  s.toY = y;
  s.toPixel = x;
  if (s.ring) {
    ctx.fillStyle = css("tint");
    for (let i = 1; i < rows.length; i++) {
      if (rows[i - 1].region !== "acreage" && rows[i].region !== "acreage" && rows[i].region)
        ctx.fillRect(x(rows[i - 1].x), top, x(rows[i].x) - x(rows[i - 1].x), bottom - top);
    }
  }
  ctx.strokeStyle = css("line");
  ctx.fillStyle = css("quiet");
  ctx.textAlign = "right";
  for (const v of min === max ? [min] : [min, (min + max) / 2, max]) {
    ctx.beginPath();
    ctx.moveTo(left, y(v));
    ctx.lineTo(right, y(v));
    ctx.stroke();
    ctx.fillText(number(v * factor, 4), left - 8, y(v) + 4);
  }
  const ticks = w < 440 ? 3 : 6;
  ctx.textAlign = "center";
  for (let i = 0; i <= ticks; i++) {
    const v = start + (lengthX * i) / ticks;
    ctx.fillText(number(Math.abs(v) < 1e-12 * lengthX ? 0 : v, 4), x(v), h - 7);
  }
  for (let i = 1; i < rows.length; i++) {
    if (rows[i].part !== rows[i - 1].part) {
      ctx.setLineDash([3, 3]);
      ctx.beginPath();
      ctx.moveTo(x(rows[i].x), top);
      ctx.lineTo(x(rows[i].x), bottom);
      ctx.stroke();
      ctx.setLineDash([]);
    }
  }
  ctx.strokeStyle = css("plot");
  ctx.lineWidth = 1.9;
  ctx.beginPath();
  let last;
  for (const r of rows) {
    if (!Number.isFinite(r.value)) {
      last = null;
      continue;
    }
    const xx = x(r.x),
      yy = y(r.value);
    if (!last || last.end || last.region !== r.region) ctx.moveTo(xx, yy);
    else ctx.lineTo(xx, yy);
    last = r;
  }
  if (s.ring && last && Number.isFinite(rows[0].value) && last.region === rows[0].region)
    ctx.lineTo(x(start + lengthX), y(rows[0].value));
  ctx.stroke();
  const r = current;
  ctx.lineWidth = 1;
  ctx.strokeStyle = css("focus");
  ctx.beginPath();
  ctx.moveTo(x(r.x), top - 4);
  ctx.lineTo(x(r.x), bottom + 4);
  ctx.stroke();
  if (Number.isFinite(r.value)) {
    ctx.beginPath();
    ctx.arc(x(r.x), y(r.value), 4, 0, TAU);
    ctx.fillStyle = css("focus");
    ctx.fill();
  }
}

function update() {
  const { view, rows, row, angle, mode, unit, n, factor } = s;
  const r = rows[row],
    part = view.parts[r.part],
    region = r.regions?.[angle % r.n],
    res = view.resolution.find((v) => v.part === part.name && (v.region ?? undefined) === region);
  if (s.solo && s.raster?.focus !== r.part) {
    Object.assign(s, { zoom: 1, panX: 0, panY: 0 });
    project(s, false);
  }
  const theta = angleAt(r, angle);
  $("angle").max = r.segments - 1;
  $("edges").hidden = !region || new Set(r.regions).size < 2;
  if (!$("edges").hidden) {
    let edge = angle;
    const step = region === "acreage" ? -1 : 1;
    while (r.regions[(edge + r.n) % r.n] === region) edge += step;
    if (step < 0) edge++;
    for (const [id, delta] of [
      ["landEdge", -1],
      ["bayEdge", 0],
    ]) {
      const target = (edge + delta + r.segments) % r.segments;
      $(id).textContent = r.regions[target % r.n];
      $(id).onclick = () => {
        s.angle = target;
        update();
      };
      $(id).setAttribute("aria-pressed", angle === target ? "true" : "false");
    }
  }
  $("axis").textContent = s.ring ? "Meridian" : "Ring";
  $("axis").title = s.ring ? "Plot the meridian at this azimuth" : "Plot the ring at this station";
  $("part").value = r.part;
  $("station").value = row;
  $("angle").value = angle;
  $("previous").disabled = row === 0;
  $("next").disabled = row + 1 === rows.length;
  $("position").textContent = number(r.x, 7) + " " + length;
  $("azimuth").textContent = degrees(theta);
  const raw = r.values?.[angle % r.n];
  const value = Number.isFinite(raw) ? raw : null;
  $("value").textContent = value == null ? "Unavailable" : number(value * factor, 7);
  $("unit").textContent = value == null ? "" : unit;
  $("details").replaceChildren();
  if (region) {
    detail("Region", region === "land" ? "Land" : region === "acreage" ? "Acreage" : region);
    if (part.pickup) detail("N11 pickup", number(part.pickup[r.local], 6));
  }
  detail("Parameter u", number(r.u, 7));
  detail("Radius", number(r.r, 6) + " " + length);
  if (mode) {
    detail(source.report?.input.stage ? "Sample" : "Node", r.local);
    if (view.method === "family") {
      detail("Work ratio", number(view.ratio, 6));
      detail("Sector family", String(view.family) + (view.governing ? " · governing" : ""));
    } else detail("Factor", number(view.factor, 7));
    if (view.lower != null)
      detail(
        view.method === "path" ? "Before / after" : "Bracket",
        number(view.lower, 7) + " → " + number(view.upper, 7),
      );
    detail("Mode share", number(res.participation * 100, 4) + "%");
    if (
      (view.case.pressure ||
        view.preload?.pressure ||
        view.case.pressure_gradient ||
        view.preload?.pressure_gradient) &&
      view.factor != null
    ) {
      const pressure = (view.preload?.pressure ?? 0) + view.factor * view.case.pressure;
      const gradient =
        (view.preload?.pressure_gradient ?? 0) + view.factor * (view.case.pressure_gradient ?? 0);
      detail(
        gradient ? "Pressure at x = 0" : "Ideal pressure",
        number(pressure * (si ? 1e-3 : 1), 6) + (si ? " kPa" : " psi"),
      );
      if (gradient) detail("Gradient", number(gradient * (si ? 1e-3 : 1)) + (si ? " kPa/m" : " psi/in"));
    }
  } else {
    if (view.path_factor != null) detail("Load factor", number(view.path_factor, 7));
    detail("Element / side", Math.floor(r.local / view.samples) + " / " + r.side);
    detail("Energy share", number(res.participation * 100, 4) + "%");
  }
  detail(mode ? "Mode residual" : "Relative residual", number(view.residual, 3));
  const flags = [];
  const job = source.report?.jobs[view.name];
  if (job?.findings?.includes("static_only"))
    flags.push("Static test only. Earlier dynamic instability is possible.");
  if (job?.outcome === "tested_bound") flags.push("No loss observed through the displayed bound.");
  if (job?.diagnostic) flags.push(job.diagnostic);
  const search = source.report?.jobs[view.name]?.stability;
  if (!mode && view.equilibrium_positive == null && !job?.outcome)
    flags.push("Check the retained tangent with a stability solve.");
  if (!mode && view.equilibrium_positive === false)
    flags.push("The retained tangent is not positive definite.");
  if (search?.nonpositive?.length)
    flags.push("Nonpositive orders " + search.nonpositive.join(", ") + ".");
  if (search?.ratio != null && !mode) {
    detail("Work ratio", number(search.ratio, 5));
    detail("Trial residual", number(search.equilibrium_residual, 4));
    if (search.ratio <= 0) flags.push("A nonpositive coupled direction was found.");
  }
  if (mode && view.coupled) detail("Trial residual", number(view.equilibrium_residual, 4));
  const extra = source.report?.jobs[view.name]?.equilibrium_check;
  if (extra) detail("Check orders residual", number(extra.residual, 4));
  if (extra?.resolved === false || search?.equilibrium_resolved === false)
    flags.push("Unresolved equilibrium in the wider orders. Refine before sizing.");
  if (view.method === "family" && view.ratio <= 0)
    flags.push("This mode has nonpositive work at the applied load.");
  if (mode && view.method !== "family" && view.factor == null && !job?.prediction)
    flags.push("Unresolved search. This trial shape carries no critical factor.");

  if (value == null) flags.push("Gray parts have no matching feature.");
  if (res.findings.includes("review_land_boundary"))
    flags.push("Check stress on both sides of the land.");
  const other = res.findings.filter((key) => key !== "review_land_boundary");
  if (other.length) flags.push("Review " + other.map(words).join(", ") + ".");
  if (part.missing.length) flags.push(part.missing.map(words).join(", ") + ".");
  $("advice").textContent = flags.join(" ");
  $("curve").textContent = s.ring
    ? (view.repeats > 1 ? "Sector" : "Ring") + " · θ (°) · " + unit
    : "Meridian · x (" + length + ")" + (n > 1 ? " at " + degrees(theta) : "") + " · " + unit;
  profile();
  selection(s);
}

function review() {
  const { view, mode } = s;
  $("review").textContent = mode ? "Mode resolution" : "Strain resolution";
  $("coverage").textContent = mode
    ? "Tested orders " + view.trial.join(", ")
    : view.samples +
      " samples per element · " +
      (view.parts.some((p) => p.regions) ? "up to " : "") +
      view.angles +
      " azimuth" +
      (view.angles === 1 ? "" : "s") +
      " per sector";
  if (mode && view.trial.every((n, i, a) => n === a[0] + i))
    $("coverage").textContent = "Tested orders " + view.trial[0] + " through " + view.trial.at(-1);
  if (mode && view.discretization) $("coverage").textContent = view.discretization;
  const rows = [];
  const pair = (value) => (value ? value.map((x) => number(x, 4)).join(" / ") : "—");
  for (const r of view.resolution)
    rows.push([
      r.part + (r.region ? " · " + r.region : ""),
      number(r.participation * 100, 4) + "%",
      number(r.peak_u),
      pair(r.pitch),
      pair(r.p_over_R),
      pair(r.p_over_response),
      number(mode ? r.elements_per_half_wave : r.strain_jump, 4),
      r.findings.map(words).join(", ") || "—",
    ]);
  $("checks").replaceChildren();
  table(
    $("checks"),
    [
      "Part",
      mode ? "Mode share" : "Energy share",
      "Peak u",
      "Pitch (" + length + ")",
      "Pitch / radius",
      mode ? "Pitch / half wave" : "Pitch / strain length",
      mode ? "Elements / half wave" : "Strain jump",
      "Review",
    ],
    rows,
  );
  $("note").textContent =
    "Pairs give meridian then hoop. A dash means unavailable or inapplicable. " +
    (mode
      ? "A mode is a relative perturbation of the ideal shell. "
      : "Stresses are nominal values recovered from the smeared section. ") +
    "Check local instability, joints and manufacturing details separately.";
}

function record() {
  const report = source.report;
  $("title").textContent = source.title;
  document.title = source.title + " · Tensyl";
  const info = [source.units];
  if (report?.assembly) {
    const a = report.assembly;
    if (a.mass != null) info.push(number(a.mass, 6) + " " + mass);
    info.push(Object.values(a.parts).reduce((t, v) => t + v.elements, 0) + " elements");
  }
  $("byline").textContent = info.join("  ·  ");
  if (!report) return;
  $("input").hidden = false;
  $("input").onclick = () =>
    save(JSON.stringify(report.input, null, 2), "study.json", "application/json");
  $("stamp").textContent = "Input " + report.input_sha256.slice(0, 16) + " · Tensyl " + report.version;
  $("stamp").title = report.input_sha256;
  $("download").hidden = false;
  $("download").onclick = () => save(JSON.stringify(report), "tensyl.result.json", "application/json");
  function block(label, open = false) {
    const details = node("details", "", $("tables"));
    details.open = open;
    node("summary", label, details);
    const wrap = node("div", "", details);
    wrap.className = "scroll";
    return wrap;
  }
  function records(label, rows, open) {
    const host = block(label, open);
    if (!rows.length) return;
    const cols = Object.keys(rows[0]);
    const clean = (key, value) => {
      if (key === "checked_orders" && Array.isArray(value) && value.every((v, i) => v === i))
        return "0–" + value.at(-1);
      if (typeof value === "number") return number(value, 7);
      if (Array.isArray(value)) return value.join(", ") || "—";
      return value;
    };
    table(
      host,
      cols.map(words),
      rows.slice(0, 100).map((r) => cols.map((k) => clean(k, r[k]))),
    );
    if (rows.length > 100)
      node(
        "p",
        "First 100 of " + rows.length + " rows. Download the JSON for the complete table.",
        host,
      );
  }
  const errors = [];
  for (const [name, job] of Object.entries(report.jobs)) {
    if (job.error) errors.push(name + " — " + job.error.message);
    else if (job.status !== "computed") errors.push(name + " — " + job.status);
    if (job.connections) {
      const rows = Object.entries(job.connections).flatMap(([ring, joint]) =>
        joint.totals.map(row => ({ ring, ...row })),
      );
      records(name + " · Branch actions on each ring in model units", rows, false);
      if (Object.keys(job.liquids).length) records(name + " · Liquid inventory in model units",
        Object.entries(job.liquids).map(([tank, data]) => ({ tank, ...data })), false);
    }
    if (job.outcome && job.modes.length) {
      records(name + " · " + words(job.outcome) + " · " + capabilityValue(job),
        job.modes.flatMap(m => m.participation.map(p => ({
          orders: m.orders, part: p.part, share: p.participation,
          peak: m.peaks[p.part][0], u: m.peaks[p.part][1], theta: m.peaks[p.part][2],
          findings: p.findings,
        }))), false);
    }
    const outputs = job.convergence?.history?.at(-1)?.outputs;
    if (outputs?.length) {
      const rows = outputs.map(r => ({
        name: r.name, quality: r.quality, value: r.estimate, change: r.change,
        reason: r.reason, action: r.action, previous: r.previous,
        tolerance: r.tolerance, cross_change: r.cross_change, sampling_change: r.sampling_change,
        location: r.location, previous_location: r.previous_location, diagnostic: r.diagnostic,
      }));
      records(name + " · Angular convergence", rows, true);
    }
    if (job.linear_buckling?.quality) {
      const { quality, factor, reciprocal, dominant_order, status, action } = job.linear_buckling;
      records(name + " · Fixed prestress", [
        { quality, factor, reciprocal, dominant_order, status, action },
      ], false);
    }
    if (job.probes && Object.keys(job.probes).length) {
      const readings = Object.entries(job.probes).map(([name, value]) => {
        const p = job.peak_locations?.[name] ?? report.input.probes[name];
        return {
          name,
          part: p.part,
          u: p.u,
          side: p.side,
          theta: p.theta,
          region: p.region,
          quantity: p.quantity,
          member: p.member,
          fiber: p.fiber,
          value,
        };
      });
      records(name + " · Probe readings in model units", readings, true);
    }
    if (job.rows)
      records(
        name + " · " + job.converged + " of " + job.rows.length + " rows converged",
        job.rows,
        true,
      );
    if (job.equilibrium_check?.spectrum)
      records(name + " · Equilibrium by Fourier order", job.equilibrium_check.spectrum, false);
    if (job.pickup) records(name + " · N11 load pickup", job.pickup, false);
    if (job.points) records(name + " · Equilibrium path · " + words(job.termination), job.points, false);
    if (job.turns?.length)
      records(
        name + " · Turning points",
        job.turns.map(({ probes, peak_locations, ...point }) => ({ ...point, ...probes })),
        true,
      );
    if (job.loss) records(name + " · First loss · " + words(job.loss.status), job.loss.samples, false);
    if (job.derivatives) records(name + " · Sensitivities", job.derivatives, false);
    if (job.strength) {
      const extremes = job.strength.map(r => ({
        part: r.part, quantity: r.quantity, extreme: r.extreme, value: r.value,
        quality: r.quality, reason: r.reason, region: r.region, label: r.label, fiber: r.fiber,
        change: r.change, ...r,
      }));
      records(name + " · Sampled extremes", extremes, false);
    }
    if (job.samples)
      records(
        name + " · " + words(job.search) + " · " + job.samples.length + " load samples",
        job.samples,
        false,
      );
  }
  if (errors.length) {
    $("messages").hidden = false;
    $("messages").textContent = errors.join(" / ");
  }
  for (const [name, section] of Object.entries(report.sections)) {
    const host = block(name + " · ABD · " + section.reference, source.views.length === 0);
    const labels = ["11", "22", "12"];
    table(
      host,
      ["", ...labels.map((x) => "ε " + x), ...labels.map((x) => "κ " + x)],
      section.abd.map((r, i) => [(i < 3 ? "N" : "M") + labels[i % 3], ...r.map((v) => number(v, 6))]),
    );
    node("p", section.assumptions.join(" "), host);
    if (section.validity.warnings.length)
      node("p", section.validity.warnings.map(words).join(", "), host);
  }
}

function exportProfile() {
  const { rows, view, field, unit, factor } = s;
  const csv = [
    [
      "part_index",
      "element_or_node",
      "u",
      "side",
      "region",
      "x",
      "radius",
      "theta",
      "profile_theta",
      field.key,
      unit,
    ],
  ];
  for (const { i, k, value, profileAngle } of s.profile) {
    const r = rows[i];
    const v = Number.isFinite(value) ? value : null;
    csv.push([
      r.part,
      s.mode ? r.local : Math.floor(r.local / view.samples),
      r.u,
      r.side,
      r.regions?.[k % r.n],
      r.x,
      r.r,
      angleAt(r, k),
      profileAngle ?? angleAt(r, k),
      v,
      v == null ? null : v * factor,
    ]);
  }
  save(csv.map((r) => r.join(",")).join("\r\n"), "tensyl-profile.csv", "text/csv");
}

function controls() {
  const redraw = () => {
    update();
    project(s, false);
  };
  const move = (step) => {
    moveStation(clamp(s.row + step, 0, s.rows.length - 1));
    update();
  };
  const fit = (yaw, pitch) => {
    Object.assign(s, { yaw, pitch, zoom: 1, panX: 0, panY: 0 });
    project(s, false);
  };
  $("solo").onclick = () => {
    s.solo = !s.solo;
    $("solo").setAttribute("aria-pressed", String(s.solo));
    fit(s.yaw, s.pitch);
  };
  $("cutaway").onclick = () => {
    s.cutaway = !s.cutaway;
    $("cutaway").setAttribute("aria-pressed", String(s.cutaway));
    project(s, false);
  };
  $("flip").onclick = () => {
    for (let j = 0; j < s.motion.length; j++) s.motion[j] *= -1;
    $("flip").setAttribute("aria-pressed", String($("flip").getAttribute("aria-pressed") !== "true"));
    selectField($("field").value);
  };
  $("home").onclick = () => fit(s.view.yaw ?? 0.54, 0.26);
  $("end").onclick = () => fit(Math.PI / 2, 0);
  $("wire").onchange = () => {
    s.wire = $("wire").checked;
    project(s, false);
  };
  $("amplify").oninput = () => {
    amplify();
    project(s, true);
  };
  $("amplify").onchange = () => project(s, false);
  const extreme = (sign) => {
    let hit = sign > 0 ? s.max : s.min;
    if (s.solo) {
      const part = s.rows[s.row].part;
      let best = -Infinity;
      hit = null;
      for (const [i, row] of s.rows.entries()) {
        if (row.part !== part || !row.values) continue;
        for (let j = 0; j < row.n; j++) {
          if (sign * row.values[j] > best) {
            best = sign * row.values[j];
            hit = [i, j];
          }
        }
      }
    }
    if (hit) [s.row, s.angle] = hit;
    update();
  };
  $("minimum").onclick = () => extreme(-1);
  $("maximum").onclick = () => extreme(1);
  $("previous").onclick = () => move(-1);
  $("next").onclick = () => move(1);
  $("station").oninput = (e) => {
    moveStation(Number(e.target.value));
    update();
  };
  $("angle").oninput = (e) => {
    s.angle = Number(e.target.value);
    update();
  };
  $("part").onchange = (e) => {
    const p = Number(e.target.value);
    const offset = s.rows.findIndex((r) => r.part === p);
    moveStation(offset + Math.floor(s.view.parts[p].u.length / 2));
    update();
  };
  $("field").onchange = (e) => selectField(e.target.value);
  $("csv").onclick = exportProfile;
  $("axis").onclick = () => {
    s.ring = !s.ring;
    update();
  };
  $("plot").onpointerdown = (e) => {
    let best = Infinity;
    for (const { i, k, x, value } of s.profile) {
      const dist =
        Math.abs(s.toPixel(x) - e.offsetX) +
        (Number.isFinite(value) ? Math.abs(s.toY(value) - e.offsetY) : 1000) * 1e-6;
      if (dist < best) {
        best = dist;
        s.row = i;
        s.angle = k;
      }
    }
    update();
  };
  let down, frame, zoomEnd;
  const canvas = $("shell");
  canvas.ondblclick = () => fit(s.view.yaw ?? 0.54, 0.26);
  canvas.addEventListener(
    "wheel",
    (e) => {
      e.preventDefault();
      const scale =
        clamp(s.zoom * Math.exp(-0.0025 * e.deltaY * (e.deltaMode === 1 ? 16 : 1)), 0.5, 12) / s.zoom;
      s.panX += (1 - scale) * (e.offsetX - canvas.clientWidth / 2 - s.panX);
      s.panY += (1 - scale) * (e.offsetY - s.originY - s.panY);
      s.zoom *= scale;
      if (!frame)
        frame = requestAnimationFrame(() => {
          frame = null;
          project(s, true);
        });
      clearTimeout(zoomEnd);
      zoomEnd = setTimeout(() => project(s, false), 100);
    },
    { passive: false },
  );
  canvas.onpointerdown = (e) => {
    canvas.setPointerCapture(e.pointerId);
    down = {
      x: e.clientX,
      y: e.clientY,
      yaw: s.yaw,
      pitch: s.pitch,
      panX: s.panX,
      panY: s.panY,
      pan: e.shiftKey || e.button === 1,
      drag: false,
    };
  };
  canvas.onpointermove = (e) => {
    if (!down) return;
    const x = e.clientX - down.x,
      y = e.clientY - down.y;
    if (!down.drag && Math.hypot(x, y) < 3) return;
    down.drag = true;
    if (down.pan) {
      s.panX = down.panX + x;
      s.panY = down.panY + y;
    } else {
      s.yaw = down.yaw + x / 140;
      s.pitch = clamp(down.pitch + y / 140, -Math.PI / 2, Math.PI / 2);
    }
    if (!frame)
      frame = requestAnimationFrame(() => {
        frame = null;
        project(s, true);
      });
  };
  canvas.onpointerup = (e) => {
    if (!down) return;
    cancelAnimationFrame(frame);
    frame = null;
    if (down.drag) project(s, false);
    else {
      const { pick, width, dpi } = s.raster;
      const i = pick[Math.round(e.offsetY * dpi) * width + Math.round(e.offsetX * dpi)];
      if (i >= 0) {
        s.row = Math.floor(i / s.segments);
        s.angle = i % s.segments;
        update();
      }
    }
    down = null;
  };
  canvas.onpointercancel = () => {
    down = null;
    cancelAnimationFrame(frame);
    frame = null;
    project(s, false);
  };
  window.addEventListener("resize", redraw);
  matchMedia("(prefers-color-scheme: dark)").addEventListener("change", redraw);
}

record();
if (source.views.length) {
  $("workspace").hidden = false;
  for (const [index, v] of source.views.entries()) {
    const label =
      v.name +
      (v.at ? " · " + v.at : "") +
      (v.governing ? " · governing" : "") +
      (v.kind === "mode" ? " · " + modeOrder(v, true) : "");
    const button = node("button", label, $("cases"));
    button.onclick = () => choose(index);
  }
  controls();
  choose(0);
}
