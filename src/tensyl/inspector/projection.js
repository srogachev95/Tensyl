// Depth-tested orthographic projection. The display mesh does not enter the solve.
// Each covered pixel retains the nearest *sample* on its visible triangle.
const TAU = Math.PI * 2;
const clamp = (x, lo, hi) => Math.min(hi, Math.max(lo, x));
const css = (key) =>
  getComputedStyle(document.documentElement)
    .getPropertyValue("--" + key)
    .trim();

function unpack(text) {
  const binary = atob(text);
  const bytes = new Uint8Array(binary.length);
  for (let i = 0; i < binary.length; i++) bytes[i] = binary.charCodeAt(i);
  if (new Uint8Array(new Float64Array([1]).buffer)[7] === 63) return new Float64Array(bytes.buffer);
  const data = new DataView(bytes.buffer);
  return Float64Array.from({ length: bytes.length / 8 }, (_, i) => data.getFloat64(i * 8, true));
}

// Each part has its own nodal azimuths. The two limits of a land
// share a location, but can carry different stress and line force.
function angleAt(row, j) {
  if (!row.theta) return (TAU * j) / row.segments;
  return row.theta[j % row.n] + Math.floor(j / row.n) * row.period;
}

function nearest(row, theta, preferred) {
  if (!row.theta)
    return ((Math.round((theta * row.segments) / TAU) % row.segments) + row.segments) % row.segments;
  const period = row.period;
  let sector = Math.floor((theta - row.theta[0]) / period);
  let local = theta - sector * period;
  let low = 0,
    high = row.n - 1;
  while (low < high) {
    const mid = (low + high) >> 1;
    if (row.theta[mid] < local) low = mid + 1;
    else high = mid;
  }
  let best = Infinity,
    hit = 0;
  for (let k = low - 2; k <= low + 2; k++) {
    const j = (k + row.n) % row.n;
    const distance = Math.abs(row.theta[j] + Math.floor(k / row.n) * period - local);
    const score = distance + (preferred && preferred !== row.regions[j] ? 1e-12 : 0);
    if (score < best) {
      best = score;
      hit = sector * row.n + k;
    }
  }
  return ((hit % row.segments) + row.segments) % row.segments;
}

function colourScale(low, high) {
  const signed = low < 0 && high > 0;
  const stops = signed
    ? ["#244494", "#3c84bd", "#93ccdb", "#e6ebdd", "#efc474", "#d97547", "#9c2c43"]
    : ["#253977", "#2767ab", "#178eaf", "#20ada7", "#82c898", "#dfde78", "#f5ae4a", "#d75534"];
  if (signed) ((high = Math.max(-low, high)), (low = -high));
  const rgb = stops.map((s) => [1, 3, 5].map((k) => parseInt(s.slice(k, k + 2), 16)));
  const table = new Float32Array(3 * 256);
  for (let i = 0; i < 256; i++) {
    const t = (i * (stops.length - 1)) / 255;
    const k = Math.min(stops.length - 2, Math.floor(t));
    for (let j = 0; j < 3; j++) table[i * 3 + j] = rgb[k][j] + (rgb[k + 1][j] - rgb[k][j]) * (t - k);
  }
  return { low, high, stops, table };
}

// Node-major order. Retain the two element limits at a material or mesh boundary.
function project(s, interactive) {
  const canvas = document.getElementById("shell");
  const ctx = canvas.getContext("2d");
  const W = canvas.clientWidth,
    H = canvas.clientHeight;
  if (W < 1 || H < 1) return;
  const dpi = interactive ? 0.85 : Math.min(2, Math.max(1.5, devicePixelRatio));
  const width = (canvas.width = Math.round(W * dpi));
  const height = (canvas.height = Math.round(H * dpi));
  const frame = ctx.createImageData(width, height);
  const image = frame.data;
  const depth = new Float32Array(width * height).fill(-Infinity);
  const pick = new Int32Array(depth.length).fill(-1);
  const { rows, view, motion, scale, n, palette, yaw, pitch } = s;
  const a = s.segments;
  const verts = new Float64Array(rows.length * a * 4);
  const cos = new Float64Array(a),
    sin = new Float64Array(a);
  for (let j = 0; j < a; j++) {
    cos[j] = Math.cos((j * TAU) / a);
    sin[j] = Math.sin((j * TAU) / a);
  }
  const cy = Math.cos(yaw),
    sy = Math.sin(yaw),
    cp = Math.cos(pitch),
    sp = Math.sin(pitch);
  let xMin = Infinity,
    xMax = -Infinity,
    yMin = Infinity,
    yMax = -Infinity;
  const focus = s.solo ? rows[s.row].part : null;
  const hidden = (row, j) => s.cutaway && Math.cos(angleAt(row, j)) >= Math.SQRT1_2;
  for (let i = 0; i < rows.length; i++) {
    const row = rows[i];
    if (focus !== null && row.part !== focus) continue;
    for (let j = 0; j < row.segments; j++) {
      const m = j % row.n;
      const k = 3 * (i * n + m);
      const x = row.x + motion[k] * scale;
      const r = row.r + motion[k + 1] * scale;
      const u = motion[k + 2] * scale;
      const uniform = !row.theta && row.segments === a;
      const theta = uniform ? 0 : angleAt(row, j);
      const c = uniform ? cos[j] : Math.cos(theta);
      const sn = uniform ? sin[j] : Math.sin(theta);
      const y = r * c - u * sn;
      const z = r * sn + u * c;
      const d = x * sy + y * cy;
      const v = 4 * (i * a + j);
      const px = (verts[v] = x * cy - y * sy);
      const py = (verts[v + 1] = d * sp - z * cp);
      verts[v + 2] = d * cp + z * sp;
      verts[v + 3] = row.values?.[m] ?? NaN;
      xMin = Math.min(px, xMin);
      xMax = Math.max(px, xMax);
      yMin = Math.min(py, yMin);
      yMax = Math.max(py, yMax);
    }
  }
  const top = (document.getElementById("viewhead").offsetHeight + 20) * dpi;
  const room = Math.max(30 * dpi, height - top - 54 * dpi);
  s.originY = (top + room / 2) / dpi;
  const fit = s.zoom * Math.min((width * 0.91) / (xMax - xMin), (room * 0.96) / (yMax - yMin));
  for (let k = 0; k < verts.length; k += 4) {
    verts[k] = width / 2 + s.panX * dpi + (verts[k] - (xMin + xMax) / 2) * fit;
    verts[k + 1] = top + room / 2 + s.panY * dpi + (verts[k + 1] - (yMin + yMax) / 2) * fit;
    verts[k + 2] *= fit;
  }

  const spread = palette.high - palette.low;
  function triangle(i, j, k) {
    const p = i * 4,
      q = j * 4,
      r = k * 4;
    const x = verts[p],
      y = verts[p + 1],
      z = verts[p + 2];
    const ax = verts[q] - x,
      ay = verts[q + 1] - y,
      az = verts[q + 2] - z;
    const bx = verts[r] - x,
      by = verts[r + 1] - y,
      bz = verts[r + 2] - z;
    const det = ax * by - ay * bx;
    if (Math.abs(det) < 1e-10) return;
    const left = Math.max(0, Math.ceil(x + Math.min(0, ax, bx)));
    const right = Math.min(width - 1, Math.floor(x + Math.max(0, ax, bx)));
    const bottom = Math.min(height - 1, Math.floor(y + Math.max(0, ay, by)));
    const top = Math.max(0, Math.ceil(y + Math.min(0, ay, by)));
    if (left > right || top > bottom) return;
    const nx = ay * bz - az * by,
      ny = az * bx - ax * bz;
    const light =
      (Math.sign(det) * (-0.24 * nx - 0.52 * ny + 0.81 * det)) /
      Math.sqrt(nx * nx + ny * ny + det * det);
    const shade = 0.77 + 0.25 * light;
    const v = verts[p + 3],
      dv = verts[q + 3] - v,
      dw = verts[r + 3] - v;
    const da = by / det,
      db = -ay / det;
    for (let py = top; py <= bottom; py++) {
      let f = ((left - x) * by - (py - y) * bx) / det;
      let g = ((py - y) * ax - (left - x) * ay) / det;
      for (let px = left; px <= right; px++, f += da, g += db) {
        const h = 1 - f - g;
        if (f < -1e-6 || g < -1e-6 || h < -1e-6) continue;
        const index = py * width + px;
        const d = z + f * az + g * bz;
        if (d < depth[index]) continue;
        depth[index] = d;
        pick[index] = h >= f && h >= g ? i : f >= g ? j : k;
        const t = spread ? (v + f * dv + g * dw - palette.low) / spread : 0.5;
        const c = 3 * clamp(Math.round(255 * t), 0, 255);
        const off = 4 * index;
        const colour = palette.table;
        image[off] = (Number.isNaN(v) ? 177 : colour[c]) * shade;
        image[off + 1] = (Number.isNaN(v) ? 187 : colour[c + 1]) * shade;
        image[off + 2] = (Number.isNaN(v) ? 195 : colour[c + 2]) * shade;
        image[off + 3] = 255;
      }
    }
  }

  for (let i = 0; i < rows.length - 1; i++) {
    if (rows[i].end || (focus !== null && rows[i].part !== focus)) continue;
    const row = rows[i];
    for (let j = 0; j < row.segments; j++) {
      if (hidden(row, j)) continue;
      if (row.regions && row.regions[j % row.n] !== row.regions[(j + 1) % row.n]) continue;
      const u = i * a + j,
        v = i * a + ((j + 1) % row.segments);
      triangle(u, v, u + a);
      triangle(u + a, v, v + a);
    }
  }

  function drawEdge(i, j, opacity) {
    const p = 4 * i,
      q = 4 * j;
    const count = Math.ceil(
      Math.max(Math.abs(verts[p] - verts[q]), Math.abs(verts[p + 1] - verts[q + 1])),
    );
    for (let n = 0; n < count; n++) {
      const t = n / count;
      const x = Math.round(verts[p] * (1 - t) + verts[q] * t);
      const y = Math.round(verts[p + 1] * (1 - t) + verts[q + 1] * t);
      const z = verts[p + 2] * (1 - t) + verts[q + 2] * t;
      const index = y * width + x;
      if (x < 0 || x >= width || y < 0 || y >= height) continue;
      if (z + 1.5 < depth[index] || pick[index] < 0) continue;
      for (let c = 0; c < 3; c++) image[4 * index + c] *= opacity;
    }
  }
  if (!interactive) {
    for (let i = 0; i < rows.length; i++) {
      const row = rows[i];
      if (focus !== null && row.part !== focus) continue;
      if (view.landEdges && !row.end) {
        for (const j of view.landEdges)
          if (!hidden(row, j)) drawEdge(i * a + j, (i + 1) * a + j, 0.62);
      }
      if (row.regions && !row.end) {
        for (let j = 0; j < row.segments; j++) {
          if (!hidden(row, j) && row.regions[j % row.n] !== row.regions[(j + 1) % row.n])
            drawEdge(i * a + j, (i + 1) * a + j, 0.67);
        }
      }
      const joint = i > 0 && rows[i].part !== rows[i - 1].part;
      if (
        joint ||
        (s.wire && (!view.samples || rows[i].local % view.samples === 0 || i === rows.length - 1))
      ) {
        for (let j = 0; j < row.segments; j++)
          if (!hidden(row, j))
            drawEdge(i * a + j, i * a + ((j + 1) % row.segments), joint ? 0.52 : 0.76);
      }
    }
  }
  s.raster = { ctx, width, height, dpi, verts, pick, frame, depth, focus };
  selection(s);
}

function selection(s) {
  if (!s.raster) return;
  const { ctx, width, dpi, verts, depth, frame } = s.raster;
  ctx.putImageData(frame, 0, 0);
  const a = s.segments;
  const point = 4 * (s.row * a + s.angle);
  const x = verts[point],
    y = verts[point + 1];
  const behind = depth[Math.round(y) * width + Math.round(x)] - verts[point + 2] > 3;
  ctx.save();
  if (behind) ctx.setLineDash([2 * dpi, 2 * dpi]);
  ctx.beginPath();
  ctx.arc(x, y, 5 * dpi, 0, TAU);
  ctx.lineWidth = 4 * dpi;
  ctx.strokeStyle = "#16304a";
  ctx.stroke();
  ctx.lineWidth = 2 * dpi;
  ctx.strokeStyle = "#fff";
  ctx.stroke();
  ctx.restore();
  document.getElementById("stationLabel").textContent = behind ? "Sample · far side" : "Selected sample";
}
