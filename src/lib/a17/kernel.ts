/**
 * A17-R1 numerical kernel.
 * Browser-side twin of python/a17_reference.py and of the historical TPS
 * solver in legacy/apollo17-xtrinsic. Synthetic residual height is not depth.
 * Zero Brown–Conrady coefficients are an ideal pinhole, not a calibration.
 */

export type XY = { x: number; y: number };
export type LL = { lon: number; lat: number };

export type Tps1 = {
  ctrl: XY[];
  w: number[];
  a: [number, number, number];
};

export type Bidir = {
  lambda: number;
  fwdLon: Tps1;
  fwdLat: Tps1;
  invX: Tps1;
  invY: Tps1;
};

export type Monge = { H: number; K: number; k1: number; k2: number };

const HISTORICAL_MIN_POINTS = 6;

export function historicalMinPoints(): number {
  return HISTORICAL_MIN_POINTS;
}

function U(r2: number): number {
  if (r2 === 0) return 0;
  return r2 * Math.log(r2 + 1e-300);
}

/** Partial-pivot LU. Same mathematical system as numpy.linalg.solve. */
export function solveLinear(A: number[][], b: number[]): number[] {
  const n = b.length;
  const M = A.map((row, i) => row.concat(b[i]!));
  for (let k = 0; k < n; k++) {
    let piv = k;
    let best = Math.abs(M[k]![k]!);
    for (let i = k + 1; i < n; i++) {
      const v = Math.abs(M[i]![k]!);
      if (v > best) {
        best = v;
        piv = i;
      }
    }
    if (best === 0 || !Number.isFinite(best)) {
      throw new Error("TPS system is singular at this regularization.");
    }
    if (piv !== k) {
      const tmp = M[k]!;
      M[k] = M[piv]!;
      M[piv] = tmp;
    }
    const diag = M[k]![k]!;
    for (let i = k + 1; i < n; i++) {
      const f = M[i]![k]! / diag;
      for (let j = k + 1; j <= n; j++) M[i]![j]! -= f * M[k]![j]!;
    }
  }
  const x = new Array<number>(n);
  for (let i = n - 1; i >= 0; i--) {
    let s = M[i]![n]!;
    for (let j = i + 1; j < n; j++) s -= M[i]![j]! * x[j]!;
    x[i] = s / M[i]![i]!;
  }
  return x;
}

export function fitTps(ctrl: XY[], values: number[], lambda: number): Tps1 {
  const n = ctrl.length;
  if (n < 3) throw new Error("TPS needs at least three sites.");
  if (values.length !== n) throw new Error("TPS value count does not match sites.");
  const K: number[][] = Array.from({ length: n }, () => new Array<number>(n).fill(0));
  for (let i = 0; i < n; i++) {
    for (let j = 0; j < n; j++) {
      const dx = ctrl[i]!.x - ctrl[j]!.x;
      const dy = ctrl[i]!.y - ctrl[j]!.y;
      K[i]![j] = U(dx * dx + dy * dy);
    }
  }
  const N = n + 3;
  const A: number[][] = Array.from({ length: N }, () => new Array<number>(N).fill(0));
  for (let i = 0; i < n; i++) {
    for (let j = 0; j < n; j++) A[i]![j] = K[i]![j]! + (i === j ? lambda : 0);
    A[i]![n] = 1;
    A[i]![n + 1] = ctrl[i]!.x;
    A[i]![n + 2] = ctrl[i]!.y;
    A[n]![i] = 1;
    A[n + 1]![i] = ctrl[i]!.x;
    A[n + 2]![i] = ctrl[i]!.y;
  }
  const sol = solveLinear(A, values.concat([0, 0, 0]));
  return {
    ctrl: ctrl.map((p) => ({ x: p.x, y: p.y })),
    w: sol.slice(0, n),
    a: [sol[n]!, sol[n + 1]!, sol[n + 2]!],
  };
}

export function evalTps(model: Tps1, q: XY): number {
  let s = model.a[0] + model.a[1] * q.x + model.a[2] * q.y;
  const { ctrl, w } = model;
  for (let i = 0; i < ctrl.length; i++) {
    const dx = q.x - ctrl[i]!.x;
    const dy = q.y - ctrl[i]!.y;
    s += w[i]! * U(dx * dx + dy * dy);
  }
  return s;
}

export function evalTpsMany(model: Tps1, qs: XY[]): number[] {
  return qs.map((q) => evalTps(model, q));
}

export function fitBidir(xy: XY[], ll: LL[], lambda: number): Bidir {
  if (xy.length < HISTORICAL_MIN_POINTS) {
    throw new Error(`The historical fit refuses fewer than ${HISTORICAL_MIN_POINTS} landmarks.`);
  }
  return {
    lambda,
    fwdLon: fitTps(xy, ll.map((p) => p.lon), lambda),
    fwdLat: fitTps(xy, ll.map((p) => p.lat), lambda),
    invX: fitTps(
      ll.map((p) => ({ x: p.lon, y: p.lat })),
      xy.map((p) => p.x),
      lambda,
    ),
    invY: fitTps(
      ll.map((p) => ({ x: p.lon, y: p.lat })),
      xy.map((p) => p.y),
      lambda,
    ),
  };
}

export function evalFwd(model: Bidir, q: XY): LL {
  return { lon: evalTps(model.fwdLon, q), lat: evalTps(model.fwdLat, q) };
}

export function evalInv(model: Bidir, q: LL): XY {
  const s = { x: q.lon, y: q.lat };
  return { x: evalTps(model.invX, s), y: evalTps(model.invY, s) };
}

/** Derivatives of one TPS with respect to its two input coordinates. */
export function tpsGrad(model: Tps1, q: XY): [number, number] {
  let dxs = model.a[1];
  let dys = model.a[2];
  const { ctrl, w } = model;
  for (let i = 0; i < ctrl.length; i++) {
    const dx = q.x - ctrl[i]!.x;
    const dy = q.y - ctrl[i]!.y;
    const r2 = dx * dx + dy * dy;
    if (r2 === 0) continue;
    const s = Math.log(r2) + 1;
    dxs += w[i]! * (2 * dx * s);
    dys += w[i]! * (2 * dy * s);
  }
  return [dxs, dys];
}

/** det d(x,y)/d(lon,lat). Negative means the inverse graticule has folded. */
export function invJacobianDet(model: Bidir, lon: number, lat: number): number {
  const q = { x: lon, y: lat };
  const [xLon, xLat] = tpsGrad(model.invX, q);
  const [yLon, yLat] = tpsGrad(model.invY, q);
  return xLon * yLat - xLat * yLon;
}

export function fitAffine(ll: LL[], xy: XY[]): { ax: [number, number, number]; ay: [number, number, number] } {
  // Normal equations for [lon, lat, 1] → pixel. n ≤ a few dozen.
  const ata = [
    [0, 0, 0],
    [0, 0, 0],
    [0, 0, 0],
  ];
  const btx = [0, 0, 0];
  const bty = [0, 0, 0];
  for (let i = 0; i < ll.length; i++) {
    const row = [ll[i]!.lon, ll[i]!.lat, 1];
    for (let r = 0; r < 3; r++) {
      btx[r]! += row[r]! * xy[i]!.x;
      bty[r]! += row[r]! * xy[i]!.y;
      for (let c = 0; c < 3; c++) ata[r]![c]! += row[r]! * row[c]!;
    }
  }
  const ax = solveLinear(
    ata.map((r) => r.slice()),
    btx.slice(),
  );
  const ay = solveLinear(
    ata.map((r) => r.slice()),
    bty.slice(),
  );
  return {
    ax: [ax[0]!, ax[1]!, ax[2]!],
    ay: [ay[0]!, ay[1]!, ay[2]!],
  };
}

export function evalAffine(aff: { ax: [number, number, number]; ay: [number, number, number] }, q: LL): XY {
  return {
    x: aff.ax[0] * q.lon + aff.ax[1] * q.lat + aff.ax[2],
    y: aff.ay[0] * q.lon + aff.ay[1] * q.lat + aff.ay[2],
  };
}

/** Historical LOO distance: sphere of radius 6371 km, not WGS84. */
export function haversineKm(lon1: number, lat1: number, lon2: number, lat2: number): number {
  const R = 6371;
  const r = Math.PI / 180;
  const dlat = (lat2 - lat1) * r;
  const dlon = (lon2 - lon1) * r;
  const a =
    Math.sin(dlat / 2) ** 2 +
    Math.cos(lat1 * r) * Math.cos(lat2 * r) * Math.sin(dlon / 2) ** 2;
  return R * 2 * Math.atan2(Math.sqrt(a), Math.sqrt(Math.max(0, 1 - a)));
}

/**
 * Graph z = h(x,y).
 * normalSign +1: camera-facing (+z), convex-positive.
 * A dome bulging toward the camera has H = +1/R.
 * Flip negates H, k1, k2 and preserves K.
 */
export function monge(hx: number, hy: number, hxx: number, hxy: number, hyy: number, normalSign = 1): Monge {
  const w2 = 1 + hx * hx + hy * hy;
  const w = Math.sqrt(w2);
  const num = (1 + hy * hy) * hxx - 2 * hx * hy * hxy + (1 + hx * hx) * hyy;
  const hUp = num / (2 * w * w * w);
  const H = normalSign * -hUp;
  const K = (hxx * hyy - hxy * hxy) / (w2 * w2);
  const disc = Math.max(0, H * H - K);
  const s = Math.sqrt(disc);
  return { H, K, k1: H + s, k2: H - s };
}

function cov3(centered: number[][]): number[][] {
  const m = centered.length;
  const mu = [0, 0, 0];
  for (const p of centered) {
    mu[0]! += p[0]!;
    mu[1]! += p[1]!;
    mu[2]! += p[2]!;
  }
  mu[0]! /= m;
  mu[1]! /= m;
  mu[2]! /= m;
  const c = [
    [0, 0, 0],
    [0, 0, 0],
    [0, 0, 0],
  ];
  for (const p of centered) {
    const d = [p[0]! - mu[0]!, p[1]! - mu[1]!, p[2]! - mu[2]!];
    for (let i = 0; i < 3; i++) for (let j = 0; j < 3; j++) c[i]![j]! += d[i]! * d[j]!;
  }
  const d = m - 1;
  for (let i = 0; i < 3; i++) for (let j = 0; j < 3; j++) c[i]![j]! /= d;
  return c;
}

/** Symmetric 3×3 Jacobi. Returns eigenvalues ascending and orthonormal columns. */
function eigh3(m: number[][]): { evals: number[]; evecs: number[][] } {
  const a = m.map((r) => r.slice());
  const v = [
    [1, 0, 0],
    [0, 1, 0],
    [0, 0, 1],
  ];
  for (let iter = 0; iter < 16; iter++) {
    let p = 0;
    let q = 1;
    let best = Math.abs(a[0]![1]!);
    if (Math.abs(a[0]![2]!) > best) {
      best = Math.abs(a[0]![2]!);
      p = 0;
      q = 2;
    }
    if (Math.abs(a[1]![2]!) > best) {
      best = Math.abs(a[1]![2]!);
      p = 1;
      q = 2;
    }
    if (best < 1e-15) break;
    const app = a[p]![p]!;
    const aqq = a[q]![q]!;
    const apq = a[p]![q]!;
    const tau = (aqq - app) / (2 * apq);
    const t = Math.sign(tau || 1) / (Math.abs(tau) + Math.sqrt(1 + tau * tau));
    const c = 1 / Math.sqrt(1 + t * t);
    const s = t * c;
    const app2 = c * c * app - 2 * s * c * apq + s * s * aqq;
    const aqq2 = s * s * app + 2 * s * c * apq + c * c * aqq;
    a[p]![p] = app2;
    a[q]![q] = aqq2;
    a[p]![q] = 0;
    a[q]![p] = 0;
    for (let r = 0; r < 3; r++) {
      if (r === p || r === q) continue;
      const arp = a[r]![p]!;
      const arq = a[r]![q]!;
      a[r]![p] = c * arp - s * arq;
      a[p]![r] = a[r]![p]!;
      a[r]![q] = s * arp + c * arq;
      a[q]![r] = a[r]![q]!;
    }
    for (let r = 0; r < 3; r++) {
      const vip = v[r]![p]!;
      const viq = v[r]![q]!;
      v[r]![p] = c * vip - s * viq;
      v[r]![q] = s * vip + c * viq;
    }
  }
  const evals = [a[0]![0]!, a[1]![1]!, a[2]![2]!];
  const order = [0, 1, 2].sort((i, j) => evals[i]! - evals[j]!);
  return {
    evals: order.map((i) => evals[i]!),
    evecs: [0, 1, 2].map((row) => order.map((col) => v[row]![col]!)),
  };
}

/**
 * Historical estimator mean(proj/dist^2) with the PCA normal forced toward +z.
 * Approximately -H/2 on an isotropic smooth patch. The legacy legend
 * (negative = concave) is reversed for a dome facing the camera.
 */
export function pcaLegacy(points: number[][], k = 9): number[] {
  const n = points.length;
  const H = new Array<number>(n).fill(0);
  for (let i = 0; i < n; i++) {
    const d2 = new Array<number>(n);
    for (let j = 0; j < n; j++) {
      const dx = points[j]![0]! - points[i]![0]!;
      const dy = points[j]![1]! - points[i]![1]!;
      const dz = points[j]![2]! - points[i]![2]!;
      d2[j] = dx * dx + dy * dy + dz * dz;
    }
    const idx = d2.map((d, j) => j).sort((a, b) => d2[a]! - d2[b]! || a - b);
    const take = idx.slice(0, Math.min(k, n));
    const neighbors = take.slice(1).map((j) => points[j]!);
    if (neighbors.length < 3) continue;
    const centered = neighbors.map((p) => [
      p[0]! - points[i]![0]!,
      p[1]! - points[i]![1]!,
      p[2]! - points[i]![2]!,
    ]);
    const { evals, evecs } = eigh3(cov3(centered));
    let nx = evecs[0]![0]!;
    let ny = evecs[1]![0]!;
    let nz = evecs[2]![0]!;
    void evals;
    const norm = Math.hypot(nx, ny, nz) + 1e-12;
    nx /= norm;
    ny /= norm;
    nz /= norm;
    if (nz < 0) {
      nx = -nx;
      ny = -ny;
      nz = -nz;
    }
    let acc = 0;
    for (let t = 0; t < centered.length; t++) {
      const proj = centered[t]![0]! * nx + centered[t]![1]! * ny + centered[t]![2]! * nz;
      const distSq = d2[take[t + 1]!]! + 1e-10;
      acc += proj / distSq;
    }
    H[i] = acc / centered.length;
  }
  return H;
}

export type Brown = {
  cx: number;
  cy: number;
  scale: number;
  k1: number;
  k2: number;
  k3: number;
  p1: number;
  p2: number;
};

export function brownZero(cx: number, cy: number, scale: number): Brown {
  return { cx, cy, scale, k1: 0, k2: 0, k3: 0, p1: 0, p2: 0 };
}

export function brownIsIdeal(b: Brown): boolean {
  return b.k1 === 0 && b.k2 === 0 && b.k3 === 0 && b.p1 === 0 && b.p2 === 0;
}

/** Ideal film point → observed film point. Coefficients are experimental unless all zero. */
export function brownForward(p: XY, b: Brown): XY {
  const x = (p.x - b.cx) / b.scale;
  const y = (p.y - b.cy) / b.scale;
  const r2 = x * x + y * y;
  const r4 = r2 * r2;
  const r6 = r4 * r2;
  const radial = 1 + b.k1 * r2 + b.k2 * r4 + b.k3 * r6;
  const xd = x * radial + 2 * b.p1 * x * y + b.p2 * (r2 + 2 * x * x);
  const yd = y * radial + b.p1 * (r2 + 2 * y * y) + 2 * b.p2 * x * y;
  return { x: xd * b.scale + b.cx, y: yd * b.scale + b.cy };
}

export function brownInverse(p: XY, b: Brown, iters = 12): XY {
  if (brownIsIdeal(b)) return { x: p.x, y: p.y };
  let g = { x: p.x, y: p.y };
  for (let k = 0; k < iters; k++) {
    const f = brownForward(g, b);
    const eps = 1e-4;
    const fx = brownForward({ x: g.x + eps, y: g.y }, b);
    const fy = brownForward({ x: g.x, y: g.y + eps }, b);
    const j00 = (fx.x - f.x) / eps;
    const j10 = (fx.y - f.y) / eps;
    const j01 = (fy.x - f.x) / eps;
    const j11 = (fy.y - f.y) / eps;
    const rx = p.x - f.x;
    const ry = p.y - f.y;
    const det = j00 * j11 - j01 * j10;
    if (Math.abs(det) < 1e-14) break;
    g = {
      x: g.x + (j11 * rx - j01 * ry) / det,
      y: g.y + (-j10 * rx + j00 * ry) / det,
    };
  }
  return g;
}

/** Signed planar curvature (1/px) in a y-up frame. Positive turns left. */
export function menger(a: XY, b: XY, c: XY, yUp = true): number {
  const sy = yUp ? -1 : 1;
  const abx = b.x - a.x;
  const aby = sy * (b.y - a.y);
  const bcx = c.x - b.x;
  const bcy = sy * (c.y - b.y);
  const acx = c.x - a.x;
  const acy = sy * (c.y - a.y);
  const cross = abx * bcy - aby * bcx;
  const denom = Math.hypot(abx, aby) * Math.hypot(bcx, bcy) * Math.hypot(acx, acy);
  if (denom === 0) return 0;
  return (2 * cross) / denom;
}

export function convexHull(pts: XY[]): XY[] {
  const p = pts
    .map((q) => ({ x: q.x, y: q.y }))
    .sort((a, b) => a.x - b.x || a.y - b.y);
  if (p.length < 3) return p;
  const cross = (o: XY, a: XY, b: XY) => (a.x - o.x) * (b.y - o.y) - (a.y - o.y) * (b.x - o.x);
  const lower: XY[] = [];
  for (const pt of p) {
    while (lower.length >= 2 && cross(lower[lower.length - 2]!, lower[lower.length - 1]!, pt) <= 0) lower.pop();
    lower.push(pt);
  }
  const upper: XY[] = [];
  for (let i = p.length - 1; i >= 0; i--) {
    const pt = p[i]!;
    while (upper.length >= 2 && cross(upper[upper.length - 2]!, upper[upper.length - 1]!, pt) <= 0) upper.pop();
    upper.push(pt);
  }
  lower.pop();
  upper.pop();
  return lower.concat(upper);
}

export function expandHull(hull: XY[], scale: number): XY[] {
  let cx = 0;
  let cy = 0;
  for (const p of hull) {
    cx += p.x;
    cy += p.y;
  }
  cx /= hull.length;
  cy /= hull.length;
  return hull.map((p) => ({ x: cx + (p.x - cx) * scale, y: cy + (p.y - cy) * scale }));
}

export function pointInPoly(p: XY, poly: XY[]): boolean {
  let inside = false;
  for (let i = 0, j = poly.length - 1; i < poly.length; j = i++) {
    const a = poly[i]!;
    const b = poly[j]!;
    const hit = a.y > p.y !== b.y > p.y && p.x < ((b.x - a.x) * (p.y - a.y)) / (b.y - a.y + 0) + a.x;
    if (hit) inside = !inside;
  }
  return inside;
}

/** Central-difference Monge field. Outside the mask, and on its one-pixel rim, values are NaN. */
export function mongeField(
  h: Float64Array,
  width: number,
  height: number,
  mask: Uint8Array,
  dx: number,
  dy: number,
  normalSign: number,
): { H: Float32Array; K: Float32Array; k1: Float32Array; k2: Float32Array } {
  const N = width * height;
  const H = new Float32Array(N);
  const K = new Float32Array(N);
  const k1 = new Float32Array(N);
  const k2 = new Float32Array(N);
  H.fill(NaN);
  K.fill(NaN);
  k1.fill(NaN);
  k2.fill(NaN);
  for (let y = 1; y < height - 1; y++) {
    for (let x = 1; x < width - 1; x++) {
      const i = y * width + x;
      if (!mask[i] || !mask[i - 1] || !mask[i + 1] || !mask[i - width] || !mask[i + width]) continue;
      const hx = (h[i + 1]! - h[i - 1]!) / (2 * dx);
      const hy = (h[i + width]! - h[i - width]!) / (2 * dy);
      const hxx = (h[i + 1]! - 2 * h[i]! + h[i - 1]!) / (dx * dx);
      const hyy = (h[i + width]! - 2 * h[i]! + h[i - width]!) / (dy * dy);
      const hxy =
        (h[i + width + 1]! - h[i + width - 1]! - h[i - width + 1]! + h[i - width - 1]!) / (4 * dx * dy);
      const c = monge(hx, hy, hxx, hxy, hyy, normalSign);
      H[i] = c.H;
      K[i] = c.K;
      k1[i] = c.k1;
      k2[i] = c.k2;
    }
  }
  return { H, K, k1, k2 };
}

/** Normalized Gaussian, then hard-cut back to the mask so smoothing cannot bleed. */
export function smoothMasked(values: Float32Array, mask: Uint8Array, width: number, height: number, sigma: number): Float32Array {
  if (sigma <= 0) return values;
  const radius = Math.max(1, Math.ceil(3 * sigma));
  const ker = new Float64Array(radius * 2 + 1);
  let acc = 0;
  for (let i = -radius; i <= radius; i++) {
    const g = Math.exp(-(i * i) / (2 * sigma * sigma));
    ker[i + radius] = g;
    acc += g;
  }
  for (let i = 0; i < ker.length; i++) ker[i]! /= acc;
  const tmpV = new Float64Array(values.length);
  const tmpW = new Float64Array(values.length);
  const out = new Float32Array(values.length);
  out.fill(NaN);
  for (let y = 0; y < height; y++) {
    for (let x = 0; x < width; x++) {
      let sv = 0;
      let sw = 0;
      for (let k = -radius; k <= radius; k++) {
        const xx = x + k;
        if (xx < 0 || xx >= width) continue;
        const i = y * width + xx;
        const w = mask[i] && Number.isFinite(values[i]!) ? ker[k + radius]! : 0;
        if (w) {
          sv += w * values[i]!;
          sw += w;
        }
      }
      const i = y * width + x;
      tmpV[i] = sv;
      tmpW[i] = sw;
    }
  }
  for (let y = 0; y < height; y++) {
    for (let x = 0; x < width; x++) {
      const i = y * width + x;
      if (!mask[i]) continue;
      let sv = 0;
      let sw = 0;
      for (let k = -radius; k <= radius; k++) {
        const yy = y + k;
        if (yy < 0 || yy >= height) continue;
        const j = yy * width + x;
        sv += ker[k + radius]! * tmpV[j]!;
        sw += ker[k + radius]! * tmpW[j]!;
      }
      if (sw > 1e-8) out[i] = sv / sw;
    }
  }
  return out;
}

export function symmetricLimit(values: ArrayLike<number>, percentile: number): { vlim: number; finite: number; clipped: number } {
  const abs: number[] = [];
  for (let i = 0; i < values.length; i++) {
    const v = values[i]!;
    if (Number.isFinite(v)) abs.push(Math.abs(v));
  }
  if (!abs.length) return { vlim: 1, finite: 0, clipped: 0 };
  abs.sort((a, b) => a - b);
  const p = Math.min(100, Math.max(50, percentile));
  const idx = ((abs.length - 1) * p) / 100;
  const lo = Math.floor(idx);
  const hi = Math.min(abs.length - 1, lo + 1);
  const vlim = abs[lo]! + (abs[hi]! - abs[lo]!) * (idx - lo);
  const limit = vlim > 0 ? vlim : 1e-12;
  let clipped = 0;
  for (const a of abs) if (a > limit) clipped++;
  return { vlim: limit, finite: abs.length, clipped: clipped / abs.length };
}

/**
 * WGS84 radii from the historical helper's constants (a = 6378137 m, b = 6356752.3142 m).
 * This is the ellipsoid model, not a measurement on the photograph.
 * Outward normal, convex-positive: principal curvatures are positive.
 */
export function wgs84Curvature(latDeg: number, normalSign = 1): Monge {
  const a = 6378137;
  const b = 6356752.3142;
  const e2 = 1 - (b / a) ** 2;
  const s = Math.sin((latDeg * Math.PI) / 180);
  const den = 1 - e2 * s * s;
  const M = (a * (1 - e2)) / den ** 1.5;
  const Nv = a / Math.sqrt(den);
  const km = normalSign / M;
  const kv = normalSign / Nv;
  const H = (km + kv) / 2;
  const K = km * kv;
  return { H, K, k1: km, k2: kv };
}

export function sphereCurvature(radiusKm: number, normalSign = 1): Monge {
  const k = normalSign / radiusKm;
  return { H: k, K: k * k, k1: k, k2: k };
}

/** Declared plate transform: crop (subtract), rotate about the origin, scale, translate. */
export function applyPlateTransform(
  p: XY,
  t: { cropX: number; cropY: number; rotationDeg: number; scale: number; tx: number; ty: number },
): XY {
  const x = p.x - t.cropX;
  const y = p.y - t.cropY;
  const rad = (t.rotationDeg * Math.PI) / 180;
  const c = Math.cos(rad);
  const s = Math.sin(rad);
  return {
    x: t.scale * (c * x - s * y) + t.tx,
    y: t.scale * (s * x + c * y) + t.ty,
  };
}

export function invertPlateTransform(
  p: XY,
  t: { cropX: number; cropY: number; rotationDeg: number; scale: number; tx: number; ty: number },
): XY {
  const x = (p.x - t.tx) / t.scale;
  const y = (p.y - t.ty) / t.scale;
  const rad = (t.rotationDeg * Math.PI) / 180;
  const c = Math.cos(rad);
  const s = Math.sin(rad);
  return { x: c * x + s * y + t.cropX, y: -s * x + c * y + t.cropY };
}

export const CURVATURE_STOPS: { t: number; rgb: [number, number, number] }[] = [
  { t: 0, rgb: [183, 28, 28] },
  { t: 0.2, rgb: [239, 83, 80] },
  { t: 0.4, rgb: [255, 205, 210] },
  { t: 0.5, rgb: [255, 255, 255] },
  { t: 0.6, rgb: [187, 222, 251] },
  { t: 0.8, rgb: [66, 165, 245] },
  { t: 1, rgb: [13, 71, 161] },
];

export function curvatureRgb(v: number, vlim: number): [number, number, number] {
  const t = Math.max(0, Math.min(1, (v / (2 * vlim) + 0.5)));
  let i = 0;
  while (i < CURVATURE_STOPS.length - 2 && CURVATURE_STOPS[i + 1]!.t < t) i++;
  const a = CURVATURE_STOPS[i]!;
  const b = CURVATURE_STOPS[i + 1]!;
  const u = (t - a.t) / (b.t - a.t || 1);
  return [
    Math.round(a.rgb[0] + (b.rgb[0] - a.rgb[0]) * u),
    Math.round(a.rgb[1] + (b.rgb[1] - a.rgb[1]) * u),
    Math.round(a.rgb[2] + (b.rgb[2] - a.rgb[2]) * u),
  ];
}

export function finiteDifferenceDome(R = 10, n = 21, span = 1): Monge & { hx: number; hy: number; hxx: number; hyy: number; hxy: number } {
  const xs = Array.from({ length: n }, (_, i) => -span + (2 * span * i) / (n - 1));
  const dx = xs[1]! - xs[0]!;
  const hAt = (i: number, j: number) => {
    const x = xs[j]!;
    const y = xs[i]!;
    return -(x * x + y * y) / (2 * R);
  };
  const i = (n / 2) | 0;
  const j = i;
  const hx = (hAt(i, j + 1) - hAt(i, j - 1)) / (2 * dx);
  const hy = (hAt(i + 1, j) - hAt(i - 1, j)) / (2 * dx);
  const hxx = (hAt(i, j + 1) - 2 * hAt(i, j) + hAt(i, j - 1)) / (dx * dx);
  const hyy = (hAt(i + 1, j) - 2 * hAt(i, j) + hAt(i - 1, j)) / (dx * dx);
  const hxy = (hAt(i + 1, j + 1) - hAt(i + 1, j - 1) - hAt(i - 1, j + 1) + hAt(i - 1, j - 1)) / (4 * dx * dx);
  return { hx, hy, hxx, hyy, hxy, ...monge(hx, hy, hxx, hxy, hyy, 1) };
}
