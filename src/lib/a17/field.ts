/**
 * Plate fields for the observatory. Every surface is named.
 * Residual height is never reported as physical depth.
 */
import {
  applyPlateTransform,
  brownForward,
  brownInverse,
  type Brown,
  curvatureRgb,
  evalAffine,
  evalFwd,
  evalInv,
  expandHull,
  convexHull,
  fitAffine,
  fitBidir,
  haversineKm,
  historicalMinPoints,
  invJacobianDet,
  menger,
  monge,
  mongeField,
  pcaLegacy,
  pointInPoly,
  smoothMasked,
  sphereCurvature,
  symmetricLimit,
  wgs84Curvature,
  type Bidir,
  type LL,
  type XY,
} from "./kernel";

export type SurfaceId = "plane" | "residual" | "sphere" | "ellipsoid";
export type QuantityId = "kappa_parallel" | "kappa_meridian" | "legacy_pca" | "H" | "K" | "k1" | "k2";
export type BenchId = "plane" | "dome" | "bowl" | "cylinder" | "saddle";

export type Landmark = {
  id: string;
  name: string;
  x: number;
  y: number;
  homeX: number;
  homeY: number;
  lon: number;
  lat: number;
  fit: boolean;
  withhold: boolean;
  vertex: boolean;
  source: "historical" | "visitor";
  ready: boolean;
};

export type PlateTransform = {
  cropX: number;
  cropY: number;
  rotationDeg: number;
  scale: number;
  tx: number;
  ty: number;
};

export const IDENTITY_TRANSFORM: PlateTransform = {
  cropX: 0,
  cropY: 0,
  rotationDeg: 0,
  scale: 1,
  tx: 0,
  ty: 0,
};

export type FieldGrid = {
  cols: number;
  rows: number;
  minX: number;
  minY: number;
  maxX: number;
  maxY: number;
  values: Float32Array;
  vlim: number;
  clip: number;
  unit: string;
  label: string;
  caveat: string;
};

export type PointError = {
  id: string;
  name: string;
  lonErrDeg: number;
  latErrDeg: number;
  km: number;
  px: number;
};

export type StageModel = {
  domain: { minX: number; minY: number; maxX: number; maxY: number; yDown: boolean };
  graticule: { pts: XY[]; folded: boolean }[];
  safeHull: XY[];
  quiver: { x: number; y: number; dx: number; dy: number }[];
  grid: FieldGrid | null;
  ghosts: XY[];
  errors: string | null;
  trainFwdRmsDeg: number | null;
  trainInvRmsPx: number | null;
  roundtripOnMarksPx: number | null;
  roundtripOffMarksPx: number | null;
  foldNeg: number;
  foldSamples: number;
  minDet: number | null;
  loo: PointError[];
  looRmseKm: number | null;
  withheld: PointError[];
  withheldRmseKm: number | null;
  compare: null | {
    exploratory: boolean;
    outsideBounds: boolean;
    aKm: number | null;
    bKm: number | null;
    aPx: number | null;
    bPx: number | null;
    note: string;
  };
  excess: null | { angles: number[]; sum: number; excess: number; note: string };
  sampleAt: (x: number, y: number) => { value: number; lon: number | null; lat: number | null } | null;
};

const EMPTY: StageModel = {
  domain: { minX: 0, minY: 0, maxX: 1, maxY: 1, yDown: true },
  graticule: [],
  safeHull: [],
  quiver: [],
  grid: null,
  ghosts: [],
  errors: null,
  trainFwdRmsDeg: null,
  trainInvRmsPx: null,
  roundtripOnMarksPx: null,
  roundtripOffMarksPx: null,
  foldNeg: 0,
  foldSamples: 0,
  minDet: null,
  loo: [],
  looRmseKm: null,
  withheld: [],
  withheldRmseKm: null,
  compare: null,
  excess: null,
  sampleAt: () => null,
};

function rms(xs: number[]): number | null {
  if (!xs.length) return null;
  return Math.sqrt(xs.reduce((s, v) => s + v * v, 0) / xs.length);
}

function active(p: Landmark, allowHistorical: boolean): boolean {
  if (!p.ready || !p.fit || p.withhold) return false;
  if (p.source === "historical" && !allowHistorical) return false;
  return Number.isFinite(p.x) && Number.isFinite(p.y) && Number.isFinite(p.lon) && Number.isFinite(p.lat);
}

function caveat(surface: SurfaceId, quantity: QuantityId): { unit: string; label: string; caveat: string } {
  const kappa = quantity === "kappa_parallel" || quantity === "kappa_meridian";
  if (kappa) {
    return {
      unit: "1/px",
      label: quantity === "kappa_parallel" ? "Signed planar curvature of parallels" : "Signed planar curvature of meridians",
      caveat:
        "Curvature of the ink line on the film, in a y-up frame, positive when the line turns left as longitude or latitude increases. Not the curvature of a surface. Meusnier: a curve's curvature is not the normal curvature unless the section contains the normal.",
    };
  }
  if (surface === "plane") {
    return {
      unit: quantity === "K" ? "1/px²" : "1/px",
      label: "Film plane",
      caveat: "The selected surface is the film plane. H, K, and both principal curvatures are zero by that choice. H = 0 here really is flat, because K is zero too.",
    };
  }
  if (quantity === "legacy_pca") {
    if (surface !== "residual") {
      return {
        unit: "—",
        label: "Legacy PCA is not defined on this surface",
        caveat: "The historical estimator needs the synthetic residual-height cloud. It is not a property of the film plane, the sphere, or WGS84.",
      };
    }
    return {
      unit: "1/px",
      label: "Legacy PCA residual proxy",
      caveat:
        "mean(projection / distance²) on the synthetic residual-height point cloud. Approximately −H/2 for an isotropic smooth patch, so the historical red-negative legend is reversed for a camera-facing dome. Height is a fitting residual in pixels, not a depth.",
    };
  }
  if (surface === "sphere") {
    return {
      unit: quantity === "K" ? "1/km²" : "1/km",
      label: quantity === "K" ? "Gaussian curvature of the chosen sphere" : "Curvature of the chosen sphere",
      caveat: "Model-conditioned. The radius is yours. A camera-facing sphere has positive mean curvature 1/R. This photograph does not determine R.",
    };
  }
  if (surface === "ellipsoid") {
    return {
      unit: quantity === "K" ? "1/m²" : "1/m",
      label: "WGS84 model at the inferred latitude",
      caveat:
        "Principal curvatures of the historical helper's ellipsoid (a = 6378137 m, b = 6356752.3142 m). Not estimated from image shading or from residual height. Not independent evidence.",
    };
  }
  return {
    unit: quantity === "K" ? "1/px²" : "1/px",
    label: "Monge curvature of residual height",
    caveat:
      "Graph over the film of h = ||TPS − affine||, mean-centered, camera-facing convex-positive. The same synthetic height as the legacy proxy. Not a measured range, not a limb radius, not the Earth.",
  };
}

function pick(q: QuantityId, c: { H: number; K: number; k1: number; k2: number }, legacy: number | null): number {
  if (q === "H") return c.H;
  if (q === "K") return c.K;
  if (q === "k1") return c.k1;
  if (q === "k2") return c.k2;
  return legacy ?? NaN;
}

export function computePlate(opts: {
  points: Landmark[];
  allowHistorical: boolean;
  ghosts: XY[];
  lambda: number;
  lonStep: number;
  latStep: number;
  showGraticule: boolean;
  showDeform: boolean;
  showField: boolean;
  surface: SurfaceId;
  quantity: QuantityId;
  normal: 1 | -1;
  sigma: number;
  percentile: number;
  resolution: number;
  probeDeg: number;
  sphereRkm: number;
  plateW: number;
  plateH: number;
  doLoo: boolean;
  brown: Brown;
  compare: null | { lambdaB: number; undistortB: boolean; locked: boolean; maxAbs: { k1: number; k2: number; k3: number; p1: number; p2: number } };
}): StageModel {
  const domain = { minX: 0, minY: 0, maxX: opts.plateW, maxY: opts.plateH, yDown: true };
  const fit = opts.points.filter((p) => active(p, opts.allowHistorical));
  const held = opts.points.filter((p) => p.ready && p.withhold && (p.source === "visitor" || opts.allowHistorical));
  const base: StageModel = { ...EMPTY, domain, ghosts: opts.ghosts, sampleAt: () => null };
  if (fit.length < historicalMinPoints()) {
    return {
      ...base,
      errors: `The historical rule stands: ${historicalMinPoints()} landmarks in the fit. You have ${fit.length}. Withheld and unconfirmed points do not count.`,
    };
  }
  let model: Bidir;
  try {
    model = fitBidir(
      fit.map((p) => ({ x: p.x, y: p.y })),
      fit.map((p) => ({ lon: p.lon, lat: p.lat })),
      opts.lambda,
    );
  } catch (err) {
    return { ...base, errors: err instanceof Error ? err.message : "The thin-plate system could not be solved." };
  }
  const aff = fitAffine(
    fit.map((p) => ({ lon: p.lon, lat: p.lat })),
    fit.map((p) => ({ x: p.x, y: p.y })),
  );
  const fwdErr: number[] = [];
  const invErr: number[] = [];
  const onMark: number[] = [];
  for (const p of fit) {
    const g = evalFwd(model, p);
    fwdErr.push(Math.hypot(g.lon - p.lon, g.lat - p.lat));
    const back = evalInv(model, p);
    const d = Math.hypot(back.x - p.x, back.y - p.y);
    invErr.push(d);
    const round = evalInv(model, g);
    onMark.push(Math.hypot(round.x - p.x, round.y - p.y));
  }
  const safeHullPts = convexHull(fit.map((p) => ({ x: p.x, y: p.y })));
  const safeHull = safeHullPts.length >= 3 ? expandHull(safeHullPts, 1.02) : [];
  const llPts = convexHull(fit.map((p) => ({ x: p.lon, y: p.lat })));
  const llHull = llPts.length >= 3 ? expandHull(llPts, 1.02) : [];

  const lons = fit.map((p) => p.lon);
  const lats = fit.map((p) => p.lat);
  const lon0 = Math.min(...lons) - 1;
  const lon1 = Math.max(...lons) + 1;
  const lat0 = Math.min(...lats) - 0.8;
  const lat1 = Math.max(...lats) + 0.8;

  const graticule: StageModel["graticule"] = [];
  if (opts.showGraticule) {
    const pushLine = (samples: LL[]) => {
      let run: XY[] = [];
      let folded = false;
      const flush = () => {
        if (run.length > 1) graticule.push({ pts: run, folded });
        run = [];
        folded = false;
      };
      for (const ll of samples) {
        const det = invJacobianDet(model, ll.lon, ll.lat);
        const xy = evalInv(model, ll);
        const inside = !safeHull.length || pointInPoly(xy, safeHull);
        if (!inside || det < 0) {
          if (det < 0 && inside) {
            folded = true;
            run.push(xy);
            flush();
          } else flush();
          continue;
        }
        run.push(xy);
      }
      flush();
    };
    const lonStep = Math.max(0.25, opts.lonStep);
    const latStep = Math.max(0.25, opts.latStep);
    for (let lon = Math.ceil(lon0 / lonStep) * lonStep; lon <= lon1 + 1e-6; lon += lonStep) {
      const samples: LL[] = [];
      for (let i = 0; i <= 36; i++) samples.push({ lon, lat: lat0 + ((lat1 - lat0) * i) / 36 });
      pushLine(samples);
    }
    for (let lat = Math.ceil(lat0 / latStep) * latStep; lat <= lat1 + 1e-6; lat += latStep) {
      const samples: LL[] = [];
      for (let i = 0; i <= 36; i++) samples.push({ lon: lon0 + ((lon1 - lon0) * i) / 36, lat });
      pushLine(samples);
    }
  }

  const quiver: StageModel["quiver"] = [];
  if (opts.showDeform) {
    for (let i = 0; i < 14; i++) {
      for (let j = 0; j < 14; j++) {
        const ll = { lon: lon0 + ((lon1 - lon0) * i) / 13, lat: lat0 + ((lat1 - lat0) * j) / 13 };
        if (llHull.length >= 3 && !pointInPoly({ x: ll.lon, y: ll.lat }, llHull)) continue;
        const tps = evalInv(model, ll);
        if (safeHull.length && !pointInPoly(tps, safeHull)) continue;
        const flat = evalAffine(aff, ll);
        quiver.push({ x: flat.x, y: flat.y, dx: tps.x - flat.x, dy: tps.y - flat.y });
      }
    }
  }

  let foldNeg = 0;
  let foldSamples = 0;
  let minDet: number | null = null;
  const off: number[] = [];
  for (let i = 0; i < 5; i++) {
    for (let j = 0; j < 5; j++) {
      const x = opts.plateW * (0.15 + 0.7 * (i / 4));
      const y = opts.plateH * (0.15 + 0.7 * (j / 4));
      if (safeHull.length && !pointInPoly({ x, y }, safeHull)) continue;
      const ll = evalFwd(model, { x, y });
      const back = evalInv(model, ll);
      off.push(Math.hypot(back.x - x, back.y - y));
      const det = invJacobianDet(model, ll.lon, ll.lat);
      foldSamples++;
      if (det < 0) foldNeg++;
      minDet = minDet == null ? det : Math.min(minDet, det);
    }
  }

  const score = (mdl: Bidir, pts: Landmark[]): PointError[] =>
    pts.map((p) => {
      const pred = evalFwd(mdl, p);
      const pix = evalInv(mdl, p);
      return {
        id: p.id,
        name: p.name,
        lonErrDeg: pred.lon - p.lon,
        latErrDeg: pred.lat - p.lat,
        km: haversineKm(p.lon, p.lat, pred.lon, pred.lat),
        px: Math.hypot(pix.x - p.x, pix.y - p.y),
      };
    });

  const withheld = score(model, held);
  let loo: PointError[] = [];
  if (opts.doLoo && fit.length <= 24) {
    loo = fit.map((left, i) => {
      const rest = fit.filter((_, j) => j !== i);
      const mdl = fitBidir(
        rest.map((p) => ({ x: p.x, y: p.y })),
        rest.map((p) => ({ lon: p.lon, lat: p.lat })),
        opts.lambda,
      );
      return score(mdl, [left])[0]!;
    });
  }

  let compare: StageModel["compare"] = null;
  if (opts.compare && held.length) {
    const b = opts.brown;
    const outside =
      Math.abs(b.k1) > opts.compare.maxAbs.k1 ||
      Math.abs(b.k2) > opts.compare.maxAbs.k2 ||
      Math.abs(b.k3) > opts.compare.maxAbs.k3 ||
      Math.abs(b.p1) > opts.compare.maxAbs.p1 ||
      Math.abs(b.p2) > opts.compare.maxAbs.p2;
    const src = opts.compare.undistortB
      ? fit.map((p) => ({ ...brownInverse(p, b), lon: p.lon, lat: p.lat }))
      : fit.map((p) => ({ x: p.x, y: p.y, lon: p.lon, lat: p.lat }));
    let bKm: number | null = null;
    let bPx: number | null = null;
    try {
      const mdlB = fitBidir(
        src.map((p) => ({ x: p.x, y: p.y })),
        src.map((p) => ({ lon: p.lon, lat: p.lat })),
        opts.compare.lambdaB,
      );
      const heldB = opts.compare.undistortB
        ? held.map((p) => ({ ...p, ...brownInverse(p, b) }))
        : held;
      const eb = score(mdlB, heldB);
      bKm = rms(eb.map((e) => e.km));
      bPx = rms(eb.map((e) => e.px));
    } catch {
      bKm = null;
    }
    compare = {
      exploratory: !opts.compare.locked,
      outsideBounds: opts.compare.locked && outside,
      aKm: rms(withheld.map((e) => e.km)),
      bKm,
      aPx: rms(withheld.map((e) => e.px)),
      bPx,
      note: opts.compare.undistortB
        ? "Model B refits landmarks after the experimental inverse distortion, without baking it into the plate."
        : "Model B is the same plate at a second regularization.",
    };
  }

  const vertices = opts.points.filter((p) => p.vertex && p.ready && (p.source === "visitor" || opts.allowHistorical));
  let excess: StageModel["excess"] = null;
  if (vertices.length === 3) {
    const ang = (A: Landmark, B: Landmark, C: Landmark) => {
      const u = (p: Landmark) => geocentric(p.lon, p.lat);
      const a = u(A);
      const b = u(B);
      const c = u(C);
      const ba = cross(b, a);
      const bc = cross(b, c);
      const num = dot(ba, bc);
      const den = Math.hypot(...ba) * Math.hypot(...bc) + 1e-12;
      return (Math.acos(Math.max(-1, Math.min(1, num / den))) * 180) / Math.PI;
    };
    const [A, B, C] = vertices;
    const angles = [ang(B!, A!, C!), ang(C!, B!, A!), ang(A!, C!, B!)];
    const sum = angles[0]! + angles[1]! + angles[2]!;
    excess = {
      angles,
      sum,
      excess: sum - 180,
      note: "Spherical excess of the historical geocentric construction on WGS84 positions. It is a property of that ellipsoid model. It is not evidence from the photograph.",
    };
  }

  let grid: FieldGrid | null = null;
  if (opts.showField) {
    grid = buildField({
      model,
      aff,
      safeHull: safeHull,
      llHull,
      plateW: opts.plateW,
      plateH: opts.plateH,
      surface: opts.surface,
      quantity: opts.quantity,
      normal: opts.normal,
      sigma: opts.sigma,
      percentile: opts.percentile,
      resolution: opts.resolution,
      probeDeg: opts.probeDeg,
      sphereRkm: opts.sphereRkm,
    });
  }

  const sampleAt = (x: number, y: number) => {
    if (!grid) return null;
    const c = Math.round(((x - grid.minX) / (grid.maxX - grid.minX)) * (grid.cols - 1));
    const r = Math.round(((y - grid.minY) / (grid.maxY - grid.minY)) * (grid.rows - 1));
    if (c < 0 || r < 0 || c >= grid.cols || r >= grid.rows) return null;
    const value = grid.values[r * grid.cols + c]!;
    let lon: number | null = null;
    let lat: number | null = null;
    try {
      const ll = evalFwd(model, { x, y });
      lon = ll.lon;
      lat = ll.lat;
    } catch {
      /* unfitted */
    }
    return { value, lon, lat };
  };

  return {
    domain,
    graticule,
    safeHull: safeHull,
    quiver,
    grid,
    ghosts: opts.ghosts,
    errors: null,
    trainFwdRmsDeg: rms(fwdErr),
    trainInvRmsPx: rms(invErr),
    roundtripOnMarksPx: rms(onMark) == null ? null : Math.max(...onMark),
    roundtripOffMarksPx: off.length ? Math.max(...off) : null,
    foldNeg,
    foldSamples,
    minDet,
    loo,
    looRmseKm: rms(loo.map((e) => e.km)),
    withheld,
    withheldRmseKm: rms(withheld.map((e) => e.km)),
    compare,
    excess,
    sampleAt,
  };
}

function buildField(opts: {
  model: Bidir;
  aff: { ax: [number, number, number]; ay: [number, number, number] };
  safeHull: XY[];
  llHull: XY[];
  plateW: number;
  plateH: number;
  surface: SurfaceId;
  quantity: QuantityId;
  normal: 1 | -1;
  sigma: number;
  percentile: number;
  resolution: number;
  probeDeg: number;
  sphereRkm: number;
}): FieldGrid {
  const meta = caveat(opts.surface, opts.quantity);
  const cols = Math.max(24, Math.min(160, Math.round(opts.resolution)));
  const rows = Math.max(24, Math.min(160, Math.round(opts.resolution * (opts.plateH / opts.plateW))));
  const values = new Float32Array(cols * rows);
  values.fill(NaN);
  const mask = new Uint8Array(cols * rows);
  const dx = opts.plateW / (cols - 1);
  const dy = opts.plateH / (rows - 1);
  const kappa = opts.quantity === "kappa_parallel" || opts.quantity === "kappa_meridian";

  if (opts.quantity === "legacy_pca") {
    if (opts.surface === "residual") {
      const n = Math.max(12, Math.min(36, Math.round(opts.resolution / 4)));
      const samples: { x: number; y: number; h: number }[] = [];
      for (let r = 0; r < n; r++) {
        for (let c = 0; c < n; c++) {
          const x = (opts.plateW * (c + 0.5)) / n;
          const y = (opts.plateH * (r + 0.5)) / n;
          if (opts.safeHull.length && !pointInPoly({ x, y }, opts.safeHull)) continue;
          const ll = evalFwd(opts.model, { x, y });
          if (opts.llHull.length >= 3 && !pointInPoly({ x: ll.lon, y: ll.lat }, opts.llHull)) continue;
          const warp = evalInv(opts.model, ll);
          const flat = evalAffine(opts.aff, ll);
          samples.push({ x: warp.x, y: warp.y, h: Math.hypot(warp.x - flat.x, warp.y - flat.y) });
        }
      }
      const mean = samples.reduce((s, p) => s + p.h, 0) / (samples.length || 1);
      const cloud = samples.map((p) => [p.x, p.y, p.h - mean]);
      const H = cloud.length >= 9 ? pcaLegacy(cloud, 9) : [];
      for (let s = 0; s < samples.length; s++) {
        const p = samples[s]!;
        const c = Math.round(p.x / dx);
        const r = Math.round(p.y / dy);
        if (c < 0 || r < 0 || c >= cols || r >= rows) continue;
        const i = r * cols + c;
        mask[i] = 1;
        const next = H[s] ?? NaN;
        values[i] = Number.isFinite(values[i]!) ? (values[i]! + next) / 2 : next;
      }
    }
  } else if (kappa || opts.surface === "plane" || opts.surface === "sphere" || opts.surface === "ellipsoid") {
    for (let r = 0; r < rows; r++) {
      for (let c = 0; c < cols; c++) {
        const x = c * dx;
        const y = r * dy;
        const i = r * cols + c;
        if (opts.safeHull.length && !pointInPoly({ x, y }, opts.safeHull)) continue;
        mask[i] = 1;
        if (kappa) {
          const ll = evalFwd(opts.model, { x, y });
          const d = Math.max(0.05, opts.probeDeg);
          const a =
            opts.quantity === "kappa_parallel"
              ? evalInv(opts.model, { lon: ll.lon - d, lat: ll.lat })
              : evalInv(opts.model, { lon: ll.lon, lat: ll.lat - d });
          const mid = evalInv(opts.model, ll);
          const cxy =
            opts.quantity === "kappa_parallel"
              ? evalInv(opts.model, { lon: ll.lon + d, lat: ll.lat })
              : evalInv(opts.model, { lon: ll.lon, lat: ll.lat + d });
          values[i] = menger(a, mid, cxy, true);
        } else if (opts.surface === "plane") {
          values[i] = 0;
        } else if (opts.surface === "sphere") {
          values[i] = pick(opts.quantity, sphereCurvature(opts.sphereRkm, opts.normal), null);
        } else {
          const ll = evalFwd(opts.model, { x, y });
          values[i] = pick(opts.quantity, wgs84Curvature(ll.lat, opts.normal), null);
        }
      }
    }
  } else {
    const h = new Float64Array(cols * rows);
    const valid: number[] = [];
    for (let r = 0; r < rows; r++) {
      for (let c = 0; c < cols; c++) {
        const x = c * dx;
        const y = r * dy;
        const i = r * cols + c;
        if (opts.safeHull.length && !pointInPoly({ x, y }, opts.safeHull)) continue;
        const ll = evalFwd(opts.model, { x, y });
        if (opts.llHull.length >= 3 && !pointInPoly({ x: ll.lon, y: ll.lat }, opts.llHull)) continue;
        const warp = evalInv(opts.model, ll);
        const flat = evalAffine(opts.aff, ll);
        h[i] = Math.hypot(warp.x - flat.x, warp.y - flat.y);
        mask[i] = 1;
        valid.push(h[i]!);
      }
    }
    const mean = valid.reduce((s, v) => s + v, 0) / (valid.length || 1);
    for (let i = 0; i < h.length; i++) if (mask[i]) h[i]! -= mean;
    const field = mongeField(h, cols, rows, mask, dx, dy, opts.normal);
    const src = opts.quantity === "K" ? field.K : opts.quantity === "k1" ? field.k1 : opts.quantity === "k2" ? field.k2 : field.H;
    values.set(src);
  }

  const smoothed = opts.sigma > 0 && opts.surface !== "sphere" && opts.surface !== "ellipsoid" && opts.surface !== "plane"
    ? smoothMasked(values, mask, cols, rows, opts.sigma)
    : values;
  const lim = symmetricLimit(smoothed, opts.percentile);
  return {
    cols,
    rows,
    minX: 0,
    minY: 0,
    maxX: opts.plateW,
    maxY: opts.plateH,
    values: smoothed,
    vlim: lim.vlim,
    clip: lim.clipped,
    ...meta,
  };
}

function geocentric(lonDeg: number, latDeg: number): [number, number, number] {
  const a = 6378137;
  const b = 6356752.3142;
  const lon = (lonDeg * Math.PI) / 180;
  const lat = (latDeg * Math.PI) / 180;
  const e2 = 1 - (b / a) ** 2;
  const N = a / Math.sqrt(1 - e2 * Math.sin(lat) ** 2);
  const x = N * Math.cos(lat) * Math.cos(lon);
  const y = N * Math.cos(lat) * Math.sin(lon);
  const z = (b * b / (a * a)) * N * Math.sin(lat);
  const n = Math.hypot(x, y, z) + 1e-12;
  return [x / n, y / n, z / n];
}
function cross(u: number[], v: number[]): [number, number, number] {
  return [u[1]! * v[2]! - u[2]! * v[1]!, u[2]! * v[0]! - u[0]! * v[2]!, u[0]! * v[1]! - u[1]! * v[0]!];
}
function dot(u: number[], v: number[]): number {
  return u[0]! * v[0]! + u[1]! * v[1]! + u[2]! * v[2]!;
}

export function computeBench(opts: {
  bench: BenchId;
  quantity: QuantityId;
  normal: 1 | -1;
  R: number;
  resolution: number;
}): StageModel {
  const n = Math.max(24, Math.min(80, Math.round(opts.resolution)));
  const values = new Float32Array(n * n);
  const R = opts.R;
  const deriv = (x: number, y: number) => {
    if (opts.bench === "plane") return { hx: 0, hy: 0, hxx: 0, hxy: 0, hyy: 0, h: 0 };
    if (opts.bench === "dome") return { hx: -x / R, hy: -y / R, hxx: -1 / R, hxy: 0, hyy: -1 / R, h: -(x * x + y * y) / (2 * R) };
    if (opts.bench === "bowl") return { hx: x / R, hy: y / R, hxx: 1 / R, hxy: 0, hyy: 1 / R, h: (x * x + y * y) / (2 * R) };
    if (opts.bench === "cylinder") return { hx: -x / R, hy: 0, hxx: -1 / R, hxy: 0, hyy: 0, h: -(x * x) / (2 * R) };
    return { hx: x / R, hy: -y / R, hxx: 1 / R, hxy: 0, hyy: -1 / R, h: (x * x - y * y) / (2 * R) };
  };
  const kappa = opts.quantity === "kappa_parallel" || opts.quantity === "kappa_meridian";
  if (!kappa && opts.quantity !== "legacy_pca") {
    for (let r = 0; r < n; r++) {
      for (let c = 0; c < n; c++) {
        const x = -1 + (2 * c) / (n - 1);
        const y = 1 - (2 * r) / (n - 1);
        const d = deriv(x, y);
        values[r * n + c] = pick(opts.quantity, monge(d.hx, d.hy, d.hxx, d.hxy, d.hyy, opts.normal), null);
      }
    }
  } else if (opts.quantity === "legacy_pca") {
    const m = 19;
    const cloud: number[][] = [];
    const locs: { r: number; c: number }[] = [];
    for (let r = 0; r < m; r++) {
      for (let c = 0; c < m; c++) {
        const x = -1 + (2 * c) / (m - 1);
        const y = 1 - (2 * r) / (m - 1);
        cloud.push([x, y, deriv(x, y).h]);
        locs.push({
          r: Math.round(((1 - y) / 2) * (n - 1)),
          c: Math.round(((x + 1) / 2) * (n - 1)),
        });
      }
    }
    const H = pcaLegacy(cloud, 9);
    values.fill(NaN);
    H.forEach((v, i) => {
      const loc = locs[i]!;
      values[loc.r * n + loc.c] = v;
    });
  } else {
    values.fill(NaN);
  }
  const lim = symmetricLimit(values, 100);
  const meta = kappa
    ? {
        unit: "—",
        label: "No graticule on the bench",
        caveat: "Planar graticule curvature belongs to a map. This bench is a graph z = h(x, y) with no geography.",
      }
    : opts.quantity === "legacy_pca"
      ? {
          unit: "1/unit",
          label: "Legacy PCA on the bench graph",
          caveat: "Same estimator as the historical heatmap. Compare its sign with corrected H on the dome.",
        }
      : {
          unit: opts.quantity === "K" ? "1/unit²" : "1/unit",
          label: "Analytic Monge field",
          caveat: "Closed-form derivatives of the chosen graph. Camera-facing, convex-positive. Flip the normal and watch H change sign while K does not.",
        };
  const grid: FieldGrid = {
    cols: n,
    rows: n,
    minX: -1,
    minY: -1,
    maxX: 1,
    maxY: 1,
    values,
    vlim: lim.vlim,
    clip: lim.clipped,
    ...meta,
  };
  return {
    ...EMPTY,
    domain: { minX: -1, minY: -1, maxX: 1, maxY: 1, yDown: false },
    grid,
    sampleAt: (x, y) => {
      const c = Math.round(((x + 1) / 2) * (n - 1));
      const r = Math.round(((1 - y) / 2) * (n - 1));
      if (c < 0 || r < 0 || c >= n || r >= n) return null;
      return { value: values[r * n + c]!, lon: null, lat: null };
    },
  };
}

export function paintField(grid: FieldGrid, alpha = 148): HTMLCanvasElement {
  const canvas = document.createElement("canvas");
  canvas.width = grid.cols;
  canvas.height = grid.rows;
  const ctx = canvas.getContext("2d");
  if (!ctx) return canvas;
  const img = ctx.createImageData(grid.cols, grid.rows);
  for (let i = 0; i < grid.values.length; i++) {
    const v = grid.values[i]!;
    const o = i * 4;
    if (!Number.isFinite(v)) {
      img.data[o + 3] = 0;
      continue;
    }
    const [r, g, b] = curvatureRgb(v, grid.vlim);
    img.data[o] = r;
    img.data[o + 1] = g;
    img.data[o + 2] = b;
    img.data[o + 3] = alpha;
  }
  ctx.putImageData(img, 0, 0);
  return canvas;
}

export function transformedGhosts(points: Landmark[], t: PlateTransform): XY[] {
  return points.filter((p) => p.source === "historical").map((p) => applyPlateTransform({ x: p.homeX, y: p.homeY }, t));
}

export function bakeBrown(points: Landmark[], brown: Brown, dir: "apply" | "remove"): { points: Landmark[]; roundtrip: number } {
  let worst = 0;
  const next = points.map((p) => {
    const moved = dir === "apply" ? brownForward(p, brown) : brownInverse(p, brown);
    const back = dir === "apply" ? brownInverse(moved, brown) : brownForward(moved, brown);
    worst = Math.max(worst, Math.hypot(back.x - p.x, back.y - p.y));
    return { ...p, x: moved.x, y: moved.y };
  });
  return { points: next, roundtrip: worst };
}

export function toCsv(points: Landmark[]): string {
  const lines = ["name,x_px,y_px,lon_deg,lat_deg"];
  for (const p of points) lines.push([p.name, p.x, p.y, p.lon, p.lat].join(","));
  return lines.join("\n");
}

export function fromCsv(text: string): Landmark[] {
  const lines = text.trim().split(/\r?\n/).slice(1);
  return lines.filter(Boolean).map((line, i) => {
    const [name, x, y, lon, lat] = line.split(",");
    return {
      id: `csv-${i}`,
      name: name || `P${i + 1}`,
      x: Number(x),
      y: Number(y),
      homeX: Number(x),
      homeY: Number(y),
      lon: Number(lon),
      lat: Number(lat),
      fit: true,
      withhold: false,
      vertex: false,
      source: "visitor" as const,
      ready: [x, y, lon, lat].every((v) => Number.isFinite(Number(v))),
    };
  });
}
