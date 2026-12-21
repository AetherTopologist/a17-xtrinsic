import { describe, it } from "node:test";
import assert from "node:assert/strict";
import { readFileSync } from "node:fs";
import {
  brownForward,
  brownInverse,
  evalFwd,
  evalInv,
  finiteDifferenceDome,
  fitAffine,
  fitBidir,
  haversineKm,
  invJacobianDet,
  menger,
  monge,
  pcaLegacy,
} from "./kernel.ts";

const golden = JSON.parse(readFileSync(new URL("./golden.json", import.meta.url), "utf8")) as {
  lambda: number;
  points: { name: string; x_px: number; y_px: number; lon_deg: number; lat_deg: number }[];
  queries_xy: number[][];
  fwd: number[][];
  queries_ll: number[][];
  inv: number[][];
  jacobian_inv_det: number[];
  affine_x: number[];
  affine_y: number[];
  loo: { name: string; err_km: number; lon_err_deg: number; lat_err_deg: number }[];
  monge: { name: string; normal: number; hx: number; hy: number; hxx: number; hxy: number; hyy: number; H: number; K: number; k1: number; k2: number }[];
  pca: { points: number[][]; H: number[]; center_index: number; H_legacy_center: number };
  distortion: {
    cx: number;
    cy: number;
    scale: number;
    k1: number;
    k2: number;
    k3: number;
    p1: number;
    p2: number;
    ideal: number[][];
    distorted: number[][];
    recovered: number[][];
    identity: number[][];
  };
  planar_kappa: number;
  fd_dome: { H: number; K: number };
};

const close = (a: number, b: number, tol: number, msg: string) => {
  assert.ok(Math.abs(a - b) <= tol, `${msg}: ${a} vs ${b} (tol ${tol})`);
};

describe("A17 browser kernel against the Python reference", () => {
  const xy = golden.points.map((p) => ({ x: p.x_px, y: p.y_px }));
  const ll = golden.points.map((p) => ({ lon: p.lon_deg, lat: p.lat_deg }));
  const model = fitBidir(xy, ll, golden.lambda);

  it("matches historical forward and inverse evaluations", () => {
    golden.queries_xy.forEach((q, i) => {
      const g = evalFwd(model, { x: q[0]!, y: q[1]! });
      close(g.lon, golden.fwd[i]![0]!, 1e-6, `fwd lon ${i}`);
      close(g.lat, golden.fwd[i]![1]!, 1e-6, `fwd lat ${i}`);
    });
    golden.queries_ll.forEach((q, i) => {
      const g = evalInv(model, { lon: q[0]!, lat: q[1]! });
      close(g.x, golden.inv[i]![0]!, 1e-4, `inv x ${i}`);
      close(g.y, golden.inv[i]![1]!, 1e-4, `inv y ${i}`);
    });
  });

  it("matches inverse-Jacobian determinants", () => {
    golden.queries_ll.forEach((q, i) => {
      close(invJacobianDet(model, q[0]!, q[1]!), golden.jacobian_inv_det[i]!, 1e-6, `det ${i}`);
    });
  });

  it("matches the affine stabilizer", () => {
    const aff = fitAffine(ll, xy);
    golden.affine_x.forEach((v, i) => close(aff.ax[i]!, v, 1e-6, `ax ${i}`));
    golden.affine_y.forEach((v, i) => close(aff.ay[i]!, v, 1e-6, `ay ${i}`));
  });

  it("matches leave-one-out distances", () => {
    golden.loo.forEach((row, i) => {
      const mxy = xy.filter((_, j) => j !== i);
      const mll = ll.filter((_, j) => j !== i);
      const mdl = fitBidir(mxy, mll, golden.lambda);
      const pred = evalFwd(mdl, xy[i]!);
      const km = haversineKm(ll[i]!.lon, ll[i]!.lat, pred.lon, pred.lat);
      close(pred.lon - ll[i]!.lon, row.lon_err_deg, 1e-6, `loo lon ${row.name}`);
      close(pred.lat - ll[i]!.lat, row.lat_err_deg, 1e-6, `loo lat ${row.name}`);
      close(km, row.err_km, 1e-6, `loo km ${row.name}`);
    });
  });

  it("matches Monge signs, the saddle, and a normal flip", () => {
    for (const c of golden.monge) {
      const g = monge(c.hx, c.hy, c.hxx, c.hxy, c.hyy, c.normal);
      close(g.H, c.H, 1e-12, `${c.name} H n=${c.normal}`);
      close(g.K, c.K, 1e-12, `${c.name} K n=${c.normal}`);
      close(g.k1, c.k1, 1e-12, `${c.name} k1`);
      close(g.k2, c.k2, 1e-12, `${c.name} k2`);
    }
  });

  it("matches the legacy PCA estimator, including the reversed dome sign", () => {
    const H = pcaLegacy(golden.pca.points, 9);
    golden.pca.H.forEach((v, i) => close(H[i]!, v, 1e-8, `pca ${i}`));
    assert.ok(H[golden.pca.center_index]! < 0, "legacy PCA on a +z dome is negative");
  });

  it("matches experimental distortion and the ideal identity", () => {
    const b = golden.distortion;
    const brown = { cx: b.cx, cy: b.cy, scale: b.scale, k1: b.k1, k2: b.k2, k3: b.k3, p1: b.p1, p2: b.p2 };
    b.ideal.forEach((p, i) => {
      const d = brownForward({ x: p[0]!, y: p[1]! }, brown);
      close(d.x, b.distorted[i]![0]!, 1e-8, `dist x ${i}`);
      close(d.y, b.distorted[i]![1]!, 1e-8, `dist y ${i}`);
      const back = brownInverse(d, brown);
      close(back.x, p[0]!, 1e-6, `undistort x ${i}`);
      close(back.y, p[1]!, 1e-6, `undistort y ${i}`);
      const id = brownForward({ x: p[0]!, y: p[1]! }, { ...brown, k1: 0, k2: 0, k3: 0, p1: 0, p2: 0 });
      close(id.x, b.identity[i]![0]!, 1e-12, `ident x ${i}`);
    });
  });

  it("matches planar curvature and the finite-difference dome", () => {
    const k = menger({ x: 10, y: 0 }, { x: 0, y: -10 }, { x: -10, y: 0 }, true);
    // Python used y-up points (10,0),(0,10),(-10,0). In y-down storage that middle point is y = -10.
    close(k, golden.planar_kappa, 1e-12, "kappa");
    const fd = finiteDifferenceDome();
    close(fd.H, golden.fd_dome.H, 1e-10, "fd H");
    close(fd.K, golden.fd_dome.K, 1e-10, "fd K");
  });
});
