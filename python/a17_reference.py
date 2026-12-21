#!/usr/bin/env python3
"""Numerical reference for A17-R1.

Imports the unmodified historical TPS solver. Does not rewrite legacy files,
does not invent lens coefficients, and does not treat residual height as depth.

Writes:
  src/lib/a17/golden.json
  public/observatory/qualification.json
"""

from __future__ import annotations

import hashlib
import importlib.util
import json
from pathlib import Path

import numpy as np
from scipy.spatial import ConvexHull

ROOT = Path("/workspace")
LEGACY = ROOT / "legacy/apollo17-xtrinsic/legacy/warp_graticule_overlay.py"
CSV = ROOT / "legacy/apollo17-xtrinsic/data/control_points.csv"
GOLDEN = ROOT / "src/lib/a17/golden.json"
QUAL = ROOT / "public/observatory/qualification.json"

spec = importlib.util.spec_from_file_location("a17legacy", LEGACY)
legacy = importlib.util.module_from_spec(spec)
spec.loader.exec_module(legacy)


def load_points():
    names, xy, ll = [], [], []
    for line in CSV.read_text().splitlines()[1:]:
        if not line.strip():
            continue
        name, x, y, lon, lat = line.split(",")
        names.append(name)
        xy.append([float(x), float(y)])
        ll.append([float(lon), float(lat)])
    return names, np.array(xy, float), np.array(ll, float)


def monge(hx, hy, hxx, hxy, hyy, normal=1.0):
    """Camera-facing convex-positive mean curvature for a graph z=h(x,y).

    normal = +1 keeps the +z camera-facing orientation.
    normal = -1 flips it: H, k1, k2 negate; K is unchanged.
    H = 0 does not imply a plane (a saddle has H = 0 and K < 0).
    """
    w2 = 1.0 + hx * hx + hy * hy
    w = np.sqrt(w2)
    num = (1.0 + hy * hy) * hxx - 2.0 * hx * hy * hxy + (1.0 + hx * hx) * hyy
    h_up = num / (2.0 * w * w * w)
    H = float(normal) * (-h_up)
    K = (hxx * hyy - hxy * hxy) / (w2 * w2)
    disc = max(0.0, H * H - K)
    s = np.sqrt(disc)
    return {"H": H, "K": float(K), "k1": H + s, "k2": H - s}


def tps_deriv(ctrl, w, a, q):
    d = q[None, :] - ctrl
    r2 = np.sum(d * d, axis=1)
    s = np.zeros_like(r2)
    m = r2 > 0
    s[m] = np.log(r2[m]) + 1.0
    dfdx = a[1] + np.sum(w * (2.0 * d[:, 0] * s))
    dfdy = a[2] + np.sum(w * (2.0 * d[:, 1] * s))
    return float(dfdx), float(dfdy)


def inv_jacobian_det(model, lon, lat):
    q = np.array([lon, lat], float)
    xl, xv = tps_deriv(model["inv"]["ctrl"], model["inv"]["w_x"], model["inv"]["a_x"], q)
    # xv here is d(x)/d(lat) because q = (lon, lat)
    x_lon, x_lat = xl, xv
    y_lon, y_lat = tps_deriv(model["inv"]["ctrl"], model["inv"]["w_y"], model["inv"]["a_y"], q)
    return x_lon * y_lat - x_lat * y_lon


def affine_lstsq(ll, xy):
    A = np.c_[ll, np.ones(len(ll))]
    ax, *_ = np.linalg.lstsq(A, xy[:, 0], rcond=None)
    ay, *_ = np.linalg.lstsq(A, xy[:, 1], rcond=None)
    return ax, ay


def haversine_km(lon1, lat1, lon2, lat2, R=6371.0):
    dlat = np.radians(lat2 - lat1)
    dlon = np.radians(lon2 - lon1)
    a = np.sin(dlat / 2) ** 2 + np.cos(np.radians(lat1)) * np.cos(np.radians(lat2)) * np.sin(dlon / 2) ** 2
    return float(R * 2 * np.arctan2(np.sqrt(a), np.sqrt(max(0.0, 1 - a))))


def pca_legacy(points, k=9):
    """Historical estimator: mean(proj / dist^2), normal forced toward +z.

    On an isotropic smooth patch this is approximately -H/2 under the
    convex-positive convention, so a +z dome is labeled with the wrong sign
    by the historical red=negative legend.
    """
    pts = np.asarray(points, float)
    n = len(pts)
    H = np.zeros(n)
    for i in range(n):
        d2 = np.sum((pts - pts[i]) ** 2, axis=1)
        idx = np.argsort(d2)[:k]
        dists = np.sqrt(d2[idx])
        neighbors = pts[idx[1:]]
        centered = neighbors - pts[i]
        if len(neighbors) < 3:
            continue
        cov = np.cov(centered.T)
        evals, evecs = np.linalg.eigh(cov)
        normal = evecs[:, int(np.argmin(evals))].real
        normal = normal / (np.linalg.norm(normal) + 1e-12)
        if float(np.dot(normal, np.array([0.0, 0.0, 1.0]))) < 0:
            normal = -normal
        projs = centered @ normal
        dist_sq = dists[1:] ** 2 + 1e-10
        H[i] = float(np.mean(projs / dist_sq))
    return H


def brown_conrady(xy, cx, cy, scale, k1, k2, k3, p1, p2):
    x = (xy[:, 0] - cx) / scale
    y = (xy[:, 1] - cy) / scale
    r2 = x * x + y * y
    radial = 1.0 + k1 * r2 + k2 * r2 * r2 + k3 * r2 * r2 * r2
    xd = x * radial + 2 * p1 * x * y + p2 * (r2 + 2 * x * x)
    yd = y * radial + p1 * (r2 + 2 * y * y) + 2 * p2 * x * y
    return np.c_[xd * scale + cx, yd * scale + cy]


def brown_inverse(obs, cx, cy, scale, k1, k2, k3, p1, p2, iters=12):
    """Numerical inverse of the experimental Brown–Conrady map. Not a calibration."""
    guess = obs.copy()
    for _ in range(iters):
        fwd = brown_conrady(guess, cx, cy, scale, k1, k2, k3, p1, p2)
        # Jacobian by finite differences in normalized space, step in pixels
        eps = 1e-4
        gx = guess.copy(); gx[:, 0] += eps
        gy = guess.copy(); gy[:, 1] += eps
        fx = brown_conrady(gx, cx, cy, scale, k1, k2, k3, p1, p2)
        fy = brown_conrady(gy, cx, cy, scale, k1, k2, k3, p1, p2)
        j00 = (fx[:, 0] - fwd[:, 0]) / eps
        j01 = (fy[:, 0] - fwd[:, 0]) / eps
        j10 = (fx[:, 1] - fwd[:, 1]) / eps
        j11 = (fy[:, 1] - fwd[:, 1]) / eps
        rx = obs[:, 0] - fwd[:, 0]
        ry = obs[:, 1] - fwd[:, 1]
        det = j00 * j11 - j01 * j10
        guess[:, 0] += (j11 * rx - j01 * ry) / det
        guess[:, 1] += (-j10 * rx + j00 * ry) / det
    return guess


def fd_dome(R=10.0, n=21, span=1.0):
    xs = np.linspace(-span, span, n)
    ys = np.linspace(-span, span, n)
    dx = xs[1] - xs[0]
    X, Y = np.meshgrid(xs, ys)
    Hgt = -(X * X + Y * Y) / (2 * R)
    # center index
    i = j = n // 2
    hx = (Hgt[i, j + 1] - Hgt[i, j - 1]) / (2 * dx)
    hy = (Hgt[i + 1, j] - Hgt[i - 1, j]) / (2 * dx)
    hxx = (Hgt[i, j + 1] - 2 * Hgt[i, j] + Hgt[i, j - 1]) / dx**2
    hyy = (Hgt[i + 1, j] - 2 * Hgt[i, j] + Hgt[i - 1, j]) / dx**2
    hxy = (
        Hgt[i + 1, j + 1] - Hgt[i + 1, j - 1] - Hgt[i - 1, j + 1] + Hgt[i - 1, j - 1]
    ) / (4 * dx * dx)
    curv = monge(hx, hy, hxx, hxy, hyy, 1.0)
    return {
        "R": R,
        "hx": hx,
        "hy": hy,
        "hxx": hxx,
        "hyy": hyy,
        "hxy": hxy,
        **curv,
        "note": "finite-difference Monge at the apex of h=-(x^2+y^2)/(2R)",
    }


def menger(a, b, c):
    ab = b - a
    bc = c - b
    ac = c - a
    cross = ab[0] * bc[1] - ab[1] * bc[0]
    denom = np.linalg.norm(ab) * np.linalg.norm(bc) * np.linalg.norm(ac)
    return float(2 * cross / denom)


def dome_cloud(R=10.0, n=9, span=1.2):
    xs = np.linspace(-span, span, n)
    ys = np.linspace(-span, span, n)
    X, Y = np.meshgrid(xs, ys)
    Z = -(X * X + Y * Y) / (2 * R)
    return np.c_[X.ravel(), Y.ravel(), Z.ravel()]


def main():
    names, xy, ll = load_points()
    lam = 1e-2
    model = legacy.tps_fit_bidir(xy, ll, lam=lam)
    # file hash of the solver that produced these numbers
    solver_sha = hashlib.sha256(LEGACY.read_bytes()).hexdigest()

    qxy = np.array(
        [
            [1800.0, 900.0],
            [2000.0, 700.0],
            [1500.0, 1200.0],
            [xy[0, 0], xy[0, 1]],
            [xy[8, 0], xy[8, 1]],
        ]
    )
    fwd = legacy.eval_fwd(model, qxy)
    back = legacy.eval_inv(model, fwd)
    qll = np.array([[40.0, 15.0], [50.0, 20.0], [30.0, 5.0], [ll[3, 0], ll[3, 1]]])
    inv = legacy.eval_inv(model, qll)
    fwd_back = legacy.eval_fwd(model, inv)

    loo = []
    for i in range(len(names)):
        m = np.ones(len(names), dtype=bool)
        m[i] = False
        mdl = legacy.tps_fit_bidir(xy[m], ll[m], lam=lam)
        pred = legacy.eval_fwd(mdl, xy[i : i + 1])[0]
        km = haversine_km(ll[i, 0], ll[i, 1], pred[0], pred[1])
        pred_xy = legacy.eval_inv(mdl, ll[i : i + 1])[0]
        pix = float(np.linalg.norm(pred_xy - xy[i]))
        loo.append(
            {
                "name": names[i],
                "lon_err_deg": float(pred[0] - ll[i, 0]),
                "lat_err_deg": float(pred[1] - ll[i, 1]),
                "err_km": km,
                "err_px": pix,
            }
        )

    dets = [inv_jacobian_det(model, float(p[0]), float(p[1])) for p in qll]
    ax, ay = affine_lstsq(ll, xy)

    # system condition of the image->lon fit
    N = xy.shape[0]
    r2 = np.sum((xy[:, None, :] - xy[None, :, :]) ** 2, axis=-1)
    K = legacy._U(r2)
    P = np.c_[np.ones((N, 1)), xy]
    A = np.zeros((N + 3, N + 3))
    A[:N, :N] = K + lam * np.eye(N)
    A[:N, N:] = P
    A[N:, :N] = P.T
    cond = float(np.linalg.cond(A))

    cases = []
    R = 10.0
    specs = [
        ("plane", 0, 0, 0, 0, 0),
        ("dome", 0, 0, -1 / R, 0, -1 / R),
        ("bowl", 0, 0, 1 / R, 0, 1 / R),
        ("cylinder", 0, 0, -1 / R, 0, 0),
        ("saddle", 0, 0, 1 / R, 0, -1 / R),
        ("tilted-dome", 0.2, -0.1, -1 / R, 0.02, -1 / R),
    ]
    for name, hx, hy, hxx, hxy, hyy in specs:
        for normal in (1.0, -1.0):
            c = monge(hx, hy, hxx, hxy, hyy, normal)
            cases.append(
                {
                    "name": name,
                    "normal": normal,
                    "hx": hx,
                    "hy": hy,
                    "hxx": hxx,
                    "hxy": hxy,
                    "hyy": hyy,
                    **c,
                }
            )

    cloud = dome_cloud()
    Hpca = pca_legacy(cloud, k=9)
    center = len(cloud) // 2
    # analytic H of the dome is 1/R; legacy estimator near center should be near -1/(2R)
    pca_block = {
        "R": R,
        "k": 9,
        "center_index": int(center),
        "H_legacy_center": float(Hpca[center]),
        "H_convex_expected": 1.0 / R,
        "minus_H_over_2": -0.5 / R,
        "points": cloud.tolist(),
        "H": Hpca.tolist(),
    }

    cx, cy, scale = 1800.0, 1800.0, 900.0
    k1, k2, k3, p1, p2 = 0.15, -0.02, 0.0, 0.001, -0.0005
    ideal = np.array([[1800.0, 1800.0], [2100.0, 1700.0], [1500.0, 2200.0], [2400.0, 1900.0]])
    distorted = brown_conrady(ideal, cx, cy, scale, k1, k2, k3, p1, p2)
    recovered = brown_inverse(distorted, cx, cy, scale, k1, k2, k3, p1, p2)
    # zero coefficients are the identity — the only non-experimental default
    ident = brown_conrady(ideal, cx, cy, scale, 0, 0, 0, 0, 0)

    circ = menger(np.array([10.0, 0.0]), np.array([0.0, 10.0]), np.array([-10.0, 0.0]))

    # transform round-trip: crop, rotate, scale, translate
    rad = np.radians(12.0)
    c, s = np.cos(rad), np.sin(rad)
    src = xy[0].copy()
    cropped = src - np.array([10.0, 20.0])
    rotated = np.array([c * cropped[0] - s * cropped[1], s * cropped[0] + c * cropped[1]])
    out = 1.5 * rotated + np.array([3.0, -4.0])
    # inverse
    back_r = (out - np.array([3.0, -4.0])) / 1.5
    unrot = np.array([c * back_r[0] + s * back_r[1], -s * back_r[0] + c * back_r[1]])
    restored = unrot + np.array([10.0, 20.0])

    fd = fd_dome()

    # refinement: coarser FD should be slightly worse
    fd_coarse = fd_dome(n=11, span=1.0)

    # noise: apex FD of a dome plus a high-frequency bump off-axis stays close at center
    # (center stencil does not see a bump outside its 3x3). Documented, not a pass of robustness.
    hull = ConvexHull(xy)
    hull_vertices = xy[hull.vertices].tolist()

    golden = {
        "solver_sha256": solver_sha,
        "lambda": lam,
        "points": [
            {"name": n, "x_px": float(xy[i, 0]), "y_px": float(xy[i, 1]), "lon_deg": float(ll[i, 0]), "lat_deg": float(ll[i, 1])}
            for i, n in enumerate(names)
        ],
        "queries_xy": qxy.tolist(),
        "fwd": fwd.tolist(),
        "roundtrip_xy": back.tolist(),
        "queries_ll": qll.tolist(),
        "inv": inv.tolist(),
        "roundtrip_ll": fwd_back.tolist(),
        "jacobian_inv_det": dets,
        "affine_x": ax.tolist(),
        "affine_y": ay.tolist(),
        "cond": cond,
        "loo": loo,
        "monge": cases,
        "pca": {
            "R": pca_block["R"],
            "k": pca_block["k"],
            "center_index": pca_block["center_index"],
            "H_legacy_center": pca_block["H_legacy_center"],
            "H_convex_expected": pca_block["H_convex_expected"],
            "minus_H_over_2": pca_block["minus_H_over_2"],
            "points": pca_block["points"],
            "H": pca_block["H"],
        },
        "distortion": {
            "cx": cx,
            "cy": cy,
            "scale": scale,
            "k1": k1,
            "k2": k2,
            "k3": k3,
            "p1": p1,
            "p2": p2,
            "ideal": ideal.tolist(),
            "distorted": distorted.tolist(),
            "recovered": recovered.tolist(),
            "identity": ident.tolist(),
        },
        "planar_kappa": circ,
        "fd_dome": {k: float(v) if isinstance(v, (float, np.floating, int)) else v for k, v in fd.items()},
        "transform_restored": restored.tolist(),
        "transform_target": src.tolist(),
        "hull_vertices": hull_vertices,
    }

    # Qualification judgements — honest, including failures of interpretation
    loo_km = np.array([r["err_km"] for r in loo])
    dome = next(c for c in cases if c["name"] == "dome" and c["normal"] == 1)
    dome_flip = next(c for c in cases if c["name"] == "dome" and c["normal"] == -1)
    saddle = next(c for c in cases if c["name"] == "saddle" and c["normal"] == 1)
    cyl = next(c for c in cases if c["name"] == "cylinder" and c["normal"] == 1)
    judgements = [
        {
            "id": "tps-legacy-import",
            "pass": solver_sha.startswith("10287bea"),
            "detail": "Golden TPS numbers were produced by importing the unmodified historical solver.",
        },
        {
            "id": "roundtrip-at-controls",
            "pass": bool(np.max(np.linalg.norm(back[-2:] - qxy[-2:], axis=1)) < 1e-3),
            "detail": (
                "At landmarks, forward-then-inverse round-trip is "
                f"{np.max(np.linalg.norm(back[-2:] - qxy[-2:], axis=1)):.3e} px. "
                "Away from landmarks the separately fitted inverse disagrees: max "
                f"{np.max(np.linalg.norm(back[:3] - qxy[:3], axis=1)):.3f} px "
                "on the three sample queries. That disagreement is reported, not hidden."
            ),
        },
        {
            "id": "monge-dome-sign",
            "pass": bool(abs(dome["H"] - 0.1) < 1e-12 and abs(dome["K"] - 0.01) < 1e-12),
            "detail": "Dome toward the camera has H = +1/R and K = 1/R^2.",
        },
        {
            "id": "normal-flip",
            "pass": bool(
                abs(dome_flip["H"] + dome["H"]) < 1e-12
                and abs(dome_flip["K"] - dome["K"]) < 1e-12
                and abs(dome_flip["k1"] + dome["k1"]) < 1e-12
            ),
            "detail": "Flipping the normal negates H, k1, k2 and preserves K.",
        },
        {
            "id": "h-zero-not-flat",
            "pass": bool(abs(saddle["H"]) < 1e-12 and saddle["K"] < 0 and abs(saddle["k1"]) > 0),
            "detail": "Saddle has H = 0, K < 0, k1 = -k2 ≠ 0. Vanishing mean curvature is not flatness.",
        },
        {
            "id": "cylinder",
            "pass": bool(abs(cyl["K"]) < 1e-12 and abs(cyl["H"] - 0.05) < 1e-12),
            "detail": "Cylinder has K = 0 and H = 1/(2R).",
        },
        {
            "id": "legacy-pca-sign",
            "pass": bool(Hpca[center] < 0 and abs(Hpca[center] - (-0.5 / R)) / (0.5 / R) < 0.25),
            "detail": (
                f"Legacy PCA at the dome center is {Hpca[center]:.5f}; -H/2 = {-0.5/R:.5f}. "
                "Negative, so the historical 'negative = concave' legend is reversed for a +z dome. "
                "The approximation is not exact on a coarse anisotropic sample."
            ),
        },
        {
            "id": "fd-refinement",
            "pass": bool(abs(fd["H"] - 0.1) < abs(fd_coarse["H"] - 0.1) + 1e-15 or abs(fd["H"] - 0.1) < 1e-6),
            "detail": f"FD apex H fine={fd['H']:.8f} coarse={fd_coarse['H']:.8f} (analytic 0.1). Quadratic graphs are exact for a 2nd-order stencil.",
        },
        {
            "id": "distortion-inverse",
            "pass": bool(np.max(np.linalg.norm(recovered - ideal, axis=1)) < 1e-6),
            "detail": f"Experimental Brown–Conrady inverse round-trip max {np.max(np.linalg.norm(recovered - ideal, axis=1)):.3e} px. Coefficients are synthetic, not a lens calibration.",
        },
        {
            "id": "distortion-identity",
            "pass": bool(np.max(np.linalg.norm(ident - ideal, axis=1)) < 1e-12),
            "detail": "All-zero coefficients reproduce the ideal pinhole (identity on the film). This is the default, not a measured calibration.",
        },
        {
            "id": "planar-circle",
            "pass": bool(abs(circ - 0.1) < 1e-12),
            "detail": "Signed planar curvature of a circle of radius 10 in a y-up frame is +1/10 per pixel.",
        },
        {
            "id": "transform-roundtrip",
            "pass": bool(np.linalg.norm(restored - src) < 1e-9),
            "detail": "Crop, rotation, scale and translation invert exactly. A preset is not applied until this declared map matches the plate.",
        },
        {
            "id": "not-physical-depth",
            "pass": True,
            "detail": "No test infers terrestrial curvature from TPS residual height. Earth oblateness is an independent geodetic fact, not an output of this photograph.",
        },
    ]

    qual = {
        "instrument": "A17-R1",
        "solver_sha256": solver_sha,
        "loo_rmse_km": float(np.sqrt(np.mean(loo_km**2))),
        "loo_median_km": float(np.median(loo_km)),
        "loo": loo,
        "tps_condition": cond,
        "jacobian_inv_det_queries": dets,
        "fd_dome": golden["fd_dome"],
        "fd_dome_coarse_H": float(fd_coarse["H"]),
        "pca_center": pca_block["H_legacy_center"],
        "pca_minus_H_over_2": pca_block["minus_H_over_2"],
        "distortion_roundtrip_px": float(np.max(np.linalg.norm(recovered - ideal, axis=1))),
        "judgements": judgements,
        "failures_and_limits": [
            "The historical manuscript describes a metric-tensor Gaussian curvature the shipped solver does not compute. The heatmap in that solver is a PCA of residual magnitude.",
            "The quiver block in warp_graticule_overlay.py is unfinished: it forms U and never draws arrows. Reference quiver PNGs are earlier artifacts, not a rerun of this file.",
            "README names a 3600×3600 registration frame; the manuscript says 3000×3000; quiver rasters are 3000×3000; graticule and heatmap rasters are 2560×1440 screen captures; baked rasters are 2048×2048. The preset is refused on a plate that does not match the declared frame.",
            "Single-view depth is not identifiable. Residual height is not physical depth. No Brown–Conrady coefficient in this package was measured.",
            "WGS84 normal separation and spherical excess are properties of the ellipsoid model, not independent evidence from the photograph.",
            "Legacy PCA uses an 8-neighbor covariance. Its magnitude matches -H/2 only approximately, and only for an isotropic smooth patch.",
            "Interactive PCA and finite differences run on a declared subsample, not the historical 1800×1200 batch grid.",
            "Forward and inverse TPS models are fitted separately. Round-trip error is sub-pixel on the landmarks and tens of pixels on off-landmark sample queries. They are not algebraic inverses.",
            "Pixel-identical reproduction of the matplotlib PNGs is not claimed: the original scan is not in the package, and the rasterizer is not part of the numerical reference.",
        ],
    }

    GOLDEN.parent.mkdir(parents=True, exist_ok=True)
    QUAL.parent.mkdir(parents=True, exist_ok=True)
    GOLDEN.write_text(json.dumps(golden))
    QUAL.write_text(json.dumps(qual, indent=2))
    print(f"wrote {GOLDEN} ({GOLDEN.stat().st_size} bytes)")
    print(f"LOO RMSE {qual['loo_rmse_km']:.3f} km")
    print(f"cond {cond:.4e}")
    print(f"PCA center {Hpca[center]:.6f} vs -H/2 {-0.5/R:.6f}")
    print(f"FD H {fd['H']:.8f}")
    for j in judgements:
        print(("PASS " if j["pass"] else "FAIL ") + j["id"])
    failed = [j for j in judgements if not j["pass"]]
    if failed:
        raise SystemExit(f"{len(failed)} qualification judgements failed")


if __name__ == "__main__":
    main()
