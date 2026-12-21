#!/usr/bin/env python3
"""
Warp a lon/lat graticule into the ISS image using TPS fit from control_points.csv.

Outputs:
  <image>_graticule_overlay.png   (warped meridians/parallels)
  <image>_control_points_LOO_overlay.png  (per-point LOO error overlay)
  <image>_tps_LOO_errors.csv      (leave-one-out per-point errors)
  prints LOO RMSE in km
  Optional: <image>_curvature_heatmap.png (signed curvature overlay)

Usage:
  python warp_graticule_overlay.py \
    --image earth_image.jpg \
    --csv control_points.csv \
    --lon-step 1 --lat-step 1 \
    --heatmap

Requirements:
  pip install numpy pandas pillow matplotlib scipy
"""

import argparse, os
import numpy as np
import pandas as pd
from PIL import Image
import matplotlib.pyplot as plt
from scipy.spatial import Delaunay, ConvexHull, KDTree
from matplotlib.path import Path
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
from scipy.ndimage import gaussian_filter

# ---------- TPS core ----------

def _U(r2: np.ndarray) -> np.ndarray:
    with np.errstate(divide="ignore", invalid="ignore"):
        out = r2 * np.log(r2 + 1e-300)
    out[r2 == 0] = 0.0
    return out

def tps_fit(ctrl_xy: np.ndarray, values: np.ndarray, lam: float = 1e-3):
    N = ctrl_xy.shape[0]
    dx = ctrl_xy[:, None, 0] - ctrl_xy[None, :, 0]
    dy = ctrl_xy[:, None, 1] - ctrl_xy[None, :, 1]
    r2 = dx * dx + dy * dy
    K = _U(r2)
    P = np.c_[np.ones((N, 1)), ctrl_xy]
    A = np.zeros((N + 3, N + 3))
    A[:N, :N] = K + lam * np.eye(N)
    A[:N, N:] = P
    A[N:, :N] = P.T
    b = np.zeros(N + 3)
    b[:N] = values
    sol = np.linalg.solve(A, b)
    w = sol[:N]
    a = sol[N:]
    return w, a

def tps_eval(ctrl_xy: np.ndarray, w: np.ndarray, a: np.ndarray, qxy: np.ndarray) -> np.ndarray:
    dx = qxy[:, None, 0] - ctrl_xy[None, :, 0]
    dy = qxy[:, None, 1] - ctrl_xy[None, :, 1]
    r2 = dx * dx + dy * dy
    K = _U(r2)
    P = np.c_[np.ones((qxy.shape[0], 1)), qxy]
    return K.dot(w) + P.dot(a)

def tps_fit_bidir(xy_img: np.ndarray, lonlat: np.ndarray, lam: float = 1e-3):
    # image->lon/lat
    w_lon, a_lon = tps_fit(xy_img, lonlat[:, 0], lam)
    w_lat, a_lat = tps_fit(xy_img, lonlat[:, 1], lam)
    # lon/lat->image
    w_x, a_x = tps_fit(lonlat, xy_img[:, 0], lam)
    w_y, a_y = tps_fit(lonlat, xy_img[:, 1], lam)
    return {
        "fwd": {"ctrl": xy_img, "w_lon": w_lon, "a_lon": a_lon, "w_lat": w_lat, "a_lat": a_lat},
        "inv": {"ctrl": lonlat, "w_x": w_x, "a_x": a_x, "w_y": w_y, "a_y": a_y},
    }

def eval_fwd(model, qxy):  # image -> lon/lat
    lon = tps_eval(model["fwd"]["ctrl"], model["fwd"]["w_lon"], model["fwd"]["a_lon"], qxy)
    lat = tps_eval(model["fwd"]["ctrl"], model["fwd"]["w_lat"], model["fwd"]["a_lat"], qxy)
    return np.c_[lon, lat]

def eval_inv(model, qll):  # lon/lat -> image
    x = tps_eval(model["inv"]["ctrl"], model["inv"]["w_x"], model["inv"]["a_x"], qll)
    y = tps_eval(model["inv"]["ctrl"], model["inv"]["w_y"], model["inv"]["a_y"], qll)
    return np.c_[x, y]

def _tps_xy_of(model, lon, lat):
    return eval_inv(model, np.array([[lon, lat]], dtype=float))[0]

# ---------- Geodesy helpers ----------

def ecef_from_ll_wgs84(lon_deg, lat_deg, a=6378137.0, b=6356752.3142):
    lon = np.radians(lon_deg)
    lat = np.radians(lat_deg)
    e2 = 1 - (b / a) ** 2
    N = a / np.sqrt(1 - e2 * np.sin(lat) ** 2)
    x = N * np.cos(lat) * np.cos(lon)
    y = N * np.cos(lat) * np.sin(lon)
    z = (b ** 2 / a ** 2) * N * np.sin(lat)
    return np.c_[x, y, z]

def unit_normals_from_ll_wgs84(lon_deg, lat_deg):
    v = ecef_from_ll_wgs84(lon_deg, lat_deg)
    norms = np.linalg.norm(v, axis=1, keepdims=True)
    return v / (norms + 1e-12)

def angle_at_vertex_deg(A_ll, B_ll, C_ll):
    A = unit_normals_from_ll_wgs84(A_ll[0], A_ll[1])[0]
    B = unit_normals_from_ll_wgs84(B_ll[0], B_ll[1])[0]
    C = unit_normals_from_ll_wgs84(C_ll[0], C_ll[1])[0]
    BA = np.cross(B, A); CA = np.cross(C, A)
    num = np.dot(BA, CA)
    den = (np.linalg.norm(BA) * np.linalg.norm(CA)) + 1e-12
    ang = np.arccos(np.clip(num / den, -1.0, 1.0))
    return np.degrees(ang)

def gc_arc_points(A_ll, B_ll, n=200):
    A = unit_normals_from_ll_wgs84(A_ll[0], A_ll[1])[0]
    B = unit_normals_from_ll_wgs84(B_ll[0], B_ll[1])[0]
    omega = np.arccos(np.clip(np.dot(A, B), -1.0, 1.0))
    if omega < 1e-12:
        return np.tile(np.array(A)[None, :], (n, 1))
    s = np.linspace(0, 1, n)[:, None]
    sin_om = np.sin(omega)
    P = (np.sin((1 - s) * omega) / sin_om) * A + (np.sin(s * omega) / sin_om) * B
    x, y, z = P[:, 0], P[:, 1], P[:, 2]
    lon = np.degrees(np.arctan2(y, x))
    lat = np.degrees(np.arctan2(z, np.sqrt(x * x + y * y)))
    return np.c_[lon, lat]

def parse_triangle_arg(s: str):
    pts = []
    for chunk in s.split(";"):
        a, b = chunk.split(",")
        pts.append((float(a), float(b)))
    if len(pts) != 3:
        raise ValueError("Need exactly 3 vertices for --triangle")
    return pts

def _estimate_limb_center(model, ll_ctrl):
    lon0 = float(np.median(ll_ctrl[:, 0])); lat0 = float(np.median(ll_ctrl[:, 1]))
    return _tps_xy_of(model, lon0, lat0)

def _draw_limb(ax, cx, cy, r, color="white", alpha=0.8, lw=1.5):
    t = np.linspace(0, 2 * np.pi, 720)
    ax.plot(cx + r * np.cos(t), cy + r * np.sin(t), color=color, lw=lw, alpha=alpha)

# ---------- Main ----------

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--image", required=True)
    ap.add_argument("--csv", default="control_points.csv")
    ap.add_argument("--lon-step", type=float, default=1.0)
    ap.add_argument("--lat-step", type=float, default=1.0)
    ap.add_argument("--lam", type=float, default=1e-2)
    ap.add_argument("--lon-min", type=float, default=None)
    ap.add_argument("--lon-max", type=float, default=None)
    ap.add_argument("--lat-min", type=float, default=None)
    ap.add_argument("--lat-max", type=float, default=None)
    ap.add_argument("--blend-w", type=float, default=0.4,
                    help="Weight for affine outside convex hull (0..1, higher = stiffer outside)")

    ap.add_argument("--show-normal-splay", action="store_true",
                    help="Overlay Δn = angular separation on WGS-84 (diagnostic only; NOT curvature)")

    ap.add_argument("--ref-lon", type=float, default=None)
    ap.add_argument("--ref-lat", type=float, default=None)
    ap.add_argument("--triangle", type=str, nargs="?", default=None, const="AUTO",
                    help='Three vertices as "lon1,lat1;lon2,lat2;lon3,lat3". '
                         'If passed with no value, an AUTO triangle is generated.')

    ap.add_argument("--full-disk", action="store_true",
                    help="Full-disk mode: draw graticule over entire visible hemisphere and (optionally) the limb.")
    ap.add_argument("--limb-x", type=float, default=None,
                    help="Image x of disk center (px). If omitted and full-disk, estimate from TPS(center lon/lat).")
    ap.add_argument("--limb-y", type=float, default=None,
                    help="Image y of disk center (px).")
    ap.add_argument("--limb-r", type=float, default=None,
                    help="Disk radius in pixels (for limb circle).")
    ap.add_argument("--quiver-normals", action="store_true",
                    help="Draw short arrows indicating outward surface normals (orthographic assumption).")
    ap.add_argument("--quiver-step", type=float, default=10.0,
                    help="Sampling step (deg) for normal arrows (lat/long grid).")
    ap.add_argument("--quiver-scale", type=float, default=18.0,
                    help="Arrow length in pixels for normal arrows.")

    ap.add_argument("--heatmap", action="store_true",
                     help="Overlay signed curvature heatmap (blue=convex, red=concave)")
    ap.add_argument("--heatmap-percentile", type=float, default=95.0,
                    help="Symmetric percentile (0–100) for robust color limits; e.g. 98 → clip to ±P98 of |H|.")
    ap.add_argument("--heatmap-sigma", type=float, default=0.0,
                    help="Gaussian smoothing sigma in pixels for H field (0 = off).")
    ap.add_argument("--heatmap-mode", choices=["imshow","contourf"], default="imshow",
                    help="Rendering mode for heatmap: 'imshow' continuous or 'contourf' banded.")
    ap.add_argument("--heatmap-levels", type=int, default=11,
                    help="Number of filled levels when heatmap-mode=contourf (odd number recommended).")

    ap.add_argument("--zone-lon-min", type=float, default=None)
    ap.add_argument("--zone-lon-max", type=float, default=None)
    ap.add_argument("--zone-lat-min", type=float, default=None)
    ap.add_argument("--zone-lat-max", type=float, default=None)

    args = ap.parse_args()

    if not os.path.exists(args.image):
        raise FileNotFoundError(args.image)
    if not os.path.exists(args.csv):
        raise FileNotFoundError(args.csv)

    # Load control points
    df = pd.read_csv(args.csv)
    df = df[["name", "x_px", "y_px", "lon_deg", "lat_deg"]].dropna()
    if len(df) < 6:
        raise RuntimeError("Need at least 6 control points.")

    xy = df[["x_px", "y_px"]].to_numpy(dtype=float)
    ll = df[["lon_deg", "lat_deg"]].to_numpy(dtype=float)

    # Fit TPS (bidirectional)
    model = tps_fit_bidir(xy, ll, lam=args.lam)

    # Convex-hull + global affine for stable extrapolation
    triLL = Delaunay(ll)
    A = np.c_[ll, np.ones(len(ll))]
    ax_aff, _, _, _ = np.linalg.lstsq(A, xy[:, 0], rcond=None)
    ay_aff, _, _, _ = np.linalg.lstsq(A, xy[:, 1], rcond=None)

    def affine_map(ll_arr: np.ndarray) -> np.ndarray:
        B = np.c_[ll_arr, np.ones(len(ll_arr))]
        return np.c_[B @ ax_aff, B @ ay_aff]

    def blend_to_affine(ll_arr: np.ndarray, xy_tps: np.ndarray, w: float = None) -> np.ndarray:
        if w is None:
            w = args.blend_w
        inside = triLL.find_simplex(ll_arr) >= 0
        if inside.all():
            return xy_tps
        xy_aff = affine_map(ll_arr)
        out = xy_tps.copy()
        outside_mask = ~inside
        if np.any(outside_mask):
            hull_pts = triLL.points[triLL.convex_hull.flatten()]
            d = np.linalg.norm(ll_arr[outside_mask, None, :] - hull_pts[None, :, :], axis=-1).min(axis=-1)
            d_norm = np.clip(d / np.percentile(d, 95), 0, 1)
            alpha = (d_norm ** 0.5) * w
            out[outside_mask] = (1 - alpha)[:, None] * xy_tps[outside_mask] + alpha[:, None] * xy_aff[outside_mask]
        return out

    # LOO validation
    rows = []
    for i in range(len(df)):
        m = np.ones(len(df), dtype=bool); m[i] = False
        mdl = tps_fit_bidir(xy[m], ll[m], lam=args.lam)
        pred = eval_fwd(mdl, xy[i:i + 1])[0]
        lon_err = pred[0] - ll[i, 0]; lat_err = pred[1] - ll[i, 1]

        # Great-circle distance from (lon_err,lat_err) ~ small-angle; compute exact haversine on actual pts
        R_km = 6371.0
        dlat = np.radians(lat_err); dlon = np.radians(lon_err)
        a = np.sin(dlat / 2) ** 2 + np.cos(np.radians(ll[i, 1])) * np.cos(np.radians(pred[1])) * np.sin(dlon / 2) ** 2
        c = 2 * np.arctan2(np.sqrt(a), np.sqrt(1 - a))
        km = R_km * c

        rows.append({"name": df.iloc[i]["name"], "lon_err_deg": lon_err, "lat_err_deg": lat_err, "err_km": km})

    df_loo = pd.DataFrame(rows)
    df_loo.to_csv(os.path.splitext(args.image)[0] + "_tps_LOO_errors.csv", index=False)
    print(f"LOO RMSE: {np.sqrt(np.mean(df_loo['err_km'] ** 2)):.2f} km")

    # Overlay LOO errors
    err = df_loo["err_km"].to_numpy()
    xy_pts = xy
    im2 = Image.open(args.image).convert("RGB")
    arr2 = np.asarray(im2)
    H2, W2, _ = arr2.shape
    fig2, ax2 = plt.subplots(figsize=(W2 / 160, H2 / 160), dpi=160)
    ax2.imshow(arr2)
    ax2.set_xlim(0, W2); ax2.set_ylim(H2, 0)
    ax2.set_xticks([]); ax2.set_yticks([])
    colors = np.where(err > 15, "red", np.where(err > 5, "orange", "lime"))
    ax2.scatter(xy_pts[:, 0], xy_pts[:, 1], c=colors, s=36, edgecolors="k", linewidths=0.6)
    for i, (x, y) in enumerate(xy_pts):
        ax2.text(x + 5, y - 5, f"{err[i]:.1f} km", fontsize=8, color="white", weight="bold")
    ax2.set_title(f"Control points LOO error (RMSE {np.sqrt(np.mean(err ** 2)):.1f} km)")
    out2 = os.path.splitext(args.image)[0] + "_control_points_LOO_overlay.png"
    plt.tight_layout(); plt.savefig(out2, dpi=160); plt.close(fig2)

    # Build graticule warp grid
    # --- load image for graticule warp grid ---
    arr = np.asarray(Image.open(args.image).convert("RGB"))
    Hpx, Wpx, _ = arr.shape
    fig, ax = plt.subplots(figsize=(16, 9))
    ax.imshow(arr)
    ax.set_xlim(0, Wpx); ax.set_ylim(Hpx, 0)

    # full-disk limb helpers
    cx = cy = Rimg = None
    if args.full_disk:
        if (args.limb_x is None) or (args.limb_y is None):
            cx, cy = _estimate_limb_center(model, ll)
        else:
            cx, cy = float(args.limb_x), float(args.limb_y)
        if args.limb_r is not None:
            Rimg = float(args.limb_r)
            _draw_limb(ax, cx, cy, Rimg, color="white", alpha=0.8, lw=1.5)

    # sample forward map on pixel grid
# --- sample forward map on pixel grid ---
    nx, ny = 1800, 1200
    xs = np.linspace(0, Wpx - 1, nx)
    ys = np.linspace(0, Hpx - 1, ny)
    XX, YY = np.meshgrid(xs, ys)
    grid_xy = np.c_[XX.ravel(), YY.ravel()]
    grid_ll = eval_fwd(model, grid_xy)
    LON = grid_ll[:, 0].reshape(ny, nx)
    LAT = grid_ll[:, 1].reshape(ny, nx)

    # mask outside expanded convex hull (for cleaner contours)
    hull = ConvexHull(xy)
    hull_poly = xy[hull.vertices]
    cx_h, cy_h = hull_poly.mean(axis=0)
    scale = 1.02
    hull_expanded = np.column_stack([
        cx_h + (hull_poly[:, 0] - cx_h) * scale,
        cy_h + (hull_poly[:, 1] - cy_h) * scale
    ])
    hpath = Path(np.vstack([hull_expanded, hull_expanded[0]]))
    mask = ~hpath.contains_points(np.c_[XX.ravel(), YY.ravel()]).reshape(ny, nx)

    # graticule levels
    lon_min = args.lon_min if args.lon_min is not None else ll[:, 0].min() - 1.0
    lon_max = args.lon_max if args.lon_max is not None else ll[:, 0].max() + 1.0
    lat_min = args.lat_min if args.lat_min is not None else ll[:, 1].min() - 0.8
    lat_max = args.lat_max if args.lat_max is not None else ll[:, 1].max() + 0.8
    lon_lines = np.arange(np.floor(lon_min), np.ceil(lon_max) + 1e-6, args.lon_step)
    lat_lines = np.arange(np.floor(lat_min), np.ceil(lat_max) + 1e-6, args.lat_step)

    if args.full_disk:
        lon0 = float(np.median(ll[:, 0])); lat0 = float(np.median(ll[:, 1]))
        lon_min, lon_max = lon0 - 90.0, lon0 + 90.0
        lat_min, lat_max = max(-90.0, lat0 - 90.0), min(90.0, lat0 + 90.0)
        lon_lines = np.arange(np.floor(lon_min), np.ceil(lon_max) + 1e-6, max(args.lon_step, 5.0))
        lat_lines = np.arange(np.floor(lat_min), np.ceil(lat_max) + 1e-6, max(args.lat_step, 5.0))

    LONm = np.ma.array(LON, mask=mask)
    LATm = np.ma.array(LAT, mask=mask)

    lon_cs = ax.contour(XX, YY, LONm, levels=lon_lines, linewidths=1.5)
    lat_cs = ax.contour(XX, YY, LATm, levels=lat_lines, linewidths=1.5)

    def _label(cs, fmt):
        try:
            ax.clabel(cs, cs.levels[::2], inline=True, fmt=fmt, fontsize=9)
        except Exception:
            pass

    _label(lon_cs, fmt=lambda v: f"lon {v:.1f}°")
    _label(lat_cs, fmt=lambda v: f"lat {v:.1f}°")

    ax.plot(np.r_[hull_expanded[:, 0], hull_expanded[0, 0]],
            np.r_[hull_expanded[:, 1], hull_expanded[0, 1]],
            color="k", lw=0.8, alpha=0.35)

    # --- optional normal-splay overlay: choose default ref point in pixel space ---
    if args.show_normal_splay:
        if (args.ref_lon is not None) and (args.ref_lat is not None):
            ref_ll = np.array([args.ref_lon, args.ref_lat])
        else:
            ref_ll = eval_fwd(model, np.array([[Wpx / 2, Hpx / 2]], dtype=float))[0]


        ref_lon_grid = np.full_like(LON, ref_ll[0])
        ref_lat_grid = np.full_like(LAT, ref_ll[1])

        n_ref = unit_normals_from_ll_wgs84(ref_lon_grid.ravel(), ref_lat_grid.ravel())
        n_pix = unit_normals_from_ll_wgs84(LON.ravel(), LAT.ravel())
        dots = np.sum(n_ref * n_pix, axis=1)
        ang_deg = np.degrees(np.arccos(np.clip(dots, -1.0, 1.0))).reshape(LON.shape)
        angm = np.ma.array(ang_deg, mask=mask)

        cs = ax.contour(XX, YY, angm, levels=np.arange(0.25, 6.01, 0.25),
                        linewidths=1.6, linestyles="--", alpha=0.9, colors="crimson")
        try:
            ax.clabel(cs, cs.levels[::2], inline=True, fmt=lambda v: f"Δn {v:.2f}°", fontsize=10)
        except Exception:
            pass

        ax.text(8, 18, "Δn = angular separation on WGS-84\n(diagnostic only; NOT curvature)",
                color="crimson", fontsize=9, bbox=dict(facecolor="black", alpha=0.35, boxstyle="round,pad=0.25"))

        ref_xy = eval_inv(model, ref_ll[None, :])[0]
        ax.plot(ref_xy[0], ref_xy[1], marker="x", ms=8, mew=2, color="red")
        ax.text(ref_xy[0] + 6, ref_xy[1] - 6, f"ref {ref_ll[0]:.2f}°, {ref_ll[1]:.2f}°",
                color="red", fontsize=9, ha="left", va="bottom", weight="bold")

###
    # --- optional quiver overlay (outward "normal" arrows in screen space) ---
    if args.quiver_normals:
        # choose a reference lon/lat (used to define "outward" direction)
        if (args.ref_lon is not None) and (args.ref_lat is not None):
            ref_ll = np.array([args.ref_lon, args.ref_lat], dtype=float)
        else:
            # default: approximate by TPS-evaluated lon/lat at image center
            ref_ll = eval_fwd(model, np.array([[Wpx / 2, Hpx / 2]], dtype=float))[0]

        # coarse sampling grid in lon/lat
        q_lon_min = np.nanmin(LON)
        q_lon_max = np.nanmax(LON)
        q_lat_min = max(-90.0, np.nanmin(LAT))
        q_lat_max = min( 90.0, np.nanmax(LAT))

        lon_s = np.arange(np.floor(q_lon_min), np.ceil(q_lon_max) + 1e-9, max(1.0, float(args.quiver_step)))
        lat_s = np.arange(np.floor(q_lat_min), np.ceil(q_lat_max) + 1e-9, max(1.0, float(args.quiver_step)))
        Lq, Bq = np.meshgrid(lon_s, lat_s)
        LLq = np.c_[Lq.ravel(), Bq.ravel()]

        # map to pixels (use affine blend for stability off hull)
        XYq = blend_to_affine(LLq, eval_inv(model, LLq))
        Xq = XYq[:, 0]; Yq = XYq[:, 1]

        # keep only samples inside the expanded hull mask
        inside_q = hpath.contains_points(np.c_[Xq, Yq])
        LLq = LLq[inside_q]
        Xq = Xq[inside_q]; Yq = Yq[inside_q]

        # build an "outward" direction at each sample:
        # step a little further away from ref_ll in lon/lat, map to pixels, and form a pixel-space vector
        # eps is a small degrees step; tie it to quiver_step but smaller to keep arrows stable
        eps = max(0.2, float(args.quiver_step) * 0.25)
        dLL = LLq - ref_ll[None, :]
        dnorm = np.linalg.norm(dLL, axis=1, keepdims=True) + 1e-12
        step_dir = dLL / dnorm
        LLq2 = LLq + eps * step_dir  # nudge "beyond" current sample

        XYq2 = blend_to_affine(LLq2, eval_inv(model, LLq2))
        U = XYq2[:, 0] - Xq  # dx in pixels
#####

    # optional geodesic triangle / spherical excess
    tri_mode = args.triangle
    if tri_mode is not None:
        if tri_mode == "AUTO":
            # pick three widely separated valid pixels
            valid = np.argwhere(~mask)
            if valid.shape[0] >= 3:
                a = valid[0]; c = valid[-1]; b = valid[len(valid) // 2]
                A_ll = (float(LON[a[0], a[1]]), float(LAT[a[0], a[1]]))
                B_ll = (float(LON[b[0], b[1]]), float(LAT[b[0], b[1]]))
                C_ll = (float(LON[c[0], c[1]]), float(LAT[c[0], c[1]]))
            else:
                A_ll = B_ll = C_ll = None
        else:
            A_ll, B_ll, C_ll = parse_triangle_arg(tri_mode)

        if A_ll and B_ll and C_ll:
            for P_ll, Q_ll, color in [(A_ll, B_ll, "cyan"), (B_ll, C_ll, "cyan"), (C_ll, A_ll, "cyan")]:
                arc_ll = gc_arc_points(P_ll, Q_ll, n=300)
                arc_xy = blend_to_affine(arc_ll, eval_inv(model, arc_ll))
                ax.plot(arc_xy[:, 0], arc_xy[:, 1], color=color, lw=2.0, alpha=0.9)

            alpha = angle_at_vertex_deg(A_ll, B_ll, C_ll)
            beta = angle_at_vertex_deg(B_ll, C_ll, A_ll)
            gamma = angle_at_vertex_deg(C_ll, A_ll, B_ll)
            excess_deg = (alpha + beta + gamma) - 180.0

            for (name, llpt, ang) in [("A", A_ll, alpha), ("B", B_ll, beta), ("C", C_ll, gamma)]:
                xypt = blend_to_affine(np.array([llpt]), eval_inv(model, np.array([llpt])))[0]
                ax.plot(xypt[0], xypt[1], marker="o", ms=6, color="yellow", mec="k")
                ax.text(xypt[0] + 5, xypt[1] - 5, f"{name}  {ang:.2f}°", color="yellow",
                        fontsize=9, weight="bold", ha="left", va="bottom")

            ax.text(12, 24,
                    f"Triangle angle sum = {alpha + beta + gamma:.2f}°   (excess {excess_deg:.2f}° on WGS-84 reference)",
                    color="yellow", fontsize=11, weight="bold",
                    bbox=dict(facecolor="black", alpha=0.35, boxstyle="round,pad=0.25"))

    ax.set_title("Warped graticule (TPS from control points; Δn is diagnostic, not curvature)")
    plt.tight_layout()
    out = os.path.splitext(args.image)[0] + "_graticule_overlay.png"
    plt.savefig(out, dpi=160)
    plt.close(fig)
    print(f"Wrote {out}")

    # ---------- Optional curvature heatmap ----------
    if args.heatmap:
        # zone gating
        zone_mask = np.ones_like(LON, dtype=bool)
        if args.zone_lon_min is not None:
            zone_mask &= (LON >= args.zone_lon_min)
        if args.zone_lon_max is not None:
            zone_mask &= (LON <= args.zone_lon_max)
        if args.zone_lat_min is not None:
            zone_mask &= (LAT >= args.zone_lat_min)
        if args.zone_lat_max is not None:
            zone_mask &= (LAT <= args.zone_lat_max)
        mask_h = mask | ~zone_mask

        # point cloud from valid pixels
        valid = ~mask_h.ravel()
        lon_valid = LON.ravel()[valid]
        lat_valid = LAT.ravel()[valid]
        # --- Build pseudo-3D surface from TPS warp (enables concave/convex symmetry) ---
        # 1) Map LL -> image pixels via TPS (observed warp)
        XY_warp = eval_inv(model, np.c_[lon_valid, lat_valid])
        # 2) Global affine LL->XY (your stabilizer); use as "flat" reference
        XY_aff  = affine_map(np.c_[lon_valid, lat_valid])
        # 3) Height = non-affine residual magnitude (zero-centered)
        h = np.linalg.norm(XY_warp - XY_aff, axis=1)
        h -= (np.mean(h) if h.size else 0.0)
        # 4) Compose pseudo-3D points in (x,y,h) screen-space
        points_3d = np.c_[XY_warp, h]

        # Exclude samples that required affine blending (outside LL hull)
        inside_ll = (Delaunay(ll).find_simplex(np.c_[lon_valid, lat_valid]) >= 0)
        points_3d = points_3d[inside_ll]
        valid_idx = np.flatnonzero(valid)[inside_ll]
       
        # local signed mean curvature estimate via PCA normal + signed height / r^2
        tree = KDTree(points_3d)

        H_curv = np.zeros(len(points_3d))
        for i in range(len(points_3d)):
            p = points_3d[i]
            dists, idx = tree.query(p, k=9)  # self + 8 neighbors
            if len(idx) < 3:
                continue
            neighbors = points_3d[idx[1:]]
            centered = neighbors - p
            cov = np.cov(centered.T)
            if cov.shape[0] == 0:
                continue
            evals, evecs = np.linalg.eigh(cov)
            min_idx = np.argmin(evals)
            normal = evecs[:, min_idx].real
            normal /= (np.linalg.norm(normal) + 1e-12)
####
            # Do NOT force "outward" via Earth-center; keep neutral orientation.
            # Sign relative to a simple viewer vector along +z (screen-space):
            view = np.array([0.0, 0.0, 1.0])
            if np.dot(normal, view) < 0:
                normal = -normal
            projs = np.dot(centered, normal)
            dist_sq = dists[1:] ** 2 + 1e-10
            # No sign flip; sign now reflects convex(away)/concave(toward) vs viewer
            H_curv[i] = np.mean(projs / dist_sq)

        H_grid = np.full_like(LON, np.nan)
        H_grid.ravel()[valid_idx] = H_curv

        fig_h, ax_h = plt.subplots(figsize=(16, 9))
        ax_h.imshow(arr)
        ax_h.set_xlim(0, Wpx); ax_h.set_ylim(Hpx, 0)

#####
        # --- Red/Blue diverging map (red pill ↔ white ↔ blue pill) ---
        # negative (concave / inward) → red, positive (convex / outward) → blue
        og_cmap = LinearSegmentedColormap.from_list(
            "og_div6",
            [
                (0.00, "#b71c1c"),  # deep red (Red Pill)
                (0.20, "#ef5350"),  # bright red
                (0.40, "#ffcdd2"),  # light pink
                (0.50, "#ffffff"),  # white neutral midpoint (balance)
                (0.60, "#bbdefb"),  # light blue
                (0.80, "#42a5f5"),  # bright blue
                (1.00, "#0d47a1"),  # deep blue (Blue Pill)
            ]
        )

        # --- Optional smoothing to reveal gradients (applied only to valid pixels) ---
        H_plot = H_grid.copy()
        if float(args.heatmap_sigma) > 0.0:
            # preserve NaNs by smoothing a masked field
            mask_valid = ~np.isnan(H_plot)
            H_filled = np.where(mask_valid, H_plot, 0.0)
            W = gaussian_filter(mask_valid.astype(float), args.heatmap_sigma)
            HF = gaussian_filter(H_filled, args.heatmap_sigma)
            with np.errstate(invalid="ignore", divide="ignore"):
                H_plot = np.where(W > 1e-6, HF / W, np.nan)

        # --- Robust symmetric color limits by percentile of |H| ---
        abs_vals = np.abs(H_plot[~np.isnan(H_plot)])
        if abs_vals.size:
            p = np.clip(float(args.heatmap_percentile), 50.0, 100.0)
            vlim = np.percentile(abs_vals, p)
        else:
            vlim = 1.0
        norm = TwoSlopeNorm(vmin=-vlim, vcenter=0.0, vmax=vlim)

        # --- Render: imshow (continuous) or contourf (banded with many levels) ---
        if args.heatmap_mode == "imshow":
            hmap = ax_h.imshow(
                H_plot, cmap=og_cmap, norm=norm, alpha=0.65, extent=(0, Wpx, Hpx, 0), interpolation="bilinear"
            )
        else:
            # levels symmetric about 0; ensure odd to include a zero band
            L = max(3, int(args.heatmap_levels) | 1)  # force odd
            levels = np.linspace(-vlim, vlim, L)
            hmap = ax_h.contourf(
                np.linspace(0, Wpx, H_plot.shape[1]),
                np.linspace(0, Hpx, H_plot.shape[0]),
                H_plot, levels=levels, cmap=og_cmap, alpha=0.65, extend="both"
            )
            # optional zero-contour line for reference
            try:
                ax_h.contour(
                    np.linspace(0, Wpx, H_plot.shape[1]),
                    np.linspace(0, Hpx, H_plot.shape[0]),
                    H_plot, levels=[0.0], colors="k", linewidths=0.8, alpha=0.6
                )
            except Exception:
                pass

        cbar = fig_h.colorbar(hmap, ax=ax_h)
        cbar.set_label("Signed 'TPS-warp' Curvature (arb. units; red=concave, blue=convex)")
        # nicer ticks: symmetric around zero
        try:
            ticks = np.linspace(-vlim, vlim, 5)
            cbar.set_ticks(ticks)
        except Exception:
            pass
######
        ax_h.set_title("Signed Curvature Heatmap  (percentile & sigma control gradients)")
        out_h = os.path.splitext(args.image)[0] + "_curvature_heatmap.png"
        plt.tight_layout()
        plt.savefig(out_h, dpi=160)
        plt.close(fig_h)
        print(f"Wrote {out_h}")

    # print spherical excess if no explicit triangle requested (quick diagnostic)
    if not args.triangle:
        try:
            flat_mask = ~mask
            A_ll = (LON[flat_mask][0], LAT[flat_mask][0])
            B_ll = (LON[flat_mask][-1], LAT[flat_mask][-1])
            C_ll = (LON[flat_mask][len(LON[flat_mask]) // 2], LAT[flat_mask][len(LON[flat_mask]) // 2])
            alpha = angle_at_vertex_deg(A_ll, B_ll, C_ll)
            beta = angle_at_vertex_deg(B_ll, C_ll, A_ll)
            gamma = angle_at_vertex_deg(C_ll, A_ll, B_ll)
            excess = (alpha + beta + gamma) - 180.0
            print(f"Spherical excess (WGS-84 reference): {excess:.2f}°")
        except Exception:
            pass

if __name__ == "__main__":
    main()
