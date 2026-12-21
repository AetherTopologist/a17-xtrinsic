#!/usr/bin/env python3
"""
Warp a lon/lat graticule into the ISS image using TPS fit from control_points.csv.

Outputs:
  <image>_graticule_overlay.png   (warped meridians/parallels)
  <image>_tps_LOO_errors.csv      (leave-one-out per-point errors)
  prints LOO RMSE in km

Usage:
  python warp_graticule_overlay.py --image ISS031-E-123071_lrg.jpg --csv control_points.csv --lon-step 1 --lat-step 1
"""

import argparse, os, json, math
import numpy as np
import pandas as pd
from PIL import Image
import matplotlib.pyplot as plt
from scipy.spatial import Delaunay
from matplotlib.path import Path
from scipy.spatial import ConvexHull

def _U(r2):
    with np.errstate(divide="ignore", invalid="ignore"):
        out = r2 * np.log(r2 + 1e-300)
    out[r2==0] = 0.0
    return out

def _tps_xy_of(model, lon, lat):
    return eval_inv(model, np.array([[lon, lat]], dtype=float))[0]

def _estimate_limb_center(model, ll_ctrl):
    # TPS of the median lon/lat is a good center proxy for orthographic EPIC
    lon0 = float(np.median(ll_ctrl[:,0])); lat0 = float(np.median(ll_ctrl[:,1]))
    return _tps_xy_of(model, lon0, lat0)

def _draw_limb(ax, cx, cy, r, color="white", alpha=0.8, lw=1.5):
    t = np.linspace(0, 2*np.pi, 720)
    ax.plot(cx + r*np.cos(t), cy + r*np.sin(t), color=color, lw=lw, alpha=alpha)

def tps_fit(ctrl_xy, values, lam=1e-3):
    N = ctrl_xy.shape[0]
    dx = ctrl_xy[:,None,0] - ctrl_xy[None,:,0]
    dy = ctrl_xy[:,None,1] - ctrl_xy[None,:,1]
    r2 = dx*dx + dy*dy
    K  = _U(r2)
    P  = np.c_[np.ones((N,1)), ctrl_xy]
    A = np.zeros((N+3, N+3))
    A[:N,:N] = K + lam*np.eye(N)
    A[:N,N:] = P
    A[N:,:N] = P.T
    b = np.zeros(N+3)
    b[:N] = values
    sol = np.linalg.solve(A,b)
    w = sol[:N]; a = sol[N:]
    return w,a

def tps_fit_bidir(xy_img, lonlat, lam=1e-3):
    w_lon,a_lon = tps_fit(xy_img, lonlat[:,0], lam)
    w_lat,a_lat = tps_fit(xy_img, lonlat[:,1], lam)
    w_x,a_x = tps_fit(lonlat, xy_img[:,0], lam)
    w_y,a_y = tps_fit(lonlat, xy_img[:,1], lam)
    return {"fwd":{"ctrl":xy_img,"w_lon":w_lon,"a_lon":a_lon,"w_lat":w_lat,"a_lat":a_lat},
            "inv":{"ctrl":lonlat,"w_x":w_x,"a_x":a_x,"w_y":w_y,"a_y":a_y}}

def tps_eval(ctrl_xy,w,a,qxy):
    dx = qxy[:,None,0] - ctrl_xy[None,:,0]
    dy = qxy[:,None,1] - ctrl_xy[None,:,1]
    r2 = dx*dx + dy*dy
    K  = _U(r2)
    P  = np.c_[np.ones((qxy.shape[0],1)), qxy]
    return K.dot(w) + P.dot(a)

def eval_fwd(model, qxy):    # image -> lon/lat
    lon = tps_eval(model["fwd"]["ctrl"], model["fwd"]["w_lon"], model["fwd"]["a_lon"], qxy)
    lat = tps_eval(model["fwd"]["ctrl"], model["fwd"]["w_lat"], model["fwd"]["a_lat"], qxy)
    return np.c_[lon,lat]
def eval_inv(model, qll):    # lon/lat -> image
    x = tps_eval(model["inv"]["ctrl"], model["inv"]["w_x"], model["inv"]["a_x"], qll)
    y = tps_eval(model["inv"]["ctrl"], model["inv"]["w_y"], model["inv"]["a_y"], qll)
    return np.c_[x,y]

ap = argparse.ArgumentParser()
ap.add_argument("--image", required=True)
ap.add_argument("--csv",   default="control_points.csv")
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
                help="Overlay contours of normal 'splay' (angle between outward normals vs reference point)")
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

args = ap.parse_args()

if not os.path.exists(args.image): raise FileNotFoundError(args.image)
if not os.path.exists(args.csv):   raise FileNotFoundError(args.csv)

df = pd.read_csv(args.csv)
df = df[["name","x_px","y_px","lon_deg","lat_deg"]].dropna()
xy = df[["x_px","y_px"]].to_numpy(float)
ll = df[["lon_deg","lat_deg"]].to_numpy(float)
if len(df) < 6: raise RuntimeError("Need at least 6 control points.")

# Fit TPS
model = tps_fit_bidir(xy, ll, lam=args.lam)

# ---- Convex-hull + global affine for stable extrapolation ----
# Triangulation in lon/lat space to know which sample points are inside the hull.
triLL = Delaunay(ll)

# Global affine: map lon/lat -> image (x,y) by least squares.
# Solve [lon lat 1] * coeffs ≈ x   and   [lon lat 1] * coeffs ≈ y
A = np.c_[ll, np.ones(len(ll))]
ax_aff, _, _, _ = np.linalg.lstsq(A, xy[:,0], rcond=None)
ay_aff, _, _, _ = np.linalg.lstsq(A, xy[:,1], rcond=None)

def affine_map(ll_arr: np.ndarray) -> np.ndarray:
    """Apply the global affine lon/lat -> (x,y)."""
    B = np.c_[ll_arr, np.ones(len(ll_arr))]
    return np.c_[B @ ax_aff, B @ ay_aff]

def blend_to_affine(ll_arr: np.ndarray, xy_tps: np.ndarray, w: float = None) -> np.ndarray:
    """
    Blend TPS with affine only for points fully outside convex hull.
    Smoothly clamp transitions using barycentric containment.
    """
    if w is None:
        w = args.blend_w

    # Identify which lon/lat samples are inside the convex hull
    inside = triLL.find_simplex(ll_arr) >= 0
    if inside.all():
        return xy_tps

    xy_aff = affine_map(ll_arr)
    out = xy_tps.copy()

    # Only blend the OUTSIDE points
    outside_mask = ~inside
    if np.any(outside_mask):
        # Gradual blend weight, 0 at hull edge → w at far field
        # Estimate distance from hull as minimum distance to convex hull vertices
        hull_pts = triLL.points[triLL.convex_hull.flatten()]
        d = np.linalg.norm(ll_arr[outside_mask, None, :] - hull_pts[None, :, :], axis=-1).min(axis=-1)
        d_norm = np.clip(d / np.percentile(d, 95), 0, 1)
        alpha = (d_norm ** 0.5) * w
        out[outside_mask] = (
            (1 - alpha)[:, None] * xy_tps[outside_mask]
            + alpha[:, None] * xy_aff[outside_mask]
        )
    return out

# LOO validation
rows = []
for i in range(len(df)):
    m = np.ones(len(df), dtype=bool); m[i] = False
    #mdl = tps_fit_bidir(xy[m], ll[m], lam=1e-3)
    mdl   = tps_fit_bidir(xy[m], ll[m], lam=args.lam)  # in LOO
    pred = eval_fwd(mdl, xy[i:i+1])[0]
    lon_err = pred[0] - ll[i,0]; lat_err = pred[1] - ll[i,1]
    # haversine
    R = 6371.0
    dlat = np.radians(lat_err); dlon = np.radians(lon_err)
    a = np.sin(dlat/2)**2 + np.cos(np.radians(ll[i,1]))*np.cos(np.radians(pred[1]))*np.sin(dlon/2)**2
    c = 2*np.arctan2(np.sqrt(a), np.sqrt(1-a))
    km = R*c
    rows.append({"name":df.iloc[i]["name"],"lon_err_deg":lon_err,"lat_err_deg":lat_err,"err_km":km})
df_loo = pd.DataFrame(rows)
df_loo.to_csv(os.path.splitext(args.image)[0]+"_tps_LOO_errors.csv", index=False)
print(f"LOO RMSE: {np.sqrt(np.mean(df_loo['err_km']**2)):.2f} km")

###################
# ---- Overlay LOO errors on the image (helps spot outliers) ----
err = df_loo["err_km"].to_numpy()
xy_pts = xy  # image control points

# Load image just for this overlay
im2  = Image.open(args.image).convert("RGB")
arr2 = np.asarray(im2)
H2, W2, _ = arr2.shape

fig2, ax2 = plt.subplots(figsize=(W2/160, H2/160), dpi=160)
ax2.imshow(arr2)
ax2.set_xlim(0, W2); ax2.set_ylim(H2, 0)
ax2.set_xticks([]); ax2.set_yticks([])

# color by error
colors = np.where(err > 15, "red", np.where(err > 5, "orange", "lime"))
ax2.scatter(xy_pts[:,0], xy_pts[:,1], c=colors, s=36, edgecolors="k", linewidths=0.6)
for i,(x,y) in enumerate(xy_pts):
    ax2.text(x+5, y-5, f"{err[i]:.1f} km", fontsize=8, color="white", weight="bold")

ax2.set_title(f"Control points LOO error (RMSE {np.sqrt(np.mean(err**2)):.1f} km)")
out2 = os.path.splitext(args.image)[0] + "_control_points_LOO_overlay.png"
plt.tight_layout(); plt.savefig(out2, dpi=160); plt.close(fig2)
#####################

# Build a graticule over the lon/lat span of your control points (with small padding)
lon_min = args.lon_min if args.lon_min is not None else ll[:,0].min()-1.0
lon_max = args.lon_max if args.lon_max is not None else ll[:,0].max()+1.0
lat_min = args.lat_min if args.lat_min is not None else ll[:,1].min()-0.8
lat_max = args.lat_max if args.lat_max is not None else ll[:,1].max()+0.8
lon_lines = np.arange(np.floor(lon_min), np.ceil(lon_max)+1e-6, args.lon_step)
lat_lines = np.arange(np.floor(lat_min), np.ceil(lat_max)+1e-6, args.lat_step)

#################
if args.full_disk:
    # Cover the whole visible hemisphere in lon/lat.
    # Choose center from the median of control points; +/- 90° spans a hemisphere.
    lon0 = float(np.median(ll[:,0]))
    lat0 = float(np.median(ll[:,1]))
    lon_min, lon_max = lon0 - 90.0, lon0 + 90.0
    lat_min, lat_max = max(-90.0, lat0 - 90.0), min(90.0, lat0 + 90.0)
    lon_lines = np.arange(np.floor(lon_min), np.ceil(lon_max) + 1e-6, max(args.lon_step, 5.0))
    lat_lines = np.arange(np.floor(lat_min), np.ceil(lat_max) + 1e-6, max(args.lat_step, 5.0))
######################

def ecef_from_ll(lon_deg, lat_deg, R=6371000.0):
    lon = np.radians(lon_deg); lat = np.radians(lat_deg)
    x = R * np.cos(lat) * np.cos(lon)
    y = R * np.cos(lat) * np.sin(lon)
    z = R * np.sin(lat)
    return np.c_[x,y,z]

def unit_normals_from_ll(lon_deg, lat_deg):
    # On a sphere, outward normal == unit ECEF position.
    v = ecef_from_ll(lon_deg, lat_deg, R=1.0)
    # Already unit on unit sphere.
    return v

def central_angle_deg(lonlatA, lonlatB):
    # great-circle central angle between two lon/lat points (spherical)
    A = unit_normals_from_ll(lonlatA[0], lonlatA[1])[0]
    B = unit_normals_from_ll(lonlatB[0], lonlatB[1])[0]
    # clamp dot to [-1,1]
    c = np.clip(np.dot(A,B), -1.0, 1.0)
    return np.degrees(np.arccos(c))

def haversine_m(lonlatA, lonlatB, R=6371000.0):
    lon1, lat1 = np.radians(lonlatA)
    lon2, lat2 = np.radians(lonlatB)
    dlon = lon2 - lon1; dlat = lat2 - lat1
    a = np.sin(dlat/2)**2 + np.cos(lat1)*np.cos(lat2)*np.sin(dlon/2)**2
    return 2*R*np.arctan2(np.sqrt(a), np.sqrt(1-a))

def angle_at_vertex_deg(A_ll, B_ll, C_ll):
    # angle at A of geodesic triangle ABC on sphere using cross-product formula
    A = unit_normals_from_ll(A_ll[0], A_ll[1])[0]
    B = unit_normals_from_ll(B_ll[0], B_ll[1])[0]
    C = unit_normals_from_ll(C_ll[0], C_ll[1])[0]
    BA = np.cross(B, A); CA = np.cross(C, A)
    # angle between BA and CA in the tangent plane at A
    num = np.dot(BA, CA)
    den = np.linalg.norm(BA) * np.linalg.norm(CA)
    ang = np.arccos(np.clip(num/den, -1.0, 1.0))
    return np.degrees(ang)

def gc_arc_points(A_ll, B_ll, n=200):
    # interpolate n points along the great circle from A to B on the unit sphere
    A = unit_normals_from_ll(A_ll[0], A_ll[1])[0]
    B = unit_normals_from_ll(B_ll[0], B_ll[1])[0]
    omega = np.arccos(np.clip(np.dot(A,B), -1.0, 1.0))
    if omega < 1e-12:
        return np.tile(np.array(A)[None,:], (n,1))
    s = np.linspace(0, 1, n)[:,None]
    # Slerp on the sphere
    sin_om = np.sin(omega)
    P = (np.sin((1-s)*omega)/sin_om)*A + (np.sin(s*omega)/sin_om)*B
    # convert back to lon/lat
    x,y,z = P[:,0], P[:,1], P[:,2]
    lon = np.degrees(np.arctan2(y, x))
    lat = np.degrees(np.arctan2(z, np.sqrt(x*x+y*y)))
    return np.c_[lon, lat]

def parse_triangle_arg(s):
    pts = []
    for chunk in s.split(";"):
        a,b = chunk.split(",")
        pts.append((float(a), float(b)))
    if len(pts)!=3: raise ValueError("Need exactly 3 vertices for --triangle")
    return pts

#######
# --------------------------------------------------------------------
# Render (contour method): draw contours of LON(x,y) and LAT(x,y)
# --------------------------------------------------------------------
arr = np.asarray(Image.open(args.image).convert("RGB"))
H, W, _ = arr.shape
fig, ax = plt.subplots(figsize=(16, 9))
ax.imshow(arr)
ax.set_xlim(0, W); ax.set_ylim(H, 0)

##############
cx = cy = Rimg = None
if args.full_disk:
    if (args.limb_x is None) or (args.limb_y is None):
        cx, cy = _estimate_limb_center(model, ll)
    else:
        cx, cy = float(args.limb_x), float(args.limb_y)

    if args.limb_r is not None:
        Rimg = float(args.limb_r)
        _draw_limb(ax, cx, cy, Rimg, color="white", alpha=0.8, lw=1.5)
################

# Build a dense image grid
nx, ny = 1800, 1200   # increase for smoother curves, decrease for speed
xs = np.linspace(0, W-1, nx)
ys = np.linspace(0, H-1, ny)
XX, YY = np.meshgrid(xs, ys)
grid_xy = np.c_[XX.ravel(), YY.ravel()]

# Evaluate TPS forward mapping (image -> lon/lat)
grid_ll = eval_fwd(model, grid_xy)
LON = grid_ll[:, 0].reshape(ny, nx)
LAT = grid_ll[:, 1].reshape(ny, nx)

# Build a convex hull in IMAGE space and mask outside (avoid extrapolation artifacts)
hull = ConvexHull(xy)          # xy are your image control points (already defined above)
hull_poly = xy[hull.vertices]  # (M,2)
# expand hull slightly so contours don't get clipped right on the edge
cx, cy = hull_poly.mean(axis=0)
# NumPy 2.0 compatibility: use np.ptp instead of ndarray.ptp()
span = max(float(np.ptp(hull_poly[:,0])), float(np.ptp(hull_poly[:,1])))
expand = 0.02 * max(W, H) / max(1.0, span)  # ~2% expansion normalized by span
# expand hull by ~2% around its centroid (scale, not translation)
scale = 1.02
hull_expanded = np.column_stack([
    cx + (hull_poly[:,0] - cx) * scale,
    cy + (hull_poly[:,1] - cy) * scale
])
hpath = Path(np.vstack([hull_expanded, hull_expanded[0]]))

mask = ~hpath.contains_points(np.c_[XX.ravel(), YY.ravel()]).reshape(ny, nx)
LONm = np.ma.array(LON, mask=mask)
LATm = np.ma.array(LAT, mask=mask)

# Draw contours at your requested levels
lon_cs = ax.contour(XX, YY, LONm, levels=lon_lines, linewidths=1.5)
lat_cs = ax.contour(XX, YY, LATm, levels=lat_lines, linewidths=1.5)

# ----------------- Normal-splay (extrinsic) overlay -----------------
if args.show_normal_splay:
    # choose reference lon/lat: user-specified or TPS(image center)
    if (args.ref_lon is not None) and (args.ref_lat is not None):
        ref_ll = np.array([args.ref_lon, args.ref_lat])
    else:
        ref_ll = eval_fwd(model, np.array([[W/2, H/2]], dtype=float))[0]

    # compute central-angle (deg) between normals at each grid point and ref normal
    ref_lon_grid = np.full_like(LON, ref_ll[0])
    ref_lat_grid = np.full_like(LAT, ref_ll[1])

    # vectorized angle via dot(n_ref, n)
    n_ref = unit_normals_from_ll(ref_lon_grid.ravel(), ref_lat_grid.ravel())
    n_pix = unit_normals_from_ll(LON.ravel(), LAT.ravel())
    dots = np.sum(n_ref * n_pix, axis=1)
    ang_deg = np.degrees(np.arccos(np.clip(dots, -1.0, 1.0))).reshape(LON.shape)

    # mask outside control hull
    angm = np.ma.array(ang_deg, mask=mask)

    # draw a few isocontours of normal separation (e.g., every 0.25°)
    levels = np.arange(0.25, 5.25, 0.25)  # tweak as you like
    cs = ax.contour(XX, YY, angm, levels=np.arange(0.25, 6.01, 0.25),
                    linewidths=1.6, linestyles="--", alpha=0.9, colors="crimson")
    try:
        ax.clabel(cs, cs.levels[::2], inline=True,
                fmt=lambda v: f"Δn {v:.2f}°", fontsize=10)
    except Exception:
        pass

    # Tiny legend
    ax.text(8, 18, "Δn = angle between outward normals\n(ref vs pixel • higher ⇒ farther on sphere)",
            color="crimson", fontsize=9, bbox=dict(facecolor="black", alpha=0.35, boxstyle="round,pad=0.25"))

    # annotate the reference point
    ref_xy = eval_inv(model, ref_ll[None,:])[0]
    ax.plot(ref_xy[0], ref_xy[1], marker="x", ms=8, mew=2, color="red")
    ax.text(ref_xy[0]+6, ref_xy[1]-6, f"ref {ref_ll[0]:.2f}°, {ref_ll[1]:.2f}°", color="red",
            fontsize=9, ha="left", va="bottom", weight="bold")

###################
# ---------- Normal quiver (orthographic radial assumption) ----------
if args.full_disk and args.quiver_normals and (cx is not None) and (cy is not None):
    # sample a coarse lat/lon grid and project to image
    lons_samp = np.arange(lon_min, lon_max + 1e-6, args.quiver_step)
    lats_samp = np.arange(lat_min, lat_max + 1e-6, args.quiver_step)
    LLs = np.array([(lo,la) for la in lats_samp for lo in lons_samp], dtype=float)
    XYs = eval_inv(model, LLs)
    # keep points that fall inside the disk (if R known) or inside hull
    keep = np.isfinite(XYs).all(axis=1)
    if Rimg is not None:
        rr = np.hypot(XYs[:,0]-cx, XYs[:,1]-cy)
        keep &= rr <= (Rimg - args.quiver_scale*1.5)
    XYs = XYs[keep]

    # radial arrows from center = projected outward normals (orthographic)
    dx = XYs[:,0] - cx
    dy = XYs[:,1] - cy
    norm = np.hypot(dx, dy) + 1e-9
    ux, uy = dx/norm, dy/norm
    L = args.quiver_scale
    # draw short line segments
    for x,y,u,v in zip(XYs[:,0], XYs[:,1], ux, uy):
        ax.plot([x, x + L*u], [y, y + L*v], color="orange", lw=1.4, alpha=0.85)
    ax.text(12, 86, "orange arrows = outward surface normals (orthographic)", color="orange",
            fontsize=9, bbox=dict(facecolor="black", alpha=0.35, boxstyle="round,pad=0.25"))
####################

# ----------------- Geodesic triangle (intrinsic curvature) -----------------
def _auto_triangle_from_mask(LON, LAT, mask):
    # pick three well-separated valid samples inside mask
    valid = np.argwhere(~mask)
    if valid.shape[0] < 3:
        raise RuntimeError("Not enough valid pixels to auto-build a triangle.")
    # corners-ish: first, last, and mid
    a = valid[0]; c = valid[-1]; b = valid[len(valid)//2]
    A_ll = (float(LON[a[0], a[1]]), float(LAT[a[0], a[1]]))
    B_ll = (float(LON[b[0], b[1]]), float(LAT[b[0], b[1]]))
    C_ll = (float(LON[c[0], c[1]]), float(LAT[c[0], c[1]]))
    return A_ll, B_ll, C_ll

# --- use triangle arg ---
tri_mode = args.triangle  # None, "AUTO", or "lon1,lat1;lon2,lat2;lon3,lat3"

if tri_mode is not None:
    if tri_mode == "AUTO":
        try:
            A_ll, B_ll, C_ll = _auto_triangle_from_mask(LON, LAT, mask)
        except Exception:
            A_ll = B_ll = C_ll = None
    else:
        A_ll, B_ll, C_ll = parse_triangle_arg(tri_mode)

    if A_ll and B_ll and C_ll:
        # (draw edges & labels exactly as in your earlier block)
        for P_ll, Q_ll, color in [(A_ll,B_ll,"cyan"), (B_ll,C_ll,"cyan"), (C_ll,A_ll,"cyan")]:
            arc_ll = gc_arc_points(P_ll, Q_ll, n=300)
            arc_xy = eval_inv(model, arc_ll)
            ax.plot(arc_xy[:,0], arc_xy[:,1], color=color, lw=2.0, alpha=0.9)

        alpha = angle_at_vertex_deg(A_ll, B_ll, C_ll)
        beta  = angle_at_vertex_deg(B_ll, C_ll, A_ll)
        gamma = angle_at_vertex_deg(C_ll, A_ll, B_ll)
        excess_deg = (alpha + beta + gamma) - 180.0

        for (name,llpt,ang) in [("A",A_ll,alpha), ("B",B_ll,beta), ("C",C_ll,gamma)]:
            xypt = eval_inv(model, np.array([llpt]))[0]
            ax.plot(xypt[0], xypt[1], marker="o", ms=6, color="yellow", mec="k")
            ax.text(xypt[0]+5, xypt[1]-5, f"{name}  {ang:.2f}°", color="yellow",
                    fontsize=9, weight="bold", ha="left", va="bottom")

        ax.text(12, 24, f"Triangle angle sum = {alpha+beta+gamma:.2f}°   (excess {excess_deg:.2f}° > 0 ⇒ K>0)",
                color="yellow", fontsize=11, weight="bold",
                bbox=dict(facecolor="black", alpha=0.35, boxstyle="round,pad=0.25"))

# Label every other contour (keeps it readable)
def _label(cs, fmt):
    try:
        ax.clabel(cs, cs.levels[::2], inline=True, fmt=fmt, fontsize=9)
    except Exception:
        pass

_label(lon_cs, fmt=lambda v: f"lon {v:.1f}°")
_label(lat_cs, fmt=lambda v: f"lat {v:.1f}°")

# Optional: outline the expanded hull so you see the “safe” region
ax.plot(np.r_[hull_expanded[:,0], hull_expanded[0,0]],
        np.r_[hull_expanded[:,1], hull_expanded[0,1]],
        color="k", lw=0.8, alpha=0.35)

ax.set_title("Warped graticule (TPS contours from control points)")
plt.tight_layout()
out = os.path.splitext(args.image)[0] + "_graticule_overlay.png"

if not args.triangle:
    try:
        # auto-pick 3 lon/lat vertices from your hull region (roughly corners)
        A_ll = (LON[~mask][0],          LAT[~mask][0])
        B_ll = (LON[~mask][-1],         LAT[~mask][-1])
        C_ll = (LON[~mask][len(LON[~mask])//2], LAT[~mask][len(LON[~mask])//2])
        # compute angles/excess (reuse helpers you added)
        alpha = angle_at_vertex_deg(A_ll, B_ll, C_ll)
        beta  = angle_at_vertex_deg(B_ll, C_ll, A_ll)
        gamma = angle_at_vertex_deg(C_ll, A_ll, B_ll)
        excess = (alpha+beta+gamma)-180.0
        ax.text(8, 42, f"Spherical excess: {excess:.2f}° ⇒ K>0",
                color="yellow", fontsize=11, weight="bold",
                bbox=dict(facecolor="black", alpha=0.35, boxstyle="round,pad=0.25"))
    except Exception:
        pass

plt.savefig(out, dpi=160)
plt.close(fig)
print(f"Wrote {out}")

########