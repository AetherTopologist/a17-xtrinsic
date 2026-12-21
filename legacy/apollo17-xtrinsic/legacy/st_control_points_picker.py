# st_control_points_picker.py
# Streamlit Control Points Picker — ISS image edition (clean, single-layout version)

import io
import zipfile
import glob
import pathlib

import os, sys, json, subprocess, tempfile
from dataclasses import dataclass, asdict
from typing import List, Optional, Tuple

import math
import numpy as np
import pandas as pd
from PIL import Image

import streamlit as st
from streamlit_image_coordinates import streamlit_image_coordinates
from streamlit_folium import st_folium
import folium
import matplotlib.pyplot as plt

from st_aggrid import AgGrid, GridOptionsBuilder, GridUpdateMode

from PIL import Image, ImageOps

# ----------------- Data model -----------------
@dataclass
class Pt:
    name: str
    x_px: float
    y_px: float
    lon_deg: float
    lat_deg: float

CSV_COLS = ["name", "x_px", "y_px", "lon_deg", "lat_deg"]

# ----------------- Session init -----------------
def _init_state():
    ss = st.session_state
    ss.setdefault("rows", [])                       # List[Pt]
    ss.setdefault("selected_idx", None)             # int | None
    ss.setdefault("image_path", "")
    ss.setdefault("csv_path", "data/control_points.csv")
    ss.setdefault("lon_step", 1.0)
    ss.setdefault("lat_step", 1.0)
    ss.setdefault("lam", 0.02)
    ss.setdefault("lon_min", None)
    ss.setdefault("lon_max", None)
    ss.setdefault("lat_min", None)
    ss.setdefault("lat_max", None)
    ss.setdefault("status", "Ready.")
    ss.setdefault("img_w", None)
    ss.setdefault("img_h", None)
    # capture buffers
    ss.setdefault("last_xy", None)                 # (x,y)
    ss.setdefault("last_lonlat", None)             # (lon,lat)
    # editor fields (so we can programmatically update)

    ss.setdefault("auto_fill", True)
    ss.setdefault("_applied_xy", None)       # guard to avoid rerun loops
    ss.setdefault("_applied_lonlat", None)
    # Initial values for editor widgets (only used the very first render)
    ss.setdefault("ed_name", "")
    ss.setdefault("ed_x", 0.0)
    ss.setdefault("ed_y", 0.0)
    ss.setdefault("ed_lon", 0.0)
    ss.setdefault("ed_lat", 0.0)

    # NEW: pending values that will be applied before widgets are created
    ss.setdefault("_ed_x_pending", None)
    ss.setdefault("_ed_y_pending", None)
    ss.setdefault("_ed_lon_pending", None)
    ss.setdefault("_ed_lat_pending", None)
    ss.setdefault("_ed_name_pending", None)   # NEW

    # --- new overlay options for warp_graticule_overlay.py ---
    ss.setdefault("show_normal_splay", False)
    ss.setdefault("ref_lon", None)
    ss.setdefault("ref_lat", None)
    ss.setdefault("triangle_arg", "")  # format: "lon1,lat1;lon2,lat2;lon3,lat3"

    ss.setdefault("full_disk", False)
    ss.setdefault("limb_x", None)
    ss.setdefault("limb_y", None)
    ss.setdefault("limb_r", None)
    ss.setdefault("quiver_normals", False)
    ss.setdefault("quiver_step", 10.0)
    ss.setdefault("quiver_scale", 18.0)
    # Viewport for zoom/pan
    ss.setdefault("viewport_w", 800)  # Fixed viewport width (px)
    ss.setdefault("viewport_h", 600)  # Fixed viewport height (px)
    ss.setdefault("zoom_level", 1.0)  # Zoom factor (1.0 = original size)
    ss.setdefault("pan_x", 0.0)       # Pan offset in original image pixels
    ss.setdefault("pan_y", 0.0)

    ss.setdefault("img_w_key", 1100)   # default photo width in px
    ss.setdefault("_img_w_pending", None)  # you already added this if you followed the last patch

    # --- curvature heatmap controls ---
    ss.setdefault("heatmap", False)
    ss.setdefault("zone_lon_min", None)
    ss.setdefault("zone_lon_max", None)
    ss.setdefault("zone_lat_min", None)
    ss.setdefault("zone_lat_max", None)

    # --- packaging (zip) ---
    ss.setdefault("_zip_payload", None)   # bytes for download_button
    ss.setdefault("_zip_name", None)      # suggested filename for the zip

# ----------------- I/O helpers -----------------
def load_image_dims(path: str):
    try:
        with Image.open(path) as im:
            # Normalize EXIF orientation so width/height match what the browser shows
            try:
                im = ImageOps.exif_transpose(im)
            except Exception:
                pass
            return im.size  # (W, H) after transpose
    except Exception:
        return None, None

def save_csv(path: str, rows: List[Pt]):
    df = pd.DataFrame([asdict(p) for p in rows], columns=CSV_COLS)
    df.to_csv(path, index=False)

def load_csv(path: str) -> List[Pt]:
    df = pd.read_csv(path)
    for c in ["x_px", "y_px", "lon_deg", "lat_deg"]:
        if c in df.columns:
            df[c] = pd.to_numeric(df[c], errors="coerce")
    out: List[Pt] = []
    for _, r in df.iterrows():
        out.append(Pt(
            name=str(r.get("name", "")),
            x_px=float(r.get("x_px", np.nan)),
            y_px=float(r.get("y_px", np.nan)),
            lon_deg=float(r.get("lon_deg", np.nan)),
            lat_deg=float(r.get("lat_deg", np.nan)),
        ))
    return out

def export_points_overlay(image_path: str, rows: List[Pt]) -> Optional[str]:
    if not os.path.exists(image_path):
        return None
    base, _ = os.path.splitext(image_path)
    out = base + "_control_points_overlay.png"

    fig, ax = plt.subplots(figsize=(10, 6))

    im = Image.open(image_path).convert("RGB")
    # Normalize orientation so pixels match what the widget showed
    try:
        im = ImageOps.exif_transpose(im)
    except Exception:
        pass

    W, H = im.size
    ax.imshow(im)
    ax.set_xlim(0, W); ax.set_ylim(H, 0)
    ax.set_xticks([]); ax.set_yticks([])

    xs = [r.x_px for r in rows if np.isfinite(r.x_px)]
    ys = [r.y_px for r in rows if np.isfinite(r.y_px)]
    ax.scatter(xs, ys, s=30)
    for i, (x, y) in enumerate(zip(xs, ys), start=1):
        ax.text(x + 6, y - 6, str(i), fontsize=9, weight="bold")

    fig.tight_layout()
    fig.savefig(out, dpi=160)
    plt.close(fig)
    return out

def _sanitize_basename(stem: str) -> str:
   """Make a safe, short file stem for downloads."""
   safe = "".join(ch if (ch.isalnum() or ch in "-_.") else "_" for ch in stem)
   return safe[:80] or "package"

def _collect_generated_artifacts(image_path: str) -> list[str]:
    """
    Gather the typical files this app (and warp script) creates for a given image.
    Returns paths that actually exist on disk.
    """
    if not image_path:
        return []
    base, _ = os.path.splitext(image_path)
    candidates = [
        f"{base}_control_points_overlay.png",
        f"{base}_graticule_overlay.png",
        f"{base}_graticule_dlt.png",
        f"{base}_curvature_heatmap.png",
        f"{base}_control_points_LOO_overlay.png",
    ]
    # Also catch any additional variants the pipeline may produce
    variants = glob.glob(base + "_graticule_*.*")
    variants += glob.glob(base + "_control_points_*.*")
    variants += glob.glob(base + "_curvature_*.*")
    pool = list(dict.fromkeys(candidates + variants))  # de-dupe, keep order
    return [p for p in pool if os.path.exists(p)]

def _rows_to_csv_bytes(rows: list[Pt]) -> bytes:
    """Serialize current rows to CSV bytes (UTF-8)."""
    df = pd.DataFrame([asdict(p) for p in rows], columns=CSV_COLS)
    return df.to_csv(index=False).encode("utf-8")

def build_results_zip(image_path: str, csv_path: str, rows: list[Pt]) -> tuple[bytes | None, str]:
    """
    Package all discovered artifacts + control_points CSV into a ZIP.
    If csv_path doesn't exist, include an in-memory CSV built from `rows`.
    Returns (zip_bytes_or_None, suggested_zip_name).
    """
    if not image_path:
        return None, "results.zip"

    stem = pathlib.Path(image_path).stem
    zip_name = _sanitize_basename(stem) + ".zip"

    artifacts = _collect_generated_artifacts(image_path)

    buf = io.BytesIO()
    with zipfile.ZipFile(buf, mode="w", compression=zipfile.ZIP_DEFLATED) as zf:
        # Add artifacts under a tidy folder
        for p in artifacts:
            try:
                arc = f"{stem}/{os.path.basename(p)}"
                zf.write(p, arcname=arc)
            except Exception:
                # Don't fail the whole zip if one file is funky
                pass

        # Always include a control_points CSV
        if csv_path and os.path.exists(csv_path):
            try:
                arc = f"{stem}/{os.path.basename(csv_path)}"
                zf.write(csv_path, arcname=arc)
            except Exception:
                # fall back to in-memory if disk write fails
                zf.writestr(f"{stem}/control_points.csv", _rows_to_csv_bytes(rows))
        else:
            zf.writestr(f"{stem}/control_points.csv", _rows_to_csv_bytes(rows))

        # Small README for provenance
        readme = (
            f"Package for base image: {os.path.basename(image_path)}\n"
            f"Generated by st_control_points_picker.py\n"
        )
        zf.writestr(f"{stem}/README.txt", readme)

    data = buf.getvalue()
    if not data:
        return None, zip_name
    return data, zip_name

def run_warp(image_path: str, csv_path: str, lon_step: float, lat_step: float, lam: float,
             lon_min, lon_max, lat_min, lat_max,
             show_normal_splay=False, ref_lon=None, ref_lat=None, triangle=None,
             full_disk=False, limb_x=None, limb_y=None, limb_r=None,
             quiver_normals=False, quiver_step=None, quiver_scale=None,
             heatmap=False, zone_lon_min=None, zone_lon_max=None, zone_lat_min=None, zone_lat_max=None) -> str:
    base_dir = os.path.dirname(__file__)
    script_path = os.path.join(base_dir, "warp_graticule_overlay.py")
    out_png = os.path.splitext(image_path)[0] + "_graticule_overlay.png"

    if not os.path.exists(script_path):
        st.session_state.status = "warp_graticule_overlay.py not found next to this file."
        return out_png

    cmd = [
        sys.executable, script_path,
        "--image", image_path, "--csv", csv_path,
        "--lon-step", str(lon_step),
        "--lat-step", str(lat_step),
        "--lam", str(lam),
    ]
    if lon_min is not None: cmd += ["--lon-min", str(lon_min)]
    if lon_max is not None: cmd += ["--lon-max", str(lon_max)]
    if lat_min is not None: cmd += ["--lat-min", str(lat_min)]
    if lat_max is not None: cmd += ["--lat-max", str(lat_max)]
    # ---- NEW flags ----
    if show_normal_splay:
        cmd += ["--show-normal-splay"]
    # only add ref if both are provided
    if (ref_lon is not None) and (ref_lat is not None):
        cmd += ["--ref-lon", str(ref_lon), "--ref-lat", str(ref_lat)]
    if triangle:
        cmd += ["--triangle", triangle]
    #############
    if full_disk: cmd += ["--full-disk"]
    if limb_x is not None and limb_y is not None: cmd += ["--limb-x", str(limb_x), "--limb-y", str(limb_y)]
    if limb_r is not None: cmd += ["--limb-r", str(limb_r)]
    if quiver_normals: cmd += ["--quiver-normals"]
    if quiver_step is not None: cmd += ["--quiver-step", str(quiver_step)]
    if quiver_scale is not None: cmd += ["--quiver-scale", str(quiver_scale)]
    #################

    # ---- curvature heatmap flags ----
    if heatmap:
        cmd += ["--heatmap"]
        if zone_lon_min is not None: cmd += ["--zone-lon-min", str(zone_lon_min)]
        if zone_lon_max is not None: cmd += ["--zone-lon-max", str(zone_lon_max)]
        if zone_lat_min is not None: cmd += ["--zone-lat-min", str(zone_lat_min)]
        if zone_lat_max is not None: cmd += ["--zone-lat-max", str(zone_lat_max)]

    env = os.environ.copy()
    env["MPLBACKEND"] = "Agg"
    env.setdefault("QT_QPA_PLATFORM", "offscreen")

    try:
        out = subprocess.run(cmd, capture_output=True, text=True, check=False, env=env)
        logs = (out.stdout or "") + ("\n" + out.stderr if out.stderr else "")
        if logs.strip():
            with st.expander("Warp logs"):
                st.code(logs)
        if os.path.exists(out_png):
            st.session_state.status = f"Warp complete → {os.path.basename(out_png)}"
        else:
            st.session_state.status = "Warp ran; output not found (check logs)."
    except Exception as e:
        st.session_state.status = f"Warp failed: {e}"
    return out_png

# ----------------- Row ops -----------------
def add_point_from_editor():
    s = st.session_state
    st.session_state.rows.append(Pt(
        s.ed_name or f"P{len(s.rows)+1}",
        float(s.ed_x), float(s.ed_y), float(s.ed_lon), float(s.ed_lat)
    ))

def update_point(idx: Optional[int]):
    s = st.session_state
    if idx is None or not (0 <= idx < len(s.rows)): return
    r = s.rows[idx]
    r.name    = s.ed_name or r.name
    r.x_px    = float(s.ed_x)
    r.y_px    = float(s.ed_y)
    r.lon_deg = float(s.ed_lon)
    r.lat_deg = float(s.ed_lat)

def delete_point(idx: Optional[int]):
    ss = st.session_state
    if idx is None: return
    if 0 <= idx < len(ss.rows):
        del ss.rows[idx]
        ss.selected_idx = None

def autorange_from_points(rows: List[Pt]):
    df = pd.DataFrame([asdict(p) for p in rows]) if rows else None
    if df is None or df.empty or df["lon_deg"].isna().all() or df["lat_deg"].isna().all():
        st.session_state.status = "No lon/lat yet — add points first."
        return
    st.session_state.lon_min = float(df["lon_deg"].min() - 1.0)
    st.session_state.lon_max = float(df["lon_deg"].max() + 1.0)
    st.session_state.lat_min = float(df["lat_deg"].min() - 0.8)
    st.session_state.lat_max = float(df["lat_deg"].max() + 0.8)
    st.session_state.status = "Auto-range filled from current points."

def _apply_pending_editor_values():
    ss = st.session_state
    for k in ("ed_name", "ed_x", "ed_y", "ed_lon", "ed_lat"):
        pend = f"_{k}_pending"
        if ss.get(pend) is not None:
            st.session_state[k] = ss[pend]
            ss[pend] = None

    # apply pending photo width BEFORE the slider is created
    if ss.get("_img_w_pending") is not None:
        st.session_state["img_w_key"] = int(ss["_img_w_pending"])
        ss["_img_w_pending"] = None

# ----------------- UI panes -----------------
def render_editor():
    ss = st.session_state
    st.subheader("Point editor")

    # ---------- Points table (render FIRST so selection can populate inputs) ----------
    st.markdown("### Points ↔")
    if ss.rows:
        df = pd.DataFrame([asdict(p) for p in ss.rows], columns=CSV_COLS)

        # Add a stable row id so we can map selection to underlying list
        df = df.copy()
        df.insert(0, "row", range(len(df)))  # 0-based row id

        # Build grid
        gob = GridOptionsBuilder.from_dataframe(df)
        gob.configure_default_column(resizable=True, filter=True, sortable=True)
        gob.configure_selection(selection_mode="single", use_checkbox=False, suppressRowDeselection=False)
        gob.configure_grid_options(rowSelection="single", suppressCellSelection=True, animateRows=True)

        grid = AgGrid(
            df,
            gridOptions=gob.build(),
            key="points_grid",
            height=320,
            theme="streamlit",
            update_mode=GridUpdateMode.SELECTION_CHANGED,   # <— optional cleanup
            allow_unsafe_jscode=True,
            fit_columns_on_grid_load=True,
            reload_data=False,
            enable_enterprise_modules=False,
        )

        # Handle selection -> set selected_idx and write PENDING editor values, then rerun
        sel_rows = grid.get("selected_rows", [])

        # st_aggrid can return a DataFrame here on some versions
        if isinstance(sel_rows, pd.DataFrame):
            sel_rows = sel_rows.to_dict("records")

        if isinstance(sel_rows, list) and len(sel_rows) > 0:
            sel = sel_rows[0]
            # "row" came from our inserted stable id column
            ridx = int(sel.get("row", -1))
            if 0 <= ridx < len(ss.rows):
                ss.selected_idx = ridx
                r = ss.rows[ridx]
                ss["_ed_name_pending"] = r.name
                ss["_ed_x_pending"]    = float(r.x_px)
                ss["_ed_y_pending"]    = float(r.y_px)
                ss["_ed_lon_pending"]  = float(r.lon_deg)
                ss["_ed_lat_pending"]  = float(r.lat_deg)
                st.rerun()

        if ss.selected_idx is not None and 0 <= ss.selected_idx < len(ss.rows):
            r = ss.rows[ss.selected_idx]
            st.caption(f"Selected → {ss.selected_idx}: {r}")
        else:
            st.caption("Select a row to load it into the editor.")
    else:
        st.caption("No points yet. Add some!")

    # ---------- Editor inputs (render AFTER the table) ----------
    c0 = st.columns(1)[0]
    st.text_input("name", key="ed_name")
    c1, c2 = st.columns(2)
    with c1:
        st.number_input("x_px", step=0.1, key="ed_x")
        st.number_input("lon (°)", step=0.000001, format="%.6f", key="ed_lon")
    with c2:
        st.number_input("y_px", step=0.1, key="ed_y")
        st.number_input("lat (°)", step=0.000001, format="%.6f", key="ed_lat")

    # Capture apply row (only shown if auto-fill is OFF)
    if not st.session_state.auto_fill:
        ca1, ca2, ca3 = st.columns(3)

        if ca1.button("Use captured x,y", use_container_width=True):
            if st.session_state.last_xy:
                x, y = st.session_state.last_xy
                # set pending values; DO NOT touch ed_x/ed_y directly after widgets exist
                st.session_state["_ed_x_pending"] = round(float(x), 2)
                st.session_state["_ed_y_pending"] = round(float(y), 2)
                st.session_state._applied_xy = (x, y)
                st.rerun()

        if ca2.button("Use captured lon,lat", use_container_width=True):
            if st.session_state.last_lonlat:
                lon, lat = st.session_state.last_lonlat
                st.session_state["_ed_lon_pending"] = round(float(lon), 6)
                st.session_state["_ed_lat_pending"] = round(float(lat), 6)
                st.session_state._applied_lonlat = (lon, lat)
                st.rerun()

        if ca3.button("Quick-Add from captures", use_container_width=True):
            x, y = st.session_state.get("last_xy", (st.session_state["ed_x"], st.session_state["ed_y"]))
            lon, lat = st.session_state.get("last_lonlat", (st.session_state["ed_lon"], st.session_state["ed_lat"]))
            st.session_state.rows.append(
                Pt(st.session_state["ed_name"] or f"P{len(st.session_state.rows)+1}",
                float(x), float(y), float(lon), float(lat))
            )
            st.session_state.status = "Quick-added point."
            st.rerun()

    # Action buttons
    b1, b2, b3 = st.columns(3)
    if b1.button("Add", use_container_width=True):
        add_point_from_editor()
        ss.status = "Added point."
        st.rerun()
    if b2.button("Update", use_container_width=True):
        update_point(ss.selected_idx)
        ss.status = "Updated point."
        st.rerun()
    if b3.button("Delete", use_container_width=True):
        delete_point(ss.selected_idx)
        ss.status = "Deleted (if a row was selected)."
        st.rerun()

    # CSV download (optional, after the editor)
    if ss.rows:
        df_dl = pd.DataFrame([asdict(p) for p in ss.rows], columns=CSV_COLS)
        st.download_button(
            "Download CSV",
            df_dl.to_csv(index=False).encode("utf-8"),
            file_name=os.path.basename(ss.csv_path) or "control_points.csv",
            mime="text/csv",
            use_container_width=True
        )

def render_photo(img_width: int, key_suffix: str = ""):
    s = st.session_state
    st.subheader("Photo (click to capture x,y)")
    # Zoom and pan controls
    zc1, zc2, zc3, zc4, zc5, zc6 = st.columns([0.1, 0.1, 0.1, 0.1, 0.1, 0.5])
    with zc1:
        if st.button("–", key=f"zoom_out_{key_suffix}"):
            s.zoom_level = max(0.5, s.zoom_level * 0.8)  # Zoom out
            st.rerun()
    with zc2:
        if st.button("+", key=f"zoom_in_{key_suffix}"):
            s.zoom_level = min(10.0, s.zoom_level * 1.25)  # Zoom in
            st.rerun()
    with zc3:
        if st.button("←", key=f"pan_left_{key_suffix}"):
            s.pan_x += 100 / s.zoom_level  # Pan left in original image space
            st.rerun()
    with zc4:
        if st.button("→", key=f"pan_right_{key_suffix}"):
            s.pan_x -= 100 / s.zoom_level  # Pan right
            st.rerun()
    with zc5:
        if st.button("↑", key=f"pan_up_{key_suffix}"):
            s.pan_y += 100 / s.zoom_level  # Pan up
            st.rerun()
    with zc6:
        if st.button("↓", key=f"pan_down_{key_suffix}"):
            s.pan_y -= 100 / s.zoom_level  # Pan down
            st.rerun()
    # Reset button
    if st.button("Reset View", key=f"reset_view_{key_suffix}"):
        s.zoom_level = 1.0
        s.pan_x = 0.0
        s.pan_y = 0.0
        st.rerun()

    if s.image_path and os.path.exists(s.image_path):
        # Load original image
        with Image.open(s.image_path) as _im:
            try:
                _im = ImageOps.exif_transpose(_im)
            except Exception:
                pass
            W_orig, H_orig = _im.size
            # Apply zoom and pan
            zoom = s.zoom_level
            pan_x, pan_y = s.pan_x, s.pan_y
            # Calculate viewport size in original image pixels
            view_w_orig = s.viewport_w / zoom
            view_h_orig = s.viewport_h / zoom
            # Center of viewport in original image
            center_x = W_orig / 2 + pan_x
            center_y = H_orig / 2 + pan_y
            # Crop boundaries (clamp to image edges)
            left = int(max(0, center_x - view_w_orig / 2))
            right = int(min(W_orig, center_x + view_w_orig / 2))
            top = int(max(0, center_y - view_h_orig / 2))
            bottom = int(min(H_orig, center_y + view_h_orig / 2))
            # Crop image
            cropped = _im.crop((left, top, right, bottom)).resize((s.viewport_w, s.viewport_h), Image.Resampling.LANCZOS)
            # Save to temporary file for display
            tmp_path = os.path.join(tempfile.gettempdir(), f"cropped_{key_suffix}_{int(zoom*100)}_{int(pan_x)}_{int(pan_y)}.png")
            cropped.save(tmp_path)

        # Display cropped image in fixed-size viewport
        res = streamlit_image_coordinates(tmp_path, key=f"photo_click_{key_suffix}_{int(zoom*100)}_{int(pan_x)}_{int(pan_y)}", width=s.viewport_w)
        if res and "x" in res and "y" in res:
            # Map viewport coords to original image coords
            x_view = float(res["x"])
            y_view = float(res["y"])
            # Scale back to original image space
            x_orig = left + (x_view / s.viewport_w) * (right - left)
            y_orig = top + (y_view / s.viewport_h) * (bottom - top)

            xy = (x_orig, y_orig)
            s.last_xy = xy
            st.success(f"Captured x={x_orig:.2f}, y={y_orig:.2f}")

            # Auto-fill editor
            if s.auto_fill and s._applied_xy != xy:
                s["_ed_x_pending"] = round(x_orig, 2)
                s["_ed_y_pending"] = round(y_orig, 2)
                s._applied_xy = xy
                st.rerun()
    else:
        st.warning("Set a valid image in the sidebar.")

    heatmap_png = os.path.splitext(s.image_path)[0] + "_curvature_heatmap.png"
    if os.path.exists(heatmap_png):
        st.markdown("**Curvature heatmap (signed mean curvature proxy)**")
        st.image(heatmap_png, use_container_width=True)

    # Display control points in viewport
    if s.image_path and s.rows:
        with Image.open(s.image_path) as _im:
            try:
                _im = ImageOps.exif_transpose(_im)
            except Exception:
                pass
            W_orig, H_orig = _im.size
            zoom = s.zoom_level
            pan_x, pan_y = s.pan_x, s.pan_y
            view_w_orig = s.viewport_w / zoom
            view_h_orig = s.viewport_h / zoom
            center_x = W_orig / 2 + pan_x
            center_y = H_orig / 2 + pan_y
            left = int(max(0, center_x - view_w_orig / 2))
            right = int(min(W_orig, center_x + view_w_orig / 2))
            top = int(max(0, center_y - view_h_orig / 2))
            bottom = int(min(H_orig, center_y + view_h_orig / 2))
            fig, ax = plt.subplots(figsize=(s.viewport_w/100, s.viewport_h/100), dpi=100)
            cropped = _im.crop((left, top, right, bottom)).resize((s.viewport_w, s.viewport_h), Image.Resampling.LANCZOS)
            ax.imshow(cropped)
            ax.set_xlim(0, s.viewport_w)
            ax.set_ylim(s.viewport_h, 0)
            ax.set_xticks([]); ax.set_yticks([])
            # Plot control points in viewport space
            for i, r in enumerate(s.rows, start=1):
                if np.isfinite(r.x_px) and np.isfinite(r.y_px):
                    x_view = (r.x_px - left) * (s.viewport_w / (right - left))
                    y_view = (r.y_px - top) * (s.viewport_h / (bottom - top))
                    if 0 <= x_view < s.viewport_w and 0 <= y_view < s.viewport_h:
                        ax.scatter([x_view], [y_view], s=30)
                        ax.text(x_view + 6, y_view - 6, str(i), fontsize=9, weight="bold")
            tmp_overlay = os.path.join(tempfile.gettempdir(), f"overlay_{key_suffix}_{int(zoom*100)}_{int(pan_x)}_{int(pan_y)}.png")
            fig.tight_layout(pad=0)
            fig.savefig(tmp_overlay, dpi=100)
            plt.close(fig)
            st.markdown("**Control points in viewport**")
            st.image(tmp_overlay, use_container_width=False, width=s.viewport_w)

    st.markdown("---")
    if s.image_path:
        over_png = os.path.splitext(s.image_path)[0] + "_control_points_overlay.png"
        if os.path.exists(over_png):
            st.markdown("**Control-points overlay preview (full image)**")
            st.image(over_png, use_container_width=True)
        warp_png = os.path.splitext(s.image_path)[0] + "_graticule_overlay.png"
        if os.path.exists(warp_png):
            st.markdown("**Graticule warp preview**")
            st.image(warp_png, use_container_width=True)

        dlt_png = os.path.splitext(s.image_path)[0] + "_graticule_dlt.png"
        if os.path.exists(dlt_png):
            st.markdown("**Graticule (DLT physics-based) preview**")
            st.image(dlt_png, use_container_width=True)

        loo_png = os.path.splitext(s.image_path)[0] + "_control_points_LOO_overlay.png"
        if os.path.exists(loo_png):
            st.markdown("**LOO error overlay (km)**")
            st.image(loo_png, use_container_width=True)

def _points_bounds(rows: List[Pt]) -> Optional[Tuple[float,float,float,float]]:
    lons = [r.lon_deg for r in rows if np.isfinite(r.lon_deg)]
    lats = [r.lat_deg for r in rows if np.isfinite(r.lat_deg)]
    if not lons or not lats: return None
    return (min(lats), min(lons), max(lats), max(lons))  # lat_min, lon_min, lat_max, lon_max

def render_map(map_height: int):
    s = st.session_state
    st.subheader("Reference map (click to capture lon/lat)")

    bounds = _points_bounds(s.rows)
    m = folium.Map(location=[20.0, 0.0], zoom_start=3, tiles="OpenStreetMap")

    for i, r in enumerate(s.rows, start=1):
        if np.isfinite(r.lon_deg) and np.isfinite(r.lat_deg):
            folium.CircleMarker(
                location=[r.lat_deg, r.lon_deg],
                radius=3, weight=2, fill=True, fill_opacity=0.8,
                tooltip=f"{i}. {r.name} ({r.lon_deg:.4f}, {r.lat_deg:.4f})"
            ).add_to(m)

    if bounds:
        lat_min, lon_min, lat_max, lon_max = bounds
        m.fit_bounds([[lat_min, lon_min], [lat_max, lon_max]])
    elif all(v is not None for v in [s.lat_min, s.lat_max, s.lon_min, s.lon_max]):
        m.fit_bounds([[float(s.lat_min), float(s.lon_min)], [float(s.lat_max), float(s.lon_max)]])

    out = st_folium(m, height=int(map_height), width=None, returned_objects=["last_clicked"])
    if out and out.get("last_clicked"):
        lon = float(out["last_clicked"]["lng"])
        lat = float(out["last_clicked"]["lat"])
        ll = (lon, lat)
        s.last_lonlat = ll
        st.success(f"Captured lon={lon:.6f}, lat={lat:.6f}")
        # apply only if new
        if s.auto_fill and s._applied_lonlat != ll:
            s["_ed_lon_pending"] = round(lon, 6)
            s["_ed_lat_pending"] = round(lat, 6)
            s._applied_lonlat = ll
            st.rerun()

##############
def lonlat_to_ecef(lon_deg: float, lat_deg: float, R: float = 1.0):
    """Spherical Earth for this test (scale doesn’t matter for DLT)."""
    lon = math.radians(lon_deg)
    lat = math.radians(lat_deg)
    x = R * math.cos(lat) * math.cos(lon)
    y = R * math.cos(lat) * math.sin(lon)
    z = R * math.sin(lat)
    return np.array([x, y, z, 1.0], dtype=np.float64)  # homogeneous 4-vector

def solve_dlt(world_X: np.ndarray, image_x: np.ndarray) -> np.ndarray:
    """
    Direct Linear Transform for a 3x4 projection matrix P.
    world_X: shape (N,4) homogeneous 3D points (X,Y,Z,1)
    image_x: shape (N,2) image coords (u,v)
    Need N >= 6 and non-degenerate configuration.
    """
    N = world_X.shape[0]
    A = []
    for i in range(N):
        X = world_X[i]  # [X,Y,Z,1]
        u, v = image_x[i]
        # two rows per correspondence
        A.append([X[0], X[1], X[2], X[3], 0,0,0,0, -u*X[0], -u*X[1], -u*X[2], -u*X[3]])
        A.append([0,0,0,0, X[0], X[1], X[2], X[3], -v*X[0], -v*X[1], -v*X[2], -v*X[3]])
    A = np.asarray(A, dtype=np.float64)
    # Solve A p = 0 (up to scale) via SVD (smallest singular vector)
    U, S, Vt = np.linalg.svd(A)
    p = Vt[-1, :]
    P = p.reshape(3, 4)
    return P

def project_points(P: np.ndarray, X: np.ndarray) -> Optional[Tuple[float,float]]:
    """Project homogeneous 3D point with P. Returns (u,v) or None if behind camera."""
    x = P @ X  # [u', v', w']
    if x[2] == 0:
        return None
    u = x[0] / x[2]
    v = x[1] / x[2]
    return float(u), float(v)

def render_graticule_dlt(image_path: str, P: np.ndarray,
                         lon_step: float, lat_step: float,
                         lon_min: Optional[float], lon_max: Optional[float],
                         lat_min: Optional[float], lat_max: Optional[float]) -> Optional[str]:
    """Render a perspective-correct graticule using DLT P."""
    if not os.path.exists(image_path) or P is None:
        return None
    base, _ = os.path.splitext(image_path)
    out = base + "_graticule_dlt.png"

    # Open image
    im = Image.open(image_path).convert("RGB")
    W, H = im.size

    # Choose bounds
    if lon_min is None or lon_max is None or lat_min is None or lat_max is None:
        # fall back to a generous box if bounds weren’t set
        lon_min, lon_max = -180.0, 180.0
        lat_min, lat_max = -80.0, 80.0

    # Build lon/lat lists
    lons = np.arange(lon_min, lon_max + 1e-9, lon_step)
    lats = np.arange(lat_min, lat_max + 1e-9, lat_step)

    fig, ax = plt.subplots(figsize=(W/160, H/160), dpi=160)
    ax.imshow(im)
    ax.set_xlim(0, W); ax.set_ylim(H, 0)
    ax.set_xticks([]); ax.set_yticks([])

    def draw_curve(points_lonlat, color=None):
        pts_2d = []
        for (lon, lat) in points_lonlat:
            X = lonlat_to_ecef(lon, lat)         # 3D on unit sphere
            uv = project_points(P, X)
            if uv is None:
                pts_2d.append((np.nan, np.nan))
            else:
                pts_2d.append(uv)
        pts_2d = np.asarray(pts_2d, dtype=float)
        ax.plot(pts_2d[:,0], pts_2d[:,1], linewidth=1.6)

    # Meridians
    for lon in lons:
        strip = [(lon, lat) for lat in np.linspace(lat_min, lat_max, 200)]
        draw_curve(strip)

    # Parallels
    for lat in lats:
        strip = [(lon, lat) for lon in np.linspace(lon_min, lon_max, 200)]
        draw_curve(strip)

    fig.tight_layout(pad=0)
    fig.savefig(out, dpi=160)
    plt.close(fig)
    return out
##############

# ----------------- App -----------------
def main():
    st.set_page_config(page_title="Control Points Picker (Streamlit)", layout="wide")
    _init_state()
    _apply_pending_editor_values()
    ss = st.session_state

    st.title("Control Points Picker — Streamlit edition")

    # ---- Sidebar: I/O + params + layout ----
    with st.sidebar:
        st.header("I/O")
        up = st.file_uploader("Photo (JPG/PNG)", type=["jpg", "jpeg", "png"], key="uploader_key")
        if up is not None:
            tmpdir = tempfile.gettempdir()
            tmp_path = os.path.join(tmpdir, f"_uploaded_{up.name}")
            with open(tmp_path, "wb") as f:
                f.write(up.getbuffer())
            ss.image_path = tmp_path
            ss._zip_payload = None
            ss._zip_name = None
        else:
            ss.image_path = st.text_input("Image path", value=ss.image_path, key="image_path_in")
            new_path = st.text_input("Image path", value=ss.image_path, key="new_image_path_in")
            if new_path != ss.image_path:
                ss.image_path = new_path
                ss._zip_payload = None
                ss._zip_name = None

        if ss.image_path and os.path.exists(ss.image_path):
            W, H = load_image_dims(ss.image_path)
            ss.img_w, ss.img_h = W, H
            st.caption(f"Image size: {W} × {H}px")

        ss.csv_path = st.text_input("CSV path", value=ss.csv_path, key="csv_path_in")

        st.divider()
        st.header("Warp params")
        ss.lon_step = st.number_input("lon_step (°)", value=float(ss.lon_step), step=0.1)
        ss.lat_step = st.number_input("lat_step (°)", value=float(ss.lat_step), step=0.1)
        ss.lam      = st.number_input("lam (smoothing)", value=float(ss.lam), step=0.01, format="%.3f")

        c1, c2 = st.columns(2)
        with c1:
            ss.lon_min = st.number_input("lon_min (opt)", value=float(ss.lon_min) if ss.lon_min is not None else 0.0, step=0.5, format="%.3f")
            ss.lat_min = st.number_input("lat_min (opt)", value=float(ss.lat_min) if ss.lat_min is not None else 0.0, step=0.5, format="%.3f")
        with c2:
            ss.lon_max = st.number_input("lon_max (opt)", value=float(ss.lon_max) if ss.lon_max is not None else 0.0, step=0.5, format="%.3f")
            ss.lat_max = st.number_input("lat_max (opt)", value=float(ss.lat_max) if ss.lat_max is not None else 0.0, step=0.5, format="%.3f")

        if st.button("Auto-range from points"):
            autorange_from_points(ss.rows)

        st.divider()
        b1, b2 = st.columns(2)
        with b1:
            if st.button("Load CSV"):
                if os.path.exists(ss.csv_path):
                    ss.rows = load_csv(ss.csv_path)
                    ss.status = f"Loaded {len(ss.rows)} rows."
                else:
                    ss.status = "CSV not found."
        with b2:
            if st.button("Save CSV"):
                try:
                    save_csv(ss.csv_path, ss.rows)
                    ss.status = f"Saved {len(ss.rows)} rows → {ss.csv_path}"
                except Exception as e:
                    ss.status = f"Save failed: {e}"

        if st.button("Export control-points overlay PNG"):
            if ss.image_path:
                out = export_points_overlay(ss.image_path, ss.rows)
                if out and os.path.exists(out):
                    ss.status = f"Exported → {os.path.basename(out)}"
                else:
                    ss.status = "Export failed."
            else:
                ss.status = "No image selected."

        st.divider()
        if st.button("📦 Package results (ZIP)"):
            if ss.image_path:
                data, zip_name = build_results_zip(ss.image_path, ss.csv_path, ss.rows)
                if data:
                    ss._zip_payload = data
                    ss._zip_name = zip_name
                    ss.status = f"Built {zip_name}"
                else:
                    ss._zip_payload = None
                    ss._zip_name = None
                    ss.status = "Nothing to package yet."
            else:
                ss.status = "No image selected."

        if ss.get("_zip_payload"):
            st.download_button(
                "⬇️ Download ZIP",
                ss._zip_payload,
                file_name=ss._zip_name or "results.zip",
                mime="application/zip",
                use_container_width=True
            )

        st.divider()
        if st.button("Warp graticule (run script)"):
            if ss.image_path and os.path.exists(ss.csv_path):
                triangle_arg = ss.triangle_arg.strip() or "AUTO"
                _ = run_warp(
                    ss.image_path, ss.csv_path, ss.lon_step, ss.lat_step, ss.lam,
                    ss.lon_min, ss.lon_max, ss.lat_min, ss.lat_max,
                    show_normal_splay=bool(ss.show_normal_splay),
                    ref_lon=ss.ref_lon, ref_lat=ss.ref_lat,
                    triangle=(ss.triangle_arg.strip() or None),
                    full_disk=bool(ss.full_disk),
                    limb_x=ss.limb_x, limb_y=ss.limb_y, limb_r=ss.limb_r,
                    quiver_normals=bool(ss.quiver_normals),
                    quiver_step=float(ss.quiver_step),
                    quiver_scale=float(ss.quiver_scale),
                    # NEW:
                    heatmap=bool(ss.heatmap),
                    zone_lon_min=ss.zone_lon_min,
                    zone_lon_max=ss.zone_lon_max,
                    zone_lat_min=ss.zone_lat_min,
                    zone_lat_max=ss.zone_lat_max
                )
            else:
                ss.status = "Need image + CSV (save first)."
        st.info(ss.status)

        st.subheader("Overlays")
        #################################
        st.subheader("Full-disk / normals")
        ss.full_disk = st.checkbox("Full-disk (limb) mode", value=bool(ss.full_disk))
        ss.quiver_normals = st.checkbox("Draw normal arrows (orthographic)", value=bool(ss.quiver_normals))
        cfx, cfy, cfr = st.columns(3)
        with cfx:
            limb_x_str = st.text_input("limb_x (px)", value="" if ss.limb_x is None else str(float(ss.limb_x)), key="limb_x_in")
        with cfy:
            limb_y_str = st.text_input("limb_y (px)", value="" if ss.limb_y is None else str(float(ss.limb_y)), key="limb_y_in")
        with cfr:
            limb_r_str = st.text_input("limb_r (px)", value="" if ss.limb_r is None else str(float(ss.limb_r)), key="limb_r_in")

        ss.limb_x = float(limb_x_str) if limb_x_str.strip() else None
        ss.limb_y = float(limb_y_str) if limb_y_str.strip() else None
        ss.limb_r = float(limb_r_str) if limb_r_str.strip() else None

        ss.quiver_step  = st.number_input("Quiver step (°)", min_value=2.0, max_value=30.0,
                                          value=float(ss.quiver_step), step=1.0)
        ss.quiver_scale = st.number_input("Quiver length (px)", min_value=6.0, max_value=60.0,
                                          value=float(ss.quiver_scale), step=2.0)
        ##################################
        ss.show_normal_splay = st.checkbox("Show normal-splay contours (Δn)", value=bool(ss.show_normal_splay),
                                           help="Extrinsic: angle between outward normals vs a reference point.")
        col_ref1, col_ref2 = st.columns(2)
        with col_ref1:
            # use empty string to display blank when None
            ref_lon_val = "" if ss.ref_lon is None else float(ss.ref_lon)
            _ref_lon_in = st.text_input("ref_lon (°)", value=str(ref_lon_val), key="ref_lon_in",
                                        help="Optional. If blank, the warp script uses image center via TPS.")
            
        with col_ref2:
            ref_lat_val = "" if ss.ref_lat is None else float(ss.ref_lat)
            _ref_lat_in = st.text_input("ref_lat (°)", value=str(ref_lat_val), key="ref_lat_in")

        # sanitize: set to None if left blank
        try:
            ss.ref_lon = float(_ref_lon_in) if _ref_lon_in.strip() != "" else None
        except Exception:
            ss.ref_lon = None
        try:
            ss.ref_lat = float(_ref_lat_in) if _ref_lat_in.strip() != "" else None
        except Exception:
            ss.ref_lat = None

        ss.triangle_arg = st.text_input(
            "Geodesic triangle (lon1,lat1;lon2,lat2;lon3,lat3)",
            value=ss.triangle_arg,
            help='Intrinsic: draws GC edges & labels angles + excess. Example: "-90,42;-85,41;-88,44"'
            , key="triangle_in")

        st.subheader("Curvature heatmap")
        ss.heatmap = st.checkbox("Generate curvature heatmap (convex=orange, concave=green)", value=bool(ss.heatmap),
                                 help="Adds a signed mean-curvature proxy overlay computed from local PCA normals.")
        with st.expander("Optional: limit to lon/lat zone"):
            z1, z2 = st.columns(2)
            with z1:
                zlon_min_str = st.text_input("zone_lon_min", value="" if ss.zone_lon_min is None else str(float(ss.zone_lon_min)), key="zone_lon_min_in")
                zlat_min_str = st.text_input("zone_lat_min", value="" if ss.zone_lat_min is None else str(float(ss.zone_lat_min)), key="zone_lat_min_in")
            with z2:
                zlon_max_str = st.text_input("zone_lon_max", value="" if ss.zone_lon_max is None else str(float(ss.zone_lon_max)), key="zone_lon_max_in")
                zlat_max_str = st.text_input("zone_lat_max", value="" if ss.zone_lat_max is None else str(float(ss.zone_lat_max)), key="zone_lat_max_in")

        # sanitize zone inputs
        try: ss.zone_lon_min = float(zlon_min_str) if zlon_min_str.strip() else None
        except Exception: ss.zone_lon_min = None
        try: ss.zone_lon_max = float(zlon_max_str) if zlon_max_str.strip() else None
        except Exception: ss.zone_lon_max = None
        try: ss.zone_lat_min = float(zlat_min_str) if zlat_min_str.strip() else None
        except Exception: ss.zone_lat_min = None
        try: ss.zone_lat_max = float(zlat_max_str) if zlat_max_str.strip() else None
        except Exception: ss.zone_lat_max = None


        ##########vvvvvvvvvvvv
        st.divider()
        if st.button("Calibrate camera (DLT) & render graticule"):
            # Need >= 6 well-distributed points
            if len(ss.rows) >= 6:
                # Assemble correspondences
                world = []
                image = []
                for r in ss.rows:
                    if np.isfinite(r.lon_deg) and np.isfinite(r.lat_deg) and np.isfinite(r.x_px) and np.isfinite(r.y_px):
                        world.append(lonlat_to_ecef(r.lon_deg, r.lat_deg))
                        image.append([r.x_px, r.y_px])
                if len(world) >= 6:
                    W = np.asarray(world, dtype=np.float64)
                    I = np.asarray(image, dtype=np.float64)
                    try:
                        P = solve_dlt(W, I)
                        ss.P_dlt = P  # store in session for reuse
                        out = render_graticule_dlt(
                            ss.image_path, P,
                            ss.lon_step, ss.lat_step,
                            ss.lon_min, ss.lon_max,
                            ss.lat_min, ss.lat_max
                        )
                        if out and os.path.exists(out):
                            ss.status = f"DLT graticule rendered → {os.path.basename(out)}"
                        else:
                            ss.status = "DLT render failed (no output)."
                    except Exception as e:
                        ss.status = f"DLT solve failed: {e}"
                else:
                    ss.status = "Need ≥6 valid (x,y ↔ lon,lat) points."
            else:
                ss.status = "Need ≥6 control points."
        #############^^^^^^^^^

        st.header("Layout")
        layout_mode = st.radio(
            "Main panel layout",
            ["Side-by-side", "Stacked: Photo → Map", "Stacked: Map → Photo"],
            index=0,
            key="layout_mode_key"
        )
        editor_frac     = st.slider("Editor column width (fraction)", 0.25, 0.65, 0.25, 0.01, key="editor_frac_key")
        # AFTER (no value=; the slider reads st.session_state["img_w_key"])
        # Removed img_w_key slider; viewport_w is fixed in session_state
        map_height_px   = st.slider("Map height (px)", 360, 900, 520, 10, key="map_h_key")

        # ... your layout controls ...
        st.session_state.auto_fill = st.checkbox("Auto-fill editor from clicks", value=st.session_state.get("auto_fill", True))

        ss = st.session_state


    # ---- Main layout (single source of truth) ----
    vis_frac = 1.0 - float(editor_frac)
    left, right = st.columns([editor_frac, vis_frac])

    _apply_pending_editor_values()
    with left:
        render_editor()

    with right:
        if layout_mode == "Side-by-side":
            pcol, mcol = st.columns([1.0, 1.0])
            with pcol:
                render_photo(img_width=ss.viewport_w, key_suffix="side")
            with mcol:
                render_map(map_height=int(map_height_px))
        else:
            order = ["photo", "map"] if layout_mode.startswith("Stacked: Photo") else ["map", "photo"]
            for pane in order:
                if pane == "photo":
                    render_photo(img_width=ss.viewport_w, key_suffix="stack")
                else:
                    render_map(map_height=int(map_height_px))
                st.markdown("---")

    st.caption(ss.status)

if __name__ == "__main__":
    main()
    