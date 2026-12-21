/** Historical landmarks. Pixel frame is the README's 3600×3600 registration, not a rescaling. */
export type HistoricalPoint = {
  name: string;
  x: number;
  y: number;
  lon: number;
  lat: number;
};

export const HISTORICAL_POINTS: HistoricalPoint[] = [
  { name: "Puntland-E_Vestige", x: 2092, y: 812.96, lon: 51.403313, lat: 10.416235 },
  { name: "Guardafui", x: 2085.6, y: 786.08, lon: 51.285768, lat: 11.83354 },
  { name: "Africa-NE_Island", x: 2134.24, y: 777.76, lon: 53.32489, lat: 12.533115 },
  { name: "Misc-A", x: 2137.4, y: 575.04, lon: 56.439514, lat: 26.32296 },
  { name: "Misc-B", x: 2211.9, y: 680.66, lon: 57.802505, lat: 18.981623 },
  { name: "Varvaia", x: 2432.2, y: 679.62, lon: 68.950882, lat: 22.322765 },
  { name: "Valsad", x: 2527.4, y: 727.52, lon: 72.913513, lat: 20.589081 },
  { name: "Djibouti", x: 1880.13, y: 784.48, lon: 43.144684, lat: 11.591033 },
  { name: "Misc-B", x: 1850.8, y: 721.59, lon: 42.603264, lat: 15.229865 },
  { name: "Misc-C", x: 1707.04, y: 638.03, lon: 37.281075, lat: 21.032276 },
  { name: "Misc-D", x: 1639.96, y: 552.81, lon: 34.631653, lat: 28.108326 },
  { name: "Misc-E_LakeW", x: 1548.94, y: 549.73, lon: 30.447235, lat: 29.441989 },
  { name: "Misc-G", x: 1313.5, y: 589.5, lon: 19.555664, lat: 30.363396 },
  { name: "Misc-H_NearConstantine", x: 1173.5, y: 590.75, lon: 10.969849, lat: 36.897194 },
  { name: "Makarati Soutou", x: 1161.2, y: 873.4, lon: 15.143967, lat: 13.094192 },
  { name: "Luanda", x: 1117.56, y: 1371, lon: 13.219299, lat: -8.879644 },
  { name: "Inhambane", x: 1675.6, y: 1747.88, lon: 35.532532, lat: -23.797911 },
];

export const FRAMES = {
  "readme-3600": {
    id: "readme-3600" as const,
    width: 3600,
    height: 3600,
    label: "README registration frame, 3600 × 3600",
  },
  "quiver-3000": {
    id: "quiver-3000" as const,
    width: 3000,
    height: 3000,
    label: "Manuscript and quiver raster, 3000 × 3000",
  },
};

export type FrameId = keyof typeof FRAMES;

export const ARCHIVE = [
  {
    id: "graticule",
    file: "/observatory/reference/_uploaded_blue_marble_apollo_17_19721207_graticule_overlay.png",
    sha256: "80bc331d903908b5f5a04428c66912a8da82afa5a13f5fdd13342b232bdb52a8",
    title: "Graticule overlay",
    note: "2560×1440 screen capture. A visual record, not a plate and not a curvature measurement.",
  },
  {
    id: "heatmap",
    file: "/observatory/reference/_uploaded_blue_marble_apollo_17_19721207_curvature_heatmap.png",
    sha256: "3e809a2c6d4ce23fa320aed71ed736b6b5950c8e34829022277358724f6f873b",
    title: "Historical heatmap",
    note: "2560×1440. The legacy PCA proxy, red/white/blue. Not physical depth.",
  },
  {
    id: "quiver-raw",
    file: "/observatory/reference/overlay_quiver_pseudo_normals_raw.png",
    sha256: "d8908a8716abd654b88ddf89e6d8ecf7811f76dc5a67f40150b95cad2c4d4826",
    title: "Pseudo-normal quiver, raw",
    note: "3000×3000 earlier artifact. The shipped solver's quiver block does not finish drawing arrows.",
  },
  {
    id: "quiver-smooth",
    file: "/observatory/reference/overlay_quiver_pseudo_normals_smooth.png",
    sha256: "71e20f1d4e358fe62e59c14a1e3ff34ad308ae5914caaf18c0f86ca1ead7b180",
    title: "Pseudo-normal quiver, smooth",
    note: "3000×3000 earlier artifact, same unfinished code path.",
  },
  {
    id: "baked-raw",
    file: "/observatory/reference/baked_raw_on_apollo.png",
    sha256: "37113d810949a36a04d3ea5b1e3b34dbda1c3a2341e6c8750683943ddfaebfd0",
    title: "Baked raw composite",
    note: "2048×2048. Composite picture, not the scan the landmarks were measured on.",
  },
  {
    id: "baked-smooth",
    file: "/observatory/reference/baked_smooth_on_apollo.png",
    sha256: "3994224c29b11b9a65d59f99f86aa9626a56b3323ef7625c324de6cf3e078639",
    title: "Baked smooth composite",
    note: "2048×2048. Smoothing here is historical picture-making, not a new measurement.",
  },
] as const;

export const SOLVER_SHA256 = "10287beae56254eba2a207d8b8617269e2078b988d09a1ee7ed80d9fbbb836ab";
export const CSV_SHA256 = "9ffb67aeb7c1609676c0e8dfb1d8ce8bd14cca0eec63bcd0cb29fb24d40c595b";

/** Published description of the exposure. Not a calibration, and not used unless you say so. */
export const CAMERA_NOMINAL = {
  body: "Hasselblad 500EL Data Camera",
  lens: "Zeiss Planar 80 mm f/2.8",
  shutter: "1/250 s",
  emulsion: "70 mm Ektachrome SO-368",
  stockWidthMm: 70,
  exposedFrame: "Not in the recovery package. Stock width is not the exposed frame.",
  frame: "AS17-148-22727",
  when: "1972-12-07, 10:39 UTC",
};
