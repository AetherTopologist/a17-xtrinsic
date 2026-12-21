import { useEffect, useMemo, useRef, useState } from "react";
import { CURVATURE_STOPS, applyPlateTransform, brownZero, type Brown } from "@/lib/a17/kernel";
import { ARCHIVE, CAMERA_NOMINAL, CSV_SHA256, FRAMES, HISTORICAL_POINTS, SOLVER_SHA256, type FrameId } from "@/lib/a17/presets";
import { RHYME, keeperLine } from "@/lib/a17/copy";
import { publicUrl } from "@/lib/a17/public-url";
import { Cenotaph } from "@/components/observatory/Cenotaph";
import { GUARDIANS, guardianLine, type GuardianId } from "@/lib/a17/quartet";
import {
  ARCHIVAL_REGISTRATION_NOTE,
  NASA_ARCHIVAL,
  NASA_SVS,
  SVS_REGISTRATION_NOTE,
  sha256Hex,
  type PlateKind,
  type RegistrationStatus,
} from "@/lib/a17/plates";
import {
  IDENTITY_TRANSFORM, bakeBrown, computeBench, computePlate, fromCsv, paintField, toCsv, transformedGhosts,
  type BenchId, type Landmark, type PlateTransform, type QuantityId, type StageModel, type SurfaceId,
} from "@/lib/a17/field";

type View = "plate" | "bench" | "archive";
type Tool = "pan" | "add" | "move";
type Qual = {
  loo_rmse_km: number;
  tps_condition: number;
  pca_center: number;
  pca_minus_H_over_2: number;
  judgements: { id: string; pass: boolean }[];
  failures_and_limits: string[];
};

function historical(): Landmark[] {
  return HISTORICAL_POINTS.map((p, i) => ({
    id: `hist-${i}`, name: p.name, x: p.x, y: p.y, homeX: p.x, homeY: p.y, lon: p.lon, lat: p.lat,
    fit: true, withhold: false, vertex: false, source: "historical" as const, ready: true,
  }));
}

function fmt(v: number | null | undefined, digits = 3): string {
  if (v == null || !Number.isFinite(v)) return "—";
  const a = Math.abs(v);
  if (a !== 0 && (a < 1e-3 || a >= 1e4)) return v.toExponential(digits);
  const p = 10 ** digits;
  return String(Math.round(v * p) / p);
}

export function Instrument() {
  const frameIds = Object.keys(FRAMES) as FrameId[];
  const [frameId, setFrameId] = useState<FrameId>("readme-3600");
  const frame = FRAMES[frameId];
  const [virtual, setVirtual] = useState(false);
  const [declared, setDeclared] = useState(false);
  const [plateKind, setPlateKind] = useState<PlateKind>("nasa-svs-30613");
  const [registration, setRegistration] = useState<RegistrationStatus>("loading");
  const [plateNote, setPlateNote] = useState("Loading the NASA hyperwall plate.");
  const [orientationNote, setOrientationNote] = useState(NASA_SVS.orientation);
  const [cropNote, setCropNote] = useState(NASA_SVS.crop);
  const [remoteUsed, setRemoteUsed] = useState<string | null>(null);
  const [plateW, setPlateW] = useState(NASA_SVS.width);
  const [plateH, setPlateH] = useState(NASA_SVS.height);
  const [fileName, setFileName] = useState<string | null>(NASA_SVS.fileName);
  const [fileSha, setFileSha] = useState<string | null>(null);
  const [image, setImage] = useState<HTMLImageElement | null>(null);
  const [points, setPoints] = useState<Landmark[]>(historical);
  const [draft, setDraft] = useState<PlateTransform>(IDENTITY_TRANSFORM);
  const [selected, setSelected] = useState<string | null>("hist-0");
  const [tool, setTool] = useState<Tool>("pan");
  const [view, setView] = useState<View>("plate");
  const [archiveId, setArchiveId] = useState<string>(ARCHIVE[0].id);
  const [lambda, setLambda] = useState(0.01);
  const [lonStep, setLonStep] = useState(2);
  const [latStep, setLatStep] = useState(2);
  const [showGraticule, setShowGraticule] = useState(true);
  const [showHull, setShowHull] = useState(true);
  const [showDeform, setShowDeform] = useState(false);
  const [showField, setShowField] = useState(true);
  const [surface, setSurface] = useState<SurfaceId>("residual");
  const [quantity, setQuantity] = useState<QuantityId>("H");
  const [normal, setNormal] = useState<1 | -1>(1);
  const [sigma, setSigma] = useState(0);
  const [percentile, setPercentile] = useState(95);
  const [resolution, setResolution] = useState(64);
  const [probeDeg, setProbeDeg] = useState(0.35);
  const [sphereR, setSphereR] = useState(6371);
  const [bench, setBench] = useState<BenchId>("dome");
  const [benchR, setBenchR] = useState(10);
  const [doLoo, setDoLoo] = useState(true);
  const [brown, setBrown] = useState<Brown>(brownZero(1800, 1800, 1800));
  const [opticsNote, setOpticsNote] = useState("Coefficients are zero. This is an ideal pinhole, not a lens calibration.");
  const [compareOn, setCompareOn] = useState(false);
  const [lambdaB, setLambdaB] = useState(0.1);
  const [undistortB, setUndistortB] = useState(false);
  const [locked, setLocked] = useState(false);
  const [bounds, setBounds] = useState({ k1: 0, k2: 0, k3: 0, p1: 0, p2: 0 });
  const [hover, setHover] = useState<{ x: number; y: number; value: number | null; lon: number | null; lat: number | null } | null>(null);
  const [zoom, setZoom] = useState(1);
  const [pan, setPan] = useState({ x: 0, y: 0 });
  const [qual, setQual] = useState<Qual | null>(null);
  const [guardian, setGuardian] = useState<GuardianId>("apollo");
  const canvasRef = useRef<HTMLCanvasElement | null>(null);
  const drag = useRef<{ kind: "pan" | "point"; id?: string; lx: number; ly: number } | null>(null);
  const loadGen = useRef(0);
  const allowHistorical = virtual || declared;
  const sizeMismatch = !virtual && (plateW !== frame.width || plateH !== frame.height);

  useEffect(() => {
    fetch(publicUrl("/observatory/qualification.json")).then((r) => r.json()).then((j) => setQual(j as Qual)).catch(() => setQual(null));
  }, []);

  useEffect(() => {
    void loadCatalog("nasa-svs-30613", false);
    // The first plate is the hosted NASA file. Later clicks pass their own generation.
    // eslint-disable-next-line react-hooks/exhaustive-deps
  }, []);

  async function decodePlate(buf: ArrayBuffer) {
    const sha = await sha256Hex(buf);
    const img = await new Promise<HTMLImageElement>((resolve, reject) => {
      const url = URL.createObjectURL(new Blob([buf]));
      const el = new Image();
      el.onload = () => resolve(el);
      el.onerror = () => reject(new Error("The plate could not be decoded."));
      el.src = url;
    });
    return { sha, img };
  }

  async function loadCatalog(which: "nasa-svs-30613" | "nasa-archival", remote: boolean) {
    const gen = ++loadGen.current;
    const spec = which === "nasa-svs-30613" ? NASA_SVS : NASA_ARCHIVAL;
    setPlateNote(remote ? `Fetching ${spec.remoteUrl}` : `Loading ${spec.fileName}`);
    setRegistration("loading");
    try {
      const res = await fetch(remote ? spec.remoteUrl : publicUrl(spec.localUrl));
      if (!res.ok) throw new Error(String(res.status));
      const { sha, img } = await decodePlate(await res.arrayBuffer());
      if (gen !== loadGen.current) return;
      const hashOk = sha === spec.sha256;
      const sizeOk = img.naturalWidth === spec.width && img.naturalHeight === spec.height;
      setImage(img);
      setVirtual(false);
      setDeclared(false);
      setPlateKind(spec.kind);
      setFileName(spec.fileName);
      setFileSha(sha);
      setPlateW(img.naturalWidth);
      setPlateH(img.naturalHeight);
      setFrameId(which === "nasa-svs-30613" ? "readme-3600" : "readme-3600");
      setOrientationNote(spec.orientation);
      setCropNote(spec.crop);
      setRemoteUsed(remote ? spec.remoteUrl : publicUrl(spec.localUrl));
      setDraft(IDENTITY_TRANSFORM);
      setPoints(historical());
      setBrown(brownZero(img.naturalWidth / 2, img.naturalHeight / 2, Math.min(img.naturalWidth, img.naturalHeight) / 2));
      setOpticsNote("Coefficients reset with the new plate. Still an ideal pinhole, not a calibration.");
      setZoom(1);
      setPan({ x: 0, y: 0 });
      setView("plate");
      if (!hashOk || !sizeOk) {
        setRegistration("hash-mismatch");
        setPlateNote(`${spec.title} decoded at ${img.naturalWidth}×${img.naturalHeight}, but the bytes do not match the recorded file ${spec.sha256}. The historical preset stays out.`);
        return;
      }
      if (which === "nasa-svs-30613") {
        setRegistration("checked-not-surveyed");
        setPlateNote(SVS_REGISTRATION_NOTE);
      } else {
        setRegistration("unregistered");
        setPlateNote(ARCHIVAL_REGISTRATION_NOTE);
      }
    } catch {
      if (gen !== loadGen.current) return;
      setRegistration(remote ? "unregistered" : "hash-mismatch");
      setPlateNote(
        remote
          ? "That NASA URL did not load from this page. The hosted copy is the reliable plate. Nothing was substituted."
          : "The hosted NASA plate did not load. Use an upload, or the empty plate.",
      );
    }
  }

  const stage: StageModel = useMemo(() => {
    if (view === "bench") return computeBench({ bench, quantity, normal, R: benchR, resolution });
    const ghostPts = !allowHistorical ? transformedGhosts(points, draft) : [];
    return computePlate({
      points: view === "archive" ? [] : points,
      allowHistorical: view !== "archive" && allowHistorical,
      ghosts: view === "plate" ? ghostPts : [],
      lambda, lonStep, latStep,
      showGraticule: view === "plate" && showGraticule,
      showDeform: view === "plate" && showDeform,
      showField: view === "plate" && showField,
      surface, quantity, normal, sigma, percentile, resolution, probeDeg, sphereRkm: sphereR,
      plateW, plateH, doLoo: view === "plate" && doLoo, brown,
      compare: view === "plate" && compareOn ? { lambdaB, undistortB, locked, maxAbs: bounds } : null,
    });
  }, [view, bench, quantity, normal, benchR, resolution, points, allowHistorical, draft, lambda, lonStep, latStep, showGraticule, showDeform, showField, surface, sigma, percentile, probeDeg, sphereR, plateW, plateH, doLoo, brown, compareOn, lambdaB, undistortB, locked, bounds]);

  useEffect(() => {
    const canvas = canvasRef.current;
    if (!canvas || view === "archive") return;
    const rect = canvas.getBoundingClientRect();
    const dpr = Math.min(2, window.devicePixelRatio || 1);
    const w = Math.max(320, rect.width);
    const h = Math.max(280, rect.height);
    canvas.width = Math.round(w * dpr);
    canvas.height = Math.round(h * dpr);
    const ctx = canvas.getContext("2d");
    if (!ctx) return;
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    ctx.fillStyle = "#07090c";
    ctx.fillRect(0, 0, w, h);
    const domain = stage.domain;
    const pad = 28;
    const dw = domain.maxX - domain.minX;
    const dh = domain.maxY - domain.minY;
    const s = Math.min((w - pad * 2) / dw, (h - pad * 2) / dh) * zoom;
    const ox = (w - dw * s) / 2 + pan.x;
    const oy = (h - dh * s) / 2 + pan.y;
    const toS = (x: number, y: number) => {
      const nx = (x - domain.minX) / dw;
      const ny = domain.yDown ? (y - domain.minY) / dh : (domain.maxY - y) / dh;
      return { x: ox + nx * dw * s, y: oy + ny * dh * s };
    };
    const a = toS(domain.minX, domain.yDown ? domain.minY : domain.maxY);
    const b = toS(domain.maxX, domain.yDown ? domain.maxY : domain.minY);
    ctx.strokeStyle = "#2c3844";
    ctx.strokeRect(a.x, a.y, b.x - a.x, b.y - a.y);
    if (image && view === "plate") ctx.drawImage(image, a.x, a.y, b.x - a.x, b.y - a.y);
    if (stage.grid && showField) {
      const paint = paintField(stage.grid);
      const g0 = toS(stage.grid.minX, domain.yDown ? stage.grid.minY : stage.grid.maxY);
      const g1 = toS(stage.grid.maxX, domain.yDown ? stage.grid.maxY : stage.grid.minY);
      ctx.drawImage(paint, g0.x, g0.y, g1.x - g0.x, g1.y - g0.y);
    }
    if (showHull && stage.safeHull.length) {
      ctx.beginPath();
      stage.safeHull.forEach((p, i) => {
        const q = toS(p.x, p.y);
        if (i === 0) ctx.moveTo(q.x, q.y); else ctx.lineTo(q.x, q.y);
      });
      ctx.closePath();
      ctx.strokeStyle = "rgba(196,164,106,0.85)";
      ctx.stroke();
    }
    for (const line of stage.graticule) {
      ctx.beginPath();
      line.pts.forEach((p, i) => {
        const q = toS(p.x, p.y);
        if (i === 0) ctx.moveTo(q.x, q.y); else ctx.lineTo(q.x, q.y);
      });
      ctx.strokeStyle = line.folded ? "rgba(183,28,28,0.95)" : "rgba(230,225,214,0.8)";
      ctx.stroke();
    }
    ctx.strokeStyle = "rgba(196,164,106,0.9)";
    for (const qv of stage.quiver) {
      const p = toS(qv.x, qv.y);
      const t = toS(qv.x + qv.dx, qv.y + qv.dy);
      ctx.beginPath(); ctx.moveTo(p.x, p.y); ctx.lineTo(t.x, t.y); ctx.stroke();
    }
    for (const g of stage.ghosts) {
      const q = toS(g.x, g.y);
      ctx.beginPath(); ctx.arc(q.x, q.y, 5, 0, Math.PI * 2);
      ctx.strokeStyle = "rgba(183,28,28,0.95)"; ctx.stroke();
    }
    for (const p of points.filter((pt) => pt.source === "visitor" || allowHistorical)) {
      const q = toS(p.x, p.y);
      ctx.beginPath(); ctx.arc(q.x, q.y, p.id === selected ? 7 : 4.5, 0, Math.PI * 2);
      ctx.fillStyle = p.withhold ? "#8e98a3" : "#c4a46a";
      ctx.fill();
    }
    Object.assign(canvas.dataset, {
      ox: String(ox), oy: String(oy), s: String(s), dw: String(dw), dh: String(dh),
      minx: String(domain.minX), miny: String(domain.minY), maxx: String(domain.maxX), maxy: String(domain.maxY),
      ydown: domain.yDown ? "1" : "0",
    });
  }, [stage, image, view, zoom, pan, showHull, showField, points, selected, allowHistorical]);

  function worldFromEvent(ev: React.PointerEvent<HTMLCanvasElement>) {
    const canvas = canvasRef.current;
    if (!canvas) return null;
    const rect = canvas.getBoundingClientRect();
    const dpr = window.devicePixelRatio || 1;
    const sx = ((ev.clientX - rect.left) / rect.width) * (canvas.width / dpr);
    const sy = ((ev.clientY - rect.top) / rect.height) * (canvas.height / dpr);
    const ox = Number(canvas.dataset.ox), oy = Number(canvas.dataset.oy), s = Number(canvas.dataset.s);
    const dw = Number(canvas.dataset.dw), dh = Number(canvas.dataset.dh);
    const nx = (sx - ox) / (dw * s), ny = (sy - oy) / (dh * s);
    const minX = Number(canvas.dataset.minx), minY = Number(canvas.dataset.miny);
    const maxX = Number(canvas.dataset.maxx), maxY = Number(canvas.dataset.maxy);
    return {
      x: minX + nx * (maxX - minX),
      y: canvas.dataset.ydown === "1" ? minY + ny * (maxY - minY) : maxY - ny * (maxY - minY),
    };
  }

  function onPointerDown(ev: React.PointerEvent<HTMLCanvasElement>) {
    if (view !== "plate") return;
    const wpt = worldFromEvent(ev);
    if (!wpt) return;
    const drawable = points.filter((p) => p.source === "visitor" || allowHistorical);
    const hit = drawable.find((p) => Math.hypot(p.x - wpt.x, p.y - wpt.y) < 22 / zoom);
    if (tool === "add") {
      const id = `v-${points.length}`;
      const suggested = stage.sampleAt(wpt.x, wpt.y);
      setPoints((ps) => [...ps, {
        id, name: "New landmark", x: wpt.x, y: wpt.y, homeX: wpt.x, homeY: wpt.y,
        lon: suggested?.lon ?? 0, lat: suggested?.lat ?? 0, fit: true, withhold: false, vertex: false,
        source: "visitor", ready: suggested?.lon != null,
      }]);
      setSelected(id);
      return;
    }
    if (hit) setSelected(hit.id);
    if (hit && tool === "move") {
      drag.current = { kind: "point", id: hit.id, lx: ev.clientX, ly: ev.clientY };
    } else drag.current = { kind: "pan", lx: ev.clientX, ly: ev.clientY };
    ev.currentTarget.setPointerCapture(ev.pointerId);
  }

  function onPointerMove(ev: React.PointerEvent<HTMLCanvasElement>) {
    const wpt = worldFromEvent(ev);
    if (wpt && view !== "archive") {
      const sample = stage.sampleAt(wpt.x, wpt.y);
      setHover({ x: wpt.x, y: wpt.y, value: sample && Number.isFinite(sample.value) ? sample.value : null, lon: sample?.lon ?? null, lat: sample?.lat ?? null });
    }
    if (!drag.current) return;
    const dx = ev.clientX - drag.current.lx;
    const dy = ev.clientY - drag.current.ly;
    drag.current.lx = ev.clientX;
    drag.current.ly = ev.clientY;
    if (drag.current.kind === "pan") setPan((p) => ({ x: p.x + dx, y: p.y + dy }));
    else if (drag.current.id && wpt) {
      const id = drag.current.id;
      setPoints((ps) => ps.map((p) => (p.id === id ? { ...p, x: wpt.x, y: wpt.y } : p)));
    }
  }

  function loadFile(file: File) {
    const gen = ++loadGen.current;
    const reader = new FileReader();
    reader.onload = () => {
      const buf = reader.result as ArrayBuffer;
      decodePlate(buf).then(({ sha, img }) => {
        if (gen !== loadGen.current) return;
        setImage(img); setFileName(file.name); setFileSha(sha); setVirtual(false); setDeclared(false);
        setPlateKind("upload"); setRegistration("unregistered"); setRemoteUsed(null);
        setPlateW(img.naturalWidth); setPlateH(img.naturalHeight);
        setOrientationNote("Orientation is the decoded raster (naturalWidth × naturalHeight). The EXIF tag is not read on an upload.");
        setCropNote("None applied. The file is the plate until you declare a transform.");
        setPlateNote("Custom photograph. The historical preset is refused until you declare a registration you have checked. A matching side length is not a registration.");
        setPoints((ps) => ps.map((p) => (p.source === "historical" ? { ...p, x: p.homeX, y: p.homeY } : p)));
        setDraft(IDENTITY_TRANSFORM);
        setBrown(brownZero(img.naturalWidth / 2, img.naturalHeight / 2, Math.min(img.naturalWidth, img.naturalHeight) / 2));
        setOpticsNote("Coefficients reset with the new plate. Still an ideal pinhole, not a calibration.");
        setView("plate"); setZoom(1); setPan({ x: 0, y: 0 });
      }).catch(() => setPlateNote("That file did not decode as an image."));
    };
    reader.readAsArrayBuffer(file);
  }

  function emptyPlate() {
    loadGen.current += 1;
    setImage(null); setVirtual(true); setDeclared(false); setPlateKind("virtual");
    setRegistration("empty"); setFileName(null); setFileSha(null); setRemoteUsed(null);
    setPlateW(frame.width); setPlateH(frame.height); setDraft(IDENTITY_TRANSFORM); setPoints([]);
    setSelected(null);
    setOrientationNote("No photograph.");
    setCropNote("None.");
    setPlateNote("Empty experimental plate. No photograph and no historical landmarks. Points you add are yours.");
    setBrown(brownZero(frame.width / 2, frame.height / 2, Math.min(frame.width, frame.height) / 2));
  }

  function virtualFilm() {
    loadGen.current += 1;
    setImage(null); setVirtual(true); setDeclared(false); setPlateKind("virtual");
    setRegistration("virtual-film"); setFileName(null); setFileSha(null); setRemoteUsed(null);
    setPlateW(frame.width); setPlateH(frame.height); setDraft(IDENTITY_TRANSFORM); setPoints(historical());
    setOrientationNote("No photograph. Pixel frame is the declared registration frame, not a scan.");
    setCropNote("None.");
    setPlateNote("Virtual film. The 17 landmarks are in their historical pixels because there is no photograph to disagree with.");
    setBrown(brownZero(frame.width / 2, frame.height / 2, Math.min(frame.width, frame.height) / 2));
    setSelected("hist-0");
  }

  function exportJson() {
    const payload = {
      instrument: "MrYLabs Observatory A17-R1",
      exportedAt: new Date().toISOString(),
      caveat: "Synthetic TPS residual height is not a measured depth. Zero distortion coefficients are an ideal pinhole, not a calibration of AS17-148-22727. WGS84 curvature and spherical excess belong to the ellipsoid model, not to this photograph.",
      legacySolverSha256: SOLVER_SHA256,
      historicalCsvSha256: CSV_SHA256,
      plate: {
        virtual, declared, kind: plateKind, registration, fileName, sha256: fileSha,
        width: plateW, height: plateH, orientation: orientationNote, crop: cropNote,
        source: remoteUsed, declaredFrame: frame, transform: draft, sizeMismatch,
        note: plateNote,
      },
      cameraNominal: CAMERA_NOMINAL,
      optics: { ...brown, note: opticsNote },
      fit: { lambda, lonStep, latStep, surface, quantity, normal, sigma, percentile, resolution, probeDeg, sphereRkm: sphereR },
      points,
      results: {
        errors: stage.errors, trainFwdRmsDeg: stage.trainFwdRmsDeg, trainInvRmsPx: stage.trainInvRmsPx,
        roundtripOnMarksPx: stage.roundtripOnMarksPx, roundtripOffMarksPx: stage.roundtripOffMarksPx,
        foldNeg: stage.foldNeg, foldSamples: stage.foldSamples, minDet: stage.minDet,
        loo: stage.loo, looRmseKm: stage.looRmseKm, withheld: stage.withheld, withheldRmseKm: stage.withheldRmseKm,
        compare: stage.compare, excess: stage.excess,
        field: stage.grid ? { label: stage.grid.label, unit: stage.grid.unit, caveat: stage.grid.caveat, vlim: stage.grid.vlim, clip: stage.grid.clip } : null,
      },
    };
    const a = document.createElement("a");
    a.href = URL.createObjectURL(new Blob([JSON.stringify(payload, null, 2)], { type: "application/json" }));
    a.download = "a17-r1-experiment.json";
    a.click();
  }

  const selectedPoint = points.find((p) => p.id === selected) ?? null;
  const archive = ARCHIVE.find((item) => item.id === archiveId) ?? ARCHIVE[0];
  const line = keeperLine({ view, surface, quantity, normal, bench, looRmseKm: stage.looRmseKm, withheld: stage.withheld.length });
  const ward = guardian === "apollo" ? null : GUARDIANS.find((g) => g.id === guardian) ?? null;
  const wardLine = guardian === "monge" ? line : guardianLine(guardian, qual?.loo_rmse_km ?? stage.looRmseKm);
  const ramp = `linear-gradient(to right, ${CURVATURE_STOPS.map((s) => `rgb(${s.rgb.join(",")}) ${s.t * 100}%`).join(", ")})`;

  return (
    <main className="obs">
      <header className="obs-bar">
        <div>
          <p className="obs-kicker">MrYLabs Observatory · A17-R1</p>
          <h1 className="obs-title">X-trinsic Curvature</h1>
          <p className="obs-sub">Map the curvature yourself. The historical solver is preserved. A fitting residual is not a depth.</p>
        </div>
        <div className="obs-row">
          <button className="obs-btn" data-on={view === "plate"} onClick={() => setView("plate")}>Plate</button>
          <button className="obs-btn" data-on={view === "bench"} onClick={() => setView("bench")}>Known surfaces</button>
          <button className="obs-btn" data-on={view === "archive"} onClick={() => setView("archive")}>Historical pictures</button>
        </div>
      </header>
      <div className="obs-body">
        <section className="obs-stage">
          <Cenotaph image={image} active={guardian} onSelect={(id) => { setGuardian(id); setView("plate"); }} />
          {stage.errors && view === "plate" ? <p className="obs-warn">{stage.errors}</p> : null}
          {registration === "loading" ? <p className="obs-fine">{plateNote}</p> : null}
          {registration === "checked-not-surveyed" ? <p className="obs-status">{plateNote}</p> : null}
          {registration === "hash-mismatch" || registration === "unregistered" ? (
            <p className="obs-warn">
              {sizeMismatch
                ? `Preset refused. This plate is ${plateW}×${plateH}; the recovery frame you declared is ${frame.width}×${frame.height}. ${plateNote}`
                : plateNote}
            </p>
          ) : null}
          {registration === "declared" ? <p className="obs-fine">You declared this registration. The instrument did not verify it for you. {plateNote}</p> : null}
          {registration === "virtual-film" || registration === "empty" ? <p className="obs-fine">{plateNote}</p> : null}
          <div className="obs-frame">
            {view === "archive" ? <img className="obs-archive" src={publicUrl(archive.file)} alt={archive.title} /> : (
              <canvas ref={canvasRef} onPointerDown={onPointerDown} onPointerMove={onPointerMove} onPointerUp={() => { drag.current = null; }}
                onWheel={(ev) => { ev.preventDefault(); setZoom((z) => Math.min(8, Math.max(0.4, z * (ev.deltaY > 0 ? 0.92 : 1.08)))); }} />
            )}
          </div>
          <div className="obs-ramp" style={{ background: ramp }} />
          <div className="obs-readout">
            <div><span>Pointer</span><strong>{hover ? `${fmt(hover.x, 4)}, ${fmt(hover.y, 4)}` : "—"}</strong></div>
            <div><span>Inferred lon / lat</span><strong>{hover?.lon != null ? `${fmt(hover.lon, 4)}°, ${fmt(hover.lat, 4)}°` : "—"}</strong></div>
            <div><span>{stage.grid?.unit ?? "Value"}</span><strong>{fmt(hover?.value ?? null, 4)}</strong></div>
            <div><span>Limit · clipped</span><strong>±{fmt(stage.grid?.vlim ?? null)} · {stage.grid ? `${(stage.grid.clip * 100).toFixed(1)}%` : "—"}</strong></div>
          </div>
          <p className="obs-fine">{stage.grid ? `${stage.grid.label}. ${stage.grid.caveat}` : view === "archive" ? `${archive.title}. SHA-256 ${archive.sha256}. ${archive.note}` : "The field is off."}</p>
        </section>
        <aside className="obs-rail">
          <section className="obs-module" data-focus={guardian === "monge" || guardian === "apollo" ? "true" : "false"}>
            <div className="obs-keeper">
              {guardian === "monge" ? (
                <img src={publicUrl("/observatory/keeper.jpg")} alt="Fictional Keeper of the Normal. Not a portrait of Gaspard Monge." />
              ) : (
                <span className="obs-sigil" data-guardian={guardian} aria-hidden="true" />
              )}
              <div>
                <p className="obs-kicker">{ward?.quadrant ?? "Known / unknown"}</p>
                <h2>{ward ? ward.name : "Apollo 17"}</h2>
                <p className="obs-fine">{ward ? `${ward.office}. ${ward.domain}.` : "The flipping point between the four."} Fictional dialogue. Not a historical quotation.</p>
              </div>
            </div>
            <p className="obs-rhyme">{(ward?.stanza ?? ["Turn the arrow, not the stone,", "What has changed, and what is known?"]).join(" ")}</p>
            <p className="obs-note">{wardLine}</p>
            {guardian === "monge" ? (
              <>
                <div className="obs-row">
                  <button className="obs-btn" onClick={() => setView("bench")}>Known surfaces</button>
                  <button className="obs-btn" onClick={() => { setQuantity("H"); setView("plate"); }}>Signed mean H</button>
                  <button className="obs-btn" onClick={() => { setQuantity("K"); setView("plate"); }}>Gaussian K</button>
                </div>
                <details className="obs-fine">
                  <summary>The Keeper's earlier verse, still fictional</summary>
                  <p className="obs-rhyme">{RHYME.join(" ")}</p>
                </details>
              </>
            ) : null}
            {guardian === "sagan" ? (
              <div className="obs-row">
                <button className="obs-btn" onClick={() => { setSurface("sphere"); setView("plate"); }}>Sphere of a chosen radius</button>
                <button className="obs-btn" onClick={() => { setSurface("ellipsoid"); setView("plate"); }}>WGS84 at inferred latitude</button>
                <button className="obs-btn" onClick={() => setView("archive")}>Pictures already made</button>
              </div>
            ) : null}
            {guardian === "mary" ? (
              <ul className="obs-fine">
                {(qual?.failures_and_limits ?? ["Single-view depth is not identifiable. Residual height is not a range."]).map((t) => <li key={t}>{t}</li>)}
              </ul>
            ) : null}
            <div className="obs-row">
              <button className="obs-btn" data-on={normal === 1} onClick={() => setNormal(1)}>Normal toward the camera</button>
              <button className="obs-btn" data-on={normal === -1} onClick={() => setNormal(-1)}>Flip the normal</button>
            </div>
          </section>

          {view === "bench" ? (
            <section className="obs-module">
              <h2>Bench</h2>
              <label className="obs-field">Surface
                <select value={bench} onChange={(e) => setBench(e.target.value as BenchId)}>
                  <option value="plane">Plane</option>
                  <option value="dome">Dome toward you</option>
                  <option value="bowl">Bowl</option>
                  <option value="cylinder">Cylinder</option>
                  <option value="saddle">Saddle</option>
                </select>
              </label>
              <label className="obs-field">Radius in graph units
                <input suppressHydrationWarning type="number" value={benchR} min={0.1} step={0.5} onChange={(e) => setBenchR(Number(e.target.value))} />
              </label>
              <p className="obs-fine">A camera-facing dome has H = +1/R and K = 1/R². The saddle has H = 0 and K negative: vanishing mean curvature is not flatness. Legacy PCA on the dome is near −H/2.</p>
            </section>
          ) : null}

          {view === "plate" ? (
            <section className="obs-module" data-focus={guardian === "columbia" || guardian === "apollo" ? "true" : "false"}>
              <h2>Plate</h2>
              <div className="obs-row">
                <button className="obs-btn" data-on={plateKind === "nasa-svs-30613"} onClick={() => void loadCatalog("nasa-svs-30613", false)}>NASA Blue Marble</button>
                <button className="obs-btn" data-on={plateKind === "nasa-archival"} onClick={() => void loadCatalog("nasa-archival", false)}>Archival frame</button>
                <button className="obs-btn" onClick={() => void loadCatalog("nasa-svs-30613", true)}>Fetch NASA URL</button>
                <button className="obs-btn" data-on={registration === "empty"} onClick={emptyPlate}>Empty plate</button>
              </div>
              <p className="obs-fine">{fileName ?? "No file"} · {plateW}×{plateH} · {fileSha ?? "hash pending"}</p>
              <p className="obs-fine">{orientationNote}</p>
              <p className="obs-fine">{cropNote} {remoteUsed ? `Source ${remoteUsed}` : ""}</p>
              {registration === "checked-not-surveyed" ? (
                <button className="obs-btn" data-on="true" onClick={() => {
                  setPoints(historical());
                  setDeclared(true);
                  setRegistration("declared");
                  setPlateNote("You placed the 17 on the SVS 30613 plate after the visual check. That check is not a survey, and these points remain editable.");
                  setSelected("hist-0");
                }}>Place the checked 17</button>
              ) : null}
              <div className="obs-row">
                <button className="obs-tool" data-on={tool === "pan"} onClick={() => setTool("pan")}>Pan</button>
                <button className="obs-tool" data-on={tool === "add"} onClick={() => setTool("add")}>Add landmark</button>
                <button className="obs-tool" data-on={tool === "move"} onClick={() => setTool("move")}>Move</button>
                <button className="obs-btn" onClick={() => { setZoom(1); setPan({ x: 0, y: 0 }); }}>Fit</button>
              </div>
              <label className="obs-field">Declared frame
                <select value={frameId} onChange={(e) => {
                  const id = e.target.value as FrameId;
                  setFrameId(id);
                  if (virtual) {
                    setPlateW(FRAMES[id].width); setPlateH(FRAMES[id].height);
                    setBrown(brownZero(FRAMES[id].width / 2, FRAMES[id].height / 2, Math.min(FRAMES[id].width, FRAMES[id].height) / 2));
                  }
                }}>
                  {frameIds.map((id) => <option key={id} value={id}>{FRAMES[id].label}</option>)}
                </select>
              </label>
              <label className="obs-field">Upload a scan
                <input suppressHydrationWarning type="file" accept="image/*" onChange={(e) => { const f = e.target.files?.[0]; if (f) loadFile(f); }} />
              </label>
              <p className="obs-fine">{virtual ? `Virtual film ${plateW}×${plateH}. Historical pixels, no scan.` : `Registration ${registration}.`}</p>
              {!virtual ? (
                <>
                  <div className="obs-row">
                    {(["scale", "rotationDeg", "tx", "ty", "cropX", "cropY"] as const).map((key) => (
                      <label className="obs-field" key={key}>{key}
                        <input suppressHydrationWarning type="number" value={draft[key]} step={0.01} disabled={declared} onChange={(e) => setDraft({ ...draft, [key]: Number(e.target.value) })} />
                      </label>
                    ))}
                  </div>
                  <p className="obs-fine">Crop, then rotate about the origin, then scale, then translate. Ghosts are not in the fit.</p>
                  <div className="obs-row">
                    <button className="obs-btn" disabled={declared || registration === "hash-mismatch"} onClick={() => {
                      setPoints((ps) => ps.map((p) => p.source === "historical" ? { ...p, ...applyPlateTransform({ x: p.homeX, y: p.homeY }, draft) } : p));
                      setDeclared(true);
                      setRegistration("declared");
                      setPlateNote("You declared this transform. The instrument recorded it. It did not certify it.");
                    }}>Declare this registration</button>
                    <button className="obs-btn" onClick={virtualFilm}>Virtual film</button>
                  </div>
                </>
              ) : (
                <div className="obs-row">
                  <button className="obs-btn" onClick={emptyPlate}>Empty preset</button>
                  <button className="obs-btn" onClick={virtualFilm}>Virtual film with the 17</button>
                </div>
              )}
              <div className="obs-row">
                <button className="obs-btn" onClick={() => { setPoints(historical()); setSelected("hist-0"); }}>Restore the 17</button>
                <button className="obs-btn" onClick={() => {
                  const a = document.createElement("a");
                  a.href = URL.createObjectURL(new Blob([toCsv(points)], { type: "text/csv" }));
                  a.download = "landmarks.csv"; a.click();
                }}>Export CSV</button>
              </div>
              <label className="obs-field">Import CSV
                <input suppressHydrationWarning type="file" accept=".csv,text/csv" onChange={(e) => {
                  const f = e.target.files?.[0];
                  if (!f) return;
                  f.text().then((text) => { setPoints(fromCsv(text)); setSelected(null); });
                }} />
              </label>
              <div className="obs-points">
                {points.map((p) => (
                  <button key={p.id} className="obs-btn obs-point" data-on={p.id === selected} onClick={() => setSelected(p.id)}>
                    <span>{p.name}</span><span className="obs-fine">{p.withhold ? "held" : p.fit ? "fit" : "off"}</span>
                  </button>
                ))}
              </div>
              {selectedPoint ? (
                <>
                  <label className="obs-field">Name
                    <input suppressHydrationWarning value={selectedPoint.name} onChange={(e) => setPoints((ps) => ps.map((p) => p.id === selectedPoint.id ? { ...p, name: e.target.value } : p))} />
                  </label>
                  <div className="obs-row">
                    {(["x", "y", "lon", "lat"] as const).map((key) => (
                      <label className="obs-field" key={key}>{key}
                        <input suppressHydrationWarning type="number" step={0.0001} value={selectedPoint[key]} onChange={(e) => {
                          const value = Number(e.target.value);
                          setPoints((ps) => ps.map((p) => p.id === selectedPoint.id ? { ...p, [key]: value, ready: true } : p));
                        }} />
                      </label>
                    ))}
                  </div>
                  <div className="obs-checks">
                    <label><input suppressHydrationWarning type="checkbox" checked={selectedPoint.fit} onChange={(e) => setPoints((ps) => ps.map((p) => p.id === selectedPoint.id ? { ...p, fit: e.target.checked } : p))} /> In the fit</label>
                    <label><input suppressHydrationWarning type="checkbox" checked={selectedPoint.withhold} onChange={(e) => setPoints((ps) => ps.map((p) => p.id === selectedPoint.id ? { ...p, withhold: e.target.checked, fit: e.target.checked ? false : p.fit } : p))} /> Withhold</label>
                    <label><input suppressHydrationWarning type="checkbox" checked={selectedPoint.vertex} onChange={(e) => setPoints((ps) => ps.map((p) => p.id === selectedPoint.id ? { ...p, vertex: e.target.checked } : p))} /> Excess vertex</label>
                  </div>
                </>
              ) : null}
            </section>
          ) : null}

          <section className="obs-module" data-focus={guardian === "monge" ? "true" : "false"}>
            <h2>Field</h2>
            <label className="obs-field">Surface
              <select value={surface} onChange={(e) => setSurface(e.target.value as SurfaceId)}>
                <option value="plane">Film plane</option>
                <option value="residual">Synthetic residual height</option>
                <option value="sphere">Sphere of a chosen radius</option>
                <option value="ellipsoid">WGS84 at inferred latitude</option>
              </select>
            </label>
            <label className="obs-field">Quantity
              <select value={quantity} onChange={(e) => setQuantity(e.target.value as QuantityId)}>
                <option value="kappa_parallel">Planar κ, parallels</option>
                <option value="kappa_meridian">Planar κ, meridians</option>
                <option value="legacy_pca">Legacy PCA proxy</option>
                <option value="H">Signed mean H</option>
                <option value="K">Gaussian K</option>
                <option value="k1">Principal κ1</option>
                <option value="k2">Principal κ2</option>
              </select>
            </label>
            {surface === "sphere" ? <label className="obs-field">Radius (km), your choice<input suppressHydrationWarning type="number" value={sphereR} min={1} onChange={(e) => setSphereR(Number(e.target.value))} /></label> : null}
            <label className="obs-field">Regularization λ<input suppressHydrationWarning type="number" value={lambda} min={0} step={0.01} onChange={(e) => setLambda(Number(e.target.value))} /></label>
            <div className="obs-row">
              <label className="obs-field">Lon step<input suppressHydrationWarning type="number" value={lonStep} min={0.25} step={0.5} onChange={(e) => setLonStep(Number(e.target.value))} /></label>
              <label className="obs-field">Lat step<input suppressHydrationWarning type="number" value={latStep} min={0.25} step={0.5} onChange={(e) => setLatStep(Number(e.target.value))} /></label>
            </div>
            <label className="obs-field">Color percentile<input suppressHydrationWarning type="number" value={percentile} min={50} max={100} onChange={(e) => setPercentile(Number(e.target.value))} /></label>
            <label className="obs-field">Mask-limited σ<input suppressHydrationWarning type="number" value={sigma} min={0} step={0.25} onChange={(e) => setSigma(Number(e.target.value))} /></label>
            <label className="obs-field">Grid<input suppressHydrationWarning type="number" value={resolution} min={24} max={120} step={4} onChange={(e) => setResolution(Number(e.target.value))} /></label>
            <label className="obs-field">Probe step (°)<input suppressHydrationWarning type="number" value={probeDeg} min={0.05} step={0.05} onChange={(e) => setProbeDeg(Number(e.target.value))} /></label>
            <div className="obs-checks">
              <label><input suppressHydrationWarning type="checkbox" checked={showGraticule} onChange={(e) => setShowGraticule(e.target.checked)} /> Graticule</label>
              <label><input suppressHydrationWarning type="checkbox" checked={showField} onChange={(e) => setShowField(e.target.checked)} /> Field</label>
              <label><input suppressHydrationWarning type="checkbox" checked={showHull} onChange={(e) => setShowHull(e.target.checked)} /> Hull</label>
              <label><input suppressHydrationWarning type="checkbox" checked={showDeform} onChange={(e) => setShowDeform(e.target.checked)} /> TPS − affine</label>
              <label><input suppressHydrationWarning type="checkbox" checked={doLoo} onChange={(e) => setDoLoo(e.target.checked)} /> Leave-one-out</label>
            </div>
          </section>

          {view === "plate" ? (
            <section className="obs-module" data-focus={guardian === "columbia" ? "true" : "false"}>
              <h2>Optics</h2>
              <p className="obs-fine">{CAMERA_NOMINAL.body}, {CAMERA_NOMINAL.lens}, {CAMERA_NOMINAL.shutter}, {CAMERA_NOMINAL.emulsion}. Stock width {CAMERA_NOMINAL.stockWidthMm} mm. {CAMERA_NOMINAL.exposedFrame} {CAMERA_NOMINAL.frame}, {CAMERA_NOMINAL.when}.</p>
              <div className="obs-row">
                {(["cx", "cy", "scale", "k1", "k2", "k3", "p1", "p2"] as const).map((key) => (
                  <label className="obs-field" key={key}>{key}
                    <input suppressHydrationWarning type="number" value={brown[key]} step={0.001} onChange={(e) => setBrown({ ...brown, [key]: Number(e.target.value) })} />
                  </label>
                ))}
              </div>
              <p className="obs-fine">{opticsNote} This is not focus curvature. r = 1 at the pixel scale.</p>
              <div className="obs-row">
                <button className="obs-btn" onClick={() => {
                  const baked = bakeBrown(points, brown, "apply");
                  setPoints(baked.points);
                  setOpticsNote(`Applied. Inverse round-trip ${baked.roundtrip.toExponential(2)} px. Experimental, not a Zeiss calibration.`);
                }}>Apply to the plate</button>
                <button className="obs-btn" onClick={() => {
                  const baked = bakeBrown(points, brown, "remove");
                  setPoints(baked.points);
                  setOpticsNote(`Removed. Forward round-trip ${baked.roundtrip.toExponential(2)} px.`);
                }}>Remove from the plate</button>
                <button className="obs-btn" onClick={() => { setBrown(brownZero(plateW / 2, plateH / 2, Math.min(plateW, plateH) / 2)); setOpticsNote("Coefficients reset to zero. The plate was not moved."); }}>Reset coefficients</button>
              </div>
            </section>
          ) : null}

          <section className="obs-module">
            <h2>Held out</h2>
            <div className="obs-checks">
              <label><input suppressHydrationWarning type="checkbox" checked={compareOn} onChange={(e) => setCompareOn(e.target.checked)} /> Compare</label>
              <label><input suppressHydrationWarning type="checkbox" checked={undistortB} onChange={(e) => setUndistortB(e.target.checked)} /> Undistort B</label>
            </div>
            <label className="obs-field">λ of model B<input suppressHydrationWarning type="number" value={lambdaB} step={0.01} onChange={(e) => setLambdaB(Number(e.target.value))} /></label>
            <div className="obs-row">
              {(["k1", "k2", "k3", "p1", "p2"] as const).map((key) => (
                <label className="obs-field" key={key}>|{key}| max
                  <input suppressHydrationWarning type="number" value={bounds[key]} step={0.001} disabled={locked} onChange={(e) => setBounds({ ...bounds, [key]: Number(e.target.value) })} />
                </label>
              ))}
            </div>
            <button className="obs-btn" data-on={locked} onClick={() => setLocked((v) => !v)}>{locked ? "Bounds locked" : "Lock bounds"}</button>
            {stage.compare ? (
              <div className="obs-stat">
                <span>{stage.compare.exploratory ? "Exploratory — bounds not locked" : stage.compare.outsideBounds ? "Outside the locked bounds. Not confirmatory." : "Inside the locked bounds"}</span>
                <strong>A {fmt(stage.compare.aKm)} km · {fmt(stage.compare.aPx)} px</strong>
                <strong>B {fmt(stage.compare.bKm)} km · {fmt(stage.compare.bPx)} px</strong>
                <p className="obs-fine">{stage.compare.note}</p>
              </div>
            ) : <p className="obs-fine">Withhold landmarks, then compare. Scores on points that entered the fit are not a test.</p>}
          </section>

          <section className="obs-module">
            <h2>Numbers</h2>
            <p className="obs-fine">Train {fmt(stage.trainFwdRmsDeg)}° forward, {fmt(stage.trainInvRmsPx)} px inverse. Round-trip on marks {fmt(stage.roundtripOnMarksPx)} px; off marks {fmt(stage.roundtripOffMarksPx)} px. Folds {stage.foldNeg}/{stage.foldSamples}, min det {fmt(stage.minDet)}.</p>
            <p className="obs-fine">Leave-one-out RMSE {fmt(stage.looRmseKm)} km. The reference run of these 17 points is about 419 km, dominated by the edge.</p>
            {stage.loo.slice().sort((a, b) => b.km - a.km).slice(0, 4).map((e) => <p key={e.id} className="obs-fine">{e.name}: {fmt(e.km)} km, {fmt(e.px)} px</p>)}
            {stage.withheld.map((e) => <p key={e.id} className="obs-fine">Withheld {e.name}: {fmt(e.km)} km, {fmt(e.px)} px</p>)}
            {stage.excess ? <p className="obs-fine">Angle sum {fmt(stage.excess.sum, 4)}°. Excess {fmt(stage.excess.excess, 4)}°. {stage.excess.note}</p> : <p className="obs-fine">Three excess vertices show the historical ellipsoid excess, labeled as not evidence.</p>}
            <button className="obs-btn" onClick={exportJson}>Export the experiment</button>
          </section>

          {view === "archive" ? (
            <section className="obs-module">
              <h2>Archive</h2>
              <div className="obs-archive-grid">
                {ARCHIVE.map((item) => <button key={item.id} className="obs-btn" data-on={item.id === archiveId} onClick={() => setArchiveId(item.id)}>{item.title}</button>)}
              </div>
            </section>
          ) : null}

          <section className="obs-module" data-focus={guardian === "mary" ? "true" : "false"}>
            <h2>Dossier</h2>
            <p className="obs-fine">Solver {SOLVER_SHA256.slice(0, 16)}… CSV {CSV_SHA256.slice(0, 16)}… {qual ? `Python LOO RMSE ${qual.loo_rmse_km.toFixed(1)} km. Condition ${qual.tps_condition.toExponential(2)}. Legacy PCA on a unit dome ${qual.pca_center.toFixed(5)} against −H/2 ${qual.pca_minus_H_over_2.toFixed(5)}. ${qual.judgements.filter((j) => j.pass).length}/${qual.judgements.length} judgements passed.` : "Qualification record is loading."}</p>
            <ul className="obs-fine">
              {(qual?.failures_and_limits ?? []).map((t) => <li key={t}>{t}</li>)}
            </ul>
            <p className="obs-fine">Gauss for K, Monge for the graph, Meusnier for why ink-bend is not yet normal curvature. Meyer et al. 2003 and Rusinkiewicz 2004 anchor discrete curvature; this plate uses analytic Monge derivatives and the historical local PCA, not those mesh operators on the Apollo scan.</p>
          </section>
        </aside>
      </div>
    </main>
  );
}
