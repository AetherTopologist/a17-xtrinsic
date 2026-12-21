import { useEffect, useRef } from "react";
import { GUARDIANS, type GuardianId } from "@/lib/a17/quartet";

const POSTS: { id: GuardianId; x: number; y: number }[] = [
  { id: "monge", x: 0.2, y: 0.3 },
  { id: "columbia", x: 0.8, y: 0.3 },
  { id: "sagan", x: 0.2, y: 0.74 },
  { id: "mary", x: 0.8, y: 0.74 },
];

export function Cenotaph({
  image,
  active,
  onSelect,
}: {
  image: HTMLImageElement | null;
  active: GuardianId;
  onSelect: (id: GuardianId) => void;
}) {
  const canvasRef = useRef<HTMLCanvasElement | null>(null);
  const hits = useRef<{ id: GuardianId; x: number; y: number; r: number }[]>([]);

  useEffect(() => {
    const canvas = canvasRef.current;
    if (!canvas) return;
    const reduce = window.matchMedia("(prefers-reduced-motion: reduce)").matches;
    let frame = 0;
    let stop = false;
    const draw = (t: number) => {
      if (stop) return;
      const rect = canvas.getBoundingClientRect();
      const dpr = Math.min(2, window.devicePixelRatio || 1);
      const w = Math.max(280, rect.width);
      const h = Math.max(220, rect.height);
      canvas.width = Math.round(w * dpr);
      canvas.height = Math.round(h * dpr);
      const ctx = canvas.getContext("2d");
      if (!ctx) return;
      ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
      const css = getComputedStyle(canvas);
      const bg = css.getPropertyValue("--color-bg").trim() || "#0c1014";
      const brass = css.getPropertyValue("--color-brass").trim() || "#c4a46a";
      const fg = css.getPropertyValue("--color-fg").trim() || "#e6e1d6";
      const muted = css.getPropertyValue("--color-muted").trim() || "#8e98a3";
      const line = css.getPropertyValue("--color-line").trim() || "#2c3844";
      const stone = css.getPropertyValue("--color-surface").trim() || "#151b21";
      ctx.fillStyle = bg;
      ctx.fillRect(0, 0, w, h);
      const cx = w * 0.5;
      const cy = h * 0.46;
      const floorY = h * 0.84;
      ctx.beginPath();
      ctx.ellipse(cx, floorY, Math.min(w * 0.28, 160), 14, 0, 0, Math.PI * 2);
      ctx.strokeStyle = line;
      ctx.stroke();
      const inset = w < 640 ? 0.27 : 0.2;
      const next: { id: GuardianId; x: number; y: number; r: number }[] = [];
      for (const post of POSTS) {
        const x = (post.x < 0.5 ? inset : 1 - inset) * w;
        const y = post.y * h;
        const on = active === post.id;
        const sh = Math.min(108, h * 0.34);
        const sw = sh * 0.48;
        ctx.beginPath();
        ctx.moveTo(x - sw / 2, y + sh * 0.42);
        ctx.lineTo(x - sw * 0.28, y - sh * 0.48);
        ctx.lineTo(x + sw * 0.28, y - sh * 0.48);
        ctx.lineTo(x + sw / 2, y + sh * 0.42);
        ctx.closePath();
        ctx.fillStyle = stone;
        ctx.fill();
        ctx.strokeStyle = on ? brass : line;
        ctx.lineWidth = on ? 2 : 1;
        ctx.stroke();
        ctx.beginPath();
        ctx.arc(x, y - sh * 0.22, 3.5, 0, Math.PI * 2);
        ctx.fillStyle = brass;
        ctx.fill();
        const g = GUARDIANS.find((item) => item.id === post.id);
        const short = g?.id === "mary" ? "Mary" : g?.id === "sagan" ? "Sagan" : (g?.name ?? "");
        ctx.fillStyle = on ? fg : muted;
        ctx.font = "600 11px 'IBM Plex Sans', sans-serif";
        ctx.textAlign = "center";
        ctx.fillText(short, x, y + sh * 0.42 + 16);
        ctx.font = "10px 'IBM Plex Sans', sans-serif";
        ctx.fillText(g?.quadrant ?? "", x, y + sh * 0.42 + 30);
        next.push({ id: post.id, x, y, r: Math.max(sw, 36) });
      }
      const spin = reduce ? -0.4 : t * 0.00035;
      ctx.save();
      ctx.translate(cx, cy);
      ctx.rotate(spin);
      ctx.beginPath();
      ctx.arc(0, 0, Math.min(w, h) * 0.3, 0.2, 1.4);
      ctx.strokeStyle = brass;
      ctx.lineWidth = 1;
      ctx.stroke();
      ctx.restore();
      const radius = Math.min(w * 0.16, h * 0.2);
      ctx.save();
      ctx.beginPath();
      ctx.arc(cx, cy, radius, 0, Math.PI * 2);
      ctx.clip();
      if (image) ctx.drawImage(image, cx - radius, cy - radius, radius * 2, radius * 2);
      else {
        ctx.fillStyle = stone;
        ctx.fillRect(cx - radius, cy - radius, radius * 2, radius * 2);
      }
      ctx.restore();
      ctx.beginPath();
      ctx.arc(cx, cy, radius, 0, Math.PI * 2);
      ctx.strokeStyle = active === "apollo" ? brass : line;
      ctx.lineWidth = active === "apollo" ? 2 : 1;
      ctx.stroke();
      ctx.fillStyle = fg;
      ctx.font = "600 12px Fraunces, serif";
      ctx.textAlign = "center";
      ctx.fillText("AS17-148-22727", cx, Math.min(h - 10, cy + radius + 22));
      next.push({ id: "apollo", x: cx, y: cy, r: radius });
      hits.current = next;
      if (!reduce) frame = requestAnimationFrame(draw);
    };
    frame = requestAnimationFrame(draw);
    const obs = new ResizeObserver(() => {
      cancelAnimationFrame(frame);
      frame = requestAnimationFrame(draw);
    });
    obs.observe(canvas);
    return () => {
      stop = true;
      cancelAnimationFrame(frame);
      obs.disconnect();
    };
  }, [image, active]);

  function pick(ev: React.PointerEvent<HTMLCanvasElement>) {
    const canvas = canvasRef.current;
    if (!canvas) return;
    const rect = canvas.getBoundingClientRect();
    const x = ev.clientX - rect.left;
    const y = ev.clientY - rect.top;
    const hit = hits.current.find((item) => Math.hypot(item.x - x, item.y - y) < item.r);
    if (hit) onSelect(hit.id);
  }

  return (
    <section className="cenotaph" aria-label="Cenotaph quartet">
      <p className="obs-kicker">X-trinsic · The Cartographer's Frontier</p>
      <p className="cenotaph-lead">Four guardians. One marble. The fifth perspective is yours.</p>
      <canvas ref={canvasRef} onPointerDown={pick} role="img" aria-label="Four stone guardians around the Apollo 17 Blue Marble" />
      <div className="obs-row">
        <button className="obs-btn" data-on={active === "apollo"} onClick={() => onSelect("apollo")}>The marble</button>
        {GUARDIANS.map((g) => (
          <button key={g.id} className="obs-btn" data-on={active === g.id} onClick={() => onSelect(g.id)}>
            {g.name}
          </button>
        ))}
      </div>
    </section>
  );
}
