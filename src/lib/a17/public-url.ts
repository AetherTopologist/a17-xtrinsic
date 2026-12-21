/** Prefix a public-file path with the build base. Root deploys stay `/…`. GitHub Pages is `/a17-xtrinsic/…`. */
export function publicUrl(path: string): string {
  if (!path || /^(https?:|data:|blob:)/.test(path)) return path;
  const base = (import.meta.env.BASE_URL || "/").replace(/\/$/, "");
  const clean = path.startsWith("/") ? path : `/${path}`;
  return `${base}${clean}`;
}
