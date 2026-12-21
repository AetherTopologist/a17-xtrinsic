import { fileURLToPath, URL } from "node:url";
import { defineConfig } from "vite";
import react from "@vitejs/plugin-react";
import tailwindcss from "@tailwindcss/vite";

/** Static client for GitHub Pages. The TanStack server build stays on `npm run build`. */
export default defineConfig({
  base: "/a17-xtrinsic/",
  plugins: [react(), tailwindcss()],
  publicDir: "public",
  resolve: {
    alias: { "@": fileURLToPath(new URL("./src", import.meta.url)) },
  },
  build: {
    outDir: "dist-pages",
    emptyOutDir: true,
    rollupOptions: {
      input: fileURLToPath(new URL("./publish/index.html", import.meta.url)),
    },
  },
});
