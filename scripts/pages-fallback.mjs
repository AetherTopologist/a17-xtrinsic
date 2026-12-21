import { cpSync, mkdirSync } from "node:fs";

const html = "dist-pages/publish/index.html";
cpSync(html, "dist-pages/index.html");
cpSync(html, "dist-pages/404.html");
mkdirSync("dist-pages/observatory/apollo17", { recursive: true });
cpSync(html, "dist-pages/observatory/apollo17/index.html");
