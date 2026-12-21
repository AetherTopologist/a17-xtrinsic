import { describe, it } from "node:test";
import assert from "node:assert/strict";
import { createHash } from "node:crypto";
import { readFileSync } from "node:fs";
import { fileURLToPath } from "node:url";
import { NASA_ARCHIVAL, NASA_SVS } from "./plates.ts";

function sha(rel: string) {
  const path = fileURLToPath(new URL(rel, import.meta.url));
  return createHash("sha256").update(readFileSync(path)).digest("hex");
}

describe("NASA plates are the fetched bytes", () => {
  it("SVS 30613 hyperwall PNG matches the recorded hash and is the hosted file", () => {
    const got = sha("../../../public/observatory/nasa/blue_marble_apollo_17_19721207.png");
    assert.equal(got, NASA_SVS.sha256);
    assert.equal(NASA_SVS.width, 3600);
    assert.equal(NASA_SVS.height, 3600);
  });

  it("Images Library derivative matches the recorded hash and is not the 3600 plate", () => {
    const got = sha("../../../public/observatory/nasa/as17-148-22727~orig.jpg");
    assert.equal(got, NASA_ARCHIVAL.sha256);
    assert.notEqual(NASA_ARCHIVAL.width, NASA_SVS.width);
    assert.equal(NASA_ARCHIVAL.width, 4579);
  });
});
