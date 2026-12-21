/** NASA plates for A17-R1. Hashes are of the hosted bytes, which were fetched unmodified. */

export type PlateKind = "virtual" | "nasa-svs-30613" | "nasa-archival" | "upload";

export type RegistrationStatus =
  | "loading"
  | "virtual-film"
  | "empty"
  | "checked-not-surveyed"
  | "unregistered"
  | "declared"
  | "hash-mismatch";

export const NASA_SVS = {
  kind: "nasa-svs-30613" as const,
  title: "NASA SVS 30613 hyperwall Blue Marble",
  fileName: "blue_marble_apollo_17_19721207.png",
  localUrl: "/observatory/nasa/blue_marble_apollo_17_19721207.png",
  remoteUrl: "https://svs.gsfc.nasa.gov/vis/a030000/a030600/a030613/blue_marble_apollo_17_19721207.png",
  resolvedUrl:
    "https://assets.science.nasa.gov/dynamicimage/assets/science/cds/svs/a030000/a030600/a030613/blue_marble_apollo_17_19721207.png",
  page: "https://svs.gsfc.nasa.gov/30613/",
  sha256: "366c491fe1731be3f5dd2f511e2cb96a7eb9f61a0c34d69c1f4721cbd6f980fd",
  width: 3600,
  height: 3600,
  orientation:
    "No EXIF orientation tag. The raster is stored with Antarctica at the bottom: the published north-up hyperwall framing, not the camera-original orientation.",
  crop: "None. The full file is the plate. Nothing is cropped, rotated, or rescaled on load.",
  credit: "Earth Science and Remote Sensing Unit, NASA Johnson Space Center. Hyperwall preparation, SVS ID 30613, released 2015-07-20. Frame AS17-148-22727, 1972-12-07.",
};

export const NASA_ARCHIVAL = {
  kind: "nasa-archival" as const,
  title: "NASA Images Library derivative ~orig.jpg",
  fileName: "as17-148-22727~orig.jpg",
  localUrl: "/observatory/nasa/as17-148-22727~orig.jpg",
  remoteUrl: "https://images-assets.nasa.gov/image/as17-148-22727/as17-148-22727~orig.jpg",
  page: "https://images.nasa.gov/details/as17-148-22727",
  sha256: "cb4c3d2da98ee72130ebfd2ea472fc84ede6726002c2a8c9cabd86e4deea9f0f",
  width: 4579,
  height: 4579,
  orientation: "EXIF orientation tag 1 (top-left, normal). This is not a claim about the camera-original roll.",
  crop: "None. The full file is the plate. It is not cropped to the hyperwall square.",
  credit:
    "NASA Images Library asset as17-148-22727, file marked ~orig.jpg, JSC. A published derivative of frame AS17-148-22727 (7 Dec 1972), not the film master and not SVS 30613.",
};

/** Visual check on the SVS 3600 file only. Not a surveyed registration, and not transferable. */
export const SVS_REGISTRATION_NOTE =
  "Named shores were inspected on this 3600×3600 raster: Cape Guardafui sits on the Horn tip; the Nile-delta neighborhood, the Maghreb coast, the Mozambique coast, and the Indian west coast fall on the corresponding geography. That is a visual check of SVS 30613, not a surveyed photogrammetric solution. The 17-point preset stays out of the fit until you place it. The check does not transfer to another crop, rotation, or scan.";

export const ARCHIVAL_REGISTRATION_NOTE =
  "This raster is 4579×4579. The historical preset is registered, in the recovery notes, to a 3600×3600 plate. Dimensions do not match, and alignment was not verified here. The preset is refused until you declare a transform you have checked yourself. Nothing is scaled silently.";

export async function sha256Hex(buf: ArrayBuffer): Promise<string> {
  const dig = await crypto.subtle.digest("SHA-256", buf);
  return [...new Uint8Array(dig)].map((b) => b.toString(16).padStart(2, "0")).join("");
}
