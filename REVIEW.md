# A17-R1 review

Branch: `review/a17-r0-r1`. Not merged. Not a promotion of the historical claim.

## Provenance

The recovery package was copied byte-for-byte to `legacy/apollo17-xtrinsic/` and checked against `SHA256SUMS`. The historical TPS numbers in `src/lib/a17/golden.json` were produced by importing the unmodified `legacy/warp_graticule_overlay.py`, not by retyping it.

This workspace had no prior MrYLabs checkout. The instrument is a TanStack Start route, `/` and `/observatory/apollo17`, in the app-builder shell. Auth and database are off. Experimental state stays in the page until the visitor exports it.

Documented camera facts, not fitted: Hasselblad 500EL, Zeiss Planar 80 mm f/2.8, 1/250 s, 70 mm Ektachrome SO-368, frame AS17-148-22727, 1972-12-07 10:39 UTC. Stock width is 70 mm. Exposed frame size is not in the package. No Brown–Conrady coefficient was measured. The default is an ideal pinhole.

## What the historical code actually does

The manuscript describes a metric tensor and a Riemann component. The shipped solver does not compute them. Its heatmap is a PCA of a synthetic residual height: the distance, in pixels, between the inverse thin-plate map and a global affine map, mean-centered, with the normal forced toward +z, then `mean(projection / distance²)`.

On an isotropic smooth patch that estimator is about −H/2 under the camera-facing, convex-positive convention. A dome facing the camera is therefore negative, and the historical legend (negative = concave) is reversed for that case. The new instrument keeps the historical number available and computes H, K, κ1, and κ2 separately.

The quiver block in the shipped solver assigns `U` and never draws. The quiver PNGs are earlier artifacts.

Frame sizes in the package disagree: README 3600×3600, manuscript and quiver rasters 3000×3000, graticule and heatmap captures 2560×1440, baked composites 2048×2048. The preset is refused on a plate that does not match the frame the visitor has declared. Nothing is scaled silently.

## Architecture

- `legacy/apollo17-xtrinsic/` — frozen recovery.
- `python/a17_reference.py` — imports that solver, writes the golden vectors and `public/observatory/qualification.json`.
- `src/lib/a17/kernel.ts` — browser twin: TPS, affine stabilizer, Monge graph, legacy PCA, Brown–Conrady with a numerical inverse, planar Menger curvature, WGS84 model curvatures.
- `src/lib/a17/field.ts` — plate fields, graticule, hull, withheld and leave-one-out scores.
- `src/components/observatory/Instrument.tsx` — the visitor's instrument.
- Python remains the reference. The browser is qualified against it; it does not call Python at runtime. Vercel will not have that stack.

Convention, fixed: camera-facing normal, convex-positive. A dome toward the camera has H = +1/R and K = 1/R². Flipping the normal negates H, κ1, and κ2, and leaves K unchanged. H = 0 does not mean flat.

## Qualification

`node --experimental-strip-types --test src/lib/a17/kernel.test.ts` — 8/8 against the Python golden file.

Python judgements, all passing:

- Unmodified solver imported (SHA-256 `10287bea…`).
- Round-trip on landmarks is sub-pixel. Off-landmark sample queries reach tens of pixels, because the forward and inverse plates are separate fits.
- Dome, bowl, cylinder, saddle, and a tilted dome match the analytic signs, including a normal flip.
- Saddle: H = 0, K < 0, κ1 = −κ2 ≠ 0.
- Legacy PCA at the center of a coarse dome: −0.049983 against −H/2 = −0.050000.
- Finite-difference apex of a quadratic dome recovers H = 0.1 exactly at this stencil.
- Experimental distortion inverse round-trip under 1e-6 px. Zero coefficients are the identity.
- Declared crop / rotation / scale / translation inverts.

Historical 17-point leave-one-out RMSE is 418.8 km at λ = 0.01. The median is much smaller; Inhambane, the Constantine point, and a few other edges dominate. The TPS matrix condition is about 2.7×10^16. Interpolation residuals on the landmarks are still tiny (about 1e-7 deg and 4e-4 px). The browser matches those evaluations to 1e-6 deg and 1e-4 px.

## Limitations, stated rather than patched over

- Single-view depth is not identifiable. Residual height is not a range.
- WGS84 curvature and the historical spherical excess are properties of the ellipsoid. They are not evidence from the photograph. Earth oblateness was established independently.
- Interactive fields use a declared grid, not the historical 1800×1200 batch. Smoothing is cut back to the mask; the historical normalized Gaussian can bleed.
- The instrument does not implement the Meyer et al. 2003 mixed-area operator or the Rusinkiewicz 2004 face tensor on a mesh of the scan. Those papers are the discrete anchors. The checked quantities are analytic Monge derivatives and the historical PCA.
- The heavy field runs on the main thread at a capped resolution. A worker is the right next change before raising that cap. It is not required for the qualified kernel.
- Pixel-identical matplotlib PNGs are not claimed. The original scan is not in the package.
- The share-card check may call the canvas a game. It is not one. `og:type` is omitted on purpose.

## Proposed commit sequence

Do not squash these into a promotion commit.

1. `archive: preserve the Apollo 17 X-trinsic recovery byte-for-byte`
2. `ref: Python qualification of the unmodified TPS solver`
3. `kernel: browser twin qualified against the Python golden vectors`
4. `observatory: A17-R1 instrument, review only`

Merge only after a reader has checked the qualification JSON, refused an unmatched plate on purpose, and flipped the normal on the saddle and the dome.
