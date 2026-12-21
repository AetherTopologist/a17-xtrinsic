# A17-R0/R1 handoff for MrYLabs
Inspect existing repo architecture and create review branch; do not merge or deploy. Preserve historical scripts and assets byte-for-byte. Proposed route /observatory/apollo17, browser worker with Python reference implementation. First reproduce legacy outputs, then implement independent scientific modes.

## UI
Image/map paired landmark picker, original 17-point preset, empty preset, CSV import/export, point toggles, LOO pixel and geographic errors, TPS regularization, hull mask, red-white-blue gradient, symmetric limits and explicit clipping fraction. Show raw and corrected film coordinates. Record source image hash, dimensions, orientation, crop and transforms; refuse incompatible point preset. Use actual pixel coordinates consistently. Report forward/inverse round-trip error and Jacobian foldovers.

## Geometry and optics
Separate signed planar graticule bending (1/px), legacy synthetic residual-height curvature proxy (not physical depth), and signed mean H / Gaussian K on explicitly specified 3D surfaces. Use camera-facing normal and convex-positive convention; flip normal must negate H and preserve K. H=0 alone does not imply flatness. Report principal curvatures and units. The legacy PCA estimator uses mean(projs/dist_sq), which is approximately -H/2 on an isotropically sampled smooth patch under the proposed convex-positive convention; its legacy sign label is reversed for +z-facing dome/bowl. Preserve historical output but correct in new mode. Do not treat WGS84 normal separation or spherical excess as independent evidence. Single-view arbitrary depth is not identifiable; show assumptions and model-conditioned results, not measured Earth curvature. Earth oblate geometry is independently established.

Camera metadata: documented nominal 80 mm lens; distinguish 70 mm film stock width from exposed frame size. No measured lens coefficients supplied. Default ideal pinhole is a model, not calibrated correction. Experimental radial/tangential parameters, numerical inverse with roundtrip tests, no conflation of focus field curvature and geometric distortion. Keep controls and image transforms synchronized. Compare candidate models with preregistered comparable parameter bounds and held-out points; report degeneracy and uncertainty.

## Qualification
Plane, convex/concave sphere, cylinder, saddle, distorted planar target; normal reversal, mesh refinement, noise and control-point perturbation, lens inversion, crop/rotation transforms, Python/browser parity. Do not infer physical curvature from TPS alone. Keep smoothing inside valid mask and use finite positive color limits. Report actual failures and limitations. Require review before promotion.

## References
Rusinkiewicz 2004: https://pixl.cs.princeton.edu/gfx/pubs/Rusinkiewicz_2004_ECA/index.php
Meyer et al. 2003: https://authors.library.caltech.edu/records/z23e7-31x10
NASA and Wikimedia sources in README.

## NPC
Fictional Monge-inspired Keeper of the Normal. Teach intrinsic vs extrinsic vs projected geometry. Flip Normal demonstration; no invented historical quotations or endorsement.
Monge, Monge, quite contrary,
How does your marble bend?
With silver rays and curved displays,
And normals that never end.
Red within and blue without,
Turn the normal, turn about.
Gauss will keep his numbers true,
Monge will change your point of view.
