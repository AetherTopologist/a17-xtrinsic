import type { SurfaceId } from "./field";

export const RHYME = [
  "Monge, Monge, quite contrary,",
  "How does your marble bend?",
  "With silver rays and curved displays,",
  "And normals that never end.",
  "Red within and blue without,",
  "Turn the normal, turn about.",
  "Gauss will keep his numbers true,",
  "Monge will change your point of view.",
];

export function keeperLine(args: {
  view: "plate" | "bench" | "archive";
  surface: SurfaceId;
  quantity: string;
  normal: 1 | -1;
  bench: string;
  looRmseKm: number | null;
  withheld: number;
}): string {
  if (args.view === "archive") {
    return "These are the pictures we already made. They are not the experiment. The scan they were painted on is not in the package.";
  }
  if (args.normal === -1 && args.quantity !== "K" && args.quantity !== "kappa_parallel" && args.quantity !== "kappa_meridian") {
    return "I have turned about. Mean curvature and both principal curvatures change sign. Gaussian curvature keeps its number. The bend of a line drawn on the film does not consult me.";
  }
  if (args.view === "bench" && args.bench === "saddle") {
    return "Mean curvature is zero all along this saddle, and the surface is not flat. Vanishing H is not a plane. Gaussian curvature is negative, and the two principal curvatures are opposite.";
  }
  if (args.view === "bench" && args.quantity === "legacy_pca") {
    return "On this dome the old estimator is negative, near minus half the mean curvature. The historical legend called that red side concave. For a dome facing you, that label is reversed. The new reading keeps the positive sign.";
  }
  if (args.view === "bench") {
    return "Nothing here was fitted to a photograph. Change the radius, flip me, or swap the surface. The relations among H, K, and the principal curvatures will hold whichever one you prefer to look at.";
  }
  if (args.surface === "plane") {
    return "You are looking at ink on a film. That bending is per pixel. Mean and Gaussian curvature of this surface are zero because the surface you selected is a plane. A bent drawing of a straight meridian is still a straight line in the world.";
  }
  if (args.quantity === "legacy_pca") {
    return "This height is the size of a spline's disagreement with a flat map. It is not a depth. The old sign is backwards for a dome that faces the camera. I will not call it the Earth.";
  }
  if (args.surface === "residual") {
    return "Same residual height, now with Monge's derivatives and a declared normal. Still not a measured depth. If mean curvature vanishes, ask Gaussian curvature before you call the place flat.";
  }
  if (args.surface === "sphere") {
    return "You chose the radius. A sphere facing you has H = 1/R and K = 1/R². Change R and both move. The photograph did not tell me R.";
  }
  if (args.surface === "ellipsoid") {
    return "These numbers belong to WGS84 at the latitude the spline guessed. Oblate Earth geometry was established without this picture. Painting it back onto the film is a model, not a detection.";
  }
  if (args.looRmseKm != null && args.looRmseKm > 100) {
    return "Leave one landmark out and some shores wander by hundreds of kilometres. That is this fit failing at the edge. It is not the planet bending differently today.";
  }
  if (args.withheld > 0) {
    return "The landmarks you withheld never entered the fit. Their miss, in pixels and in kilometres, is the only comparison these models have earned.";
  }
  return "Register what you can point to. I will keep the normal honest, and I will not promote a residual into a depth.";
}
