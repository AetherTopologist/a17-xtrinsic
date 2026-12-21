/** Fictional wardens. None of these lines is a historical quotation. */

export type GuardianId = "apollo" | "monge" | "columbia" | "sagan" | "mary";

export const QUARTET_RHYME = [
  "Mother Earth or Mother Hearth?",
  "Mary, Mary, quite contrary,",
  "How does your marble glow?",
  "With silver rays and sapphire haze,",
  "And a hearth we cannot show.",
  "Columbia sailed the ancient seas,",
  "Apollo sailed the sky.",
  "Both returned with maps in hand,",
  "Drawn through the observer's eye.",
  "Gauss shall measure, Monge shall turn,",
  "The light shall cross the foam.",
  "A thousand maps of worlds unknown,",
  "And every map leads home.",
  "Turn the arrow, not the stone,",
  "What has changed, and what is known?",
  "Neither red nor blue decree,",
  "What the measured world must be.",
];

export const GUARDIANS: {
  id: Exclude<GuardianId, "apollo">;
  quadrant: string;
  name: string;
  office: string;
  domain: string;
  stanza: string[];
}[] = [
  {
    id: "monge",
    quadrant: "Known known",
    name: "Monge",
    office: "Keeper of the Normal",
    domain: "Mathematical invariants, signed mean curvature, normal orientation",
    stanza: QUARTET_RHYME.slice(9, 13),
  },
  {
    id: "columbia",
    quadrant: "Known unknown",
    name: "Columbia",
    office: "the Cartographer",
    domain: "Geographic registration, optical calibration, missing depth",
    stanza: QUARTET_RHYME.slice(5, 9),
  },
  {
    id: "sagan",
    quadrant: "Unknown known",
    name: "Carl Sagan",
    office: "Keeper of the Marble",
    domain: "Inherited knowledge, model assumptions, planetary perspective",
    stanza: QUARTET_RHYME.slice(13, 17),
  },
  {
    id: "mary",
    quadrant: "Unknown unknown",
    name: "Mary of Guadalupe",
    office: "Mother Hearth",
    domain: "Unresolved questions, limits of observation",
    stanza: QUARTET_RHYME.slice(0, 5),
  },
];

export function guardianLine(id: GuardianId, looKm: number | null): string {
  if (id === "apollo") {
    return "Apollo 17 holds the center, the place where known and unknown trade. Turn the normal, not the stone. This marble is frame AS17-148-22727. It is not the Pale Blue Dot.";
  }
  if (id === "monge") {
    return "I keep the normal. Mean curvature and the principal curvatures change sign when you flip me. Gaussian curvature does not. Vanishing mean curvature is not flatness.";
  }
  if (id === "columbia") {
    return "I can put a shore on a pixel. I cannot put a range on it. The hyperwall plate was checked by eye on named coasts, and that is not a survey. The archival derivative is a different raster, and the preset is refused there until you declare a transform you have looked at. Zero lens coefficients are an ideal pinhole, not a measurement of the Zeiss.";
  }
  if (id === "sagan") {
    return "I am a warden in this room, not a recording, and I will not counterfeit a speech. The Pale Blue Dot is a different photograph: Voyager 1, 1990, looking back from the outer solar system. This marble is Apollo 17, 7 December 1972. A sphere of a radius you chose, and the WGS84 numbers at a guessed latitude, are models you inherited. The photograph did not measure them.";
  }
  const loo = looKm != null ? ` The reference leave-one-out on these seventeen points is about ${looKm.toFixed(0)} km, mostly at the edge.` : "";
  return `Mother Earth or Mother Hearth? The picture does not settle it. A spline residual is not a depth, and a single view does not identify one.${loo} What you cannot point to stays outside the fit.`;
}
