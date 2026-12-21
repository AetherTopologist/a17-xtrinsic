import { createFileRoute } from "@tanstack/react-router";
import { Instrument } from "@/components/observatory/Instrument";

export const Route = createFileRoute("/observatory/apollo17")({
  component: Instrument,
});
