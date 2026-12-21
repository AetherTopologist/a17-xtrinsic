import { createRoot } from "react-dom/client";
import { Instrument } from "@/components/observatory/Instrument";
import "@/styles.css";

const root = document.getElementById("root");
if (!root) throw new Error("Missing publication root");
createRoot(root).render(<Instrument />);
