# X-trinsic Curvature | Apollo 17
Historical recovery and Grok implementation handoff. No repository changes or deployment performed.

## Contents
- legacy/: three original Python scripts and manuscript, unmodified.
- data/control_points.csv: 17 original landmarks, registered to the historical 3600 x 3600 image.
- reference/: six historical output PNGs (visual references, not validated physical curvature).
- GROK_HANDOFF.md: implementation and qualification scope.

## Run historical tools
From legacy/: `python -m pip install -r ../requirements.txt`, then `streamlit run st_control_points_picker.py` or `python warp_graticule_overlay.py --image PATH --csv ../data/control_points.csv --heatmap`.
Python syntax was checked; full runtime and numerical reproduction were not tested. Dependencies are unpinned historical compatibility candidates.

## Image provenance
NASA frame AS17-148-22727, 1972-12-07. High-resolution input intentionally omitted; user supplies it. Original points must not be used on a different crop, rotation, scan or scale without verified registration.
- https://science.nasa.gov/svs/apollo-17-30th-anniversary-blue-marble-drift-in/
- https://en.wikipedia.org/wiki/The_Blue_Marble
- https://commons.wikimedia.org/wiki/File:The_Blue_Marble,_AS17-148-22727.png
