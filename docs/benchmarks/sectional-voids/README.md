# Submerged area and lateral occupancy of disconnected and hollow prisms

Use a 4 m extrusion in x. The twin hull has two unit-wide rectangular sections at y∈[−2,−1] and [1,2] m, both between z=0 and 2 m. The second prism has an outer rectangle y∈[−2,2], z∈[0,2] m and a through aperture y∈[−0.25,1.25], z∈[0.5,1.5] m. Connect the two rings at both ends to build a closed tube. Slice the triangulated solids at three longitudinal stations and six waterline elevations. The analytical reference is a sum of immersed rectangles and their first moments. No hull geometry or material parameters are fitted.

For 0<d≤2 m the twin hull has area 2d and vertical centroid d/2. For the tube let h=min(1,max(0,d−0.5)); subtract the immersed aperture of area 1.5h at y=0.5, z=0.5+h/2 from the outer rectangle of area 4d at y=0, z=d/2. At d=1 m a solid envelope gives 4.00 m². Adding the void would give 4.75 m²; the occupied area is 3.25 m². The measured lateral intervals at that elevation are [−2,−0.25] and [1.25,2] m. On a horizontal edge, the interval convention samples just above the waterline. A waterline at the top may therefore have no lateral intervals while its immersed area includes the full section.

Use `tensorcad.section_properties(mesh, station, waterline_z)` for area and first moments and `tensorcad.section_waterline_intervals(mesh, station, waterline_z)` for occupied lateral intervals. Nested nonintersecting contours alternate material and void, independent of trace direction. An open or branching section cannot supply occupied intervals. The polygon call `tensorcad.section_properties(section, level)` continues to use the polygon hydrostatics routine.

| Section | Waterline (m) | Immersed area (m²) | Single envelope (m²) | Centroid y/z (m) |
|---|---:|---:|---:|---|
| twin | 0.50 | 1.00000 | 2.00000 | +0.00000 / 0.25000 |
| twin | 1.00 | 2.00000 | 4.00000 | +0.00000 / 0.50000 |
| twin | 1.50 | 3.00000 | 6.00000 | +0.00000 / 0.75000 |
| twin | 2.00 | 4.00000 | 8.00000 | +0.00000 / 1.00000 |
| hollow | 0.50 | 2.00000 | 2.00000 | +0.00000 / 0.25000 |
| hollow | 1.00 | 3.25000 | 4.00000 | -0.11538 / 0.44231 |
| hollow | 1.50 | 4.50000 | 6.00000 | -0.16667 / 0.66667 |
| hollow | 2.00 | 6.50000 | 8.00000 | -0.11538 / 1.00000 |

The [raw regression](result.json) contains 36 rows. On these symmetric-envelope controls the outermost half-breadth bridges empty space. Applying the interval method to real ONRT sections requires measured closed contours there. [ONRT envelope grouping](../onrt-mixed-patches/BOUNDED-SHEETS.md)

```sh
PYTHONPATH=. python -m pytest -q tests/test_bonjean.py tests/test_section_gz.py tests/test_section_gz_independent.py tests/test_cb_sections.py tests/test_mixed_iges_prism.py
PYTHONPATH=. python tools/baseline_fleet/verify_nested_wet_sections.py --check
```
