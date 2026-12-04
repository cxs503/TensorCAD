# ONRT displacement from bounded and independent IGES faces

Use the Tokyo 2015 fully appended ONRT hull, 154 m per model unit, 5.494 m design draft and 18.78 m beam. Keep the scale fixed. The source carries 80 bounded faces and 52 independent free faces. Six trims contain zero interior nodes on the original 1 sample/m grid. For a missed trim, split its polygons at consecutive vertex heights, intersect a horizontal line midway in each open band, and take midpoints of the even-odd interior intervals. An analytic planar rectangular ring tests all four predicted samples, including exclusion of its central hole.

The integrated half-breadth field and its closed triangle mesh use 1 m longitudinal and 0.25 m vertical spacing, with 120 waterline points. All five runs use all 132 bases and produce a closed edge-manifold mesh. Compare each volume separately against the two published interpretations: [NMRI 2015](https://www.t2015.nmri.go.jp/onrt_gc.html) gives 8507 tonnes, equivalent to about 8299.5 m³ at 1.025 t/m³; the [SIMMAN table](https://simman2020.kr/contents/Ship_data_summary.php) lists 8507 m³. The [source audit](../../fleet_refs_round7_onrt_iihr.md) records the unit conflict.

| Surface samples/m | Patches requiring interval sampling | Mesh m³ | Field m³ | NMRI volume error | SIMMAN volume error |
|---:|---:|---:|---:|---:|---:|
| 0.5 | 6 | 7032.215 | 7046.626 | -15.269% | -17.336% |
| 1 | 6 | 7751.199 | 7766.051 | -6.606% | -8.884% |
| 2 | 2 | 8602.363 | 8612.644 | +3.649% | +1.121% |
| 4 | 2 | 9257.292 | 9271.275 | +11.540% | +8.820% |
| 8 | 2 | 9355.539 | 9370.426 | +12.724% | +9.975% |

The resolution sweep is non-monotonic in absolute reference error. Passing the face-coverage and topology checks does not establish displacement convergence. Keep both published reference errors and the sampling density with any reported volume.

The [result](result.json) records the input SHA-256, all affected basis DE pointers, units and raw errors. Obtain the source ONRT IGES from the workshop or use the matching local geometry asset. The regression verifies the digest before reconstruction and checks all five rows.

```sh
PYTHONPATH=. python tools/baseline_fleet/verify_onrt_mixed_patches.py /path/to/onrt.igs --check
PYTHONPATH=. python -m pytest -q tests/test_fleet_trim_intake.py tests/test_mixed_iges_prism.py
```

## Reproducing the ONRT studies

Choose a question below to find the setup, reference and regression command. Lengths and half-breadths are reported in ship metres and displacement volumes in cubic metres.

| Question | Benchmark | Data | 中文教程 |
|---|---|---|---|
| Reconstruct displacement from the published hull and compare the two reference volumes | [Setup](README.md) | [JSON](result.json) | [教程](https://github.com/cxs503/TensorAcademy/blob/99b54fc6286dc8546f15f4d881b024e0274d5db4/docs/ONRT-MIXED-PATCHES.md) |
| Compare the declared side sheets to the complete envelope | [Setup](BARE-SHELL.md) | [JSON](bare-shell.json) | [教程](https://github.com/cxs503/TensorAcademy/blob/99b54fc6286dc8546f15f4d881b024e0274d5db4/docs/ONRT-BARE-SHELL.md) |
| Check waterline elevation against dimensions on the declared side sheets | [Setup](WATERLINE-DATUM.md) | [JSON](waterline.json) | [教程](https://github.com/cxs503/TensorAcademy/blob/99b54fc6286dc8546f15f4d881b024e0274d5db4/docs/ONRT-WATERLINE-DATUM.md) |
| Measure how much volume comes from longitudinal gap filling | [Setup](FILL-VOLUME.md) | [JSON](fill-volume.json) | [教程](https://github.com/cxs503/TensorAcademy/blob/99b54fc6286dc8546f15f4d881b024e0274d5db4/docs/ONRT-FILL-VOLUME.md) |
| Compare linear and cubic waterline interpolation | [Setup](HERMITE-WATERLINES.md) | [JSON](hermite-waterlines.json) | [教程](https://github.com/cxs503/TensorAcademy/blob/99b54fc6286dc8546f15f4d881b024e0274d5db4/docs/ONRT-HERMITE-WATERLINES.md) |
| Test the interpolants on held-out sampled nodes | [Setup](HELD-OUT-WATERLINES.md) | [JSON](held-out-waterlines.json) | [教程](https://github.com/cxs503/TensorAcademy/blob/99b54fc6286dc8546f15f4d881b024e0274d5db4/docs/ONRT-HELD-OUT-WATERLINES.md) |
| Locate regional differences between the complete and side-sheet envelopes | [Setup](REGIONAL-ENVELOPE.md) | [JSON](regional-envelope.json) | [教程](https://github.com/cxs503/TensorAcademy/blob/99b54fc6286dc8546f15f4d881b024e0274d5db4/docs/ONRT-REGIONAL-ENVELOPE.md) |
| Separate the contributions of bounded and independent sheets | [Setup](BOUNDED-SHEETS.md) | [JSON](bounded-sheets.json) | [教程](https://github.com/cxs503/TensorAcademy/blob/99b54fc6286dc8546f15f4d881b024e0274d5db4/docs/ONRT-BOUNDED-SHEETS.md) |
| Compare individual lattice nodes to intersections of the original CAD faces | [Setup](CAD-CROSSINGS.md) | [JSON](cad-crossings.json) | [教程](https://github.com/cxs503/TensorAcademy/blob/99b54fc6286dc8546f15f4d881b024e0274d5db4/docs/ONRT-CAD-CROSSINGS.md) |

[Querying triangulated surfaces at the prescribed heights](FACETED-BREADTH.md) repeats the 24-point comparison and checks eight additional positions against the original faces. [Numerical record](faceted-breadth.json)

[Integrating the faceted outer envelope](FACETED-VOLUME.md) compares two triangulations on two integration grids with both published displacement references. [Numerical record](faceted-volume.json)

[Free edges below the design waterline](SHELL-BOUNDARIES.md) checks an analytic open box and measures which sewn ONRT components have submerged boundaries. [Numerical record](shell-boundaries.json)

[Attributing half-breadth to individual sewn components](COMPONENT-BREADTHS.md) traces all 32 transverse queries back to individual surface intersections. [Numerical record](component-breadths.json)

[Closed cross-sections on two outboard components](CLOSED-SECTIONS.md) verifies local chord widths at three stations against the component geometry. [Numerical record](closed-sections.json)

[Free endpoints of the central section](CENTRAL-SECTION-GAPS.md) measures remaining gaps after checking three endpoint tolerances at the same three stations. [Numerical record](central-section-gaps.json)
