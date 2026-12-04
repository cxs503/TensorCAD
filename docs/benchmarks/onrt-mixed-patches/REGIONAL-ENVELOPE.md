# Where the complete-minus-side-sheet ONRT envelope gains volume

Use the same Tokyo IGES, fixed 5.494 m draft, physical coordinates, two surface selections and two lattices as the [bare side sheet study](BARE-SHELL.md). At every station and elevation take the signed full-minus-side-sheet half-breadth, double it and apply the tensor trapezoidal quadrature weight. Attribute each nodal contribution to one of four longitudinal quarters and one of two height bands. At internal dividers a node belongs to the higher bin; boundary nodes retain their half weights. These are partitions of nodal quadrature contributions. Independently group the same contributions by direct positive half-breadth observations on both, one or neither of the two source selections. The remainder is the mesh-volume difference minus the directly integrated field difference. All contributions are in cubic metres. Missing direct support can describe either a filled or an exterior zero node.

An analytic pair of 4 × 2 m rectangular domains with constant half-breadths 1 and 0.5 m differs by 8 m³. Withhold the middle station on the thinner body. Exactly 2 m³ of the difference is attributed to full-only support and 6 m³ to jointly measured stations. Both partitions also close for the real hull. The source selections are sampled independently; this volume difference includes the effect of the envelope operation and cannot measure appended solid volumes individually.

| Samples/m | Max Δx (m) | Four x-quarters, in increasing coordinate order (m³) | Both direct | Full direct only | Shell direct only | Neither direct | Mesh minus field difference |
|---:|---:|---|---:|---:|---:|---:|---:|
| 2 | 1.0 | +39.64 / +69.98 / +97.93 / +451.94 | +140.06 | +356.81 | +0.00 | +162.62 | -3.30 |
| 2 | 0.5 | +37.47 / +69.12 / +83.50 / +386.21 | +55.48 | +258.32 | +0.00 | +262.51 | -3.70 |
| 8 | 1.0 | +46.10 / +66.03 / +92.23 / +537.64 | +173.63 | +440.38 | +0.00 | +127.99 | -8.99 |
| 8 | 0.5 | +41.83 / +60.20 / +84.21 / +480.92 | +145.90 | +371.00 | +0.00 | +150.25 | +0.28 |

[Raw signed bins and displacement errors against NMRI and SIMMAN](regional-envelope.json) · [Tokyo geometry source](https://www.t2015.nmri.go.jp/onrt_gc.html)

```sh
PYTHONPATH=. python -m pytest -q tests/test_fleet_iges_field_integration.py
PYTHONPATH=. python tools/baseline_fleet/verify_onrt_bare_shell.py /path/to/onrt.igs --regions --check
```
