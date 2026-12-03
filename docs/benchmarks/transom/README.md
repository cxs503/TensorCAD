# Reproducing box volume from an IGES transom

The single type-128 IGES surface defines a vertical starboard panel from x=0 to 4000 mm, at y=1000 mm, extending from the keel to z=1000 mm. The hull builder mirrors this side and closes the immersed solid at the 1 m design draft. Length × breadth × draft gives an independent volume of 8 m³. The input file includes a standard pointer to its owning directory entry in columns 66–72 of each P record.

With the earlier parser, a directory pointer entered the numeric coordinate at a parameter record break, producing a nonfinite control point. After reading the four correct control points, the former equal-distance ring sampler still cut across corners when its spacing did not divide the lengths of the rectangular sides. The new sampler places points on both ends of each finite-width transom, then distributes the remaining points by arc length along each portion. Both samplers use the same IGES bytes, requested spacings dx=dz=0.3 m, and 15 patch samples per metre.

| Points per waterline | Prior mesh volume (m³) | Corrected mesh volume (m³) |
|---:|---:|---:|
| 5 | 6.240000 | 8.000000 |
| 7 | 7.102041 | 8.000000 |
| 11 | 7.636364 | 8.000000 |
| 17 | 7.847751 | 8.000000 |
| 31 | 7.954214 | 8.000000 |
| 119 | 7.996893 | 8.000000 |
| 120 | 8.000000 | 8.000000 |

All seven meshes were watertight. The maximum absolute volume error was 5.33 × 10⁻¹⁵ m³. A separate reader integrated the signed tetrahedral volumes of the exported binary STL triangles and recovered 8 m³ within 4.45 × 10⁻¹⁵ m³. The box verifies sampling of sharp transom corners under IGES import and STL export. The published JBC displacement needs its original hull surfaces and draft-specific reconstruction. [Analytic IGES panel](prism.igs) · [Uniform arc-length measurements after pointer decoding](uniform.json) · [Corner-preserving results and SHA-256](corners.json)

Run from the repository root with Python:

```sh
PYTHONPATH=. python tools/baseline_fleet/verify_transom_sampling.py | diff docs/benchmarks/transom/corners.json -
PYTHONPATH=. python -m pytest -q tests/test_iges_surface_census.py
```
