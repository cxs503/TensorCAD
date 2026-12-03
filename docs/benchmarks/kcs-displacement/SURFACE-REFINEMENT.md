# Comparing lofted and original KCS plating at fixed draft

Use the same frozen KCS hull, full-scale metres and 10.8 m draft on both routes. Reconstruct the first from a point cloud on a 0.5 × 0.1 m field with 240 points per waterline. Integrate the resulting binary STL plating excluding the waterplane. For the second, triangulate all 55 original untrimmed sheets and clip at the waterline, then use the existing hidden- and coincident-sheet filter with the documented half-model factor. The original file is an open sheet. The sensitivity of that filter is part of this comparison.

| Route | Resolution | Wetted area (m²) | Error vs Tokyo 2015, 9,424 m² | Error vs SIMMAN 2008, 9,530 m² |
|---|---:|---:|---:|---:|
| waterline loft (points/m) | 6 | 12,142.744 | +28.849% | +27.416% |
| waterline loft (points/m) | 10 | 9,617.242 | +2.051% | +0.915% |
| waterline loft (points/m) | 12 | 9,616.554 | +2.043% | +0.908% |
| waterline loft (points/m) | 16 | 9,606.953 | +1.941% | +0.807% |
| waterline loft (points/m) | 24 | 9,604.057 | +1.911% | +0.777% |
| source sheets (points/axis) | 9 | 9,526.249 | +1.085% | -0.039% |
| source sheets (points/axis) | 17 | 9,494.501 | +0.748% | -0.372% |
| source sheets (points/axis) | 25 | 9,455.007 | +0.329% | -0.787% |
| source sheets (points/axis) | 33 | 9,351.634 | -0.768% | -1.872% |

The source-sheet diagnostics include raw and discarded area. The two geometric routes share the IGES input. Their agreement and each discrepancy from a published value are distinct measurements. The independent tables differ by 106 m². Surface-area qualification alone provides no resistance measurement.

```bash
git checkout 4c408c6e8d467bc9c4c0e9944773c56628e7f115
PYTHONPATH=. python tools/baseline_fleet/verify_kcs_surface_routes.py --check-against docs/benchmarks/kcs-displacement/surface-refinement.json
```

[Original measurements](https://github.com/cxs503/TensorCAD/blob/4c408c6e8d467bc9c4c0e9944773c56628e7f115/docs/benchmarks/kcs-displacement/surface-refinement.json) · [Workshop tables](https://github.com/cxs503/TensorPapers/blob/957b0ca1f584014a4c2954a2a74af8376a72dde9/papers/wetted-surface-geometry/evidence_pack.md)

## Footprint containment on slender facets

A 100 m × 0.01 m vertical rectangle split along its diagonal has an exact area of 1 m². Expanding each candidate triangle laterally by the model plane tolerance incorrectly discarded half of the rectangle. With a coordinate-roundoff bound for edge containment and a separate normal distance tolerance, the kept area is 1 m² for one or two coincident panels. The duplicate contributes 1 m² to the discarded area. The regression also covers heights of 1, 0.1 and 0.001 m.

Repeat the direct KCS route on the same four meshes at the 10.8 m draft. The raw skin sum is conserved to rounding.

| Points/axis | Previously discarded (m²) | Discarded (m²) | Wetted (m²) | Error vs Tokyo | Error vs SIMMAN |
|---|---:|---:|---:|---:|---:|
| 9 | 12.052 | 1.722 | 9,536.579 | +1.195% | +0.069% |
| 17 | 49.650 | 3.209 | 9,540.942 | +1.241% | +0.115% |
| 25 | 90.226 | 4.277 | 9,540.956 | +1.241% | +0.115% |
| 33 | 193.970 | 4.151 | 9,541.453 | +1.246% | +0.120% |

Run on the current revision. The facet-centroid occlusion test still approximates partial overlap.

```bash
PYTHONPATH=. python -m pytest -q tests/test_hull_surface_dedup.py
PYTHONPATH=. python tools/baseline_fleet/verify_kcs_surface_routes.py --check-against docs/benchmarks/kcs-displacement/surface-refinement.json
```

[Current measurements](surface-refinement.json)

## Normal evaluations on a fixed triangulation

Each indexed triangle has a fixed unit normal during the wetted-area query. Reuse that normal for candidate tests and source rays. Compare the corrected footprint implementation at 41d78661 with cached normals on the same immersed KCS meshes. For the CPU-time comparison, alternate the two versions over six calls in the same Python process and report the ratio of median process times. Timing excludes tessellation and instrumentation.

| Points/axis | Triangles | Earlier normal evaluations | Cached evaluations | Median CPU speedup |
|---:|---:|---:|---:|---:|
| 9 | 7,040 | 516,299 | 7,040 | 1.40× |
| 17 | 28,160 | 7,388,258 | 28,160 | 1.43× |

All four direct meshes (9, 17, 25 and 33 points per axis) reproduce kept and discarded areas exactly. One normal per indexed triangle is the work-count regression. Timings depend on the machine.

```bash
for n in 9 17 25 33; do PYTHONPATH=. python tools/baseline_fleet/verify_kcs_normal_evaluations.py --axis "$n" --check-against docs/benchmarks/kcs-displacement/normal-evaluations.json || exit 1; done
```

[Current counts](normal-evaluations.json) · [Earlier counts](normal-evaluations-before.json) · [Measured process times](normal-timings.json)
