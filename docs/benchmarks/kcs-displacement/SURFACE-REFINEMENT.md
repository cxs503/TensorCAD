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
PYTHONPATH=. python tools/baseline_fleet/verify_kcs_surface_routes.py --check-against docs/benchmarks/kcs-displacement/surface-refinement.json
```

[Full measurements](surface-refinement.json) · [Workshop tables](https://github.com/cxs503/TensorPapers/blob/957b0ca1f584014a4c2954a2a74af8376a72dde9/papers/wetted-surface-geometry/evidence_pack.md)
