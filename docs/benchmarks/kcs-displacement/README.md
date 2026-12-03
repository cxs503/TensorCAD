# KCS full-scale displacement from the archived IGES surface

Use the KRISO container ship with design draft 10.8 m, perpendicular length 230 m and beam 32.2 m. The fleet manifest records 52,030 m³ from both NMRI Tokyo 2015 and the SIMMAN series. Their reference entries, units, source URLs and recorded hashes are included in the result. The calculation uses that archived reference record.

Read the existing 246,164-byte `work/assets/kcs.igs` and verify its SHA-256 against the fleet manifest before reconstruction. The file declares metres; the vessel is full-scale. All four reconstructions use the same 55 surfaces, zero vertical frame shift and a scale factor of one. Compute signed volume directly from the triangular mesh, independently integrate the binary STL vertices as signed tetrahedra and compare both to the published displacement.

| Longitudinal / vertical grid spacing (m) | Points per waterline | Surface samples per metre | Exported volume (m³) | Error against 52,030 m³ |
|---|---:|---:|---:|---:|
| 1.0 / 0.2 | 120 | 4 | 52,403.293 | +0.71746% |
| 0.5 / 0.1 | 120 | 4 | 51,956.093 | −0.14205% |
| 0.5 / 0.1 | 240 | 4 | 51,983.986 | −0.08844% |
| 0.5 / 0.1 | 240 | 8 | 52,214.160 | +0.35395% |

Every mesh is watertight and edge-manifold with zero degenerate triangles. All meet the 1% displacement tolerance. At fixed reconstruction grid and 240 points per waterline, doubling the surface sampling density changes the STL volume by 230.17 m³. Export rounding accounts for less than 0.0016 m³ in each run. The error does not decrease monotonically with sampling density. These measurements qualify displacement at the specified draft; they provide no resistance or propulsion measurement.

From the TensorCAD repository root, run

```bash
PYTHONPATH=. python tools/baseline_fleet/verify_kcs_displacement.py --check-against docs/benchmarks/kcs-displacement/result.json
```

[Reconstructed and exported measurements](result.json) · [Frozen input and published particulars](../../../benchmarks/verified/baseline_fleet/fleet_specs.json) · [NMRI KCS particulars](https://www.t2015.nmri.go.jp/kcs_gc.html) · [SIMMAN KCS particulars](https://simman2014.dk/ship-data/moeri-container-ship/geometry-and-conditions-moeri-container-ship/)

## Full-scale wetted area at 10.8 m draft

The archived reference comparison transcribes 9,424 m² for Tokyo 2015 and 9,530 m² for SIMMAN 2008. It labels both as excluding the rudder. The two tables differ by 106 m². This comparison uses the archived transcription and reports both signed differences independently.

The four meshes use the same input and configurations as the displacement test above. Integrate wetted plating and the waterplane closure separately, first in memory and then directly from binary STL triangles using the exported float32 draft coordinate. The design-waterline closure belongs only to the closed mesh area.

| Longitudinal spacing (m) | Points per waterline | Samples per metre | Exported wetted area (m²) | Error vs Tokyo 2015 | Error vs SIMMAN 2008 |
|---:|---:|---:|---:|---:|---:|
| 1 | 120 | 4 | 9755.730 | +3.520% | +2.369% |
| 0.5 | 120 | 4 | 20970.390 | +122.521% | +120.046% |
| 0.5 | 240 | 4 | 20917.037 | +121.955% | +119.486% |
| 0.5 | 240 | 8 | 9765.886 | +3.628% | +2.475% |

The largest area difference between in-memory and binary STL plating is 0.00113228 m². The displacement tolerance in the preceding test applies only to volume. A wetted-area discrepancy can affect friction-resistance normalization, which is outside this geometric test.

```bash
PYTHONPATH=. python tools/baseline_fleet/verify_kcs_displacement.py --surface-area --check-against docs/benchmarks/kcs-displacement/wetted-area.json
```

[STL measurements](wetted-area.json) · [Tokyo 2015 / SIMMAN 2008](https://github.com/cxs503/TensorPapers/blob/957b0ca1f584014a4c2954a2a74af8376a72dde9/papers/wetted-surface-geometry/evidence_pack.md)

[Original-surface and waterline-loft sampling refinement](SURFACE-REFINEMENT.md)
