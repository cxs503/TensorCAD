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
