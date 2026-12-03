# Contribution of interpolated half-breadths to ONRT volumes

Obtain the fully appended ONRT IGES from the [Tokyo 2015 workshop](https://www.t2015.nmri.go.jp/onrt_gc.html) and supply its local path to the reproduction command. The solver checks SHA-256 ff061ab8584e5b0a8965e02b2665940003ceeeb29b848c9684eb327afb7bab21. Use that geometry, 154 m per file unit and the 5.494 m design draft. At each density sample the complete 132 basis surfaces and the trimmed side sheets with basis DE 2211 and 2373. Keep the waterplane, full-model longitudinal bounds and lattice coordinates fixed within each pair. First leave unsampled lattice nodes at zero with `field_from_points(..., fill_longitudinal_gaps=False)`. Then bridge longitudinal runs between observed endpoints at each elevation as in the normal reconstruction. The zero-filled integral is an accounting term; it does not represent a physical displacement estimate.

Compute the observed field integral and sum the interpolated nodes separately with weights 2 dx dz, halved at each trapezoid endpoint. The total reproduces the filled-field volume. Each previously archived mesh volume, node count and independent-reference error reproduces exactly. On a 2 × 1 × 1 m rectangular barge, omitting the central keel sample leaves a 1.50 m³ observed integral. Bridging that one node restores precisely 0.50 m³ and the analytic 2 m³ volume.

| Samples/m | Max dx/dz (m) | Sheets | Filled nodes | Observed (m³) | Added by interpolation (m³) | Share of field (%) | Filled field (m³) | Mesh minus field (m³) |
|---:|---|---|---:|---:|---:|---:|---:|---:|
| 2 | 1.0/0.25 | Full | 1322 | 4894.69 | 3717.95 | 43.17 | 8612.64 | -10.28 |
| 2 | 1.0/0.25 | Side sheets | 1265 | 4220.50 | 3732.65 | 46.93 | 7953.15 | -6.98 |
| 2 | 0.5/0.125 | Full | 8245 | 2841.71 | 5363.54 | 65.37 | 8205.24 | -10.37 |
| 2 | 0.5/0.125 | Side sheets | 7796 | 2233.86 | 5395.08 | 70.72 | 7628.93 | -6.67 |
| 8 | 1.0/0.25 | Full | 114 | 9138.06 | 232.37 | 2.48 | 9370.43 | -14.89 |
| 8 | 1.0/0.25 | Side sheets | 49 | 8524.05 | 104.38 | 1.21 | 8628.43 | -5.90 |
| 8 | 0.5/0.125 | Full | 2104 | 7212.18 | 1898.82 | 20.84 | 9111.00 | -6.18 |
| 8 | 0.5/0.125 | Side sheets | 1860 | 6583.71 | 1860.14 | 22.03 | 8443.85 | -6.46 |

The fill share measures reliance on interpolation. It cannot determine the physical error of the unsampled surface. Compare the actual mesh to the independent NMRI and SIMMAN references in the [side-sheet study](BARE-SHELL.md). [Full volume budget and both reference errors](fill-volume.json)

```sh
PYTHONPATH=. python -m pytest -q tests/test_fleet_iges_field_integration.py
PYTHONPATH=. python tools/baseline_fleet/verify_onrt_bare_shell.py /path/to/onrt.igs --fill-budget --check
```
