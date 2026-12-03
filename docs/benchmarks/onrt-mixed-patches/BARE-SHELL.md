# ONRT bare side sheets against the complete mixed-sheet envelope

The Tokyo 2015 fully appended model has two full-length side sheets, zero-based type-128 indices 126 and 127, identified in the [fleet specification](../../../benchmarks/verified/baseline_fleet/fleet_specs.json). The bounded faces point to basis DE 2211 and 2373. Keep all six boundaries on each of these faces, including their inner loops. Independently reconstruct the complete 132-basis set and the selected side sheets. Scale at 154 m per file unit and use the declared waterplane z = 0 and published draft 5.494 m. For each sampling density both point sets share the full model's immersed longitudinal grid bounds, vertical grid, 120 points per waterline and reconstruction method.

| Surface samples/m | Maximum dx/dz (m) | Complete volume (m³) | Side sheets volume (m³) | Complete minus side sheets (m³) | Side sheets vs NMRI / SIMMAN |
|---:|---|---:|---:|---:|---|
| 2 | 1.0/0.25 | 8602.36 | 7946.17 | +656.19 | -4.257% / -6.593% |
| 2 | 0.5/0.125 | 8194.87 | 7622.26 | +572.61 | -8.160% / -10.400% |
| 8 | 1.0/0.25 | 9355.54 | 8622.52 | +733.01 | +3.892% / +1.358% |
| 8 | 0.5/0.125 | 9104.82 | 8437.39 | +667.43 | +1.661% / -0.818% |

At 8 samples/m, subtracting the lowest sampled elevation on the two side sheets from the declared waterplane gives 5.51263 m. Selecting only samples at or beyond 98% of the maximum half-beam gives 0.86705 m. The measured beam is 18.78938 m against the published 18.78 m. A V-section of depth 1 m and beam 2 m independently demonstrates the distinction: the keel gives 1 m and the 98%-beam band gives 0.02 m. Neither the waterplane nor the scale is fitted to displacement.

Volumes include the half-breadth envelope, field interpolation and waterline meshing. Their difference measures the effect of including the other sheets in that reconstruction. Holes in the two side sheets and intervening gaps can be bridged by the envelope, so the difference is not a direct integral of appendage solids. The [numeric archive](bare-shell.json) records both field and mesh volumes, observed and interpolated node counts, under-water dimensions and both source-relative errors. Obtain the digest-matched file locally as described in the [reference case](README.md).

```sh
PYTHONPATH=. python tools/baseline_fleet/verify_onrt_bare_shell.py /path/to/onrt.igs --check
PYTHONPATH=. python -m pytest -q tests/test_mixed_iges_prism.py
```
