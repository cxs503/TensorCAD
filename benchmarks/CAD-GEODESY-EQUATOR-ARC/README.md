# Benchmark Audit: CAD-GEODESY-EQUATOR-ARC (R1)

## 1. Problem & Reference
**Case**: WGS84 ellipsoidal geodesic along the equator.
**Physics**: The equator of an oblate spheroid is a geodesic, so the ellipsoidal geodesic distance between two equatorial points equals the exact arc `a * dlat`.
**Reference Values** (computed in-repo from `tensorcad.geodesy.WGS84_A`):
- 1 deg: `111319.49079327357` m
- 10 deg: `1113194.9079327357` m
- 90 deg: `10018754.171394622` m
**Tolerance**: `1e-9` relative error.

## 2. Method & Implementation
**Solver**: `tensorcad.geodesy.vincenty_inverse` (Vincenty 1975 inverse series).
**Cross-checks**:
- `clairaut_distance`: Clairaut quadrature (exact `a*|dlat|` on equator).
- Round-trip: `vincenty_direct` from inverse solution.
**Verification**: Re-ran `benchmarks/CAD-GEODESY-EQUATOR-ARC/run.py` independently.

## 3. Parameters
- Ellipsoid: WGS84 (`a=6378137.0`, `f=1/298.257223563`)
- Spans: 1, 10, 90 degrees along equator.
- Tolerance: `1e-9` relative.

## 4. Results
| Span | Ref (m) | Got (m) | Rel Error | Pass? |
|------|---------|---------|-----------|-------|
| 1 deg | 111319.49079327357 | 111319.4907932264 | 4.238e-13 | ✅ |
| 10 deg | 1113194.9079327357 | 1113194.907932264 | 4.237e-13 | ✅ |
| 90 deg | 10018754.171394622 | 10018754.171390377 | 4.235e-13 | ✅ |

**Worst Error**: `4.238e-13` at 1 deg.
**Verdict**: PASS (all errors < `1e-9`).

## 5. Convergence & Sensitivity
- Errors are consistent across spans (~4e-13), indicating floating-point round-off of the series, not a systematic bias.
- Cross-checks (Clairaut, round-trip) agree to <1e-12 relative.

## 6. Failure Modes & Artifacts
- **Tampering Check**: `git diff main...HEAD` shows only addition of benchmark files. No modification of reference values, tolerances, or test logic.
- **Artifacts**:
  - `benchmarks/CAD-GEODESY-EQUATOR-ARC/verdict.json`
  - `runs/case_cad_geodesy_equator_arc/results.json`
  - `runs/case_cad_geodesy_equator_arc/figures/geodesy_equator_arc.png`
  - `benchmarks/CAD-GEODESY-EQUATOR-ARC/audit.json`
