# CAD-SPHERE-CAP-VOLUME-AREA

Spherical cap (radius `R`, cap height `h`) mesh-integrated volume and curved
(spherical) surface area vs the exact closed forms

```
V        = π · h² · (3R − h) / 3
A_curved = 2 · π · R · h
```

on a 3-rung `[stations, segments]` resolution ladder.

## Problem

A spherical cap is the bounded part of a sphere of radius `R` above a cutting
plane, closed by a flat base disc.  With the base plane at `z = 0` and the apex
at `z = h`, the generatrix of the solid of revolution is

```
r(s) = sqrt(R² − (R − h + s)²),   s ∈ [0, h]
r(0) = sqrt(2Rh − h²)  (base radius),   r(h) = 0  (apex)
```

and the flat base disc (radius `sqrt(2Rh − h²)`) closes the solid at `s = 0`.
Unlike the full-sphere cases, the cap is a non-symmetric partial sphere with a
flat/curved base junction; it exercises the mesh at that rim.

Every non-base vertex lies exactly on the sphere, so the mesh is an **inscribed
polyhedron of a convex body**: both the volume deficit and the curved-area
deficit are negative and must shrink monotonically at `O(h²)` as the station
and segment counts double (`mean_edge_length` is a valid `h` here).

## Parameters

| symbol | value | meaning |
|---|---|---|
| `R` | 1.0 m | sphere radius |
| `h` | 0.5 m | cap height (base plane `z=0`, apex `z=h`) |
| base radius | 0.866025403784 m | `sqrt(2Rh − h²)` |
| `[stations, segments]` | (16,32), (32,64), (64,128) | 3-rung resolution ladder |
| `rel_tol` | 0.02 | acceptance: max abs rel error of volume **and** curved area at finest rung |

## Reference

| quantity | value | unit | source |
|---|---|---|---|
| volume | 0.6544984694979 | m³ | `π·h²·(3R − h)/3` evaluated in code; independently re-derived by composite-Simpson quadrature of `π·r(s)² ds` and the complementary-cap identity `V(h)+V(2R−h)=4/3·π·R³` (max pairwise rel diff 8.5e-16) |
| curved surface area | 3.1415926535898 | m² | `2·π·R·h` (= π) evaluated in code; independently re-derived by Gauss-Legendre quadrature of the exact area element `2π·r(s)·sqrt(1+(dr/ds)²) ds` (rel diff 8.5e-16) |
| base disc area (informational) | 2.3561944901923 | m² | `π·(2Rh − h²)` |

## Ref vs got

All values read from `verdict.json` / `runs/case_cad_sphere_cap_volume_area/results.json`
(zero hand-transcription).  `rel err` is `(got − ref)/ref`.

| rung (stations×segments) | faces | volume (m³) | rel err (vol) | curved area (m²) | rel err (area) |
|---|---|---|---|---|---|
| 16×32 | 1024 | 0.6485142183 | -0.009143 | 3.1250357891 | -0.005270 |
| 32×64 | 4096 | 0.6529539609 | -0.002360 | 3.1373821944 | -0.001340 |
| 64×128 | 16384 | 0.6541009606 | -0.000607 | 3.1405231358 | -0.000340 |

All rungs are watertight (χ=2, genus 0), both summation routes agree to
round-off (`route_difference ≤ 1.7e-16`), and both deficits are strictly
negative and monotonically decreasing.

## Verdict

**PASS** (m33013, round 1).  Finest-rung
abs rel errors: volume 0.000607, curved area
0.000340 (max
0.000607) ≤ `rel_tol 0.02`;
monotonicity holds for both quantities; observed order of the volume deficit
1.976 (second order, as expected for a
piecewise-linear inscribed polyhedron).

## Reproduction

```bash
python benchmarks/CAD-SPHERE-CAP-VOLUME-AREA/run.py --out runs/case_cad_sphere_cap_volume_area
```

Writes `results.json` + `convergence.png` into the output directory and the
committed `verdict.json` into the case directory.  Independent audit (zero
shared code with the runner or solver):

```bash
python benchmarks/CAD-SPHERE-CAP-VOLUME-AREA/audit_recompute.py
```

Runtime ≈ seconds CPU on the finest 16384-face rung.

## Limitations

- The reference is a textbook closed form (spherical cap / spherical zone); it
  is *not* an experimental measurement, so the 2 % line is a
  tessellation-convergence gate, not a physical-accuracy claim.
- The curved-area gate measures only the spherical faces; the flat base disc is
  measured and reported separately (its own N-gon deficit also converges at
  `O(1/n²)`).
