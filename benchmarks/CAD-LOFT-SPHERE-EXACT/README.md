# CAD-LOFT-SPHERE-EXACT

## 1. Problem

Skin a NURBS surface through the exact rational circles `r(x) = sqrt(R^2 - x^2)` that section a sphere of radius R = 1 m. The section radius follows a quarter-circle envelope, which is not a polynomial, so interpolating the scaled control points of the exact circle `circle_curve(1.0, arcs=4)` with a degree-3 spline in the loft (u) direction only approximates the sphere. The case measures the loft kernel's interpolation error on that curved section envelope: surface area vs the closed form `4*pi*R^2` and the max radial deviation `| |P| - R |` vs the analytic value 0.

## 2. Method

Uniform x stations over `x_range` (endpoints included); the pole stations carry the exact rational circle scaled by `r(x) = 0`, i.e. a degenerate exact ring. The loft uses `tensorcad.loft.loft_sections(sections, degree_u=3)` (the standard chord-mean parameterised homogeneous interpolation) and the surface area uses `NURBSSurface.area(order=24)` (Gauss-Legendre per knot span). The radial deviation is scanned over a 20001-point u grid x a 7-point v grid; at fixed u the loft is an exact scaled circle so the distance from the origin is v-invariant (measured spread <= 1e-15).


### Parameter table

| parameter | value |
|---|---|
| `R_m` | `1.0` |
| `x_range` | `[-1.0, 1.0]` |
| `degree_u` | `3` |
| `area_order` | `24` |
| `section_arcs` | `4` |
| `station_ladder` | `[5, 10, 20, 40]` |
| `radial_samples_u` | `20001` |
| `radial_samples_v` | `7` |
| `radial_deviation_gate_m` | `0.02` |
| `acceptance_rung` | `40` |


## 3. Reference values and provenance

| quantity | ref | source / locator | declaration check |
|---|---|---|---|
| surface_area (m^2) | 12.566370614359172 | `4*pi*1.0^2` | recomputed 12.566370614359172 (abs diff 0.0e+00); surface-of-revolution integral 12.566370614359172 (rel diff 0.0e+00) |
| max_radial_deviation (m) | 0.0 | exact sphere: every surface point at radius R | analytic, no numeric re-derivation needed |


## 4. Ref vs got at the acceptance rung (n = 40)

| quantity | ref | got | error | gate | pass |
|---|---|---|---|---|---|
| surface_area (m^2) | 12.566370614359172 | 12.566361668192293 | rel 7.119e-07 | rel_tol 0.02 | PASS |
| max_radial_deviation (m) | 0.0 | 1.406e-05 | abs 1.406e-05 (/R = 1.406e-05) | abs_tol 0.02 | PASS |


### Station ladder (convergence)

| stations | area (m^2) | area rel err | independent area rel err | max radial dev (m) |
|---|---|---|---|---|
| 5 | 12.734536775027 | 1.338e-02 | 1.338e-02 | 2.875e-02 |
| 10 | 12.568057438577 | 1.342e-04 | 1.342e-04 | 8.657e-04 |
| 20 | 12.566354079675 | 1.316e-06 | 1.319e-06 | 1.338e-05 |
| 40 | 12.566361668192 | 7.119e-07 | 7.152e-07 | 1.406e-05 |


### Sensitivity checks

Quadrature order (n = 40 surface):

| order | area (m^2) | rel err vs ref |
|---|---|---|
| 8 | 12.566361668075455 | 7.119e-07 |
| 12 | 12.566361668192375 | 7.119e-07 |
| 16 | 12.566361668192226 | 7.119e-07 |
| 24 | 12.566361668192293 | 7.119e-07 |
| 32 | 12.566361668192656 | 7.119e-07 |
| 48 | 12.566361668192586 | 7.119e-07 |

Radial-deviation sampling resolution (n = 40):

| u samples | max radial dev (m) |
|---|---|
| 2501 | 1.405671e-05 |
| 5001 | 1.405693e-05 |
| 10001 | 1.405693e-05 |
| 20001 | 1.405693e-05 |


## 5. Independent verification

- reference re-derivation (composite Simpson on the revolution integral): rel diff 9.895e-15;
- area by Pappus polyline revolution on the v=0 profile (no surface Jacobian): 12.566361657947 m^2, rel error 7.127e-07, agreement with the Gauss route 8.153e-10;
- fixed-u circle radius spread over v: 5.551e-16 (the 20k-station ladder area error is interpolation error, not v-direction error);
- mutation check: at a tightened rel_tol 1e-08 the same numbers (rel err 7.119e-07) fail the gate, so the PASS gate is live.


## 6. Verdict, reproduction, limitations

**PASS** — surface_area rel error 7.119e-07 <= 0.02, max radial deviation 1.406e-05 m <= 0.02 m.

```bash
cd /root/tp-agent/work/m35752 && python benchmarks/CAD-LOFT-SPHERE-EXACT/run.py --out runs/case_cad_loft_sphere_exact
python benchmarks/CAD-LOFT-SPHERE-EXACT/independent_verify.py
```

- Runtime: ~51 s single core (runner), ~5 s (independent_verify.py).
- Limitations: the ladder radial deviation is non-monotone between 20 and 40 stations (1.34e-5 -> 1.41e-5 m) since the chord-mean loft parameters pack spans differently near the degenerate pole rings where r(x) has infinite slope; it resumes falling at 80/160 stations. The pole rings are degenerate (all control points coincide) which is acceptable for the loft kernel but a shell/solid workflow would need cap faces. The case measures only the loft kernel's envelope interpolation, not G1 continuity or surface normal quality.
