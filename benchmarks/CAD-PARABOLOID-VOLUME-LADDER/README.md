# CAD-PARABOLOID-VOLUME-LADDER

Paraboloid of revolution mesh-integrated volume vs `(1/2)·π·R²·H` on a 3-rung
resolution ladder.

## Problem

The surface of revolution

```
r(z) = R · sqrt(z/H),   z ∈ [0, H]
```

(apex at `z=0`, base ring of radius `R` at `z=H`) is triangulated on an
`(n_axial+1) × n_circumferential` grid; the base disc at `z=H` closes the
solid.  Because `r²` is *linear* in `z`, the enclosed volume is exactly half
the circumscribed cylinder — Archimedes' paraboloid result:

```
V = ∫₀ᴴ π r(z)² dz = π R² H / 2
```

The mesh is an **inscribed** polyhedron (vertices on the curved surface, chords
inside), so every volume error is negative and must shrink rung-to-rung at
`O(h²)` — the curved generatrix is resolved by both the axial and the
circumferential divisions (unlike the cone, whose side is a single flat-faced
pyramid).  The apex is a single point (no cap), so the apex region contributes
an `O(1/n²)` deficit that does not dominate.

## Parameters

| symbol | value | meaning |
|---|---|---|
| `R` | 1.0 m | base radius (at `z = H`) |
| `H` | 2.0 m | height (apex at `z=0`, base at `z=H`) |
| `(n_axial, n_circumferential)` | (32,16), (64,32), (128,64) | 3-rung resolution ladder |
| `rel_tol` | 0.02 | acceptance: `abs_rel_error_volume_at_finest_rung` |

## Reference

| quantity | value | unit | source |
|---|---|---|---|
| volume | 3.141592653589793 | m³ | `(1/2)·π·R²·H` at R=1.0, H=2.0 (= π); evaluated in code as `0.5*pi*R^2*H`, independently re-derived by composite-Simpson quadrature of `π·r(z)²` (spread 0.0e+00) |
| area (informational) | 12.185818452942643 | m² | `πR/(6H²)·[(4H²+R²)^{3/2}−R³] + πR²`; cross-checked by quadrature of the exact area element (rel diff 1.8e-13) |

## Ref vs got

| rung | faces | volume (m³) | rel err (vol) | area (m²) | rel err (area) |
|---|---|---|---|---|---|
| 32×16 | 1024 | 3.0596097584 | −0.002610 | 12.0168039411 | −0.001387 |
| 64×32 | 4096 | 3.1209276100 | −0.000658 | 12.1430738318 | −0.000351 |
| 128×64 | 16384 | 3.1364074210 | −0.000165 | 12.1750503437 | −0.000088 |

All numbers read from `verdict.json` (zero hand-transcription).  Every rung is
watertight (χ=2, genus 0), both summation routes agree to round-off
(`route_difference ≤ 1.4e-16`), and the volume deficit is strictly negative and
monotone-decreasing.

## Verdict

**PASS** (m31545, round 1).  Finest-rung `abs_rel_error_volume = 0.00165`
(0.165 %) ≤ `rel_tol 0.02`; monotonicity holds; all errors negative; observed
order of the volume deficit `1.997` (second order, as expected-order for a
piecewise-linear inscribed polyhedron).

## Reproduction

```bash
python benchmarks/CAD-PARABOLOID-VOLUME-LADDER/run.py --out runs/case_cad_paraboloid_volume_ladder
```

Writes `results.json` + `convergence.png` into the output directory and the
committed `verdict.json` into the case directory.  Runtime ≈ 1 min CPU
(16384-face finest rung).

## Limitations

- The reference is a textbook closed form (paraboloid = half the circumscribed
  cylinder); it is *not* an experimental measurement, so the 2 % line is a
  tessellation-convergence gate, not a physical-accuracy claim.
- The area reference is informational (not gated): the case contract gates only
  on volume.
- `mean_edge_length` is a usable `h` here (the mesh is a regular grid on the
  surface), so `observed_order` reports the true second-order slope — unlike
  the cone case, where the single-axial-division mesh makes `h` a poor proxy.
