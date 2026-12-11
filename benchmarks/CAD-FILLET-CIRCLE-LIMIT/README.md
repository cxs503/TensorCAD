# CAD-FILLET-CIRCLE-LIMIT

**Fillet of a square section to its circle limit: exact area/perimeter/second-moment
vs the textbook circle closed form.**

## Problem

A square of side `2r = 2.0` filleted with radius `r = 1.0` is the **bubble test** of
`tensorcad/fillet.py`: `r` is exactly the largest feasible radius (the four fillet arcs
meet tangentially on the vanished edges), so the filleted section *is* the circle of
radius `r = 1.0`.  The fillet kernel evaluates the section moments by Green's theorem
over the exact path (straight lines plus circular arcs, integrated in closed form) and
independently by a per-corner closed form; `area_crosscheck_error` is their relative
difference (~1e-16).  The benchmark exercises the kernel end-to-end against an
independent reference: the textbook circle.

## Parameters

| parameter | value | meaning |
|---|---|---|
| `side` | 2.0 m | square side `2r` (centred at the origin) |
| `radius` | 1.0 m | fillet radius `r` = the largest feasible radius |
| `arc_points` | 64 | chords per arc (the chorded outline is what a mesh receives) |
| `allow_clamp` | true | clamp to the exact limit (here `r = r_max`, no clamping needed) |
| `rel_tol` | 1e-9 | predeclared acceptance: max abs rel error over the three quantities |

## Reference (textbook circle, evaluated in code)

| quantity | unit | reference | source |
|---|---|---|---|
| `area` | m^2 | 3.141592653589793 | `A = pi*r^2` |
| `perimeter` | m | 6.283185307179586 | `P = 2*pi*r` |
| `second_moment_u` | m^4 | 0.7853981633974483 | `I_u = int u^2 dA = pi*r^4/4` (about the centroid) |

Pinned by `tests/test_fillet.py::test_the_circle_limit` and independently re-derived in
`docs/fillet_independent_verification.md` (R1 hand closed form, R2 brute-force midpoint
integration, R4 Richardson limit).  Note: the case.json source labels `second_moment_u`
"polar second moment"; the value `pi*r^4/4` is the centroidal second moment about one
axis (`I_u = I_v`), the polar moment is `2x` this = `pi*r^4/2` — the quantity name and
value are correct as filed.

## Ref vs got

| quantity | ref | got | rel error | gate (1e-9) |
|---|---:|---:|---:|---|
| `area` | 3.141592653589793 | 3.141592653589793 | 0.0e+00 | ✔ |
| `perimeter` | 6.283185307179586 | 6.283185307179587 | 1.4e-16 | ✔ |
| `second_moment_u` | 0.7853981633974483 | 0.7853981633974486 | 4.2e-16 | ✔ |
| `second_moment_v` | 0.7853981633974483 | 0.7853981633974485 | 2.8e-16 | ✔ |
| `polar_second_moment` | 1.5707963267948966 | 1.570796326794897 | 2.8e-16 | ✔ |

**Verdict: PASS** — max abs rel error `4.24e-16` ≤ `1e-9` (7 orders under the gate).
`area_crosscheck_error` (Green's-theorem path sum vs per-corner closed form) `1.4e-16`;
`g1_error_deg` `0.0`; `clamped` `False` (the radius is exactly on the limit).

## Sensitivity

1. **arc_points ladder** — the chorded (sampled) outline is what a mesh receives, so the
   sampled area must converge to the exact value at `O(1/n^2)`:

   | arc_points | sampled area | rel err vs `pi` | doubling ratio |
   |---|---|---|---|
   | 4 | 3.061467458920718 | 2.55e-2 | — |
   | 8 | 3.121445152258053 | 6.41e-3 | 3.977 |
   | 16 | 3.136548490545939 | 1.61e-3 | 3.994 |
   | 32 | 3.1403311569547525 | 4.02e-4 | 3.999 |
   | 64 | 3.141277250932773 | 1.00e-4 | 4.000 |

   Observed order `-1.998` (second order); the exact `moments` stay at round-off
   (`0.0` / `1.4e-16` / `4.2e-16`) at every rung — the exact value is the mesh's own limit.

2. **translation robustness** — translating the whole section by `1e3` m (the same check
   as `tests/test_fillet.py::test_far_from_the_origin`) reproduces the centroidal `I_u`
   to `3.9e-11` relative (parallel-axis theorem), the area to `0.0`, and the centroid to
   `1.1e-13` abs — no cancellation loss.  The conditioning floor is probed at `1e8` m:
   the `_clean_ring` signed-area check cancels to zero and the kernel **refuses** the
   section as degenerate (honest failure, documented as F2 in
   `docs/fillet_independent_verification.md`) rather than silently returning a garbage
   moment.

## Reproduction

```bash
python benchmarks/CAD-FILLET-CIRCLE-LIMIT/run.py --out runs/case_cad_fillet_circle_limit
```

Writes `results.json` + `convergence.png` into the output directory and the committed
`verdict.json` into the case directory.  Independent verification:

```bash
python benchmarks/CAD-FILLET-CIRCLE-LIMIT/audit_independent_check.py
```

(R2 brute-force midpoint integration of the circle indicator, R4 Richardson limit of the
chorded outline, and a mutation check that a `1e-6` reference slip trips the `1e-9` gate.)

## Limitations

* The benchmark is an **exact-oracle** case: the kernel's moments are closed-form
  (Green's theorem over the arc path), so the errors are round-off (`~1e-16`), not
  discretisation.  The `1e-9` gate is tight because the case is exact; a discretisation
  ladder would need a looser gate.
* The second-moment shift-back is conditioning-bound (F2): at `~1e8` m translation the
  signed-area check cancels and the kernel refuses (honest), and at `1e6` m the
  centroidal `I_u` recovered by subtraction carries `~3e-4` cancellation — a caller
  should translate the ring to its centroid first.
* No B-rep, no radius varying around one section, no corner-sphere blend — the module's
  documented scope (`docs/fillet_chamfer.md` §7).
