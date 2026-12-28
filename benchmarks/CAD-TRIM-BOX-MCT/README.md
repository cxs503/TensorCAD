# CAD-TRIM-BOX-MCT

**Box barge trim and the centimetre constants: TPC/MCT and the wall-sided trim angle vs
the analytic closed forms.**

> Every numeric value in this README is injected from `verdict.json` and `results.json`
> (rendered by a generator; no hand transcription).

## Problem

A weight shift on a wall-sided box barge (L = 20.0 m, B = 4.0 m,
T = 5.0 m, sea water rho = 1025.0 kg/m^3) must produce the analytic trim angle
and the drawing-office centimetre constants:

* **TPC** = `rho*A_w/1e5` = 0.82 t/cm (tonnes per centimetre immersion);
* **MCT** = `rho_t*I_L/(100*L)` = 1.3666666666666665 t*m/cm (moment to change trim
  one centimetre), with `I_L = B*L^3/12`;
* **wall-sided trim** = `atan(w*s/(rho*I_L))` at finite angle — for a box the waterplane is
  shape-invariant under trim, so this closed form is exact at any angle, not a small-angle
  limit: 2.0115127435471747 deg for w = 24000 N at s = 4 m and
  7.997020444046825 deg for w = 48000 N at s = 8 m (about 8 degrees of trim);
* the two centimetre routes — `w*d/MCT` from the loading computer and the small-angle route
  — must agree (280.97560975609747 cm for w = 48000 N, s = 8 m).

The benchmark evaluates all five quantities through the package's own **mesh route**
(`tensorcad.trim`): section areas by Simpson and waterplane moments in
`hydrostatic_particulars`, a conservation solve on a per-station tilted waterline in
`equilibrium_trim` (no linearisation), and the centimetre change of trim in
`small_angle_trim` — never the closed forms themselves. For a box the station area is
linear in `x`, so Simpson is exact at every station count and the mesh route must
reproduce the closed forms to round-off.

## Parameters

| parameter | value | meaning |
|---|---|---|
| `L_m` | 20.0 | box length (m) |
| `B_m` | 4.0 | box beam (m) |
| `T_m` | 5.0 | box draft (m) |
| `water_density_kg_per_m3` | 1025.0 | sea-water density (kg/m^3) |
| `weight_shift_pairs` | [[24000.0, 4.0], [48000.0, 8.0]] | (weight N, longitudinal shift m) |
| `station_count` | 41 | Simpson stations for the mesh route |
| `lcb_tolerance` | 1e-10 | equilibrium-trim LCB tolerance (m) |
| `rel_tol` | 1e-08 | predeclared acceptance: max abs rel error over the five quantities |

## Reference (closed forms, evaluated in code)

| quantity | unit | reference | source / locator |
|---|---:|---:|---|
| `tpc_t_per_cm` | t/cm | 0.82 | drawing-office TPC = rho*A_w/1e5 = 1025*20*4/1e5 (tonnes per centimetre immersion); `tests/test_trim.py::test_the_centimetre_constants_have_the_units_the_drawing_office_uses` |
| `mct_t_m_per_cm` | t*m/cm | 1.3666666666666665 | drawing-office MCT = 1.025*B*L^3/12/(100*L) = 1.025*4*8000/12/2000 (moment to change trim one centimetre); `tests/test_trim.py::test_the_centimetre_constants_have_the_units_the_drawing_office_uses` |
| `trim_angle_deg_w24000_s4` | deg | 2.0115127435471747 | wall-sided closed form trim = atan(box_trim_tangent(20,4,24000,4)) (no linearisation in the solve); `tests/test_trim.py::test_box_trim_matches_the_wallsided_closed_form_at_finite_angle` |
| `trim_angle_deg_w48000_s8` | deg | 7.997020444046825 | wall-sided closed form trim = atan(box_trim_tangent(20,4,48000,8)) (8 degrees of trim, agreement to round-off); `tests/test_trim.py::test_box_trim_matches_the_wallsided_closed_form_at_finite_angle` |
| `small_angle_trim_change_cm` | cm | 280.97560975609747 | w*d/MCT centimetres = 48000/1000*8/1.3667 (the two centimetre routes agree); `tests/test_trim.py::test_the_two_centimetre_routes_agree` |

The closed forms are the textbook naval-architecture answers, pinned by `tests/test_trim.py`
and independently re-derived by the R1 reviewer before the run (see `audit.json`; recorded
max deviation from the closed forms 4e-16, machine precision).

## Tolerance

`rel_tol = 1e-08` on `max_abs_rel_error_over_trim_closed_forms`. The case is an **exact-oracle**
benchmark (not a discretisation ladder), so the gate is tight for that reason.

## Ref vs got

| quantity | ref | got | rel error | gate (1e-08) |
|---|---:|---:|---:|---|
| `tpc_t_per_cm` | 0.82 | 0.82 | 0.000e+00 | ✔ |
| `mct_t_m_per_cm` | 1.3666666666666665 | 1.3666666666666671 | 4.874e-16 | ✔ |
| `trim_angle_deg_w24000_s4` | 2.0115127435471747 | 2.011512743547181 | 3.091e-15 | ✔ |
| `trim_angle_deg_w48000_s8` | 7.997020444046825 | 7.997020444046782 | 5.442e-15 | ✔ |
| `small_angle_trim_change_cm` | 280.97560975609747 | 280.9756097560974 | 2.023e-16 | ✔ |

**Verdict: PASS** — max abs rel error `5.442e-15` ≤ `1e-08`.
The two centimetre routes agree to rel `2.023e-16`
(small-angle route 280.9756097560974 cm vs loading route
`w*d/MCT` 280.97560975609747 cm).
Solved trims: 2.011512744 deg (w = 24000 N, s = 4 m, residual
0.00e+00 m) and 7.997020444 deg
(w = 48000 N, s = 8 m, residual -0.00e+00 m).

## Convergence and sensitivity

1. **Station-count ladder** — the box section area is linear in `x`, so Simpson is exact at
   every rung and the relative error stays flat at round-off (no discretisation trend):

   | stations | trim w24000 s4 (deg) | rel err | trim w48000 s8 (deg) | rel err |
   |---:|---:|---:|---:|---:|
| 21 | 2.0115127435471836 | 4.42e-15 | 7.997020444046815 | 1.22e-15 |
| 41 | 2.011512743547181 | 3.09e-15 | 7.997020444046782 | 5.44e-15 |
| 81 | 2.0115127435471924 | 8.83e-15 | 7.997020444046825 | 0.00e+00 |

2. **LCB-tolerance ladder** — the solved angle is stable to 15 digits across
   `lcb_tolerance` 1e-9 .. 1e-11; the residual sits at the machine floor:

   | lcb_tolerance (m) | trim w24000 s4 (deg) | residual (m) | trim w48000 s8 (deg) | residual (m) |
   |---:|---:|---:|---:|---:|
| 1e-09 | 2.011512743547181 | 2.16e-12 | 7.997020444046782 | -5.33e-15 |
| 1e-10 | 2.011512743547181 | 2.16e-12 | 7.997020444046782 | -5.33e-15 |
| 1e-11 | 2.011512743547181 | 2.16e-12 | 7.997020444046782 | -5.33e-15 |

## Reproduction

```bash
python benchmarks/CAD-TRIM-BOX-MCT/run.py --out runs/case_cad_trim_box_mct
```

Runtime: `1.08 s` wall clock on the run recorded in `results.json`.
Writes `result.json` (TensorBench benchmark-result schema v1.0.0), `results.json` (per-quantity
detail + convergence/sensitivity evidence) into the output directory, and refreshes the
committed `verdict.json` in this directory. Exits non-zero when the gate breaks.

## Artifacts and figure

* `runs/case_cad_trim_box_mct/result.json` — TensorBench result record
* `runs/case_cad_trim_box_mct/results.json` — full per-quantity detail
* `runs/case_cad_trim_box_mct/trim_box_mct.png` — 4-panel figure (tilted waterline, solve vs
  closed form, station-count ladder, LCB-tolerance ladder), every number injected from
  `results.json`; regenerate with
  `python benchmarks/CAD-TRIM-BOX-MCT/gen_fig.py`
* `benchmarks/CAD-TRIM-BOX-MCT/verdict.json` — committed verdict
* `benchmarks/CAD-TRIM-BOX-MCT/audit.json` — independent re-verification (R1)

`runs/` is git-ignored; the committed artifacts are `case.json`, `spec.json`, `run.py`,
`gen_fig.py`, `README.md`, `verdict.json`, `audit.json`.

## Limitations and failure modes

* **Exact-oracle case**: the box is the one hull whose station area is linear in `x`, so
  Simpson is exact at every station count. The residual (~1e-15) is the conservation
  solve's own tolerance, not a discretisation error — this case does not measure mesh
  convergence for curved hulls.
* The box is **wall-sided** (constant waterplane): `tan(theta) = w*s/(rho*I_L)` is exact at
  any angle, so this case does not exercise the small-angle limit or deck-immersion /
  bilge-emergence regimes; non-box hulls with flared sections would need flotation-corrected
  or iteration-based trim.
* No experimental datum exists for a 20×4×5 m box barge weight shift; the reference is the
  standard textbook closed forms (pinned by `tests/test_trim.py`) and was independently
  re-derived in `audit.json`.
* `result.json` requires `spec.json` for the provenance hash; the runner hashes the
  committed `spec.json`/`case.json`/`verdict.json` as recorded in the run.
