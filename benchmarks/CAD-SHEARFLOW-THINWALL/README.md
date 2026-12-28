# CAD-SHEARFLOW-THINWALL

**Thin-walled section shear flow: V*Q/I distribution and shear centre vs the textbook closed forms**

## Problem

A thin-walled open/closed section carrying a transverse shear force `V` develops
a shear flow `q = V·Q(s)/I` along its wall centre-lines. For the three textbook
sections used here the section properties and the shear centre have exact
closed forms:

| section | closed forms |
|---|---|
| I-section | `A = 2·w·t_f + d·t_w`, `I = 2·(w·t_f)·(d/2)² + t_w·d³/12` |
| closed single-cell box | `A = 2·(w·t_f + d·t_w)`, `I = 2·(w·t_f)·(d/2)² + 2·t_w·d³/12` |
| channel | centroid `c_y = b²/(h+2b)`, shear centre `e = 3·b²/(6·b+h)` |

The case checks three things at once:

1. **Section properties** — `tensorcad.shear_flow` integrates the thin-walled
   section properties (area, second moment about the horizontal centroidal axis,
   channel centroid) in closed form along the wall centre-lines and must
   reproduce the textbook expressions;
2. **Shear centre** — the channel shear centre (the point where the applied
   shear must act for zero twist) must sit at the classical offset `e` behind
   the web centreline;
3. **Flow distribution and conservation** — the web shear flow must match
   `q(z) = V·Q(z)/I` station by station, and the integrated flow resultant
   must equal the applied shear force (equilibrium on the section graph).

## Parameters

| section | symbol | value | meaning |
|---|---|---|---|
| I-section | d | 3.0 m | section depth |
| I-section | w | 2.0 m | flange width (each) |
| I-section | t_web | 0.02 m | web thickness |
| I-section | t_flange | 0.03 m | flange thickness |
| box | d | 2.0 m | section depth |
| box | w | 3.0 m | section width |
| box | t_web | 0.02 m | side-wall thickness |
| box | t_flange | 0.025 m | top/bottom wall thickness |
| channel | h | 3.0 m | web depth |
| channel | b | 1.0 m | flange width |
| channel | t | 0.02 m | uniform wall thickness |
| shear force (I, box) | V | 1000.0 N, -2500000.0 N | applied transverse shear |
| acceptance | rel_tol | 1e-09 | max abs rel error over the eight gated quantities |

## Reference values (with provenance)

| quantity | value | unit | source / locator |
|---|---|---|---|
| i_section_area_m2 | 0.18 | m^2 | textbook thin-walled I-section A = 2*w*t_f + d*t_w = 2*2*0.03 + 3*0.02 — `tests/test_shear_flow.py::_i_section_closed_form (A7)` |
| i_section_second_moment_horizontal_m4 | 0.315 | m^4 | textbook I = 2*(w*t_f)*(d/2)^2 + t_w*d^3/12 = 2*(2*0.03)*1.5^2 + 0.02*27/12 — `tests/test_shear_flow.py::_i_section_closed_form (A7)` |
| box_section_area_m2 | 0.23 | m^2 | textbook closed box A = 2*(w*t_f + d*t_w) = 2*(3*0.025 + 2*0.02) — `tests/test_shear_flow.py::_box_closed_form (A7)` |
| box_section_second_moment_horizontal_m4 | 0.1766666666666667 | m^4 | textbook closed box I = 2*(w*t_f)*(d/2)^2 + 2*t_w*d^3/12 = 2*(3*0.025)*1 + 2*0.02*8/12 — `tests/test_shear_flow.py::_box_closed_form (A7)` |
| channel_centroid_y_m | 0.2 | m | channel centroid c_y = b^2/(h+2b) = 1/(3+2) (A = t*(h+2b), S_y = t*b^2) — `tests/test_shear_flow.py::test_channel_centroid_is_off_the_web` |
| channel_shear_centre_e_m | 0.3333333333333333 | m | classical thin-walled channel shear centre e = 3*b^2/(6*b+h) = 3*1/(6+3) behind the web centreline — `tests/test_shear_flow.py::A4 (module docstring anchor)` |
| flow_vertical_resultant_N | 1000.0 | N | shear-flow resultant must equal the applied shear force (V=1e3 on the I-section) — `tests/test_shear_flow.py::TestEquilibrium::test_resultant_equals_applied_shear` |
| flow_vertical_resultant_neg_N | -2500000.0 | N | shear-flow resultant must equal the applied shear force (V=-2.5e6 on the box section) — `tests/test_shear_flow.py::TestEquilibrium::test_resultant_equals_applied_shear` |

All eight references are re-derived in `run.py` from closed forms written in that
file (never read from an artifact): max relative spread
1.21e-16. They were further
re-derived independently in **exact rational arithmetic** (`fractions.Fraction`)
by the m32738 audit (`docs/m32738/independent_recompute.py`,
`docs/m32738/independent_recompute.json`): declared vs exact max rel
1.89e-16, module vs exact max rel
3.73e-16.

## Ref vs got

| quantity | ref | got | abs rel error | gate (1e-09) |
|---|---|---|---|---|
| I-section area A | 0.18 | 0.18 | 0.000e+00 | PASS |
| I-section second moment I | 0.315 | 0.31499999999999995 | 1.762e-16 | PASS |
| box section area A | 0.23 | 0.23000000000000004 | 1.207e-16 | PASS |
| box second moment I | 0.1766666666666667 | 0.1766666666666667 | 0.000e+00 | PASS |
| channel centroid c_y | 0.2 | 0.19999999999999998 | 1.388e-16 | PASS |
| channel shear centre e | 0.3333333333333333 | 0.33333333333333326 | 1.665e-16 | PASS |
| I-section flow resultant (V=+1e3 N) | 1000.0 | 1000.0 | 0.000e+00 | PASS |
| box flow resultant (V=-2.5e6 N) | -2500000.0 | -2500000.0000000005 | 1.863e-16 | PASS |

* **max abs rel error** = 1.863e-16 <= rel_tol = 1e-09 → PASS
* **I-section web flow vs textbook `V·Q(z)/I`** over 9 stations
  (z from 1.500 m to -1.500 m): max rel
  error 1.990e-16 → PASS
* **Section-graph equilibrium residuals**: I-section 0.0e+00,
  box 1.9e-16 → PASS (flow resultant equals the applied shear)
* Criteria passed: 3/3 (score = 1.0)

Verdict (from `verdict.json`): **PASS**, round 1.

## Figure

`runs/case_cad_shearflow_thinwall/shear_flow.png` — left: I-section web shear
flow `q(z)` from the module vs the textbook `V·Q(z)/I`; right: absolute relative
error of all eight gated quantities on a log scale against the 1e-09 gate.

## Reproduction

```bash
python benchmarks/CAD-SHEARFLOW-THINWALL/run.py --out runs/case_cad_shearflow_thinwall
```

Writes `result.json` (TensorBench benchmark-result schema v1.0.0, validated with
`jsonschema`), `results.json` and `shear_flow.png` into the output directory and
the committed `verdict.json` into the case directory. Module compute wall **9 ms** on the local CPU (pure closed-form
algebra; no mesh, no iteration — no cluster job needed); the whole CLI process
is ~3 s dominated by the matplotlib import for the figure.

## Limitations

- The module is a **thin-walled idealisation**: walls are line elements carrying
  constant shear flow `q` per wall, so the answers are exact against the
  textbook thin-walled closed forms by construction. The case tests the
  correctness of the implementation (section-graph topology, shear-centre
  torque balance, flow signs and conservation), **not** the fidelity of a
  thick-walled / shell FEM model; a solid-section reference would differ by
  O((t/d)²).
- The declared closed forms omit corner rounding and the fillet role of the
  flange-web junctions (standard textbook assumption); the `I` formula also
  neglects the flange's own second moment `w·t_f³/12` (~1e-4 relative here) —
  consistent with the textbook convention, not an error of the solver.
- Shear centre is only checked for the uniform-thickness channel; the I-section
  (doubly symmetric) and box (closed single cell, symmetric) have shear centres
  on the symmetry axis by construction and their no-twist residuals are checked
  instead (-2.55e-16 on the box).
- A large `V` (-2500000.0 N) is included only to show the closed
  form is scale-invariant to round-off; the case makes no claim about material
  linearity or yield.
