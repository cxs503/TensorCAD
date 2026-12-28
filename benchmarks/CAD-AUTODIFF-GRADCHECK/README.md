# CAD-AUTODIFF-GRADCHECK

**Forward-mode autodiff gradient vs the complex-step derivative: 1e-12 precision
anchor for the sketch Jacobian.**

## Problem

`tensorcad/autodiff.py` (forward-mode `Dual` with a sparse gradient dict) is the
derivative engine behind `tensorcad/sketch.py`'s Newton iteration.  The sketch solver's
acceptance bound is a **1e-10 position tolerance** (`docs/sketch_acceptance.md`), which
is unreachable if the Jacobian carries truncation error from finite differences.  This
benchmark pins the kernel to an **independent oracle**: the complex-step derivative

$$ f'(x) \approx \frac{\operatorname{Im} f(x + i h)}{h},\quad h = 10^{-30} $$

which for a real-analytic expression carries **no subtractive cancellation** and agrees
with the exact derivative to rounding error.  The oracle runs on Python `complex`, never
on the `Dual` class being checked — comparing AD against a central difference would only
prove both agree, while a central difference has its own `O(h^2)` truncation error that
can mask a wrong sign or factor at coarse `h`.

Two expressions are checked at the benchmark point `(1.3, 0.7)`:

- **poly**: `f(p0,p1) = p0^3 - 2*p0*p1 + p1^2 + 5`
- **rational**: `f(p0,p1) = (p0^2 + 1)/(p1 - 0.3)`

## Parameters

| parameter | value | meaning |
|---|---|---|
| `point` | (1.3, 0.7) | benchmark evaluation point |
| `functions` | `["poly", "rational"]` | the two analytic expressions checked |
| `complex_step_h` | 1e-30 | complex-step perturbation (no subtractive cancellation) |
| `rel_tol` | 1e-12 | predeclared acceptance: max abs rel error over all gradient components |

## Reference (closed-form derivatives, evaluated in code)

| quantity | unit | reference | source |
|---|---|---|---|
| `poly_value` | dimensionless | 5.867 | `p0^3 - 2*p0*p1 + p1^2 + 5` at (1.3, 0.7) = 2.197 - 1.82 + 0.49 + 5 |
| `poly_grad_dp0` | dimensionless | 3.67 | `d/dp0 = 3*p0^2 - 2*p1` = 5.07 - 1.4 |
| `poly_grad_dp1` | dimensionless | -1.2 | `d/dp1 = -2*p0 + 2*p1` = -2.6 + 1.4 |
| `rational_value` | dimensionless | 6.725 | `(p0^2+1)/(p1-0.3)` at (1.3, 0.7) = 2.69/0.4 |
| `rational_grad_dp0` | dimensionless | 6.5 | `d/dp0 = 2*p0/(p1-0.3)` = 2.6/0.4 |
| `rational_grad_dp1` | dimensionless | -16.8125 | `d/dp1 = -(p0^2+1)/(p1-0.3)^2` = -2.69/0.16 |

Pinned by `tests/test_autodiff_gradcheck.py` (23 tests, including 5 additional function
families — trig/atan2, hypot/sqrt, fractional power, chain rule — and structural
semantics) and independently re-derived in this case's `audit.json`.

## Ref vs got

| quantity | ref | got | rel error | gate (1e-12) |
|---|---:|---:|---:|---|
| `poly_value` | 5.867 | 5.867 | 1.5e-16 | ✔ |
| `poly_grad_dp0` | 3.67 | 3.6700000000000004 | 1.2e-16 | ✔ |
| `poly_grad_dp1` | -1.2 | -1.2000000000000002 | 1.9e-16 | ✔ |
| `rational_value` | 6.725 | 6.725000000000001 | 0.0e+00 | ✔ |
| `rational_grad_dp0` | 6.5 | 6.5 | 0.0e+00 | ✔ |
| `rational_grad_dp1` | -16.8125 | -16.812500000000004 | 2.1e-16 | ✔ |

**Verdict: PASS** — max abs rel error `2.113e-16` ≤ `1e-12` (4 orders under the gate).

## Sensitivity

1. **Machine-epsilon floor** — the `2.113e-16` error is at the level of IEEE 754
   double-precision rounding: the AD kernel is exact to machine precision.  The
   complex-step oracle (h=1e-30) is itself exact to rounding for analytic expressions,
   so the two independent paths (AD on `Dual`, complex-step on Python `complex`) agree
   to the last bit.

2. **Central-difference contrast** — the existing test
   `test_central_difference_error_floor_vs_ad` confirms that finite-difference gradients
   have a **U-shaped error curve** with no safe `h` (best `3.2e-11` at `h=1e-5`, then
   cancellation rebound to `2.7e-09` at `h=1e-10`), while AD error is exactly `0`.  This
   is why the sketch solver's `1e-10` position bound is only reachable with an exact
   Jacobian — the benchmark's stated purpose.

## Figures

| figure | path | content |
|---|---|---|
| per-component rel error vs 1e-12 gate | `docs/m32771/fig_r2_gradcheck_rel_error.png` | R2 independent-review rerun: each gradient component's relative error vs the 1e-12 gate (all ~1e-16, 4 orders under) |
| R2 gradcheck comparison | `docs/m32767/fig_r2_gradcheck.png` | round-2 comparison of AD vs complex-step oracle per component |
| central-difference vs AD | `docs/m32757/fig2_central_diff_vs_ad.png` | U-shaped finite-difference error curve (best 3.2e-11 at h=1e-5, rebound 2.7e-09 at h=1e-10) vs exact AD error — why the 1e-10 sketch bound needs an exact Jacobian |
| R1 rel-error figure | `docs/m32757/fig1_gradcheck_rel_error.png` | round-1 per-component relative error |

## Reproduction

```bash
python benchmarks/CAD-AUTODIFF-GRADCHECK/run --out runs/case_cad_autodiff_gradcheck
```

Writes `result.json` (TensorBench schema v1.0.0) and `results.json` into the output
directory, and the committed `verdict.json` into the case directory.  Runtime ~1 s.

## Limitations

- The benchmark checks two scalar expressions at one point.  The full derivative-law
  coverage (all operators `+ - * / pow sqrt sin cos atan2`, plus structural semantics)
  lives in `tests/test_autodiff_gradcheck.py`; this case is the precision-floor anchor,
  not a replacement for the test suite.
- The complex-step oracle requires the expression to be real-analytic at the evaluation
  point; the rational expression's pole at `p1 = 0.3` is outside the checked region.
