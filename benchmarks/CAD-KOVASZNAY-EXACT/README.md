# CAD-KOVASZNAY-EXACT — Kovasznay (1948) exact NS reference fields

Benchmark: `tensorcad/kovasznay.py` (`KovasznayFlow`) reproduces the Kovasznay
(1948) exact steady 2-D incompressible Navier–Stokes velocity field at the
case-spec probe points and leaves the analytic momentum/continuity residual at
machine round-off.

| | |
|---|---|
| code | `CAD-KOVASZNAY-EXACT` |
| physics | manufactured solution: `u = 1 - e^{lam x} cos(2πy)`, `v = lam/(2π) e^{lam x} sin(2πy)`, `lam = (Re - sqrt(Re² + 16π²))/2` |
| Re | 40 (unit U, L) |
| lam | -0.9637405441957689 (quadratic residual 8.5e-14) |
| probe points | (0, 0.25), (0, 0.5), (0.5, 0.25) |
| reference | Kovasznay (1948), *Proc. Cambridge Phil. Soc.* 44(1), 58–62, doi:10.1017/S0305004100023999 |
| tolerance | rel_tol 0.02 (max abs rel err velocity over probe points) + NS residual < 1e-12 |
| verdict | **PASS** (m30945) |

## Reference vs got

| probe | component | ref (independent closed form) | got (module) | rel error |
|---|---|---|---|---|
| (0, 0.25) | u | 1.0 | 0.9999999999999999 | 1.1e-16 |
| (0, 0.25) | v | -0.15338407146682986 | -0.15338407146682986 | 0.0 |
| (0, 0.5) | u | 2.0 | 2.0 | 0.0 |
| (0, 0.5) | v | -1.878e-17 | -1.8784131216204206e-17 | 0.0 |
| (0.5, 0.25) | u | 1.0 | 1.0 | 0.0 |
| (0.5, 0.25) | v | -0.09473417152405315 | -0.09473417152405315 | 0.0 |

Worst velocity relative error **0.00e+00 %** (machine round-off); worst steady
NS momentum/continuity residual **2.11e-15** (exact solution, analytic
derivatives). Both gates inside the predeclared bar.

## How the check is built

`run.py` evaluates two independent routes so a module bug cannot hide behind its
own formula: `ref` is the closed-form Kovasznay velocity computed **in run.py**
from the published formula (lam from the quadratic, u/v from the exponentials);
`got` is `KovasznayFlow.velocity`. The NS residual uses the module's analytic
derivatives (no finite-difference stencil), so only round-off survives.

## Reproduction

```bash
python benchmarks/CAD-KOVASZNAY-EXACT/run.py --out runs/case_cad_kovasznay
python -m pytest tests/test_kovasznay.py -q   # 59 tests, ~1.5 s
```

## Limitations

* This benchmark verifies the **reference-data** side (TensorCAD's role in the
  ecosystem). The *solver* error order of a converged NS solution is a separate
  anchor (`FVM-KOVASZNAY-ORDER`) and is WITHHELD here — no flow solve is run.
* Pressure is defined only up to a constant (`p0 = 0`); compare gradients or
  differences, never absolute values.
* The domain is finite (`[-0.5, 1.5]²`); the truncation imposes Dirichlet data
  from the exact solution, the standard benchmark convention.
