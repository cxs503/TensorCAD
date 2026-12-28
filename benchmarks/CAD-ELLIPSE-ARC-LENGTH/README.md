# CAD-ELLIPSE-ARC-LENGTH

Perimeter of the exact rational-quadratic NURBS ellipse (a=1.0 m, b=0.6 m,
e=0.8) against the complete elliptic integral of the second kind:
`perimeter = 4*a*E(e) = 5.105399772679625 m` (mpmath, 50 digits).

* **Measured capability** — `tensorcad.nurbs.NURBSCurve.arc_length(order)` on
  the ellipse built by affinely scaling the control points of
  `circle_curve(1.0, arcs=4)` by `(a, b)` (weights untouched; exact by NURBS
  affine invariance, Piegl & Tiller 4.2.2 — the same construction as
  `tensorcad.dg_handoff.ellipse_contract`).
* **Documented cross-check** — `tensorcad.dg_handoff.ellipse_perimeter(a, b,
  order)`, an independent trigonometric parametrisation `(A cos t, B sin t)`.
* **Reference** — `4*a*E(e)`, re-derived in-run by four independent routes
  (mpmath 50-digit `ellipe`, `scipy.special.ellipe`, direct definition
  quadrature of `sqrt(1 - e^2 sin^2 theta)`, in-repo `ellipse_perimeter`
  at order 48).
* **Bar** — `rel_error = |got - ref| / |ref| <= 1e-4` at every rung of the
  Gauss-Legendre order ladder [8, 16, 24, 32].

Run:

```bash
python benchmarks/CAD-ELLIPSE-ARC-LENGTH/run.py --out runs/case_cad_ellipse_arc_length
```

Writes `verdict.json` (this directory), `results.json` and the convergence
figure under `--out`. Expected outcome: superexponential convergence
(order 8 ~4e-9, round-off saturation <=4e-16 from order 16) — PASS.
