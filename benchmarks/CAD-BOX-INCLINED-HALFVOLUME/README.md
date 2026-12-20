# CAD-BOX-INCLINED-HALFVOLUME

Combined heel/trim half-volume box benchmark for TensorCAD.

## Reproduction

```bash
python benchmarks/CAD-BOX-INCLINED-HALFVOLUME/run.py --out runs/CAD-BOX-INCLINED-HALFVOLUME
```

The runner recomputes all references with an independent 80-digit Decimal
oracle, calls `tensorcad.box_inclined.box_inclined_hydrostatics`, and gates all
11 quantities with `abs(got-ref)/max(abs(ref), 1e-12) <= 1e-9`.

## Current verdict

**FAIL**. The production waterplane centroid is `(0.07519186659021485,
0.4297234839342202, 0.2556970926204215)` m instead of `(0, 0, 1)` m.
`tensorcad/box_inclined.py::submerged_box` reconstructs the centroid as
`cu*u + cv*v` and omits the plane-offset term `c*n`. Adding `c*n` recovers the
reference centroid to floating-point roundoff. The other eight non-centroid
quantities pass.

This benchmark intentionally does not modify the solver. See `verdict.json` and
`docs/m33526/report.md` for the full evidence and next-step recommendation.
