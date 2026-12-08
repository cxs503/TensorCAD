# CAD-WIGLEY-WP-INERTIA-LADDER

**Wigley hull waterplane inertia (I_T, I_L) vs exact rational closed forms: 3-rung resolution ladder**

## Problem

The classic Wigley parabolic hull (`y(x,w) = (B/2)(1 - |2x/L - 1|^n)(1 - (w/T)^m)`,
`n = m = 2`) has exact rational hydrostatic coefficients. The existing
`CAD-WIGLEY-HYDRO-LADDER` case covers the *first-moment* family (volume,
waterplane area, VCB, Cb/Cm/Cp). This case covers the **second-moment** family —
the waterplane inertia:

- **I_T** (transverse, about the centreline) = `∫ y² dA` = `4·L·B³/105`
- **I_L** (longitudinal, about the centre of flotation) = `∫ (x−L/2)² dA` = `B·L³/30`

The waterplane inertia is a higher-order quantity than the volume/area/VCB
ladder: it integrates the *cube* of the half-breadth (so the Beta integral
carries `3n`, not `n`), and it sets the metacentric radius `BM = I/∇` — the
quantity a transverse-stability (KM/GM) calculation actually feeds on.

## Parameters

| symbol | value | meaning |
|---|---|---|
| L | 10.0 m | length |
| B | 1.5 m | beam |
| T | 0.6 m | draft |
| n | 2 | longitudinal exponent |
| m | 2 | vertical exponent |
| grids | 81×21, 161×41, 321×81 | station × waterline levels |
| rel_tol | 0.02 | acceptance: max abs rel err @ 321×81 |

## Reference (with provenance)

| quantity | value | unit | source |
|---|---|---|---|
| I_T | 1.2857142857142856 | m⁴ | `tensorcad/wigley.py::analytic_waterplane_inertia(10.0,1.5,2.0)` — hand-derived Beta integral `K(n)=1−3/(n+1)+3/(2n+1)−1/(3n+1)`, `K(2)=16/35`, `I_T=(B³L/12)K` |
| I_L | 49.999999999999986 | m⁴ | `tensorcad/wigley.py::analytic_waterplane_inertia_longitudinal(10.0,1.5,2.0)` — `I_L=(BL³/4)(1/3−1/(n+3))`, bracket `2/15` at n=2 |

Both are **independently re-derived** in the harness by composite-Simpson
quadrature of the *analytic half-breadth* (not the mesh, not the closed-form
Beta integral): agreement 1e-15 relative (see `verdict.json`
`reference_consistency.independent_quadrature`).

## Ref vs got

| grid | I_T got | I_T rel err | I_L got | I_L rel err |
|---|---|---|---|---|
| 81×21 | 1.285245609 | 3.65e-04 | 49.986979980 | 2.60e-04 |
| 161×41 | 1.285597103 | 9.11e-05 | 49.996744843 | 6.51e-05 |
| 321×81 | 1.285684989 | 2.28e-05 | 49.999186201 | 1.63e-05 |

All values within rel_tol = 0.02; **monotonic** decrease rung-to-rung for both
quantities. Derived `BM_T = I_T/∇` at the finest rung = 0.321437 m vs the
analytic `3B²/(35T) = 0.321429 m` (rel err 2.6e-5).

## Reproduction

```bash
python benchmarks/CAD-WIGLEY-WP-INERTIA-LADDER/run.py --out runs/case_cad_wigley_wp_inertia_ladder
```

Writes `result.json` + `results.json` into the output dir and the committed
`verdict.json` into the case dir. Runtime ~5 s (3 rungs, 321×81 finest).

## Limitations

- The mesh route integrates the *sampled* loft (piecewise-linear stations), so
  the second-moment error is dominated by the station spacing near the
  shoulders; the observed order is ~4 (error ×4 per ×2 refinement), consistent
  with a smooth integrand on a uniform ladder.
- The reference is the exact closed form of the *analytic* surface; a mesh that
  does not sample the analytic half-breadth exactly (e.g. a NURBS
  reconstruction) would need its own reference.
