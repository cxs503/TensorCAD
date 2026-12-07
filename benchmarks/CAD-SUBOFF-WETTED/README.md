# CAD-SUBOFF-WETTED — SUBOFF bare-hull mesh-integrated wetted surface area

## Problem

Mesh-integrated wetted surface area of the DARPA SUBOFF bare hull
(L = 4.3561 m, R = 0.2540 m, L/D = 8.575) must reproduce the published
experimental wetted area of **5.998 m²** (Groves, Huang & Chang 1989,
*Geometric Characteristics of DARPA SUBOFF Models*, DTRC/SHD-1298-01).

The hull is an axisymmetric body of revolution built from the published
four-segment offset table (bow / parallel midbody / stern taper / stern cap),
implemented as an analytic signed-distance field (`tensorcad/suboff.py`).
The mesh is produced by the `examples/suboff` pipeline — analytic SDF →
`to_mesh` at the example's default resolutions (coarse `(109,13,13)`, fine
`(218,26,26)`, `margin=2`) — and the wetted area is the mesh-integrated
surface area reported by the sampled field.

## Parameters

| Item | Value |
|---|---|
| Length L | 4.356100 m |
| Max radius R | 0.254000 m |
| L/D | 8.575 |
| Source | Groves, Huang & Chang 1989, DTRC/SHD-1298-01 (offset table, feet) |
| Mesh rungs | `(109,13,13)` coarse, `(218,26,26)` fine (cells per axis, `margin=2`) |
| Quantity | wetted surface area of the bare hull (m²) |

## Reference

| Quantity | Value | Source |
|---|---|---|
| wetted_surface_area | 5.998 m² | published experimental wetted area, `docs/suboff.md` (Groves, Huang & Chang 1989) |
| analytic offset-table wetted area (cross-check) | 5.988264 m² | `suboff_reference_geometry()` quadrature (−0.162 % vs experimental) |

Tolerance: **rel_tol 0.02** (2 %) on `wetted_surface_area`.

## Ref vs got

| Rung | Mesh area (m²) | vs experimental | vs analytic | PASS |
|---|---|---|---|---|
| `(109,13,13)` | 5.966293 | 0.53 % | 0.37 % | ✓ |
| `(218,26,26)` (default) | 5.984292 | **0.23 %** | 0.07 % | ✓ |

All numbers are read from `runs/case_cad_suboff_wetted/results.json`
(zero hand-transcription). The fine (default) rung is the primary judgment:
**0.23 % ≤ 2 % → PASS**.

## Convergence / sensitivity

1. **Resolution ladder**: coarse → fine shrinks the mesh-vs-experimental error
   from 0.53 % to 0.23 % and the mesh-vs-analytic error from 0.37 % to 0.07 % —
   the mesh-integrated area converges toward the analytic offset-table value,
   which itself sits −0.162 % below the experimental figure (the residual is
   the published radius-convention difference, not a discretisation artefact).
2. **Topology**: both rungs are watertight, edge-manifold, Euler = 2 (genus
   zero), so the area integral is over a closed valid shell — no open-boundary
   leakage contributes to the error.

## Reproduction

```bash
python benchmarks/CAD-SUBOFF-WETTED/run.py --out runs/case_cad_suboff_wetted
```

Writes `runs/case_cad_suboff_wetted/results.json` and the committed
`verdict.json`. Runtime ≈ 10 s (coarse 1.6 s + fine 8.7 s) on one core.

## Limitations

- The mesh stops short of the two zero-area tips (bow sharp point, stern
  ellipse pole) by about one local cell; the area error stays < 0.6 % because
  there is almost no area there (reported in `docs/suboff.md`, not smoothed).
- This case verifies the *shape* (wetted area), not any flow/hydrodynamic
  prediction.
