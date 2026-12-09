# CAD-SUBOFF-VOXEL-VOLUME — SUBOFF bare-hull SDF voxel-grid volume

## Problem

Cell-centred signed-distance (SDF) voxel-grid volume sampling of the DARPA
SUBOFF bare hull (AFF-1) must converge to the **published displacement volume
0.699211 m³** (Groves, Huang & Chang 1989, *Geometric Characteristics of DARPA
SUBOFF Models*, DTRC/SHD-1298-01) as the grid is refined.

This is a **new Regime**: every existing SUBOFF benchmark in this repo
(`CAD-SUBOFF-VOLUME`, `CAD-SUBOFF-WETTED`) integrates a *surface mesh*. Here the
quantity under test is `VoxelGrid.volume()` — the partial-fill rule
`f = clip(1/2 − s/h, 0, 1)` summed over cell-centred signed distances — which is
what a finite-volume / LBM / L2-encoder consumer actually reads from a geometry
field. The grid is *not* an approximation of the hull: every sample is the
field's own analytic distance (zero sampling error); the error is entirely the
integral of that field over cells.

## Parameters

| Item | Value |
|---|---|
| Length L | 4.356100 m |
| Max radius R | 0.254000 m |
| L/D | 8.575 |
| Cb (L×B×B circumscribed box) | 0.621989 |
| Cp | 0.791941 |
| Source | Groves, Huang & Chang 1989, DTRC/SHD-1298-01 (offset table, feet) |
| Grid rungs | `(109,13,13)` → `(218,26,26)` → `(436,52,52)` (cells per axis) |
| Sampling | cell-centred signed distance, `to_voxel_grid`, no padding |
| Quantity | `VoxelGrid.volume()` (partial-fill, m³) |

## Reference

| Quantity | Value | Source |
|---|---|---|
| displacement_volume | 0.699211 m³ | published DARPA SUBOFF bare-hull displacement, `docs/suboff.md` offset-table row (0.254000 \| 0.699211 \| 5.988264); `docs/voxel_export.md` "The published hull" |
| offset-table quadrature (cross-check) | 0.699210785 m³ | `suboff_reference_geometry()` (1e6 samples), 3.07e-7 relative to published |

Tolerance: **rel_tol 0.02** (2 %) on `max_abs_rel_err_voxel_volume_over_3_rungs`;
plus the monotonicity gate: `abs(rel_err)` must decrease rung to rung.

## Ref vs got

| Rung | cells | `volume()` (m³) | rel err | `occupied_volume()` (m³) | rel err | PASS |
|---|---|---|---|---|---|---|
| `(109,13,13)` | 18,421 | 0.700481556 | **+0.1817 %** | 0.716745640 | +2.5078 % | ✓ |
| `(218,26,26)` | 147,368 | 0.698982292 | **−0.0327 %** | 0.707469749 | +1.1812 % | ✓ |
| `(436,52,52)` | 1,178,944 | 0.699410899 | **+0.0286 %** | 0.700402222 | +0.1704 % | ✓ |

All numbers are read from `runs/case_cad_suboff_voxel/results.json`
(zero hand-transcription). Max abs rel err over the three rungs =
**0.1817 % ≤ 2 % → PASS**.

## Convergence / sensitivity

1. **Resolution ladder**: the partial-fill error falls monotonically
   +0.1817 % → −0.0372 % → +0.0286 % (abs 0.1817 % → 0.0327 % → 0.0286 %),
   i.e. the cell-centred integral converges to the published displacement as the
   grid is refined — the monotonicity gate is met.
2. **Estimator contrast**: the boolean-occupancy (`occupied_volume()`) error
   starts at +2.5078 % and ends at +0.1704 % — a cell whose centre is inside
   counts as fully solid, so it is first-order aliasing. The partial-fill rule
   beats it by a factor ~6 at the finest rung (0.0286 % vs 0.1704 %), which is
   the argument for the partial-fill estimator as the solver-facing volume.
3. **Reference independence**: the published 0.699211 m³ is reproduced by
   offset-table quadrature to 3.07e-7 relative, so the voxel error is
   attributable to the grid integration, not to the reference.

## Reproduction

```bash
python benchmarks/CAD-SUBOFF-VOXEL-VOLUME/run.py --out runs/case_cad_suboff_voxel
```

Writes `runs/case_cad_suboff_voxel/results.json` and the committed
`verdict.json`; exits non-zero when a gate breaks. Runtime ~8 s (vectorised
path; the 436×52×52 rung is 6.5 s).

## Limitations

- The grid is cell-centred with no padding (the field's own bounds), so the
  volume is the hull's displacement within `[0, L] × [−R, R] × [−R, R]` — a
  solver adding a far field must use `padding=` (interior samples stay
  bit-identical).
- `surface_area()` is deliberately not provided on the voxel path (lattice-delta
  quadrature loses −8.4 % on the SUBOFF stern taper); the mesh path
  (`to_mesh`) keeps that job.
