# CAD-VOXEL-TORUS-VOLUME — Torus occupancy-lattice (voxel) volume vs Pappus

## Problem

Voxelized solid measurement of a torus (major radius **R = 2.0 m**, minor
radius **r = 0.8 m**): `tensorcad.voxel_solid.solid_lattice` casts one ray per
column through a uniform-grid spatial index and fills the interior *spans* by
ray-crossing **parity** (cell-centre occupancy), giving

```
V_voxel = occupied_cells * actual_cell_volume
```

on a three-rung uniform-spacing ladder (0.0583 / 0.0292 / 0.0146 m, halving).
The ladder must converge to the **Pappus centroid-theorem closed form**

```
V = (2*pi*R) * (pi*r^2) = 2*pi^2*R*r^2 = 25.266187266788762 m^3
```

This is a **new Regime**: every existing torus benchmark in this repo
(`CAD-TORUS-VOLUME-LADDER`, `CAD-TORUS-SURFACE-LADDER`) integrates a *surface
mesh* via the divergence theorem. Here the quantity under test is the
occupancy-lattice (voxel) volume — a first-order, cell-centre parity fill that
is what a finite-volume / LBM / L2-encoder consumer actually reads from a
geometry field. The existing voxel case (`CAD-SUBOFF-VOXEL-VOLUME`) is a
partial-fill SDF grid on the SUBOFF hull; this case is the boolean-occupancy
parity-fill route on a closed analytic solid.

## Parameters

| Item | Value |
|---|---|
| Major radius R | 2.0 m |
| Minor radius r | 0.8 m |
| Mesh | `tensorcad.mesh_volume.torus_mesh(R=2.0, r=0.8, nu=128, nv=64)` → `tensorcad.geometry.Mesh` (8,192 verts / 16,384 tris) |
| Spacing rungs | 0.0583 → 0.0292 → 0.0146 m (nominal, halving) |
| Volume rule | `occupied_cells * spacing^3` (uniform cubic cells via `spacing=`; actual cell volume used) |
| Ray axis | x (one ray per column, parity span fill) |
| Quantity | `torus_volume` (m³) |

## Reference

| Quantity | Value | Source |
|---|---|---|
| torus_volume | 25.266187266788762 m³ | Pappus centroid theorem: `V = (2*pi*R)*(pi*r^2) = 2*pi^2*R*r^2` at R=2.0, r=0.8; matches `tensorcad.mesh_volume.analytic_torus_volume(2.0, 0.8)` to 1e-15 |
| shell-method quadrature (cross-check) | 25.266246350125293 m³ | independent midpoint-rule quadrature of `V = ∫∫_D 2*pi*x dA` over the generating disk (N=4000, no closed form used), rel 2.3e-6 |
| 3-D Monte Carlo (cross-check) | 25.273606041599997 m³ | 2e7 samples in the bounding box (seed 42), rel +2.9e-4 (~1.5 SE) |

Tolerance: **rel_tol 0.02** (2 %) on `max_abs_rel_error` over the three rungs.
No monotonicity gate: parity fill is first-order with sign-random
straddling-cell contributions, so `|rel_err|` need not decrease rung to rung.

## Ref vs got

| Rung | nominal spacing (m) | shape | cells | solid cells | `V_voxel` (m³) | rel err | PASS |
|---|---|---|---|---|---|---|---|
| 1 | 0.0583 | (96, 96, 27) | 248,832 | 125,298 | 25.26585185185185 | **−1.33e-5** | ✓ |
| 2 | 0.0292 | (192, 192, 55) | 2,027,520 | 1,019,968 | 25.24163232323232 | **−9.72e-4** | ✓ |
| 3 | 0.0146 | (384, 384, 110) | 16,220,160 | 8,154,095 | 25.22415751262626 | **−1.66e-3** | ✓ |

All numbers are read from `runs/case_cad_voxel_torus_volume/results.json`
(zero hand-copy). Max abs rel err over the three rungs =
**1.663e-3 ≤ 2 % → PASS**.

## Convergence / sensitivity

1. **Resolution ladder**: the parity-fill error is −1.33e-5 → −9.72e-4 →
   −1.66e-3 (abs 1.33e-5 → 9.72e-4 → 1.66e-3), i.e. every rung sits within
   the 2 % gate and the finest rung is 0.166 % from the Pappus closed form.
   `|rel_err|` is **not monotone** (1.3e-5 → 9.7e-4 → 1.7e-3): parity fill is
   first-order with sign-random straddling-cell contributions, so no
   monotonicity gate is applied — the O(h) worst-case bound `A*h/2 = 0.461 m³`
   (1.823e-2 rel) at the finest rung is respected.
2. **Cross-regime contrast**: the same 128×64 mesh integrated by the
   divergence theorem gives 25.215490432411684 m³ (rel **−2.007e-3**) — the
   triangulated mesh lies slightly *inside* the analytic torus (chord error).
   The voxel parity-fill route (rel −1.66e-3 at the finest rung) and the
   independent direct analytic-surface occupancy test (rel +2.16e-4, see
   `audit_recompute.json`) straddle the reference from both sides and agree at
   the ~2e-3 level, corroborating the measurement.
3. **Reference independence**: the Pappus closed form is reproduced by
   shell-method midpoint quadrature to 2.3e-6 and by 3-D Monte Carlo to 2.9e-4
   (within ~1.5 SE), so the voxel error is attributable to the grid
   integration, not to the reference.

## Reproduction

```bash
python benchmarks/CAD-VOXEL-TORUS-VOLUME/run.py --out runs/case_cad_voxel_torus_volume
```

Writes `runs/case_cad_voxel_torus_volume/result.json` (TensorBench
benchmark-result schema v1.0.0) and `results.json` (per-rung detail), plus the
committed `verdict.json`; exits non-zero when a gate (or the reference
cross-check) breaks. Runtime ~20 s total (finest rung 15.5 s).

## Figures

- `fig1_convergence.png` — `|rel_err|` vs actual spacing, log-log, with the 2 %
  gate line and the O(h) worst-case bound `A*h/2` for scale.
- `fig2_occupancy_slice.png` — z=0 occupancy slice of the finest rung
  (staircase boundary of the parity fill).

Regenerate with `python benchmarks/CAD-VOXEL-TORUS-VOLUME/gen_fig.py`.

## Limitations

- The grid is cell-centred with no padding (the mesh's own bounds), so the
  volume is the torus within the mesh bounding box; a solver adding a far field
  must use `padding=` (interior samples stay bit-identical).
- The parity-fill route is first-order: `|rel_err|` is not monotone on this
  ladder, so the case gates on the 2 % tolerance only, not on convergence
  order. The observed log-log slopes (−6.19 rung1→2, −0.78 rung2→3) are
  informational, not gated.
- `surface_area()` is deliberately not provided on the voxel path (lattice-delta
  quadrature is not the subject of this case); the mesh path keeps that job.
