# Benchmark Audit Report: CAD-VOXEL-ELLIPSOID-VOLUME (m32871)

## 1. Case Introduction
**Mission ID**: m32871 (Independent Audit of m32866)
**Case**: Triaxial ellipsoid SDF voxel-grid partial-fill volume vs analytic volume.
**Geometry**: Triaxial ellipsoid with semi-axes $a=1.0\,\text{m}, b=0.7\,\text{m}, c=0.5\,\text{m}$.
**Analytic Volume**: $V_{\text{analytic}} = \frac{4}{3}\pi abc = 1.4660765716752366\,\text{m}^3$.
**Method**: Cell-centred signed-distance partial-fill volume (`VoxelGrid.volume()`) on a voxel grid.
**Goal**: Verify that the voxel volume converges to the analytic volume as the grid is refined, and that the relative error is within tolerance ($2\%$).

## 2. Methodology
**Independent Re-run**:
- Merged previous branch `agent/m32866` into `agent/m32871`.
- Executed `python benchmarks/CAD-VOXEL-ELLIPSOID-VOLUME/run.py --out runs/case_cad_voxel_ellipsoid`.
- Verified reference value independently: `tensorcad.analytic_solids.ellipsoid_volume` and `tensorcad.mesh_volume.analytic_ellipsoid_volume` both yield $1.4660765716752366\,\text{m}^3$.
- Checked for tampering: `git diff main...HEAD` shows only new files added by m32866. No modifications to existing code or configuration.

**Convergence Ladder**:
- 3 rungs: $N=41, 81, 161$ (resolution along longest axis).
- Metrics: `volume_m3`, `rel_error_volume`, `occupied_volume_m3`.

## 3. Parameters
| Parameter | Value |
|---|---|
| Semi-axes (m) | $1.0, 0.7, 0.5$ |
| Analytic Volume (m³) | $1.4660765716752366$ |
| Tolerance (rel) | $0.02$ ($2\%$) |
| Grid Resolutions | $41, 81, 161$ |

## 4. Results
| Rung | Resolution | Volume (m³) | Rel. Error | Status |
|---|---|---|---|---|
| 1 | 41 | 1.467089173 | $6.91 \times 10^{-4}$ | PASS |
| 2 | 81 | 1.466334904 | $1.76 \times 10^{-4}$ | PASS |
| 3 | 161 | 1.466157103 | $5.49 \times 10^{-5}$ | PASS |

**Convergence**:
- Max abs rel error: $6.91 \times 10^{-4}$ (well within $2\%$ tolerance).
- Monotonicity: Yes ($6.91 \times 10^{-4} \to 1.76 \times 10^{-4} \to 5.49 \times 10^{-5}$).
- Convergence rate: $\approx 3.9\times$ and $3.2\times$ per 2x refinement (consistent with 2nd-order partial-fill rule).

## 5. Convergence & Sensitivity
- **Convergence**: The error decreases monotonically with grid refinement, confirming the correctness of the voxel integration.
- **Sensitivity**: The error is dominated by the curvature bias of the plane-cut partial-fill rule on the smooth ellipsoid surface. The anisotropic cell sizes (due to bounding box $2.0 \times 1.4 \times 1.0$) contribute to the error magnitude but do not break convergence.

## 6. Failure Modes & Artifacts
- **Failure Modes**: None detected. The test is robust.
- **Artifacts**:
  - `runs/case_cad_voxel_ellipsoid/results.json`
  - `benchmarks/CAD-VOXEL-ELLIPSOID-VOLUME/audit.json`

## 7. Verdict
**PASS**. The independent re-run confirms the results of m32866. No tampering detected. The voxel volume converges to the analytic volume within the specified tolerance.
