# Benchmark Audit Report: CAD-S60-BULB-VOLUME-LADDER (R1 Independent Verification)

## 1. Case Introduction
**Mission ID**: m30790 (Independent Verification of m30761)
**Case Code**: CAD-S60-BULB-VOLUME-LADDER
**Physics**: Mesh-integrated submerged volume of a Series 60 bulbous-bow (half-spheroid) must converge monotonically to the closed-form volume as the mesh is refined.
**Geometry**: Half-spheroid with semi-axis $a = 1.0$ m (longitudinal) and transverse radius $b = 0.3$ m. Fully submerged (waterline offset = $b$).
**Closed-Form Reference**: $V = \frac{2}{3} \pi a b^2 = \frac{2}{3} \pi (1.0) (0.3)^2 \approx 0.18849555921538755$ m³.
**Tolerance**: Relative error at the finest rung must be $\le 2\%$.
**Resolution Ladder**: 3 rungs with $(n_\theta, n_u)$ = (24, 16), (48, 32), (96, 64).

## 2. Methodology
The benchmark runner (`run.py`) performs the following steps:
1.  **Reference Verification**: Computes the reference volume in three independent ways:
    *   Direct formula: $(2/3) \pi a b^2$.
    *   Module function: `bulb_volume(a, b, h=b)`.
    *   Hull object: `series60_bulb(p).volume`.
    All three must agree to within $10^{-15}$ relative error.
2.  **Mesh Generation**: Uses `tensorcad.series60.build_bulb_mesh` to generate the half-spheroid mesh at each rung.
3.  **Volume Measurement**: Uses `tensorcad.mesh_volume.check_closed_body` to compute the mesh-integrated volume via the divergence theorem and a centroid-tet summation route.
4.  **Gates**:
    *   **Monotonicity**: Absolute relative error must decrease from rung to rung.
    *   **Inscribed Polyhedron**: All volume errors must be negative (mesh lies inside the bulb).
    *   **Tolerance**: Finest rung relative error $\le 2\%$.
    *   **Observed Order**: Should approach $O(h^2)$ for a piecewise-linear inscribed polyhedron.

## 3. Parameters
| Parameter | Value |
|-----------|-------|
| $a$ (semi-axis) | 1.0 m |
| $b$ (radius) | 0.3 m |
| Reference Volume | 0.18849555921538755 m³ |
| Tolerance | 2% |
| Grids | (24, 16), (48, 32), (96, 64) |

## 4. Results
| Rung | Grid ($n_\theta \times n_u$) | Faces | Volume (m³) | Rel. Error | Abs. Rel. Error |
|------|-------------------------------|-------|-------------|------------|-----------------|
| 1 | 24 × 16 | 768 | 0.185588 | -1.54% | 1.54% |
| 2 | 48 × 32 | 3072 | 0.187760 | -0.39% | 0.39% |
| 3 | 96 × 64 | 12096 | 0.188309 | -0.10% | 0.10% |

**Verdict**: **PASS**
*   Monotonicity: **True** (1.54% > 0.39% > 0.10%)
*   All Errors Negative: **True** (inscribed polyhedron)
*   Finest Rung Error: **0.099%** < 2% tolerance
*   Observed Order: **1.964** (close to theoretical $O(h^2)$)

## 5. Convergence and Sensitivity
The volume error decreases monotonically with mesh refinement, confirming the correctness of the mesh generation and volume integration. The observed convergence order of 1.964 is consistent with the theoretical second-order convergence expected for a piecewise-linear approximation of a curved surface (half-spheroid). The volume deficit is strictly negative, as expected for an inscribed polyhedron.

## 6. Failure Modes and Artifacts
*   **Failure Modes**: If the mesh were not watertight, the divergence theorem would fail. The code explicitly checks for watertightness and topological closure. If the waterline were not fully submerged, the volume formula would be different. The code verifies `waterline_offset >= radius`.
*   **Artifacts**:
    *   `runs/case_cad_s60_bulb_ladder/results.json`: Full run results.
    *   `runs/case_cad_s60_bulb_ladder/convergence.png`: Convergence plot.
    *   `benchmarks/CAD-S60-BULB-VOLUME-LADDER/verdict.json`: Verdict summary.
    *   `benchmarks/CAD-S60-BULB-VOLUME-LADDER/audit.json`: This audit report.

**Tamper Check**: `git diff main...HEAD` shows only additions. No modifications to reference values, tolerances, or test logic. Reference value is computed in code.
