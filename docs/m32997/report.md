# Benchmark Audit Report: CAD-HEXPRISM-VOLUME (m32997)

## 1. Case Introduction
**Objective**: Verify the mesh volume of a regular hexagonal prism against the closed-form analytical solution.
**Geometry**: Regular hexagonal prism with side length $s=1.0$ m and height $h=2.0$ m.
**Analytical Formula**: $V = \frac{3\sqrt{3}}{2} s^2 h = 3\sqrt{3} \approx 5.196152422706632 \text{ m}^3$.
**Tolerance**: Relative error $\le 10^{-9}$.

## 2. Methodology
The benchmark (`run.py`) performs the following checks:
1.  **Reference Verification**: Independently calculates the exact volume using three methods (closed-form, 6 equilateral triangles, shoelace area of section) and compares with `case.json`.
2.  **Mesh Volume Calculation**: Computes volume using two independent numerical routes:
    *   Divergence theorem (`total_signed_volume`).
    *   Centroid-tetrahedra summation (`volume_by_tet_centroid`).
3.  **Watertightness Audit**: Checks for open edges, non-manifold edges, duplicate faces, and winding conflicts. Verifies Euler characteristic $\chi=2$.
4.  **Invariance Controls**: Verifies volume invariance under rotation (17°), translation, x0 offset, and reversed winding.
5.  **Falsification Control**: Confirms that a 1% radial perturbation of a vertex changes the volume significantly ($>10^{-9}$) while matching the perturbed polygon's own area.

## 3. Parameters
| Parameter | Value | Unit |
|-----------|-------|------|
| Side length ($s$) | 1.0 | m |
| Height ($h$) | 2.0 | m |
| Number of sides | 6 | - |
| Tolerance (rel) | $10^{-9}$ | - |

## 4. Results
| Quantity | Reference (m³) | Got (m³) | Rel. Error | Pass? |
|----------|----------------|----------|------------|-------|
| Volume | 5.196152422706632 | 5.196152422706635 | $5.13 \times 10^{-16}$ | ✅ |
| Route Agreement (Div vs Tet) | - | - | $0.00 \times 10^{00}$ | ✅ |
| Watertightness | - | - | 0 open edges, $\chi=2$ | ✅ |
| Invariance (Max) | - | - | $0.00 \times 10^{00}$ | ✅ |
| Falsification (Perturbed) | - | - | $3.33 \times 10^{-03}$ vs Hex | ✅ |

**Verdict**: **PASS**

## 5. Convergence & Sensitivity
*   **Route Agreement**: The divergence theorem and centroid-tetrahedra methods agree to machine precision ($0.0$ relative error), confirming the robustness of the volume integrator.
*   **Invariance**: The volume is invariant under rotation, translation, and coordinate offset (error $< 10^{-12}$), confirming the mesh generation and integration are coordinate-system independent.
*   **Falsification**: The 1% vertex perturbation changes the volume by $3.33 \times 10^{-3}$, which is well above the tolerance, proving the integrator is sensitive to geometric changes and not "geometry-blind".

## 6. Failure Modes & Artifacts
*   **Tamper Check**: No evidence of reference value manipulation or tolerance relaxation in the git history.
*   **Artifacts**:
    *   `runs/case_cad_hexprism_volume/results.json`
    *   `runs/case_cad_hexprism_volume/verdict.json`
    *   `runs/case_cad_hexprism_volume/geometry.png`
    *   `runs/case_cad_hexprism_volume/error_comparison.png`
