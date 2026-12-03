# Benchmark Audit: CAD-SPHERE-VOLUME-LADDER (m29668)

## 1. Case Introduction
**Mission ID:** m29668 (Independent Verification of m29655)
**Benchmark:** CAD-SPHERE-VOLUME-LADDER
**Objective:** Verify the mesh-integrated volume of a sphere converges to the analytic value $V = \frac{4}{3}\pi r^3$ as the mesh resolution increases.
**Geometry:** Sphere with radius $r=1.0$ m.
**Method:** UV-sphere parametrisation (inscribed polyhedron) with 3-rung resolution ladder.
**Tolerance:** 2% relative error on volume at the finest rung.

## 2. Methodology
**Implementation:**
- Mesh generation: `uv_sphere()` function in `run.py` creates a closed UV-sphere mesh with $N_\theta \times N_\phi$ divisions.
- Volume calculation: `tensorcad.mesh_volume` module (divergence theorem / centroid-tet summation).
- Reference: Analytic volume $V = \frac{4}{3}\pi r^3$ evaluated in code.

**Parameters:**
- Radius: 1.0 m
- Grids: [32, 16], [64, 32], [128, 64]
- Tolerance: 0.02 (2%)

**Execution:**
- Command: `python benchmarks/CAD-SPHERE-VOLUME-LADDER/run.py --out runs/case_cad_sphere_volume_ladder`
- Environment: TensorCAD repository, local execution.

## 3. Results
| Rung | Grid ($N_\theta \times N_\phi$) | Mesh Volume (m³) | Abs Rel Error | Pass? |
|------|----------------------------------|-------------------|---------------|-------|
| 1    | 32 × 16                          | 4.072129          | 2.785%        | -     |
| 2    | 64 × 32                          | 4.159420          | 0.701%        | -     |
| 3    | 128 × 64                         | 4.181435          | 0.176%        | ✅    |

**Analytic Reference:** 4.1887902047863905 m³
**Observed Convergence Order:** 1.979 (consistent with theoretical $O(h^2)$ for inscribed polyhedra)

## 4. Verification & Error Analysis
- **Reference Check:** Analytic volume verified via two independent derivations ($4/3\pi r^3$ and cylinder formula). Match to machine precision.
- **Tamper Check:** No evidence of tolerance relaxation or reference value modification. `verdict.json` matches independent run output.
- **Error Judgment:** Finest rung error (0.176%) is well within the 2% tolerance. **Result: PASS (<3% threshold met).**

## 5. Convergence & Sensitivity
- **Monotonicity:** Volume error decreases monotonically with refinement (2.785% → 0.701% → 0.176%).
- **Convergence Rate:** Observed order 1.979 confirms second-order convergence, as expected for piecewise-linear approximation of a convex body.
- **Sensitivity:** The UV-sphere mesh is an inscribed polyhedron, so volume is strictly underestimated. Error scales with $h^2$.

## 6. Limitations & Artifacts
- **Limitations:** UV-sphere parametrisation has pole singularities, but volume integration remains robust.
- **Artifacts:**
  - `runs/case_cad_sphere_volume_ladder/results.json`
  - `runs/case_cad_sphere_volume_ladder/convergence.png`
  - `benchmarks/CAD-SPHERE-VOLUME-LADDER/verdict.json`
  - `benchmarks/CAD-SPHERE-VOLUME-LADDER/audit.json`

**Verdict: PASS**
