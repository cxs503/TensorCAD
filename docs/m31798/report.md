# Benchmark Audit Report: CAD-GAUSS-BONNET-TOPO (m31798)

## ① Case Introduction
**Physics**: Discrete Gauss-Bonnet Theorem. For any closed triangulated surface, the sum of vertex angle defects ($2\pi - \sum \theta_{f,v}$) equals $2\pi \chi$, where $\chi$ is the Euler characteristic.
**Geometries**:
- Sphere ($\chi=2$): Radius $R=1.0$, icosphere subdivisions=4 (5120 faces).
- Torus ($\chi=0$): Major radius $R=2.0$, minor radius $r=1.0$, resolution $96 \times 96$ (18432 faces).
**Reference Values**:
- Sphere: $4\pi \approx 12.566370614359172$.
- Torus: $0.0$.

## ② Method & Implementation
- **Mesh Generation**: TensorCAD `mf.icosphere` and `mf.torus` analytic bodies.
- **Calculation**: `mesh.gauss_bonnet()` computes the sum of vertex angle defects.
- **Verification**: Independent re-run of `run.py` with strict tolerance ($1e-6$).
- **Convergence**: Tested across multiple resolutions to ensure topological invariance.

## ③ Parameters
| Body | R_m | r_m | Chi | Resolution | Vertices | Faces |
|---|---|---|---|---|---|---|
| Sphere | 1.0 | - | 2 | 64 (subdiv=4) | 2562 | 5120 |
| Torus | 2.0 | 1.0 | 0 | 96x96 | 9216 | 18432 |

## ④ Results Comparison
| Quantity | Reference | Got | Abs Error | Rel Error | Pass? |
|---|---|---|---|---|---|
| Sphere GB | 12.566370614359172 | 12.56637061435859 | 5.83e-13 | 4.64e-14 | ✅ |
| Torus GB | 0.0 | -2.23e-12 | 2.23e-12 | 2.23e-12 | ✅ |

**Verdict**: PASS. Errors are at round-off level, consistent with topological identity.

## ⑤ Convergence & Sensitivity
- **Resolution Independence**: The Gauss-Bonnet invariant is topological; errors remain at $\sim 10^{-12}$ across all tested resolutions (subdiv 2-5 for sphere, nu 32-128 for torus).
- **Sensitivity**: No drift observed. The invariant holds exactly (within floating-point precision) regardless of mesh density.

## ⑥ Failure Modes & Artifacts
- **Failure Modes**: None expected for valid closed triangulations. Degenerate meshes (non-manifold) could cause undefined behavior, but TensorCAD's analytic bodies are guaranteed valid.
- **Artifacts**:
  - `runs/case_cad_gauss_bonnet_topo/results.json`
  - `benchmarks/CAD-GAUSS-BONNET-TOPO/verdict.json`
  - `benchmarks/CAD-GAUSS-BONNET-TOPO/audit.json`
  - `docs/m31798/convergence.png`

**Audit Conclusion**: The previous run (m31790) was honest. Results are reproducible and correct. No tampering detected.
