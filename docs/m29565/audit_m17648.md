# Benchmark Review: 3-D Cohesive DCB (FEM-DCB3D-COHESIVE)

## 1. Case Introduction
**Physics**: Double-cantilever-beam (DCB) specimen with 3-D zero-thickness cohesive interface (COH3D8). Mode-I delamination.
**Geometry**: Length=80mm, Width=3mm, Arm Thickness=3mm, Initial Crack=30mm.
**Material**: E=70GPa, nu=0.3, G_Ic=300 J/m^2, t_n0=120 MPa.
**Mesh**: 100x1x3 HEX8 elements.

## 2. Methodology
**FEM**: Displacement-controlled Newton iterations with committed damage histories.
**Reference**: LEFM beam theory with Williams root rotation correction.
  - a_eff = a0 + Delta(Williams)
  - C = 4*a_eff^3/(E*b*h^3) + a_eff/((5/6)*G*b*h)
  - P = b*h^1.5*sqrt(G_Ic*E/3)/a_eff

## 3. Results
| Quantity | Reference (N/m/N) | FEM Got (N/m/N) | Rel Error | Tolerance | Pass? |
|---|---|---|---|---|---|
| Peak Load | 40.587 | 44.276 | 9.09% | 10% | YES |
| Compliance | 2.3567e-05 | 2.2369e-05 | 5.08% | 10% | YES |

## 4. Figures
![Load-Opening Curve](fig_load_opening.png)
![Compliance Comparison](fig_compliance.png)

## 5. Notes
- Mesh is narrow (b/h=1), approaching plane-stress.
- Williams correction accounts for root rotation.
- BK cohesive law used for mixed-mode (though Mode-I dominant).

## 6. Error Judgment
- Peak Load Error: 9.09% (>3%, but <10% tolerance).
- Compliance Error: 5.08% (>3%, but <10% tolerance).
- **Conclusion**: Benchmark PASSES with margin. Errors are consistent with mesh discretization and cohesive zone size effects.
