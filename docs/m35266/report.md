# BENCH-CAD-SUBOFF-FULL-VOLUME: Independent Review R1

## ① Case Introduction
**Physical Background**: DARPA SUBOFF full configuration (bare hull + sail + cruciform fins, min-union). The multi-body boolean union of the AFF-1 hull with the AFF-8 sail and stern fins must conserve volume against the closed-form quadrature of the published sections. This is a partial-overlap union regime absent from the bare-hull SUBOFF cases.
**Geometry**: 
- Hull: AFF-1 (DTRC/SHD-1298-01)
- Sail: AFF-8
- Fins: Four stern fins
**Parameters**:
| Parameter | Value |
|---|---|
| Reference Volume | 0.70754064 m³ |
| Tolerance (rel_tol) | 0.02 (2%) |
| Voxel Grid Rung 1 | 218 × 26 × 38 |
| Voxel Grid Rung 2 | 436 × 52 × 76 |

## ② Methodology
**Method**: Voxelization of the implicit `SuboffFullField` (min-union of hull, sail, and fin SDFs) followed by cell-centred partial-fill volume calculation via `to_voxel_grid` + `VoxelGrid.volume()`.
**Toolchain**: TensorCAD (`SuboffFullField`, `to_voxel_grid`, `VoxelGrid`), Python 3.x.
**Key Settings**: Two-rung voxel ladder (coarse to fine). Independent reference cross-check performed inside `run.py` via `suboff_appendage_volumes()` (quadrature over published sections).

## ③ Calculation Results
| Rung | Resolution | Volume (m³) | Rel Error | Status |
|---|---|---|---|---|
| 1 | 218×26×38 | 0.708942223 | 0.1981% | PASS |
| 2 | 436×52×76 | 0.708101792 | 0.0793% | PASS |
| **Max Rel Error** | | | **0.1981%** | **PASS** |

**Reference Cross-Check**: Independent section quadrature gives 0.70754064 m³ vs case ref 0.70754064 m³ (rel diff 3.149e-09, quadrature self-convergence 6.028e-05). The designed value stands.

## ④ Result Figures
No field contour plots or comparison curves are applicable for this volume-conservation benchmark. The result is a scalar volume comparison against a closed-form reference.

## ⑤ Notes
**Pitfalls/Limitations**: 
- The voxel volume is a first-order approximation of the true implicit volume. The error decreases monotonically with grid refinement (0.1981% -> 0.0793%), confirming convergence.
- The `occupied_volume` (hard cell counting) shows higher error (+0.3453% / +0.1619%) but is not gated, as it represents a different discretisation strategy.
- The partial-overlap union regime (appendages buried inside the hull) is correctly handled by the min-union of implicit fields.

**Applicable Scope**: TensorCAD `SuboffFullField` volume conservation for multi-body boolean unions with partial overlap.

## ⑥ Error Judgment
| Quantity | Baseline | Error | <3%? |
|---|---|---|---|
| Rung 1 Volume | 0.70754064 m³ | 0.1981% | ✅ Yes |
| Rung 2 Volume | 0.70754064 m³ | 0.0793% | ✅ Yes |
| Max Rel Error | 0.70754064 m³ | 0.1981% | ✅ Yes |

All key quantities are well within the 3% threshold. The benchmark passes with a comfortable margin (0.1981% vs 2% tolerance).

**Independent Verification**: Re-run on `agent/m35266` reproduces results exactly. No tampering detected in `git diff main...HEAD`.
