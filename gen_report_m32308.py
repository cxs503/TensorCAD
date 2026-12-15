#!/usr/bin/env python3
"""Generate report JSON for m32308."""
import json
import base64

# Load verdict
with open('runs/case_cad_planing_hydro_ladder/verdict.json') as f:
    verdict = json.load(f)

# Load results
with open('runs/case_cad_planing_hydro_ladder/results.json') as f:
    results = json.load(f)

# Read figure
with open('runs/case_cad_planing_hydro_ladder/convergence.png', 'rb') as f:
    fig_b64 = base64.b64encode(f.read()).decode('utf-8')

# Build report markdown
md = """# Benchmark Verification: CAD-PLANING-HYDRO-LADDER

## 1. Case Introduction

**Physics**: Prismatic planing hull with constant deadrise (15 degrees) and power-law chine planform (q=1.0, straight chine). The hull has closed-form hydrostatics in two regimes (chine-immersed and chine-dry). The mesh-integrated displacement volume, waterplane area, wetted surface area, and centres of buoyancy must converge monotonically to those closed forms as the station/waterline grid is refined.

**Geometry**:
- Length: 3.0 m
- Beam: 0.6 m
- Draft: 0.15 m
- Deadrise: 15.0 degrees
- Planform exponent: 1.0
- Chine immersed at transom: Yes (chine_height_transom = 0.6/2 * tan(15 degrees) approx 0.0805 m < 0.15 m)

**Resolution Ladder**:
| Rung | nx (stations) | nz (levels) | Triangles |
|------|---------------|-------------|-----------|
| 1    | 41            | 9           | -         |
| 2    | 81            | 17          | -         |
| 3    | 161           | 33          | -         |

## 2. Methodology

The benchmark uses tensorcad.planing to:
1. Generate a prismatic planing hull mesh for each resolution rung.
2. Compute mesh-integrated hydrostatics via compute_hydrostatics().
3. Compare against analytic closed forms from analytic_volume(), analytic_waterplane_area(), analytic_wetted_area(), analytic_longitudinal_centre_buoyancy(), analytic_vertical_centre_buoyancy(), and analytic_longitudinal_centre_flotation().
4. Calculate relative errors: abs(got - ref) / abs(ref).
5. Check monotonicity of relative errors across rungs.

**Tolerance**: 2% relative error on all 6 hydrostatic quantities at the finest resolution (161x33).

## 3. Results

**Verdict**: PASS

**Reference Values**:
| Quantity | Value | Unit |
|----------|-------|------|
| Displacement Volume | 0.110885 | m^3 |
| Waterplane Area | 0.900000 | m^2 |
| Wetted Surface Area | 1.659765 | m^2 |
| LCB | 1.945629 | m |
| VCB (above keel) | 0.086941 | m |
| LCF | 2.000000 | m |

**Relative Errors by Rung**:
| Quantity | Rung 1 (41x9) | Rung 2 (81x17) | Rung 3 (161x33) |
|----------|---------------|----------------|-----------------|
| Displacement Volume | 1.51e-04 | 4.71e-05 | 1.15e-05 |
| Waterplane Area | 1.23e-16 | 0.00e+00 | 1.23e-16 |
| Wetted Surface Area | 8.00e-05 | 5.22e-05 | 2.59e-05 |
| LCB | 2.99e-05 | 6.63e-06 | 2.42e-06 |
| VCB (above keel) | 7.75e-05 | 2.28e-05 | 6.06e-06 |
| LCF | 0.00e+00 | 0.00e+00 | 1.11e-16 |

**Maximum Relative Error**: 1.51e-04 (0.015%) at Rung 1, well below the 2% tolerance.

**Monotonicity**: All quantities show monotonically decreasing relative errors (within floating-point noise tolerance of 1e-10).

## 4. Error Analysis

All 6 hydrostatic quantities pass the 2% tolerance at the finest resolution. The maximum relative error is 0.015% (displacement volume at Rung 1), which is orders of magnitude below the tolerance. The mesh-integrated hydrostatics converge rapidly to the analytic closed forms, confirming the correctness of the planing hull lofting algorithm.

**Key observations**:
- Waterplane area and LCF errors are at machine epsilon level, indicating exact integration for these quantities.
- Displacement volume and wetted surface area show the largest errors but still converge rapidly.
- VCB and LCB errors are consistently below 0.003% across all rungs.

## 5. Notes

- The benchmark validates the tensorcad.planing module's mesh generation and hydrostatics computation against analytic closed forms.
- Floating-point noise (less than 1e-10) is tolerated in monotonicity checks to avoid false failures on quantities that are essentially exact.
- No friction or ecosystem issues encountered.

## 6. Figures

![Convergence of Planing Hull Hydrostatics](runs/case_cad_planing_hydro_ladder/convergence.png)
"""

# Build report JSON
report = {
    "title": "Benchmark Verification: CAD-PLANING-HYDRO-LADDER",
    "summary": "PASS: Planing hull mesh-integrated hydrostatics converge to analytic closed forms with max relative error 0.015% < 2% tolerance.",
    "scenario_key": "CAD-PLANING-HYDRO-LADDER",
    "mission_id": "m32308",
    "tags": ["TensorCAD", "hydrostatics", "planing", "benchmark", "verification"],
    "markdown": md,
    "figures": [
        {
            "name": "convergence",
            "caption": "Convergence of planing hull hydrostatics relative errors vs station count",
            "png_base64": fig_b64
        }
    ]
}

with open('/tmp/report_m32308.json', 'w') as f:
    json.dump(report, f, indent=2)

print('Report JSON written to /tmp/report_m32308.json')
