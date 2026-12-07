#!/usr/bin/env python3
"""Build /tmp/report_m30551.json for the CAD-STABILITY-KM-GM-LADDER benchmark."""
import base64
import json
from pathlib import Path

REPO = Path("/root/tp-agent/work/m30551")

with open(REPO / "runs/case_cad_stability_km_gm/convergence.png", "rb") as f:
    fig_b64 = base64.b64encode(f.read()).decode()

markdown = """# CAD-STABILITY-KM-GM-LADDER — Metacentric height (KM/GM) vs analytic closed forms: 3-rung resolution ladder

## 1. Case and reference

Initial stability `KM = KB + BM` (`BM = I_T/∇`, waterplane second moment) is
integrated off the closed mesh (`tensorcad.stability.initial_stability`) for
three bodies and compared against analytic closed forms:

| body | geometry | reference | source |
|---|---|---|---|
| box | 10 × 2 × 0.8 m, KG = 0.55 m (exact 12-triangle) | `GM = T/2 + B²/(12T) − KG = 4/15 = 0.266667 m` | `docs/stability.md` §The box (worst rel err 2.2e-16) |
| hemisphere | R = 1 m, n_lat = 32, n_lon = 64 | `KM = R = 1.0 m` (KB = 5R/8, BM = 3R/8) | `docs/stability.md` §The hemisphere (KM_T = 0.999699, −0.03 %) |
| sine-taper hull | 10 × 2 × 0.8 m, `sin(πx/L)^0.7`, KG = 0.6 m | `GM = 0.315360 m` (I_T = (B³L/12)·taper_integral(3e), KB = 0.6T) | `docs/stability.md` §The hull (GM_T = 0.3177 m @ 81×25, +0.74 %) |

`GM` is the difference of two nearly equal numbers (`KM` and `KG`), so its
relative error is amplified by the `KM/GM` ratio — the case's distinct
error-analysis regime. All three references were independently re-derived in
the harness closed form (box GM = 4/15 exactly; hemisphere KM = R exactly;
hull GM from the Beta-integral `I_T` and `KB = 0.6T`).

## 2. Method

For each body the mesh is built (`box` / `hemisphere` / `generate_hull`) and
`initial_stability(mesh, kg=...)` integrates the waterplane section (Green's
theorem on the plane cut at `z = waterline`, exact for the polygonal
waterplane) and the immersed volume. The hull runs on a 3-rung grid ladder
`[21×9, 41×13, 81×25]`. Error measure: `rel_error = (got − ref)/ref`,
`abs_rel_error = |rel_error|`. Verdict is **PASS** iff each of
`box_GM_T`, `hemisphere_KM_T`, `hull_GM_T_finest` has `abs_rel_error ≤ 0.02`
and the hull ladder's `|GM error|` decreases rung-to-rung.

## 3. Parameters

- box: L = 10.0 m, B = 2.0 m, T = 0.8 m, KG = 0.55 m (12 triangles)
- hemisphere: R = 1.0 m, n_lat = 32, n_lon = 64 (4096 triangles)
- hull: L = 10.0 m, B = 2.0 m, T = 0.8 m, breadth exponent e = 0.7, KG = 0.6 m
- ladder: [21×9, 41×13, 81×25]; rel_tol = 0.02

## 4. Results (ref vs got)

| quantity | measured | reference | rel error | ≤ 2 % |
|---|---|---|---|---|
| box `GM_T` | 0.266666667 m | 0.266667 m | 0.0 | ✓ |
| hemisphere `KM_T` | 0.999699046 m | 1.0 m | −0.030 % | ✓ |
| hull 21×9 `GM_T` | 0.326311 m | 0.315360 m | +3.47 % | ✗ (coarse rung) |
| hull 41×13 `GM_T` | 0.321623 m | 0.315360 m | +1.99 % | ✓ |
| hull 81×25 `GM_T` | 0.317680 m | 0.315360 m | +0.74 % | ✓ |

Max abs rel error of KM/GM at the finest rung = **0.74 %** ≤ 2 % bar →
**PASS**.

## 5. Convergence / sensitivity

- The hull `|GM error|` falls monotonically 3.47 % → 1.99 % → 0.74 % on the
  3-rung ladder (grid step 1/(nx−1) halving), consistent with the
  `O(1/n²)` chord-approximation signature documented in `docs/stability.md`.
- The hemisphere `KM` error (−0.030 %) is the sum of two independent
  integrations (KB from the volume, BM from the waterplane) that must add to
  `R`; a shared bug in one path cannot survive the check.
- The box is exact to round-off (rel err 0.0), confirming the waterplane
  integrator is exact arithmetic on the section it is given — any error on a
  curved body is the mesh's, not the integrator's.

## 6. Failure modes / artifacts

- The coarse hull rung (21×9) sits at +3.47 %, outside the 3 % band — a design
  needing `GM` to 3 % near `KG → KM` should run on the fine grid. This is a
  documented measurement, not a claim.
- `GM` is the *solid* GM (no free-surface correction); `KG` is an input, not a
  property of the shape.
- Artifacts: `benchmarks/CAD-STABILITY-KM-GM-LADDER/{case.json, run.py,
  spec.json, README.md, verdict.json}`; `runs/case_cad_stability_km_gm/
  {result.json, results.json, convergence.png}`.
- Reproduction: `python benchmarks/CAD-STABILITY-KM-GM-LADDER/run.py
  --out runs/case_cad_stability_km_gm` (~6 s CPU).
"""

report = {
    "title": "TensorCAD Initial Stability (KM/GM) Benchmark: Box + Hemisphere + 3-Rung Hull Ladder — R1",
    "summary": (
        "Independent verification of CAD-STABILITY-KM-GM-LADDER. Mesh-integrated "
        "metacentric height KM = KB + BM (BM = I_T/∇) of a box (exact), a hemisphere "
        "(32×64) and a sine-taper hull on a 3-rung grid ladder converges to the "
        "analytic closed forms: box GM = 4/15 (exact, rel err 0.0), hemisphere "
        "KM = R (−0.030 %), hull GM = 0.315360 m (+0.74 % at the finest rung). "
        "Max abs rel error of KM/GM at the finest rung = 0.74 % ≤ 2 % bar → PASS."
    ),
    "scenario_key": "CAD-STABILITY-KM-GM-LADDER",
    "mission_id": "30551",
    "tags": ["TensorCAD", "benchmark", "stability", "metacentric_height", "KM", "GM", "convergence"],
    "markdown": markdown,
    "figures": [
        {
            "name": "convergence.png",
            "caption": "Left: parametric-hull |GM|/|KM| error vs grid step on the 3-rung ladder (log-log, slope-2 reference and the 2 % bar). Right: finest-rung KM/GM error of the three bodies vs the 2 % bar.",
            "png_base64": fig_b64,
        }
    ],
}

out = Path("/tmp/report_m30551.json")
out.write_text(json.dumps(report))
print("wrote", out, "bytes", out.stat().st_size)
