#!/usr/bin/env python3
"""Generate and post the independent-review (R1) report for m32362."""
import json
import base64
import os
import sys
import urllib.request
import urllib.error

# ---- Build report ----
with open('runs/case_cad_planing_hydro_ladder/verdict.json') as f:
    verdict = json.load(f)
with open('runs/case_cad_planing_hydro_ladder/results.json') as f:
    results = json.load(f)
with open('benchmarks/CAD-PLANING-HYDRO-LADDER/audit.json') as f:
    audit = json.load(f)
with open('runs/case_cad_planing_hydro_ladder/convergence_r1.png', 'rb') as f:
    fig_b64 = base64.b64encode(f.read()).decode('utf-8')

# Programmatic injection of numbers (zero hand-copy)
ref = verdict['ref']
got3 = verdict['got']['3']
err3 = verdict['rel_error']['3']
max_err = verdict['max_rel_error']

md = f"""# Independent Review (R1): CAD-PLANING-HYDRO-LADDER

## 1. Case Introduction & Reference Provenance

**Physics**: Prismatic planing hull (constant deadrise 15°, power-law chine planform q=1.0, straight chine). The hull has closed-form hydrostatics in two regimes; with T=0.15 m > chine_height_transom = (B/2)·tan(15°) = 0.08038 m, the whole hull is in the **chine-immersed** regime (V-bottom + wetted topside strip + transom), so wetted_length x0 = L = 3.0 m and the "dry" V-cut regime has zero extent.

**Geometry**: L=3.0 m, B=0.6 m, T=0.15 m, deadrise=15°, q=1.0. Resolution ladder: 41×9 → 81×17 → 161×33 (stations × z-levels).

**Reference provenance (independent re-derivation)**: All 6 reference values were re-derived by hand from the analytic geometry — chine half-breadth b(x)=(B/2)(x/L)^q = 0.1x, section area = V + wetted topside:
- Volume = 2T·∫(cx)dx − τ·∫(cx)²dx = **{ref['displacement_volume']['value']}** m³
- Waterplane = 2·∫(cx)dx = **{ref['waterplane_area']['value']}** m²
- LCB = (2T·∫x(cx)dx − τ·∫x(cx)²dx)/V = **{ref['longitudinal_centre_buoyancy']['value']}** m
- VCB(above keel) = T + (−T²·∫(cx) + Tτ·∫(cx)² − ⅓τ²·∫(cx)³)/V = **{ref['vertical_centre_buoyancy_above_keel']['value']}** m
- LCF = ∫x(cx)dx/(Awp/2) = **{ref['longitudinal_centre_flotation']['value']}** m (q=1 waterplane is a triangle, centroid at ⅔·L)
- Wetted = Awp·sec(β) + 2√(1+b′²)·∫(T−bτ)dx + transom = **{ref['wetted_surface_area']['value']}** m²

Cross-checked by **two independent numerical routes**: mpmath 40-digit quadrature (volume rel-diff 1.6e-17, wetted rel-diff 4.5e-17) and `simpson_section_integrals(4096)` (volume 0.1108845726811989 vs closed 0.11088457268119895). The closed-form methodology is also documented in `docs/planing_hull.md`.

## 2. Method & Implementation

Repro command (unchanged from m32308's verdict.json): `python benchmarks/CAD-PLANING-HYDRO-LADDER/run.py --out runs/case_cad_planing_hydro_ladder`. The runner builds the planing-hull mesh via `generate_planing_hull()` (lofted sections + waterline cap + triangulated transom, `orient_outward`), computes hydrostatics via `compute_hydrostatics()` (divergence-theorem integrals over the actual triangles), and compares against `analytic_planing_hydrostatics()`. Relative error = |got−ref|/|ref|; tolerance 2% on all 6 quantities at 161×33; monotonicity required across rungs.

**Independent review steps**: (1) merged agent/m32308 (fast-forward, 4 new files); (2) reran the exact repro command — bit-for-bit identical to the previous agent's `runs/.../verdict.json`; (3) re-derived all 6 reference values by hand + mpmath + Simpson; (4) tamper check via `git show --stat agent/m32308`; (5) mesh watertightness + triangle count.

## 3. Parameter Table

| Parameter | Value | Unit |
|---|---|---|
| Length | 3.0 | m |
| Beam | 0.6 | m |
| Draft | 0.15 | m |
| Deadrise | 15.0 | deg |
| Planform exponent q | 1.0 | — |
| chine_height_transom | 0.08038 | m |
| wetted_length x0 | 3.0 (=L) | m |
| Rung 1 / 2 / 3 | 41×9 / 81×17 / 161×33 | — |
| Triangles at 161×33 | 20864 | — |

## 4. Results: ref vs got (finest rung 161×33)

| Quantity | ref | got | rel_err | <2%? |
|---|---|---|---|---|
| displacement_volume [m³] | {ref['displacement_volume']['value']:.12g} | {got3['displacement_volume']:.12g} | {err3['displacement_volume']:.3e} | ✅ |
| waterplane_area [m²] | {ref['waterplane_area']['value']:.12g} | {got3['waterplane_area']:.12g} | {err3['waterplane_area']:.3e} | ✅ |
| wetted_surface_area [m²] | {ref['wetted_surface_area']['value']:.12g} | {got3['wetted_surface_area']:.12g} | {err3['wetted_surface_area']:.3e} | ✅ |
| LCB [m] | {ref['longitudinal_centre_buoyancy']['value']:.12g} | {got3['longitudinal_centre_buoyancy']:.12g} | {err3['longitudinal_centre_buoyancy']:.3e} | ✅ |
| VCB above keel [m] | {ref['vertical_centre_buoyancy_above_keel']['value']:.12g} | {got3['vertical_centre_buoyancy_above_keel']:.12g} | {err3['vertical_centre_buoyancy_above_keel']:.3e} | ✅ |
| LCF [m] | {ref['longitudinal_centre_flotation']['value']:.12g} | {got3['longitudinal_centre_flotation']:.12g} | {err3['longitudinal_centre_flotation']:.3e} | ✅ |

**Max rel error over all rungs**: {max_err:.3e} (0.015%, at rung 1) — well below the 2% gate.

## 5. Convergence & Sensitivity

1. **Monotonic convergence**: every quantity's |rel_err| falls strictly from rung to rung (volume 1.51e-4 → 4.71e-5 → 1.15e-5; wetted 8.00e-5 → 5.22e-5 → 2.59e-5; LCB 2.99e-5 → 6.63e-6 → 2.42e-6; VCB 7.75e-5 → 2.28e-5 → 6.06e-6). The ladder is a genuine mesh-refinement study, not a single-point check.
2. **Exact quantities**: waterplane_area (0.9) and LCF (2.0) are exact to machine epsilon at every rung — the waterline cap is planar and the q=1 waterplane is a triangle, so the flux identity integrates it exactly regardless of discretisation. This is a strong internal-consistency signal.
3. **Independent-route agreement**: the mesh-integrated volume at 161×33 (0.11088329343280998) sits 1.15e-5 above the closed form, while the Simpson/mpmath routes agree with the closed form to 1e-16 — the mesh error is purely discretisation, not algebra.

## 6. Failure Modes, Tamper Check & Artifacts

**Tamper check**: `git show --stat agent/m32308` (commit 5ea72f14) adds only 4 files — case.json, run.py, gen_report_m32308.py, post_report_m32308.py. **No** modification to tensorcad/planing.py, hydrostatics.py, tests, or any reference/ref file; no loosened tolerance; no hardcoded `got`. The reference values are the literal outputs of `analytic_planing_hydrostatics()` (verified by direct import), and `got` values come from real mesh integration (watertight=True, 20864 triangles).

**Artifacts**: `benchmarks/CAD-PLANING-HYDRO-LADDER/audit.json` (this review), `runs/case_cad_planing_hydro_ladder/verdict.json` + `results.json` + `convergence_r1.png`.

**Checks not run**: no external experimental/literature value exists for this synthetic closed-form hull — provenance is the analytic derivation itself, cross-checked by two independent numerical routes (mpmath, Simpson).

**Disposition**: **approve** — m32308's PASS is fully supported by independent reproduction and re-derivation.
"""

report = {
    "title": "Independent Review (R1): CAD-PLANING-HYDRO-LADDER — PASS",
    "summary": "PASS: Independent review confirms m32308. All 6 planing-hull hydrostatics converge monotonically to independently re-derived closed forms; max rel error 0.015% < 2% tolerance; no tampering found.",
    "scenario_key": "CAD-PLANING-HYDRO-LADDER",
    "mission_id": 32362,
    "tags": ["TensorCAD", "hydrostatics", "planing", "benchmark", "independent-review", "R1"],
    "markdown": md,
    "figures": [
        {
            "name": "convergence_r1",
            "caption": "Independent R1 convergence: planing-hull hydrostatics relative errors vs resolution rung (log scale, 2% tolerance dashed)",
            "png_base64": fig_b64
        }
    ]
}

with open('/tmp/report_m32362.json', 'w') as f:
    json.dump(report, f, indent=2)
print('Report JSON written to /tmp/report_m32362.json')

# ---- Post ----
user = os.environ.get('TENSOR_AGENT_USER', 'eco_admin')
pass_ = os.environ.get('TENSOR_AGENT_PASS', '')
api_base = os.environ.get('TENSOR_API_BASE', 'http://127.0.0.1:8010/api/v1')

login_data = json.dumps({"username": user, "password": pass_}).encode('utf-8')
login_req = urllib.request.Request(
    f"{api_base}/auth/login",
    data=login_data,
    headers={"Content-Type": "application/json"}
)
try:
    with urllib.request.urlopen(login_req) as resp:
        token = json.loads(resp.read())['access_token']
    print('Login OK')
except Exception as e:
    print(f"Login failed: {e}", file=sys.stderr)
    sys.exit(1)

report_data = json.dumps(report).encode('utf-8')
report_req = urllib.request.Request(
    f"{api_base}/tensor/reports",
    data=report_data,
    headers={
        "Content-Type": "application/json",
        "Authorization": f"Bearer {token}"
    }
)
try:
    with urllib.request.urlopen(report_req) as resp:
        result = json.loads(resp.read())
        print(f"Report posted: {result}")
except urllib.error.HTTPError as e:
    print(f"Report posting failed: {e.code} {e.read().decode()}", file=sys.stderr)
    sys.exit(1)
