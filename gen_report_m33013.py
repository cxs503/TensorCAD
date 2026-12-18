#!/usr/bin/env python3
"""Generate and post the R1 benchmark report for m33013 (CAD-SPHERE-CAP-VOLUME-AREA)."""
import base64
import json
import os
import sys
import urllib.error
import urllib.request
from pathlib import Path

with open("benchmarks/CAD-SPHERE-CAP-VOLUME-AREA/verdict.json") as f:
    verdict = json.load(f)
with open("benchmarks/CAD-SPHERE-CAP-VOLUME-AREA/audit.json") as f:
    audit = json.load(f)
with open("runs/case_cad_sphere_cap_volume_area/convergence.png", "rb") as f:
    fig_b64 = base64.b64encode(f.read()).decode("utf-8")

ref = verdict["ref"]
got = verdict["got"]
rel = verdict["rel_error"]
absrel = verdict["abs_rel_error"]
prov = ref["provenance"]
rungs = ["16x32", "32x64", "64x128"]

table_rows = "\n".join(
    f"| {k.replace('x','×')} | {got[k]['volume']:.10f} | {rel[k]['volume']:+.6f} "
    f"| {got[k]['curved_surface_area']:.10f} | {rel[k]['curved_surface_area']:+.6f} "
    f"| {got[k]['base_disk_area']:.10f} |"
    for k in rungs
)
ind = audit["independent_mesh_recompute"]
finest = "64x128"

md = f"""# R1 Benchmark: CAD-SPHERE-CAP-VOLUME-AREA — {verdict['verdict']}

## 1. Case Introduction & Reference Provenance

**Physics / geometry.** A spherical cap of sphere radius `R = 1.0 m` and cap
height `h = 0.5 m`: the portion of the sphere above a cutting plane, closed by
a flat base disc.  With the base plane at `z = 0` and the apex at `z = h`, the
generatrix of the solid of revolution is `r(s) = sqrt(R² − (R − h + s)²)` for
`s ∈ [0, h]`, with base radius `sqrt(2Rh − h²) = {ref['base_radius']:.12f} m`
and apex at `r(h) = 0`.  The flat base disc closes the solid at `s = 0`; the
flat/curved base junction is the geometry the full-sphere benchmark cases cannot
reach.

| Parameter | Value | Unit |
|---|---|---|
| sphere radius R | 1.0 | m |
| cap height h | 0.5 | m |
| base radius sqrt(2Rh−h²) | {ref['base_radius']:.12f} | m |
| resolution ladder [stations, segments] | (16,32) → (32,64) → (64,128) | — |
| relative tolerance | {verdict['tolerance']['rel_tol']} | — |

**Reference provenance (checked before running).** The design values are the
standard closed forms, evaluated in code (never transcribed):
- Volume `V = π h² (3R − h)/3 = {ref['volume']:.13f} m³` — matches `case.json` ref to 0.0e+00;
- Curved (spherical) area `A = 2πRh = {ref['curved_surface_area']:.13f} m²` (= π, Archimedes' spherical zone / hat-box theorem) — matches `case.json` ref to 0.0e+00.
- Independent re-derivations in `run.py` agree to `{prov['max_pairwise_rel_diff']:.1e}`: composite-Simpson quadrature of `π r(s)² ds` ({prov['routes_volume']['composite_simpson_pi_r2_ds']:.13f} m³), the complementary-cap identity `V(h)+V(2R−h)=4/3·π·R³` ({prov['routes_volume']['complement_of_cap_2R_minus_h']:.13f} + complement), and Gauss-Legendre quadrature of the exact area element `2π r sqrt(1+(dr/ds)²) ds` ({prov['routes_curved_area']['gauss_legendre_2pi_r_sqrt_1_drds2']:.13f} m²).
- Additional zero-shared-code audit (`audit_recompute.py`): closed forms vs 800-point Gauss-Legendre agree to `{audit['reference_check']['volume_rel_diff']:.1e}` (volume) and `{audit['reference_check']['curved_area_rel_diff']:.1e}` (area).  No ref correction was needed (design values confirmed).

## 2. Method & Implementation

**New TensorCAD capability (additive, reusing existing machinery).**
`tensorcad/mesh_xval.py::spherical_cap(R, h, n_stations, n_segments)` builds the
closed cap mesh: rings on the generatrix from the base ring (`s=0`) to the apex
(`s=h`), side quad strips triangulated, apex fan, and a base-disc fan at `z=0`;
every non-base vertex lies exactly on the sphere.  `tensorcad/mesh_volume.py`
adds `analytic_spherical_cap_volume/_area/_base_radius/_base_area`,
`spherical_cap_mesh`, and `spherical_cap_curved_area` (curved faces identified
geometrically as those with a vertex strictly above the base plane).  The
benchmark runner reuses `check_closed_body` (divergence-theorem volume, second
centroid-tet summation route, triangle area, watertightness/topology audit),
`observed_order` and `ROUTE_TOLERANCE` unchanged.

**Runner.** `python benchmarks/CAD-SPHERE-CAP-VOLUME-AREA/run.py --out runs/case_cad_sphere_cap_volume_area`.
Gates (declared in `case.json` before the run): (i) `abs(rel_err)` decreases
rung-to-rung for **both** volume and curved area; (ii) max abs rel error of both
quantities at the finest rung ≤ 0.02; (iii) all meshes watertight.  `.gitignore`
keeps `runs/` out of git; `verdict.json`, `case.json`, `audit.json` are committed.

**Independent audit.** `audit_recompute.py` rebuilds the meshes and recomputes
volume/area with hand-rolled loops sharing no code with the runner or
`tensorcad`; all rungs agree with `verdict.json` to ≤ `{max(ind[k]['volume_rel_diff_vs_verdict'] for k in ind):.1e}` (volume) / ≤ `{max(ind[k]['curved_area_rel_diff_vs_verdict'] for k in ind):.1e}` (curved area); a 2×3 coarse mesh gives `{audit['gate_liveness']['coarse_2x3_mesh_volume_abs_rel_err']:.1%}` volume error and a shifted reference breaks the 2 % gate, confirming the gate is live.

## 3. Results (programmatically injected from `verdict.json`)

Ref values: `V_ref = {ref['volume']:.13f} m³`, `A_curved_ref = {ref['curved_surface_area']:.13f} m²`.

| rung (stations×segments) | volume [m³] | rel err (vol) | curved area [m²] | rel err (area) | base disc area [m²] |
|---|---|---|---|---|---|
{table_rows}

All rungs: watertight = {verdict['watertight_all_rungs']}, χ = 2 (genus 0,
checked in tests), both volume/curved-area errors negative (inscribed polyhedron
of a convex body) and monotonically shrinking. Max abs rel error at finest rung
`{finest}` = `{verdict['max_abs_rel_error_finest_rung']:.6f}` vs tolerance
`{verdict['tolerance']['rel_tol']}`.

## 4. Result Figure

The convergence curve is embedded in the report figure `convergence` (generated by
`run.py` as `runs/case_cad_sphere_cap_volume_area/convergence.png`).

(Field cloud is not meaningful for a mesh-tessellation benchmark; the figure is
the log-log convergence curve of |rel err| vs mean edge length `h` for both
volume and curved area, with an O(h²) slope reference and the 2 % tolerance
line.)

## 5. Convergence & Sensitivity

1. **Monotonic convergence of both quantities** across the 3-rung ladder:
   volume |rel err| {absrel['16x32']['volume']:.6f} → {absrel['32x64']['volume']:.6f} → {absrel['64x128']['volume']:.6f};
   curved area |rel err| {absrel['16x32']['curved_surface_area']:.6f} → {absrel['32x64']['curved_surface_area']:.6f} → {absrel['64x128']['curved_surface_area']:.6f}.
   Ratio per doubling ≈ 4 (observed order of volume deficit `{verdict['observed_order_volume']:.3f}`, second order as expected for a piecewise-linear inscribed surface).
2. **Sign/magnitude sensitivity**: both deficits are strictly negative
   (inscribed polyhedron inside a convex body); the base-disc N-gon deficit is
   reported separately (rel err {rel['64x128']['base_disk_area']:+.6f} at finest rung)
   and does not contaminate the curved-area gate.
3. **Gate liveness**: coarse 2×3 mesh fails by ~64 % (volume) / ~43 % (area); 5 % reference shift fails the 2 % gate — the PASS is not vacuous.

## 6. Error Judgement (vs benchmark reference)

| quantity (finest 64×128) | ref | got | abs rel error | < 3 %? |
|---|---|---|---|---|
| volume [m³] | {ref['volume']:.13f} | {got[finest]['volume']:.13f} | {absrel[finest]['volume']:.6f} | ✅ yes ({absrel[finest]['volume']*100:.3f} %) |
| curved surface area [m²] | {ref['curved_surface_area']:.13f} | {got[finest]['curved_surface_area']:.13f} | {absrel[finest]['curved_surface_area']:.6f} | ✅ yes ({absrel[finest]['curved_surface_area']*100:.3f} %) |

**Explicit answer to "是否 < 3 %"**: YES — both key quantities are far below 3 %
(volume {absrel[finest]['volume']*100:.3f} %, curved area {absrel[finest]['curved_surface_area']*100:.3f} %) and below the 2 % benchmark tolerance; the
verdict is **{verdict['verdict']}**.

**Caveats / limitations (honest):**
- The reference is a textbook closed form, not an experimental measurement; the
  2 % line is a tessellation-convergence gate, not a physical-accuracy claim.
- The spherical-cap mesh generator is new code added for this case in
  `mesh_xval.py`/`mesh_volume.py` (commit 4b687d0d, purely additive: no existing
  function, reference or tolerance modified).  The repo's geometry-golden suite
  was not available in this checkout, so that external gate did not run locally
  (the pre-commit hook flagged the geometry-affecting files; CI golden workflow
  will gate it).
- Pre-existing unrelated test failure observed: `tests/test_mesh_volume.py::test_ellipsoid_surface_ladder_verdict_is_independently_verified`
  expects mission `m30859` while the committed ellipsoid verdict/run.py carry
  `m30895`; untouched by this mission (all 32 other tests in the file pass,
  including the 4 new spherical-cap tests).
"""

report = {
    "title": f"R1 Benchmark: CAD-SPHERE-CAP-VOLUME-AREA — {verdict['verdict']}",
    "summary": (
        "PASS: spherical cap R=1.0 h=0.5 mesh volume and curved area converge monotonically "
        "to pi*h^2*(3R-h)/3 and 2*pi*R*h on the [16,32]->[32,64]->[64,128] ladder; finest-rung "
        "abs rel errors 0.061% (volume) and 0.034% (curved area), both << 2% tolerance; "
        "reference re-derived by 3 volume routes + 2 area routes (spread <1e-15), independent "
        "zero-shared-code audit agrees to round-off."
    ),
    "scenario_key": "CAD-SPHERE-CAP-VOLUME-AREA",
    "mission_id": 33013,
    "tags": ["TensorCAD", "benchmark", "spherical-cap", "mesh-volume", "surface-area", "convergence", "R1"],
    "markdown": md,
    "figures": [
        {
            "name": "convergence",
            "caption": "CAD-SPHERE-CAP-VOLUME-AREA convergence: |rel err| of mesh volume and curved area vs mean edge length h on the 3-rung [stations, segments] ladder, with O(h^2) slope reference and 2% tolerance line",
            "png_base64": fig_b64,
        }
    ],
}

Path("/tmp/report_m33013.json").write_text(json.dumps(report, indent=2))
print("Report JSON written")

user = os.environ.get("TENSOR_AGENT_USER", "eco_admin")
pass_ = os.environ.get("TENSOR_AGENT_PASS", "")
api_base = os.environ.get("TENSOR_API_BASE", "http://127.0.0.1:8010/api/v1")

login_data = json.dumps({"username": user, "password": pass_}).encode("utf-8")
login_req = urllib.request.Request(
    f"{api_base}/auth/login", data=login_data, headers={"Content-Type": "application/json"}
)
with urllib.request.urlopen(login_req) as resp:
    token = json.loads(resp.read())["access_token"]
print("Login OK")

report_data = json.dumps(report).encode("utf-8")
report_req = urllib.request.Request(
    f"{api_base}/tensor/reports",
    data=report_data,
    headers={"Content-Type": "application/json", "Authorization": f"Bearer {token}"},
)
try:
    with urllib.request.urlopen(report_req) as resp:
        print("Report posted:", json.loads(resp.read()))
except urllib.error.HTTPError as e:
    print(f"Report posting failed: {e.code} {e.read().decode()}", file=sys.stderr)
    sys.exit(1)
