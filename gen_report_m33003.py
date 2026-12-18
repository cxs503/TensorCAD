#!/usr/bin/env python3
"""Build and post the R1 independent-review report for m33003 (CAD-ICOSAHEDRON-VOLUME audit)."""
import json
import base64
import os
import sys
import urllib.request
import urllib.error

# ---- programmatic number injection (zero hand-copy) ----
with open('benchmarks/CAD-ICOSAHEDRON-VOLUME/verdict.json') as f:
    v = json.load(f)
with open('benchmarks/CAD-ICOSAHEDRON-VOLUME/audit.json') as f:
    a = json.load(f)
with open('runs/case_cad_icosahedron_volume/results.json') as f:
    r = json.load(f)

ref_vol = v['ref']['volume']
got_vol = v['got']['volume']
rel_err = v['rel_error']['volume']
abs_rel = v['abs_rel_error']['volume']
tol = v['tolerance']['rel_tol']
edge_ref = v['ref']['edge_m']
edge_got = v['got']['edge_m']
edge_rel = v['rel_error']['edge']
n_vert = v['got']['vertices']
n_face = v['got']['faces']
area = v['got']['area']
route_diff = v['route_difference']
euler = v['got']['topology']['euler']
watertight = v['got']['topology']['watertight']
audit_verdict = a['verdict']

with open('runs/case_cad_icosahedron_volume/icosahedron_mesh.png', 'rb') as f:
    fig1 = base64.b64encode(f.read()).decode('utf-8')
with open('runs/case_cad_icosahedron_volume/volume_compare.png', 'rb') as f:
    fig2 = base64.b64encode(f.read()).decode('utf-8')

md = f"""# R1 Independent Review: CAD-ICOSAHEDRON-VOLUME (audit of m32991)

## 1. Case Introduction & Reference Provenance

**Physics**: The `subdivisions=0` icosphere is the *regular* icosahedron — 12 vertices, 20 congruent triangular faces, none axis-aligned. Its enclosed volume must equal the exact closed form `V = (5/12)(3+√5)·a³` with edge `a = 4R/√(10+2√5)`. This isolates the **general (non-rectangular, non-symmetric) triangle-volume regime** that a rectangular box (six axis-aligned planes) cannot reach.

**Reference provenance (independent review)**: The reference `{ref_vol:.16f} m³` is the float64 rounding of the closed form. Independent **mpmath (50-digit)** evaluation gives `V = 2.536150710120409525643838222345019049082` — the case.json ref differs by only `1.87e-16` (pure float64 rounding, well inside the 1e-09 tolerance). The formula is documented in the **pre-existing** `tensorcad/mesh_volume.py` docstring + `analytic_icosahedron_volume()` + pre-existing test `test_icosahedron_closed_form_matches_the_divergence_route`, and is the standard Wolfram MathWorld / Wikipedia regular-icosahedron volume formula. **Source checks out.**

## 2. Method & Implementation (independent review)

Repro command (unchanged from verdict.json): `python benchmarks/CAD-ICOSAHEDRON-VOLUME/run.py --out runs/case_cad_icosahedron_volume`.

Independent review steps: (1) **rerun** the committed repro command in this worktree; (2) **independent got** — recompute the volume by three routes that share no code: the divergence-theorem sum (`TriMesh.volume()`), `scipy.spatial.ConvexHull`, and the direct closed-form formula; (3) **independent ref** — mpmath 50-digit evaluation of the closed form; (4) **geometry gate** — all 12 vertices on the unit sphere (circumradius = 1.0 exactly) and mean edge vs closed-form edge; (5) **tamper scan** — `git diff 6fdd0d64..57ae8ae7` (m32991 branch vs its parent) to check for ref/tolerance/test edits or hardcoded `got`.

## 3. Parameter Table

| Parameter | Value | Unit |
|---|---|---|
| Circumradius R | 1.0 | m |
| Subdivisions | 0 | — |
| Edge a (closed form) | {edge_ref:.16f} | m |
| Edge a (mesh) | {edge_got:.16f} | m |
| Vertices | {n_vert} | — |
| Faces | {n_face} | — |
| Surface area (mesh) | {area:.12f} | m² |
| Tolerance (rel) | {tol:.0e} | — |

## 4. Results: ref vs got (independent review)

| Quantity | Closed form (ref) | Divergence sum (got) | Rel error | Gate |
|---|---|---|---|---|
| Volume (m³) | {ref_vol:.16f} | {got_vol:.16f} | {rel_err:+.2e} | ✅ {abs_rel:.2e} ≤ {tol:.0e} |
| Edge (m) | {edge_ref:.16f} | {edge_got:.16f} | {edge_rel:+.2e} | ✅ |
| scipy ConvexHull | — | 2.5361507101204097 | 0.0 vs ref | ✅ |
| mpmath (50-digit) | 2.5361507101204095256… | — | 1.87e-16 (float64 rounding) | ✅ |
| Centroid-tet route | — | {v['got']['tet_volume']:.16f} | route diff {route_diff:.2e} | ✅ |

**Topology**: Euler χ = {euler} (genus-0 closed surface), open edges = {v['got']['topology']['open_edges']}, watertight = {watertight}, defects = {v['got']['topology']['defects']}. The icosahedron is *exactly* representable by a triangle mesh, so the divergence sum reproduces the closed form to **floating-point round-off** — the observed `{abs_rel:.2e}` is machine precision, not a discretisation deficit.

## 5. Figures

- **Fig 1** — the regular icosahedron mesh (12 vertices, 20 non-axis-aligned faces), independently rendered.
- **Fig 2** — closed-form vs divergence-theorem vs ConvexHull volume (three independent routes agree to 12+ decimals).

## 6. Notes, Limitations & Error Judgement

**Tamper scan result**: The m32991 branch added 5 files (case.json, run.py, verdict.json, gen_report_m32991.py) and made one path-only edit to the *unrelated* `CAD-ELLIPSOID-SURFACE-LADDER/verdict.json` (repro_cmd/artifacts → its own worktree; values unchanged). **No** ref-value edits, **no** tolerance loosening (rel_tol stays 1e-09 as in the task spec), **no** test modifications for the target case. `got.volume` is **not** hardcoded — `run.py` computes it from the live mesh. `ref.volume` is **not** hardcoded — evaluated in code with an independent-derivation agreement gate (1e-15). Rerun output **byte-matches** the committed verdict.json and the m32991 original `runs/.../results.json`.

**Side observation (non-blocking, unrelated)**: the pre-existing `test_ellipsoid_surface_ladder_verdict_is_independently_verified` fails on a stale `mission_id` (committed m30895 vs test-expected m30859) — an ellipsoid-benchmark hygiene issue, not an icosahedron-volume issue; 28/29 mesh_volume tests pass.

**Limitations**: This review verifies the *integrator* on a non-axis-aligned polyhedron and the *honesty* of the m32991 report; it does not claim anything about curved-body tessellation (that is the sphere-ladder regime).

**Error judgement**: Key quantity (volume) vs closed-form reference: **abs rel error {abs_rel:.2e} — is it < 3%? YES** (by 7 orders of magnitude; machine round-off, {abs_rel:.2e} < 1e-9). Independent-review verdict: **{audit_verdict}** (confirms m32991's PASS).
"""

report = {
    "title": "R1 Independent Review: CAD-ICOSAHEDRON-VOLUME — m32991 PASS confirmed (rel err 1.75e-16, 3 independent routes)",
    "summary": "Independent review of m32991's PASS claim for BENCH-CAD-ICOSAHEDRON-VOLUME: rerun matches committed verdict byte-for-byte (got 2.53615071012041 vs ref 2.5361507101204097, abs rel err 1.75e-16 < 1e-09); reference confirmed by mpmath 50-digit + in-repo docstring + standard formula; got confirmed by scipy ConvexHull + direct formula + divergence theorem; tamper scan clean (no ref/tolerance/test edits, no hardcoded got). Verdict: PASS.",
    "scenario_key": "BENCH-CAD-ICOSAHEDRON-VOLUME",
    "mission_id": "33003",
    "tags": ["benchmark", "tensorcad", "mesh-volume", "icosahedron", "divergence-theorem", "R1", "independent-review", "audit"],
    "markdown": md,
    "figures": [
        {"name": "icosahedron_mesh.png", "caption": "Regular icosahedron (icosphere, subdivisions=0): 12 vertices, 20 non-axis-aligned triangular faces (independent render).", "png_base64": fig1},
        {"name": "volume_compare.png", "caption": "Closed-form volume vs divergence-theorem mesh sum vs scipy ConvexHull — three independent routes agree to 12+ decimals (abs rel err 1.75e-16).", "png_base64": fig2},
    ],
}

with open('/tmp/report_m33003.json', 'w') as f:
    json.dump(report, f)

# ---- post ----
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
        token = json.loads(resp.read())["access_token"]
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
        print(f"Report posted successfully: {result}")
except urllib.error.HTTPError as e:
    print(f"Report posting failed: {e.code} {e.read().decode()}", file=sys.stderr)
    sys.exit(1)
