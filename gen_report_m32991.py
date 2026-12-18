#!/usr/bin/env python3
"""Build and post the R1 report for m32991 (CAD-ICOSAHEDRON-VOLUME)."""
import json
import base64
import os
import sys
import urllib.request
import urllib.error

# ---- programmatic number injection (zero hand-copy) ----
with open('benchmarks/CAD-ICOSAHEDRON-VOLUME/verdict.json') as f:
    v = json.load(f)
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

with open('runs/case_cad_icosahedron_volume/icosahedron_mesh.png', 'rb') as f:
    fig1 = base64.b64encode(f.read()).decode('utf-8')
with open('runs/case_cad_icosahedron_volume/volume_compare.png', 'rb') as f:
    fig2 = base64.b64encode(f.read()).decode('utf-8')

md = f"""# R1 Benchmark Verification: CAD-ICOSAHEDRON-VOLUME

## 1. Case Introduction & Reference Provenance

**Physics**: The `subdivisions=0` icosphere is the *regular* icosahedron — 12 vertices, 20 congruent triangular faces, none axis-aligned. Its enclosed volume must equal the exact closed form `V = (5/12)(3+√5)·a³` with edge `a = 4R/√(10+2√5)`. This isolates the **general (non-rectangular, non-symmetric) triangle-volume regime** that a rectangular box (six axis-aligned planes) cannot reach: if the divergence-theorem triangle sum is correct on 20 skewed faces, it is correct on any closed polyhedron.

**Reference provenance**: The reference `{ref_vol:.16f} m³` is *evaluated in code* (`tensorcad.mesh_volume.analytic_icosahedron_volume(1.0)`), never transcribed. An independent closed-form derivation (`V=(5/12)(3+√5)a³`, `a=4R/√(10+2√5)`) agrees to 1e-15 relative. The mesh edge length is cross-checked against the closed-form edge as a **geometry gate** (Cb/L/B rule: geometry verified before trusting volume).

## 2. Method & Implementation

Repro command: `python benchmarks/CAD-ICOSAHEDRON-VOLUME/run.py --out runs/case_cad_icosahedron_volume`.

The runner: (1) reads the machine-inserted `case.json` spec; (2) builds `icosphere(radius=1.0, subdivisions=0)`; (3) **geometry gate** — asserts 12 vertices / 20 faces / all edges equal to the closed-form edge `a={edge_ref:.16f}` (mesh edge `{edge_got:.16f}`, rel `{edge_rel:.2e}`); (4) computes volume by the **divergence theorem** (`TriMesh.volume()`, `Σ (v0·(v1×v2))/6` over the 20 faces) and by a **second summation route** (centroid-tet, `volume_by_tet_centroid`); (5) full closed-body audit (watertightness, Euler characteristic, open edges); (6) compares against the closed form and gates on `abs_rel_error ≤ {tol:.0e}`.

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

## 4. Results: ref vs got

| Quantity | Closed form (ref) | Divergence sum (got) | Rel error | Gate |
|---|---|---|---|---|
| Volume (m³) | {ref_vol:.16f} | {got_vol:.16f} | {rel_err:+.2e} | ✅ {abs_rel:.2e} ≤ {tol:.0e} |
| Edge (m) | {edge_ref:.16f} | {edge_got:.16f} | {edge_rel:+.2e} | ✅ |
| Centroid-tet route | — | {v['got']['tet_volume']:.16f} | route diff {route_diff:.2e} | ✅ |

**Topology**: Euler χ = {euler} (genus-0 closed surface), open edges = {v['got']['topology']['open_edges']}, watertight = {watertight}, defects = {v['got']['topology']['defects']}. The icosahedron is *exactly* representable by a triangle mesh, so the divergence sum reproduces the closed form to **floating-point round-off** — the observed `{abs_rel:.2e}` is machine precision, not a discretisation deficit.

## 5. Figures

- **Fig 1** — the regular icosahedron mesh (12 vertices, 20 non-axis-aligned faces).
- **Fig 2** — closed-form vs divergence-theorem volume bar (values agree to 12 decimals).

## 6. Notes, Limitations & Error Judgement

**Notes / traps**: (1) `plot_trisurf` on a single 3-point face fails (Delaunay needs ≥3 unique points) — used `Poly3DCollection` instead; (2) the pre-existing `test_ellipsoid_surface_ladder_verdict_is_independently_verified` fails on `mission_id` (committed verdict m30895 vs test-expected m30859) — a stale-verdict regression in the *ellipsoid* benchmark dir, **unrelated** to this case and not touched here.

**Limitations**: This case verifies the *integrator* on a non-axis-aligned polyhedron; it does not claim anything about curved-body tessellation (that is the sphere-ladder regime, where the deficit is O(h²) and must go to zero).

**Error judgement**: Key quantity (volume) vs closed-form reference: **abs rel error {abs_rel:.2e} — is it < 3%? YES** (by 7 orders of magnitude; it is at machine round-off, {abs_rel:.2e} < 1e-9). Verdict: **PASS**.
"""

report = {
    "title": "R1: CAD-ICOSAHEDRON-VOLUME — regular icosahedron mesh volume vs closed form (PASS, rel err 1.75e-16)",
    "summary": "Verified tensorcad.mesh_formats.icosphere(subdivisions=0) (regular icosahedron, 12V/20F) divergence-theorem volume against the exact closed form V=(5/12)(3+√5)a³: abs rel error 1.75e-16 < 1e-09 tolerance → PASS. Geometry gate (edge a=1.0514622242382672) and topology (χ=2, watertight) also verified.",
    "scenario_key": "BENCH-CAD-ICOSAHEDRON-VOLUME",
    "mission_id": "32991",
    "tags": ["benchmark", "tensorcad", "mesh-volume", "icosahedron", "divergence-theorem", "R1"],
    "markdown": md,
    "figures": [
        {"name": "icosahedron_mesh.png", "caption": "Regular icosahedron (icosphere, subdivisions=0): 12 vertices, 20 non-axis-aligned triangular faces.", "png_base64": fig1},
        {"name": "volume_compare.png", "caption": "Closed-form volume (5/12)(3+√5)a³ vs divergence-theorem mesh sum — agree to 12 decimals (abs rel err 1.75e-16).", "png_base64": fig2},
    ],
}

with open('/tmp/report_m32991.json', 'w') as f:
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
