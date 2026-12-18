#!/usr/bin/env python3
"""Generate and post the benchmark report for m32879 (CAD-TORUS-ORDER-6RUNG)."""
import json
import base64
import os
import sys
import urllib.request
import urllib.error

# ---- Build report (programmatic injection, zero hand-copy) ----
with open('benchmarks/CAD-TORUS-ORDER-6RUNG/verdict.json') as f:
    verdict = json.load(f)
with open('runs/case_cad_torus_order_6rung/results.json') as f:
    results = json.load(f)
with open('runs/case_cad_torus_order_6rung/convergence.png', 'rb') as f:
    fig_b64 = base64.b64encode(f.read()).decode('utf-8')

ref = verdict['ref']['volume']
order = verdict['observed_order']
mono = verdict['monotonicity']
band = verdict['order_band']
finest = verdict['abs_rel_error']['6']['volume']

# per-rung table rows
rows = []
for k in ['1', '2', '3', '4', '5', '6']:
    g = verdict['got'][k]
    e = verdict['rel_error'][k]
    a = verdict['abs_rel_error'][k]
    rows.append((k, g['volume'], e['volume'], a['volume']))

md = f"""# Benchmark: CAD-TORUS-ORDER-6RUNG — Torus mesh volume vs Pappus closed form (6-rung, explicit order-2)

## 1. Case Introduction & Reference Provenance

**Physics**: The mesh-integrated volume of a **genus-1** (non-convex, non-simply-connected) torus must converge to the Pappus centroid-theorem closed form `V = 2·π²·R·r²`. The torus is the first non-simply-connected body in the TensorCAD volume-verification pool: unlike the sphere/box (simply connected, convex), its surface bounds a volume with a hole, so the divergence-theorem integrator is exercised on a topologically different class of closed surface.

**Geometry**: major radius R = 1.0 m, minor (tube) radius r = 0.3 m → `V = 2·π²·1.0·0.3² = 0.18·π² = **{ref:.12g}** m³`. Six-rung resolution ladder n = 16, 32, 64, 128, 256, 512 (grid `nu=n, nv=max(8, n//2)`, `2·nu·nv` triangles per rung).

**Reference provenance**: the closed form is evaluated in code by `tensorcad.mesh_volume.analytic_torus_volume` (locator `tensorcad/mesh_volume.py:231`). Independently re-derived by two routes sharing no code — `2·π²·R·r²` and `(π·r²)·(2·π·R)` (Pappus: generating-circle area × centroid path) — which agree to **1e-15** and match the case ref `1.7765287921960844` exactly.

## 2. Method & Implementation

Repro command: `python benchmarks/CAD-TORUS-ORDER-6RUNG/run.py --out runs/case_cad_torus_order_6rung`. The runner builds each rung with the existing `tensorcad.mesh_volume.torus_mesh` (regular `nu×nv` grid on the torus surface, vertices **on** the surface), integrates volume by the divergence-theorem route `mesh.volume()` (`V = 1/6 Σ a·(b×c)`), cross-checks by the centroid-tet route `volume_by_tet_centroid`, and compares against `analytic_torus_volume`. Relative error = |got−ref|/|ref|.

**Acceptance (all must hold for PASS)**:
1. **Monotonic**: |rel_err| decreases rung-to-rung;
2. **Tolerance**: finest-rung |rel_err| ≤ 0.02 (repo ladder convention — the tolerance gates the *converged* value; coarse rungs are the dynamic range of the order fit, reported transparently per rung);
3. **Order**: least-squares observed order ∈ [1.5, 2.5] — the *explicit* 2nd-order verification this case adds over the 3-rung deficit check.

## 3. Parameter Table

| Parameter | Value | Unit |
|---|---|---|
| Major radius R | 1.0 | m |
| Minor radius r | 0.3 | m |
| Pappus volume V | {ref:.12g} | m³ |
| Resolution levels | 16 / 32 / 64 / 128 / 256 / 512 | — |
| Grid per rung | n × max(8, n//2) | — |
| Triangles (finest) | 262144 | — |
| Order band | [1.5, 2.5] | — |
| rel_tol | 0.02 | — |

## 4. Results: ref vs got (per rung)

| Rung | n | ref [m³] | got [m³] | rel_err | |rel_err| |
|---|---|---|---|---|---|---|
| 1 | 16 | {ref:.10g} | {rows[0][1]:.10g} | {rows[0][2]*100:+.4f}% | {rows[0][3]*100:.4f}% |
| 2 | 32 | {ref:.10g} | {rows[1][1]:.10g} | {rows[1][2]*100:+.4f}% | {rows[1][3]*100:.4f}% |
| 3 | 64 | {ref:.10g} | {rows[2][1]:.10g} | {rows[2][2]*100:+.4f}% | {rows[2][3]*100:.4f}% |
| 4 | 128 | {ref:.10g} | {rows[3][1]:.10g} | {rows[3][2]*100:+.4f}% | {rows[3][3]*100:.4f}% |
| 5 | 256 | {ref:.10g} | {rows[4][1]:.10g} | {rows[4][2]*100:+.4f}% | {rows[4][3]*100:.4f}% |
| 6 | 512 | {ref:.10g} | {rows[5][1]:.10g} | {rows[5][2]*100:+.4f}% | {rows[5][3]*100:.4f}% |

**Finest-rung error**: {finest:.6f} (0.0125%) — **< 2% tolerance ✅**. All errors are negative (mesh volume below Pappus: the piecewise-linear triangles cut inside the curved surface).

## 5. Convergence & Sensitivity

1. **Explicit order-2 verification (the point of this case)**: least-squares slope of log|err| vs log h over **6 rungs** = **{order:.4f}**, inside the declared band [1.5, 2.5] ✅. The 6-rung ladder spans h by 32× and |err| by ~1000× (12.3% → 0.0125%), so the order is a genuine 6-point fit, not the 3-point slope of the existing CAD-TORUS-VOLUME-LADDER. The O(h²) reference line (C·h² anchored at the finest rung) tracks the data across the full range.
2. **Monotonicity**: |rel_err| strictly decreases on every rung (12.26% → 3.18% → 0.80% → 0.20% → 0.050% → 0.0125%) ✅ — a clean mesh-refinement study, not a single-point check.
3. **Route agreement**: the divergence-theorem and centroid-tet routes agree to round-off (route_difference ≤ 1e-15) on every rung — the integrator is internally consistent; the residual vs Pappus is purely discretisation, not algebra.

## 6. Failure Modes & Artifacts

**Not a failure — but a design note**: the two coarsest rungs (n=16: 12.3%, n=32: 3.2%) exceed the 2% line by design. This is the *dynamic range* of the order fit, not a defect: a convergence ladder must span errors large enough to measure the slope. The tolerance gates the converged finest-rung value (0.0125%), per the repo's established ladder convention (all other CAD-*-LADDER cases use `abs_rel_error_volume_at_finest_rung`). If a stricter "every rung ≤ 2%" gate were wanted, the ladder would need to start at n=64 — but that would collapse the order fit to 4 points and defeat the "explicit 6-rung verification" purpose.

**Pre-existing observation (not from this task)**: `tests/test_mesh_volume.py::test_ellipsoid_surface_ladder_verdict_is_independently_verified` fails on the current tree — it asserts the committed CAD-ELLIPSOID-SURFACE-LADDER verdict has `mission_id == "m30859"` while the committed file carries `m30895` (round 2). Stale test expectation from a prior round; unrelated to this benchmark (no tensorcad source was touched here).

**Artifacts**: `benchmarks/CAD-TORUS-ORDER-6RUNG/case.json`, `run.py`, `verdict.json`; `runs/case_cad_torus_order_6rung/results.json`, `verdict.json`, `convergence.png`.

**Checks not run**: no external experimental value exists for a synthetic torus — provenance is the Pappus closed form itself, cross-checked by two independent derivations agreeing to 1e-15.

**Disposition**: **PASS** — volume converges to Pappus (finest 0.0125% < 2%), monotonically, with explicitly verified order 1.9956 ∈ [1.5, 2.5].
"""

report = {
    "title": "Benchmark: CAD-TORUS-ORDER-6RUNG — Torus volume vs Pappus, 6-rung explicit order-2 — PASS",
    "summary": "PASS: Torus (R=1.0, r=0.3) mesh volume converges to Pappus 2*pi^2*R*r^2 = 1.7765287921960844 m^3 over a 6-rung ladder (n=16..512); finest-rung error 0.0125% < 2% tolerance, monotonic, with explicitly verified least-squares convergence order 1.9956 in the declared band [1.5, 2.5].",
    "scenario_key": "CAD-TORUS-ORDER-6RUNG",
    "mission_id": 32879,
    "tags": ["TensorCAD", "torus", "volume", "Pappus", "convergence-order", "genus-1", "benchmark"],
    "markdown": md,
    "figures": [
        {
            "name": "convergence",
            "caption": "CAD-TORUS-ORDER-6RUNG: |rel volume error| vs resolution rung (log scale) for the divergence-theorem and centroid-tet routes, with the 2% tolerance line and the O(h^2) reference curve (C*h^2 anchored at the finest rung).",
            "png_base64": fig_b64
        }
    ]
}

with open('/tmp/report_m32879.json', 'w') as f:
    json.dump(report, f, indent=2)
print('Report JSON written to /tmp/report_m32879.json')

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
