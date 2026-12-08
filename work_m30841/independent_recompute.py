#!/usr/bin/env python3
"""Independent recompute for CAD-CYLINDER-VOLUME-LADDER (audit m30841).

Deliberately does NOT call tensorcad's volume integrators. Three routes:
  A. own divergence-theorem sum (written from scratch)
  B. exact closed form of the inscribed N-gonal prism: V_n = (n/2) r^2 sin(2 pi/n) h
     (the mesh IS that polyhedron: planar side faces, exact triangle caps)
  C. Monte Carlo point-inclusion in the bounding box (fixed seed)
Reference: V = pi r^2 h evaluated in code (2*pi for r=1, h=2).
"""
import json
import math
import sys

import numpy as np

sys.path.insert(0, "/root/tp-agent/work/m30841")
from tensorcad.mesh_volume import cylinder_mesh  # generator under test only

R, H = 1.0, 2.0
GRIDS = [[32, 8], [64, 16], [128, 32]]
REF_CASE = 6.283185307179586  # from case.json
REF = math.pi * R * R * H     # independent evaluation

print(f"ref case.json = {REF_CASE!r}")
print(f"ref 2*pi      = {REF!r}")
print(f"bit-identical: {REF_CASE == REF}")
print(f"abs diff      = {abs(REF_CASE - REF):.3e}")

out = {"ref_case_json": REF_CASE, "ref_evaluated": REF, "ref_bit_identical": REF_CASE == REF, "rungs": []}

for nr, na in GRIDS:
    mesh = cylinder_mesh(R, H, n_radial=nr, n_axial=na)
    P = np.asarray(mesh.points, dtype=np.float64)
    F = np.asarray(mesh.faces, dtype=np.int64)

    # Route A: own divergence-theorem sum
    a, b, c = P[F[:, 0]], P[F[:, 1]], P[F[:, 2]]
    volA = float(np.sum(np.einsum("ij,ij->i", a, np.cross(b, c))) / 6.0)

    # Route B: exact inscribed N-gonal prism volume
    volB = 0.5 * nr * R * R * math.sin(2.0 * math.pi / nr) * H

    # Route C: Monte Carlo in bounding box [-R,R]^2 x [-H/2,H/2]
    rng = np.random.default_rng(20261208 + nr)
    N = 400_000
    x = rng.uniform(-R, R, N)
    y = rng.uniform(-R, R, N)
    z = rng.uniform(-H / 2, H / 2, N)
    inside = x * x + y * y <= R * R  # cylinder test (z always inside)
    box_vol = (2 * R) * (2 * R) * H
    volC = float(inside.mean()) * box_vol
    mc_se = box_vol * math.sqrt(inside.mean() * (1 - inside.mean()) / N)

    relA = (volA - REF) / REF
    relB = (volB - REF) / REF
    relC = (volC - REF) / REF

    out["rungs"].append({
        "grid": [nr, na],
        "faces": int(F.shape[0]),
        "vol_routeA_divergence": volA,
        "vol_routeB_prism_closed_form": volB,
        "vol_routeC_monte_carlo": volC,
        "mc_standard_error": mc_se,
        "rel_error_A": relA,
        "rel_error_B": relB,
        "rel_error_C": relC,
        "A_minus_B": volA - volB,
    })
    print(f"\ngrid {nr}x{na}: faces={F.shape[0]}")
    print(f"  A div-thm   = {volA:.12f}  rel={relA:+.6e}")
    print(f"  B prism-ex  = {volB:.12f}  rel={relB:+.6e}")
    print(f"  C monte-carlo = {volC:.6f} +/- {mc_se:.2e}  rel={relC:+.6e}")
    print(f"  A-B (integrator vs exact polyhedron) = {volA - volB:+.3e}")

# gates, recomputed independently
errs = [abs(r["rel_error_A"]) for r in out["rungs"]]
signed = [r["rel_error_A"] for r in out["rungs"]]
out["gates"] = {
    "all_errors_negative": all(e < 0 for e in signed),
    "monotonic_abs_decrease": all(errs[i] > errs[i + 1] for i in range(len(errs) - 1)),
    "finest_abs_rel_error": errs[-1],
    "tolerance": 0.02,
    "finest_within_tolerance": errs[-1] <= 0.02,
    "error_ratio_32_to_64": errs[0] / errs[1],
    "error_ratio_64_to_128": errs[1] / errs[2],
    "expected_ratio_for_order2": 4.0,
}
print("\ngates:", json.dumps(out["gates"], indent=2))

with open("/root/tp-agent/work/m30841/work_m30841/independent_recompute.json", "w") as f:
    json.dump(out, f, indent=2)
print("\nwrote work_m30841/independent_recompute.json")
