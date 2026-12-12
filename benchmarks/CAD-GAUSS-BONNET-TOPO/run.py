#!/usr/bin/env python3
"""
Benchmark: CAD-GAUSS-BONNET-TOPO
Verify the discrete Gauss-Bonnet theorem on a Sphere (chi=2) and a Torus (chi=0)
using the TensorCAD library capability ``TriMesh.gauss_bonnet`` /
``tensorcad.mesh_formats.vertex_angle_defects``.

Physics: for any closed triangulated surface the sum of the vertex angle defects
(``2*pi`` minus the sum of incident face angles) equals ``2*pi`` times the Euler
characteristic.  The invariant must hold on a genus-0 sphere and, where the
Gaussian curvature changes sign and cancels, on a genus-1 torus.

Reference (topological identity, exact to machine precision on a valid
triangulation):
  * sphere  chi=2 -> 4*pi = 12.566370614359172
  * torus   chi=0 -> 0.0
Gate: abs(sum_defect - 2*pi*chi) < 1e-6 for each body.
"""
import sys
import os
import json
import math
from pathlib import Path

# Add TensorCAD to path (script lives in benchmarks/CAD-GAUSS-BONNET-TOPO/)
worktree_root = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
sys.path.insert(0, worktree_root)

from tensorcad import mesh_formats as mf


def main():
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument('--out', type=str, default='runs/case_cad_gauss_bonnet_topo')
    args = parser.parse_args()

    out_dir = Path(args.out)
    out_dir.mkdir(parents=True, exist_ok=True)

    # ---- parameters (from case.json) ----
    # sphere: R_m=1.0, chi=2, resolution=64 -> icosphere subdivisions=4 (5120 faces)
    sphere_R = 1.0
    sphere_chi = 2
    sphere_subdiv = 4
    # torus: R_m=2.0, r_m=1.0, chi=0, resolution=96 -> nu=nv=96 (18432 faces)
    torus_R = 2.0
    torus_r = 1.0
    torus_chi = 0
    torus_nu = 96
    torus_nv = 96

    # ---- generate meshes (TensorCAD analytic bodies) ----
    print("Generating sphere mesh...")
    sphere_mesh = mf.icosphere(radius=sphere_R, subdivisions=sphere_subdiv)
    print(f"Sphere: {len(sphere_mesh.points)} vertices, {len(sphere_mesh.faces)} faces")

    print("Generating torus mesh...")
    torus_mesh = mf.torus(major=torus_R, minor=torus_r, nu=torus_nu, nv=torus_nv)
    print(f"Torus: {len(torus_mesh.points)} vertices, {len(torus_mesh.faces)} faces")

    # ---- compute the discrete Gauss-Bonnet invariant (library capability) ----
    sphere_sum_defect = sphere_mesh.gauss_bonnet()
    sphere_expected = 2 * math.pi * sphere_chi
    sphere_error = abs(sphere_sum_defect - sphere_expected)

    torus_sum_defect = torus_mesh.gauss_bonnet()
    torus_expected = 2 * math.pi * torus_chi
    torus_error = abs(torus_sum_defect - torus_expected)

    # ---- results ----
    results = {
        "sphere": {
            "sum_defect": float(sphere_sum_defect),
            "expected": float(sphere_expected),
            "error": float(sphere_error),
            "chi": sphere_chi,
            "vertices": len(sphere_mesh.points),
            "faces": len(sphere_mesh.faces),
            "euler": sphere_mesh.euler(),
        },
        "torus": {
            "sum_defect": float(torus_sum_defect),
            "expected": float(torus_expected),
            "error": float(torus_error),
            "chi": torus_chi,
            "vertices": len(torus_mesh.points),
            "faces": len(torus_mesh.faces),
            "euler": torus_mesh.euler(),
        },
    }


    # ---- convergence / sensitivity: the invariant is resolution-independent ----
    # The discrete Gauss-Bonnet is a topological identity: the residual must stay
    # at the round-off level as the mesh is refined (no drift with resolution).
    convergence = {
        "sphere": [],
        "torus": [],
    }
    for subdiv in (2, 3, 4, 5):
        m = mf.icosphere(radius=sphere_R, subdivisions=subdiv)
        gb = m.gauss_bonnet()
        convergence["sphere"].append({
            "subdivisions": subdiv,
            "vertices": len(m.points),
            "faces": len(m.faces),
            "euler": m.euler(),
            "sum_defect": float(gb),
            "abs_error": float(abs(gb - 2 * math.pi * sphere_chi)),
        })
    for nu in (32, 64, 96, 128):
        m = mf.torus(major=torus_R, minor=torus_r, nu=nu, nv=nu)
        gb = m.gauss_bonnet()
        convergence["torus"].append({
            "nu": nu,
            "vertices": len(m.points),
            "faces": len(m.faces),
            "euler": m.euler(),
            "sum_defect": float(gb),
            "abs_error": float(abs(gb - 2 * math.pi * torus_chi)),
        })
    results["convergence"] = convergence

    # ---- verdict ----
    tol = 1e-6
    sphere_pass = sphere_error < tol
    torus_pass = torus_error < tol
    verdict = "PASS" if (sphere_pass and torus_pass) else "FAIL"

    verdict_json = {
        "mission_id": "m31790",
        "round": 2,
        "verdict": verdict,
        "ref": {
            "sphere": 4 * math.pi,
            "torus": 0.0,
        },
        "got": {
            "sphere": float(sphere_sum_defect),
            "torus": float(torus_sum_defect),
        },
        "rel_error": {
            "sphere": float(sphere_error / abs(4 * math.pi)) if abs(4 * math.pi) > 0 else 0,
            "torus": float(torus_error),  # torus ref is 0 -> use abs error
        },
        "abs_error": {
            "sphere": float(sphere_error),
            "torus": float(torus_error),
        },
        "tolerance": {
            "abs_tol": tol,
        },
        "repro_cmd": "python benchmarks/CAD-GAUSS-BONNET-TOPO/run.py --out runs/case_cad_gauss_bonnet_topo",
        "artifacts": [
            str(out_dir / "results.json"),
            "benchmarks/CAD-GAUSS-BONNET-TOPO/verdict.json",
        ],
        "notes": (
            f"Sphere error: {sphere_error:.2e}, Torus error: {torus_error:.2e}; "
            "discrete Gauss-Bonnet is a topological identity, residual at round-off."
        ),
    }

    # ---- save ----
    with open(out_dir / "results.json", "w") as f:
        json.dump(results, f, indent=2)
    with open(out_dir / "verdict.json", "w") as f:
        json.dump(verdict_json, f, indent=2)
    # also pin the verdict in the benchmark directory (standard layout)
    bench_dir = Path(__file__).resolve().parent
    with open(bench_dir / "verdict.json", "w") as f:
        json.dump(verdict_json, f, indent=2)

    print(f"Verdict: {verdict}")
    print(f"Sphere: {sphere_sum_defect:.10f} (expected {sphere_expected:.10f}, error {sphere_error:.2e})")
    print(f"Torus: {torus_sum_defect:.10f} (expected {torus_expected:.10f}, error {torus_error:.2e})")


if __name__ == "__main__":
    main()
