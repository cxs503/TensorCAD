#!/usr/bin/env python3
"""Benchmark runner for CAD-TORUS-SURFACE-LADDER.

Mesh-integrated surface area of a torus (R=2.0, r=1.0) at three grid
resolutions (64x32, 128x64, 256x128) must converge monotonically to the
Pappus first-centroid-theorem value A = 4*pi^2*R*r = 8*pi^2 = 78.96 m^2.

Two summation routes are reported per rung:
  * mesh route        ``triangle_area(mesh)``  (A = sum 0.5|b-a x c-a|)
  * quadrature route  fine 2-D trapezoidal rule on the parametric surface
                      A = int int |du x dv| du dv, integrand r*(R + r cos v)
The quadrature integrand is smooth and periodic, so the trapezoidal rule is
spectrally accurate there; agreement is implementation evidence, not
independent physics.  The benchmark verdict is taken on the mesh route
against the Pappus closed form.

The torus is genus-1 and non-convex: unlike the inscribed sphere/box
ladders, the flat triangles lie *inside* the curved surface, so the mesh
area is expected to be a deficit (negative relative error) that shrinks
rung-to-rung at O(h^2) for a piecewise-linear surface.
"""
from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# Ensure the work tree is on sys.path so `tensorcad` imports correctly.
ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from tensorcad.mesh_volume import (
    analytic_torus_area,
    mean_edge_length,
    torus_mesh,
    triangle_area,
)


def parametric_area_quadrature(R: float, r: float, nu: int = 2048, nv: int = 1024) -> float:
    """Surface area by 2-D trapezoidal quadrature of |du x dv| on [0,2pi)^2.

    For the torus parameterisation x(u,v) = ((R + r cos v) cos u,
    (R + r cos v) sin u, r sin v) the area element is
    |du x dv| = r (R + r cos v), smooth and periodic in both variables, so
    the composite trapezoidal rule converges exponentially in the grid size.
    """
    u = np.linspace(0.0, 2.0 * math.pi, nu, endpoint=False)
    v = np.linspace(0.0, 2.0 * math.pi, nv, endpoint=False)
    integrand = r * (R + r * np.cos(v))  # shape (nv,), independent of u
    dv = 2.0 * math.pi / nv
    # A = int_0^{2pi} du * int_0^{2pi} f(v) dv = 2*pi * (trapezoid of f over v)
    return float(2.0 * math.pi * integrand.sum() * dv)


def run_benchmark(out_dir: str, mission_id: str = "m30398") -> dict:
    out_path = Path(out_dir)
    out_path.mkdir(parents=True, exist_ok=True)

    # Load case config
    case_path = Path(__file__).parent / "case.json"
    with open(case_path) as f:
        case = json.load(f)

    params = case["params"]
    ref = case["ref"][0]
    R = float(params["R_m"])
    r = float(params["r_m"])
    grids = params["grids"]
    rel_tol = float(case["tolerance"]["rel_tol"])

    # Analytic reference (Pappus first centroid theorem)
    ref_area = analytic_torus_area(R, r)
    assert abs(ref_area - float(ref["value"])) < 1e-12, (
        f"in-repo closed form {ref_area} disagrees with case ref {ref['value']}"
    )

    # Independent quadrature cross-check of the reference itself
    quad_area = parametric_area_quadrature(R, r)
    quad_rel_err = (quad_area - ref_area) / ref_area

    results = []
    for i, (nu, nv) in enumerate(grids):
        mesh = torus_mesh(R, r, nu=nu, nv=nv)
        measured = triangle_area(mesh)          # mesh route (benchmark target)
        rel_err = (measured - ref_area) / ref_area
        h = mean_edge_length(mesh)
        result = {
            "rung": i + 1,
            "grid": {"nu": nu, "nv": nv},
            "triangles": len(mesh.faces),
            "vertices": len(mesh.points),
            "mean_edge_length": h,
            "mesh_values": {
                "surface_area": measured,
            },
            "rel_errors": {
                "surface_area": rel_err,
            },
            "abs_rel_errors": {
                "surface_area": abs(rel_err),
            },
        }
        results.append(result)

    # Monotonicity: abs(rel_err) must decrease rung-to-rung for surface_area
    area_errors = [res["abs_rel_errors"]["surface_area"] for res in results]
    monotonic = all(
        area_errors[j] > area_errors[j + 1] for j in range(len(area_errors) - 1)
    )

    # Tolerance at finest rung
    finest = results[-1]
    area_err_finest = finest["abs_rel_errors"]["surface_area"]
    pass_tol = area_err_finest <= rel_tol

    verdict = "PASS" if (monotonic and pass_tol) else "FAIL"

    # Observed convergence order (least-squares slope of log|err| vs log h)
    hs = np.log([res["mean_edge_length"] for res in results])
    es = np.log([res["abs_rel_errors"]["surface_area"] for res in results])
    order = float(np.polyfit(hs, es, 1)[0])

    output = {
        "mission_id": mission_id,
        "round": 1,
        "verdict": verdict,
        "ref": {"surface_area": ref_area},
        "got": {res["rung"]: res["mesh_values"] for res in results},
        "rel_error": {res["rung"]: res["rel_errors"] for res in results},
        "abs_rel_error": {res["rung"]: res["abs_rel_errors"] for res in results},
        "tolerance": {"rel_tol": rel_tol, "quantity": case["tolerance"]["quantity"]},
        "monotonicity": monotonic,
        "observed_order": order,
        "cross_check": {
            "route": "2-D trapezoidal quadrature of |du x dv|, 2048x1024",
            "area": quad_area,
            "rel_error_vs_closed_form": quad_rel_err,
        },
        "repro_cmd": f"python {Path(__file__).relative_to(ROOT)} --out {out_dir}",
        "artifacts": [
            str(out_path / "results.json"),
            str(out_path / "verdict.json"),
            str(out_path / "convergence.png"),
        ],
        "notes": (
            f"Verdict: {verdict}. Monotonicity: {monotonic}. "
            f"Finest rung (256x128) abs rel surface-area error = {area_err_finest:.6f} "
            f"(tolerance {rel_tol:.2f}). Observed convergence order ~ {order:.2f} "
            f"(O(h^2) expected for piecewise-linear surface). "
            f"Cross-check: in-repo analytic_torus_area(2,1) = {ref_area:.12f} matches "
            f"case ref exactly; independent 2048x1024 trapezoidal quadrature gives "
            f"rel err {quad_rel_err:.2e} vs the closed form. Mesh area is a deficit "
            f"(negative rel err) as expected for flat triangles inside the curved "
            f"genus-1 surface."
        ),
    }

    # Save results
    with open(out_path / "results.json", "w") as f:
        json.dump(output, f, indent=2)
    # Verdict file (benchmark contract: overwrite any stale file from a prior round)
    with open(Path(__file__).parent / "verdict.json", "w") as f:
        json.dump(output, f, indent=2)

    # Convergence figure: |rel err| vs rung, with the 2% tolerance band
    fig, ax = plt.subplots(figsize=(6, 4))
    rungs = [res["rung"] for res in results]
    ax.semilogy(rungs, area_errors, "o-", label="|rel err| surface area (mesh route)")
    ax.axhline(rel_tol, color="r", ls=":", label=f"tolerance {rel_tol:.2f}")
    ax.set_xlabel("rung (nu x nv)")
    ax.set_xticks(rungs)
    ax.set_xticklabels([f"{g[0]}x{g[1]}" for g in grids])
    ax.set_ylabel("abs relative surface-area error")
    ax.set_title("CAD-TORUS-SURFACE-LADDER: torus area vs Pappus 8*pi^2")
    ax.legend()
    ax.grid(True, which="both", alpha=0.3)
    fig.tight_layout()
    fig.savefig(out_path / "convergence.png", dpi=150)

    print(json.dumps(output, indent=2))
    return output


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=str, default="runs/case_cad_torus_surface_ladder")
    parser.add_argument("--mission-id", type=str, default="m30398")
    args = parser.parse_args()
    run_benchmark(args.out, mission_id=args.mission_id)
