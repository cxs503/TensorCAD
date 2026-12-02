#!/usr/bin/env python3
"""Benchmark runner for CAD-S60-MESH-CLOSEDFORM-LADDER.

Generates Series 60 hull (Cb=0.7, L=10, B=1.5, T=0.6) at three grid resolutions,
integrates hydrostatics, and compares against the analytic closed form.
"""
from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

# Ensure the root is in the path
ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from tensorcad.series60 import (
    Series60Parameters,
    analytic_series60_hydrostatics,
    generate_series60,
)
from tensorcad.hydrostatics import compute_hydrostatics


def run_benchmark(out_dir: str) -> dict:
    out_path = Path(out_dir)
    out_path.mkdir(parents=True, exist_ok=True)

    # Load case config
    case_path = Path(__file__).parent / "case.json"
    with open(case_path) as f:
        case = json.load(f)

    params = case["params"]
    ref = case["ref"]
    grids = params["grids"]
    cb = params["cb"]
    L = params["L_m"]
    B = params["B_m"]
    T = params["T_m"]

    # Analytic reference
    p = Series60Parameters(length=L, beam=B, draft=T, cb=cb)
    analytic = analytic_series60_hydrostatics(p)

    results = []
    for i, (nx, nz) in enumerate(grids):
        # Generate hull
        hull = generate_series60(p, nx=nx, nz=nz)
        hydro = hull.hydrostatics

        # Compute relative errors
        vol_err = hydro.displacement_volume / analytic["displacement_volume"] - 1.0
        area_err = hydro.waterplane_area / analytic["waterplane_area"] - 1.0
        max_sec_err = hydro.maximum_section_area / analytic["maximum_section_area"] - 1.0

        result = {
            "rung": i + 1,
            "grid": {"nx": nx, "nz": nz},
            "triangles": len(hull.mesh.faces),
            "mesh_values": {
                "displacement_volume": hydro.displacement_volume,
                "waterplane_area": hydro.waterplane_area,
                "maximum_section_area": hydro.maximum_section_area,
            },
            "rel_errors": {
                "displacement_volume": vol_err,
                "waterplane_area": area_err,
                "maximum_section_area": max_sec_err,
            },
            "abs_rel_errors": {
                "displacement_volume": abs(vol_err),
                "waterplane_area": abs(area_err),
                "maximum_section_area": abs(max_sec_err),
            }
        }
        results.append(result)

    # Check monotonicity
    monotonic = True
    for key in ["displacement_volume", "maximum_section_area"]:
        errors = [r["abs_rel_errors"][key] for r in results]
        for j in range(len(errors) - 1):
            if errors[j] < errors[j+1]:
                monotonic = False
                break

    # Check tolerance at finest grid
    finest = results[-1]
    vol_err_finest = abs(finest["rel_errors"]["displacement_volume"])
    area_err_finest = abs(finest["rel_errors"]["maximum_section_area"])
    tolerance = params.get("tolerance", 0.02)
    pass_tol = vol_err_finest <= tolerance and area_err_finest <= tolerance

    verdict = "PASS" if (monotonic and pass_tol) else "FAIL"

    output = {
        "mission_id": "m28967",
        "round": 1,
        "verdict": verdict,
        "ref": {
            "displacement_volume": analytic["displacement_volume"],
            "waterplane_area": analytic["waterplane_area"],
            "maximum_section_area": analytic["maximum_section_area"],
        },
        "got": {r["rung"]: r["mesh_values"] for r in results},
        "rel_error": {r["rung"]: r["rel_errors"] for r in results},
        "abs_rel_error": {r["rung"]: r["abs_rel_errors"] for r in results},
        "tolerance": tolerance,
        "monotonicity": monotonic,
        "repro_cmd": f"python {Path(__file__).relative_to(ROOT)} --out {out_dir}",
        "artifacts": [str(out_path / "results.json")],
        "notes": f"Verdict: {verdict}. Monotonicity: {monotonic}. Finest grid rel errors: Vol={vol_err_finest:.6f}, Area={area_err_finest:.6f}."
    }

    # Save results
    with open(out_path / "results.json", "w") as f:
        json.dump(output, f, indent=2)

    print(json.dumps(output, indent=2))
    return output


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=str, default="runs/case_cad_s60_mesh_ladder")
    args = parser.parse_args()
    run_benchmark(args.out)
