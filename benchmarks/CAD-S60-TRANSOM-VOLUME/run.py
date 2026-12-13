#!/usr/bin/env python3
"""Benchmark runner for CAD-S60-TRANSOM-VOLUME."""
import sys
import os
import json
import argparse

# Add the repo root to path
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from tensorcad.series60 import Series60Parameters, build_series60_mesh
from tensorcad.hydrostatics import compute_hydrostatics


def run_benchmark(out_dir):
    os.makedirs(out_dir, exist_ok=True)

    # Load case
    case_path = os.path.join(os.path.dirname(__file__), "case.json")
    with open(case_path) as f:
        case = json.load(f)

    params = case["params"]
    ref_vol = case["ref"]["displacement_volume"]
    rel_tol = case["tolerance"]["rel_tol"]
    grids = params["grids"]

    results = []
    for nx, nz in grids:
        p = Series60Parameters(
            length=params["L_m"],
            beam=params["B_m"],
            draft=params["T_m"],
            cb=params["cb"],
            nx=nx,
            nz=nz,
            transom_ratio=params["transom_ratio"],
        )
        mesh, _ = build_series60_mesh(p)
        hydro = compute_hydrostatics(mesh, 0.0, water_density=p.water_density, closed=True)
        got_vol = hydro.displacement_volume
        rel_err = abs(got_vol - ref_vol) / ref_vol
        results.append(
            {
                "grid": [nx, nz],
                "displacement_volume": got_vol,
                "rel_error": rel_err,
            }
        )
        print(f"Grid {nx}x{nz}: V={got_vol:.6f} m^3, rel_err={rel_err:.6f}")

    # Check monotonicity
    monotonic = True
    for i in range(len(results) - 1):
        if results[i + 1]["rel_error"] >= results[i]["rel_error"]:
            monotonic = False
            break

    # Check tolerance on finest grid
    finest_err = results[-1]["rel_error"]
    passed = finest_err <= rel_tol and monotonic

    verdict = {
        "mission_id": "m31963",
        "round": 1,
        "verdict": "PASS" if passed else "FAIL",
        "ref": {"displacement_volume": ref_vol},
        "got": {f"{r['grid'][0]}x{r['grid'][1]}": r["displacement_volume"] for r in results},
        "rel_error": {f"{r['grid'][0]}x{r['grid'][1]}": r["rel_error"] for r in results},
        "tolerance": {"rel_tol": rel_tol, "quantity": "displacement_volume"},
        "monotonicity": monotonic,
        "repro_cmd": f"python {os.path.join(os.path.dirname(__file__), 'run.py')} --out {out_dir}",
        "artifacts": [os.path.join(out_dir, "results.json")],
        "notes": f"Monotonicity: {monotonic}. Finest grid error: {finest_err:.6f} vs tol {rel_tol}.",
    }

    # Save results
    with open(os.path.join(out_dir, "results.json"), "w") as f:
        json.dump(results, f, indent=2)

    # Save verdict
    with open(os.path.join(os.path.dirname(__file__), "verdict.json"), "w") as f:
        json.dump(verdict, f, indent=2)

    print(f"Verdict: {verdict['verdict']}")
    return verdict


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", default="runs/case_cad_s60_transom_volume")
    args = parser.parse_args()
    run_benchmark(args.out)
