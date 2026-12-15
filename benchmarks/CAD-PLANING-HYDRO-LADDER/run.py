#!/usr/bin/env python3
"""Benchmark runner for CAD-PLANING-HYDRO-LADDER.

Runs the 3-rung resolution ladder on the prismatic planing hull and compares
mesh-integrated hydrostatics against analytic closed forms.

Usage:
    python benchmarks/CAD-PLANING-HYDRO-LADDER/run.py --out runs/case_cad_planing_hydro_ladder
"""
from __future__ import annotations

import argparse
import json
import math
import os
import sys
from pathlib import Path

# Ensure the work tree is on the path so tensorcad can be imported
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from tensorcad.planing import (
    PlaningHullParameters,
    generate_planing_hull,
    analytic_volume,
    analytic_waterplane_area,
    analytic_wetted_area,
    analytic_longitudinal_centre_buoyancy,
    analytic_vertical_centre_buoyancy,
    analytic_longitudinal_centre_flotation,
)


def relative_error(got: float, ref: float) -> float:
    """Return |got - ref| / |ref|."""
    if ref == 0.0:
        return float("inf") if got != 0.0 else 0.0
    return abs(got - ref) / abs(ref)


def run_benchmark(out_dir: str) -> dict:
    """Run the full benchmark and return results dict."""
    case_path = Path(__file__).parent / "case.json"
    with open(case_path) as f:
        case = json.load(f)

    params = case["params"]
    ref = case["ref"]
    tol = case["tolerance"]["rel_tol"]

    # Build the base parameters
    base_p = PlaningHullParameters(
        length=params["length_m"],
        beam=params["beam_m"],
        draft=params["draft_m"],
        deadrise_deg=params["deadrise_deg"],
        planform_exponent=params["planform_exponent"],
    )

    # Compute analytic reference values
    analytic_refs = {
        "displacement_volume": analytic_volume(base_p),
        "waterplane_area": analytic_waterplane_area(base_p),
        "wetted_surface_area": analytic_wetted_area(base_p),
        "longitudinal_centre_buoyancy": analytic_longitudinal_centre_buoyancy(base_p),
        "vertical_centre_buoyancy": analytic_vertical_centre_buoyancy(base_p),
        "longitudinal_centre_flotation": analytic_longitudinal_centre_flotation(base_p),
    }

    # Convert VCB from below-WL to above-keel for comparison
    vcb_above_keel = base_p.draft + analytic_refs["vertical_centre_buoyancy"]
    analytic_refs["vertical_centre_buoyancy_above_keel"] = vcb_above_keel

    results = []
    all_pass = True
    max_rel_err = 0.0

    for i, (nx, nz) in enumerate(params["grids"]):
        trial_p = PlaningHullParameters(
            length=base_p.length,
            beam=base_p.beam,
            draft=base_p.draft,
            deadrise_deg=base_p.deadrise_deg,
            planform_exponent=base_p.planform_exponent,
            nx=nx,
            nz=nz,
        )
        model = generate_planing_hull(trial_p)
        hydro = model.hydrostatics

        rung_result = {
            "rung": i + 1,
            "nx": nx,
            "nz": nz,
            "triangles": len(model.mesh.faces),
            "got": {},
            "rel_error": {},
        }

        # Compare each quantity
        quantities = [
            "displacement_volume",
            "waterplane_area",
            "wetted_surface_area",
            "longitudinal_centre_buoyancy",
            "vertical_centre_buoyancy_above_keel",
            "longitudinal_centre_flotation",
        ]

        for qty in quantities:
            # Get the hydro value
            if qty == "vertical_centre_buoyancy_above_keel":
                got_val = base_p.draft + hydro.vertical_centre_buoyancy
            else:
                got_val = getattr(hydro, qty)

            ref_val = analytic_refs[qty]
            rel_err = relative_error(got_val, ref_val)

            rung_result["got"][qty] = got_val
            rung_result["rel_error"][qty] = rel_err

            if rel_err > max_rel_err:
                max_rel_err = rel_err

        results.append(rung_result)

        # Check pass/fail for this rung
        rung_pass = all(rel_err <= tol for rel_err in rung_result["rel_error"].values())
        if not rung_pass:
            all_pass = False

    # Check monotonicity (allowing for floating point noise < 1e-10)
    monotonicity_ok = True
    quantities_for_mono = [
        "displacement_volume",
        "waterplane_area",
        "wetted_surface_area",
        "longitudinal_centre_buoyancy",
        "vertical_centre_buoyancy_above_keel",
    ]
    for qty in quantities_for_mono:
        errs = [r["rel_error"][qty] for r in results]
        for j in range(len(errs) - 1):
            # Treat errors below machine epsilon as zero
            e_curr = errs[j] if errs[j] > 1e-10 else 0.0
            e_next = errs[j + 1] if errs[j + 1] > 1e-10 else 0.0
            if e_curr < e_next:
                monotonicity_ok = False
                break

    # Final verdict
    final_pass = all_pass and monotonicity_ok and max_rel_err <= tol

    # Build ref dict for output
    ref_output = {}
    for k in quantities:
        ref_output[k] = {
            "value": analytic_refs[k],
            "unit": case["ref"][k]["unit"] if k in case["ref"] else case["ref"]["vertical_centre_buoyancy_above_keel"]["unit"]
        }

    verdict = {
        "mission_id": "m32308",
        "round": 1,
        "verdict": "PASS" if final_pass else "FAIL",
        "ref": ref_output,
        "got": {r["rung"]: r["got"] for r in results},
        "rel_error": {r["rung"]: r["rel_error"] for r in results},
        "tolerance": {"rel_tol": tol, "quantity": "max_abs_rel_error_over_6_hydrostatics_at_161x33"},
        "max_rel_error": max_rel_err,
        "monotonicity_ok": monotonicity_ok,
        "repro_cmd": f"python benchmarks/CAD-PLANING-HYDRO-LADDER/run.py --out {out_dir}",
        "artifacts": [f"{out_dir}/results.json", f"{out_dir}/verdict.json"],
        "notes": "" if final_pass else f"FAIL: max_rel_error={max_rel_err:.6f} > tol={tol}, monotonicity_ok={monotonicity_ok}",
    }

    # Write outputs
    out_path = Path(out_dir)
    out_path.mkdir(parents=True, exist_ok=True)

    with open(out_path / "results.json", "w") as f:
        json.dump(results, f, indent=2)

    with open(out_path / "verdict.json", "w") as f:
        json.dump(verdict, f, indent=2)

    return verdict


def main():
    parser = argparse.ArgumentParser(description="Run CAD-PLANING-HYDRO-LADDER benchmark")
    parser.add_argument("--out", type=str, default="runs/case_cad_planing_hydro_ladder",
                        help="Output directory")
    args = parser.parse_args()

    verdict = run_benchmark(args.out)
    print(json.dumps(verdict, indent=2))

    if verdict["verdict"] == "PASS":
        print("PASS")
        sys.exit(0)
    else:
        print("FAIL")
        sys.exit(1)


if __name__ == "__main__":
    main()
