#!/usr/bin/env python3
"""Benchmark runner for CAD-FILLET-SOLID-VOLUME.

Verifies that the mesh volume of a swept filleted rectangular section converges
to the closed-form analytical volume as the arc-point discretisation is refined.

Usage:
    python3 benchmarks/CAD-FILLET-SOLID-VOLUME/run.py --out runs/case_cad_fillet_solid_volume
"""

import argparse
import json
import math
import os
import sys

# Add the work directory to the path to import tensorcad
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from tensorcad.fillet import fillet_solid, rectangle_section


def run_benchmark(out_dir: str):
    # Parameters
    width = 2.0
    height = 1.0
    length = 4.0
    radius = 0.25
    arc_points_list = [8, 16, 32]
    ref_volume = 7.785398163397448
    rel_tol = 0.0001

    # Get section points
    points = rectangle_section(width, height)

    results = []
    errors = []

    for arc_points in arc_points_list:
        solid = fillet_solid(points, length, radius, arc_points=arc_points)
        vol_mesh = solid.volume_mesh
        vol_exact = solid.volume_exact
        rel_error = abs(vol_mesh - vol_exact) / abs(vol_exact)

        results.append({
            "arc_points": arc_points,
            "volume_mesh": vol_mesh,
            "volume_exact": vol_exact,
            "rel_error": rel_error
        })
        errors.append(rel_error)

    # Check tolerance at finest rung
    finest_error = errors[-1]
    pass_tolerance = finest_error <= rel_tol

    # Check monotone decrease
    monotone = all(errors[i] >= errors[i+1] for i in range(len(errors)-1))

    verdict = "PASS" if (pass_tolerance and monotone) else "FAIL"

    # Save results
    os.makedirs(out_dir, exist_ok=True)

    with open(os.path.join(out_dir, "results.json"), "w") as f:
        json.dump({
            "case": "CAD-FILLET-SOLID-VOLUME",
            "params": {
                "width": width,
                "height": height,
                "length": length,
                "radius": radius,
                "arc_points_list": arc_points_list
            },
            "ref": {
                "volume_exact": ref_volume,
                "base_area": width * height,
                "area_coefficient": -(4 - math.pi)
            },
            "results": results
        }, f, indent=2)

    # Save verdict
    with open(os.path.join(out_dir, "verdict.json"), "w") as f:
        json.dump({
            "mission_id": "m35125",
            "round": 1,
            "verdict": verdict,
            "ref": {"volume_exact": ref_volume},
            "got": {f"arc_points_{r['arc_points']}": r["volume_mesh"] for r in results},
            "rel_error": {f"arc_points_{r['arc_points']}": r["rel_error"] for r in results},
            "tolerance": {"rel_tol": rel_tol},
            "repro_cmd": f"python3 benchmarks/CAD-FILLET-SOLID-VOLUME/run.py --out {out_dir}",
            "artifacts": [f"runs/case_cad_fillet_solid_volume/results.json", f"runs/case_cad_fillet_solid_volume/verdict.json"],
            "notes": f"Monotone: {monotone}, Tolerance: {pass_tolerance}"
        }, f, indent=2)

    print(f"Verdict: {verdict}")
    print(f"Results saved to {out_dir}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Run CAD-FILLET-SOLID-VOLUME benchmark")
    parser.add_argument("--out", type=str, default="runs/case_cad_fillet_solid_volume",
                        help="Output directory for results")
    args = parser.parse_args()
    run_benchmark(args.out)
