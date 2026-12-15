#!/usr/bin/env python3
"""Benchmark runner for CAD-GIRDER-CIRCLE-CONVERGENCE.

Computes the second moment of area for an inscribed n-gon approximating a circle,
verifies convergence to the analytic value I = pi*r^4/4, and checks the 1/n^2 error law.
"""
from __future__ import annotations

import argparse
import json
import math
import os
import sys

# Ensure tensorcad is importable
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from tensorcad.girder import girder_section


def generate_inscribed_polygon(radius: float, sides: int) -> list[tuple[float, float]]:
    """Generate vertices of an inscribed regular polygon."""
    return [
        (radius * math.cos(2.0 * math.pi * k / sides), radius * math.sin(2.0 * math.pi * k / sides))
        for k in range(sides)
    ]


def run_benchmark(out_dir: str) -> None:
    radius = 2.0
    exact = math.pi * radius**4 / 4.0
    sides_list = [16, 64, 256, 1024]
    
    results = []
    for n in sides_list:
        polygon = generate_inscribed_polygon(radius, n)
        section = girder_section(polygon)
        i_calc = section.second_moment_horizontal
        rel_err = abs(i_calc - exact) / exact
        conv_coeff = rel_err * n**2
        
        results.append({
            "sides": n,
            "second_moment_horizontal": i_calc,
            "rel_error": rel_err,
            "convergence_coefficient": conv_coeff
        })
    
    # Check convergence law
    predicted_coeff = 4.0 * math.pi**2 / 3.0
    measured_coeff = results[-1]["convergence_coefficient"]
    coeff_err = abs(measured_coeff - predicted_coeff) / predicted_coeff
    
    # Check tolerance at 1024 sides
    max_rel_err = results[-1]["rel_error"]
    rel_tol = 0.02
    pass_tol = max_rel_err <= rel_tol
    
    # Check monotonic decrease
    errors = [r["rel_error"] for r in results]
    monotonic = all(errors[i] > errors[i+1] for i in range(len(errors)-1))
    
    # Check ratio of errors (should be ~256 for 1/n^2)
    ratio = errors[1] / errors[3]
    ratio_ok = abs(ratio - 256.0) / 256.0 < 0.05
    
    verdict = "PASS" if (pass_tol and monotonic and ratio_ok) else "FAIL"
    
    output = {
        "mission_id": "m32314",
        "round": 1,
        "verdict": verdict,
        "ref": {
            "second_moment_horizontal": exact,
            "convergence_coefficient": predicted_coeff
        },
        "got": {
            "second_moment_horizontal_1024": results[-1]["second_moment_horizontal"],
            "convergence_coefficient_1024": measured_coeff
        },
        "rel_error": {
            "second_moment_horizontal_1024": max_rel_err,
            "convergence_coefficient": coeff_err
        },
        "tolerance": {
            "rel_tol": rel_tol,
            "quantity": "max_abs_rel_error_second_moment_at_1024_sides"
        },
        "details": results,
        "checks": {
            "monotonic_decrease": monotonic,
            "error_ratio_64_1024": ratio,
            "ratio_ok": ratio_ok
        },
        "repro_cmd": "python benchmarks/CAD-GIRDER-CIRCLE-CONVERGENCE/run.py --out runs/case_cad_girder_circle_convergence",
        "artifacts": [
            "runs/case_cad_girder_circle_convergence/results.json",
            "runs/case_cad_girder_circle_convergence/verdict.json"
        ],
        "notes": f"Verdict: {verdict}. Max rel error at 1024 sides: {max_rel_err:.6f} (tol: {rel_tol}). Convergence coeff: {measured_coeff:.6f} (pred: {predicted_coeff:.6f})."
    }
    
    os.makedirs(out_dir, exist_ok=True)
    
    with open(os.path.join(out_dir, "results.json"), "w") as f:
        json.dump(results, f, indent=2)
    
    with open(os.path.join(out_dir, "verdict.json"), "w") as f:
        json.dump(output, f, indent=2)
    
    print(f"Verdict: {verdict}")
    print(f"Max rel error at 1024 sides: {max_rel_err:.6f} (tol: {rel_tol})")
    print(f"Convergence coeff: {measured_coeff:.6f} (pred: {predicted_coeff:.6f})")
    print(f"Results written to {out_dir}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=str, default="runs/case_cad_girder_circle_convergence")
    args = parser.parse_args()
    run_benchmark(args.out)
