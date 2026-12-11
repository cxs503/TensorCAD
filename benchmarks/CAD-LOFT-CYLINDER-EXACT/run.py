#!/usr/bin/env python3
"""Benchmark runner for CAD-LOFT-CYLINDER-EXACT.

Lofts exact rational circles and verifies the resulting surface is a cylinder
(within round-off error) and has the correct lateral area.
"""
from __future__ import annotations

import json
import math
import sys
from pathlib import Path

# Ensure the worktree root is on the path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from tensorcad.loft import loft_sections
from tensorcad.nurbs import circle_curve


def yz_circle(x0: float, radius: float = 0.5, *, arcs: int = 3):
    """Exact rational circle in the plane x = x0."""
    base = circle_curve(radius, arcs=arcs)
    from tensorcad.nurbs import NURBSCurve
    return NURBSCurve(
        degree=base.degree,
        knots=base.knots,
        control_points=tuple((x0, point[0], point[1]) for point in base.control_points),
        weights=base.weights,
    )


def main():
    import argparse
    parser = argparse.ArgumentParser(description="Run CAD-LOFT-CYLINDER-EXACT benchmark")
    parser.add_argument("--out", type=str, default="runs/case_cad_loft_cylinder_exact",
                        help="Output directory")
    args = parser.parse_args()

    # Load case config
    case_path = Path(__file__).parent / "case.json"
    with open(case_path) as f:
        case = json.load(f)

    params = case["params"]
    ref = case["ref"]
    tolerance = case["tolerance"]

    h = params["h_m"]
    r = params["r_m"]
    area_order = params["area_order"]
    section_xs = params["section_xs"]

    # 1. Create sections
    sections = [yz_circle(x, r) for x in section_xs]

    # 2. Loft
    loft = loft_sections(sections)

    # 3. Compute area
    got_area = loft.surface.area(order=area_order)
    ref_area = ref["surface_area"]
    rel_error_area = abs(got_area - ref_area) / abs(ref_area) if ref_area != 0 else 0.0

    # 4. Compute max radial deviation
    # Sample points on the surface
    n_u = 101
    n_v = 101
    max_dev = 0.0
    for i in range(n_u):
        u = i / (n_u - 1)
        for j in range(n_v):
            v = j / (n_v - 1)
            point = loft.surface.evaluate(u, v)
            # point is (x, y, z)
            # Theoretical radius at this x is r
            actual_r = math.hypot(point[1], point[2])
            dev = abs(actual_r - r)
            if dev > max_dev:
                max_dev = dev

    ref_dev = ref["max_radial_deviation"]
    # For deviation, we use absolute error since ref is 0
    abs_error_dev = abs(max_dev - ref_dev)

    # 5. Verdict
    area_pass = rel_error_area <= tolerance["rel_tol"]
    dev_pass = max_dev <= params["radial_deviation_gate_m"]
    verdict = "PASS" if (area_pass and dev_pass) else "FAIL"

    # 6. Save results
    out_dir = Path(args.out)
    out_dir.mkdir(parents=True, exist_ok=True)

    results = {
        "case_code": case["code"],
        "got": {
            "surface_area": got_area,
            "max_radial_deviation": max_dev
        },
        "ref": ref,
        "rel_error": {
            "surface_area": rel_error_area,
            "max_radial_deviation": abs_error_dev
        },
        "tolerance": tolerance,
        "verdict": verdict,
        "details": {
            "area_pass": area_pass,
            "dev_pass": dev_pass,
            "n_sections": len(sections),
            "area_order": area_order
        }
    }

    results_path = out_dir / "results.json"
    with open(results_path, "w") as f:
        json.dump(results, f, indent=2)

    print(f"Results saved to {results_path}")
    print(f"Verdict: {verdict}")
    print(f"Area: {got_area:.15f} (ref: {ref_area:.15f}, rel_err: {rel_error_area:.2e})")
    print(f"Max Dev: {max_dev:.2e} (gate: {params['radial_deviation_gate_m']:.2e})")

    return 0 if verdict == "PASS" else 1


if __name__ == "__main__":
    sys.exit(main())
