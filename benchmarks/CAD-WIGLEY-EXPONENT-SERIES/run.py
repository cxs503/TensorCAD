#!/usr/bin/env python3
"""Benchmark runner for CAD-WIGLEY-EXPONENT-SERIES.

Runs mesh-integrated hydrostatics for 9 (n, m) exponent pairs of the Wigley
parabolic hull family at grid 161×41, compares each quantity against the
exact closed-form reference, and writes results.json + verdict.json.

Usage:
    python benchmarks/CAD-WIGLEY-EXPONENT-SERIES/run.py [--out PATH]
"""
from __future__ import annotations

import argparse
import json
import math
import os
import sys
from pathlib import Path

# Ensure the worktree's tensorcad is importable
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from tensorcad.wigley import (
    WigleyParameters,
    generate_wigley,
    analytic_volume,
    analytic_waterplane_area,
    analytic_wetted_surface_area,
    analytic_maximum_section_area,
    analytic_vertical_centre_buoyancy_z,
    analytic_block_coefficient,
    analytic_midship_coefficient,
    analytic_prismatic_coefficient,
    analytic_waterplane_area as _awa,
)

# ----------------------------------------------------------------------- helpers

QUANTITIES = (
    "displacement_volume",
    "waterplane_area",
    "wetted_surface_area",
    "maximum_section_area",
    "longitudinal_centre_buoyancy",
    "longitudinal_centre_flotation",
    "vertical_centre_buoyancy",
    "block_coefficient",
    "prismatic_coefficient",
)

# Mapping from quantity name to the analytic function call
# (some quantities are derived from others)
def analytic_value(name: str, L: float, B: float, T: float, n: float, m: float) -> float:
    """Return the exact closed-form value for *name*."""
    if name == "displacement_volume":
        return analytic_volume(L, B, T, n, m)
    if name == "waterplane_area":
        return analytic_waterplane_area(L, B, n)
    if name == "wetted_surface_area":
        return analytic_wetted_surface_area(L, B, T, n, m)
    if name == "maximum_section_area":
        return analytic_maximum_section_area(B, T, m)
    if name == "longitudinal_centre_buoyancy":
        return 0.5 * L  # symmetry
    if name == "longitudinal_centre_flotation":
        return 0.5 * L  # symmetry
    if name == "vertical_centre_buoyancy":
        # The mesh hydrostatics reports VCB in the package frame (z=0 at WL, negative down)
        # analytic_vertical_centre_buoyancy_z returns the same frame
        from tensorcad.wigley import analytic_vertical_centre_buoyancy_z
        return analytic_vertical_centre_buoyancy_z(T, m)
    if name == "block_coefficient":
        return analytic_block_coefficient(n, m)
    if name == "prismatic_coefficient":
        return analytic_prismatic_coefficient(n, m)
    if name == "midship_coefficient":
        return analytic_midship_coefficient(m)
    raise ValueError(f"unknown quantity: {name}")


def rel_error(got: float, ref: float) -> float:
    """Absolute relative error."""
    if ref == 0.0:
        return 0.0 if got == 0.0 else float("inf")
    return abs(got - ref) / abs(ref)


# ----------------------------------------------------------------------- main

def run_benchmark(out_dir: str | None = None) -> dict:
    """Run the full exponent-series benchmark and return the verdict dict."""
    case_path = Path(__file__).parent / "case.json"
    with open(case_path) as f:
        case = json.load(f)

    L = case["params"]["L_m"]
    B = case["params"]["B_m"]
    T = case["params"]["T_m"]
    nx = case["params"]["nx"]
    nz = case["params"]["nz"]
    rho = case["params"]["water_density"]
    pairs = case["params"]["exponent_pairs"]
    rel_tol = case["tolerance"]["rel_tol"]
    quantities = case["quantities"]

    results: dict = {
        "benchmark": "CAD-WIGLEY-EXPONENT-SERIES",
        "grid": {"nx": nx, "nz": nz},
        "params": {"L": L, "B": B, "T": T, "rho": rho},
        "exponent_pairs": pairs,
        "tolerance_rel": rel_tol,
        "total_comparisons": len(pairs) * len(quantities),
        "pair_results": [],
    }

    all_pass = True
    max_err = 0.0
    max_err_pair = None
    max_err_qty = None

    for n, m in pairs:
        pair_result = {
            "n": n, "m": m,
            "quantity_results": [],
        }

        # Generate mesh and compute hydrostatics
        p = WigleyParameters(
            length=L, beam=B, draft=T,
            nx=nx, nz=nz,
            water_density=rho,
            longitudinal_exponent=n,
            vertical_exponent=m,
        )
        model = generate_wigley(p)
        hs = model.hydrostatics

        for qty in quantities:
            ref = analytic_value(qty, L, B, T, n, m)
            got = float(getattr(hs, qty))
            err = rel_error(got, ref)
            ok = err <= rel_tol
            if not ok:
                all_pass = False
            if err > max_err:
                max_err = err
                max_err_pair = (n, m)
                max_err_qty = qty

            pair_result["quantity_results"].append({
                "quantity": qty,
                "reference": ref,
                "measured": got,
                "abs_rel_error": err,
                "pass": ok,
            })

        results["pair_results"].append(pair_result)

    results["max_abs_relative_error"] = max_err
    results["max_error_location"] = {
        "n": max_err_pair[0], "m": max_err_pair[1],
        "quantity": max_err_qty,
        "error": max_err,
    }
    results["overall_pass"] = all_pass

    # Write results
    if out_dir:
        out_path = Path(out_dir)
        out_path.mkdir(parents=True, exist_ok=True)
        with open(out_path / "results.json", "w") as f:
            json.dump(results, f, indent=2)

    return results


def write_verdict(results: dict, out_dir: str | None = None) -> dict:
    """Write verdict.json and return the verdict dict."""
    verdict = {
        "mission_id": 35249,
        "round": 1,
        "verdict": "PASS" if results["overall_pass"] else "FAIL",
        "benchmark": "CAD-WIGLEY-EXPONENT-SERIES",
        "grid": results["grid"],
        "tolerance": {"rel_tol": results["tolerance_rel"]},
        "total_comparisons": results["total_comparisons"],
        "max_abs_relative_error": results["max_abs_relative_error"],
        "max_error_location": results["max_error_location"],
        "pair_results": results["pair_results"],
        "repro_cmd": f"python benchmarks/CAD-WIGLEY-EXPONENT-SERIES/run.py --out {out_dir or 'runs/case_cad_wigley_exponent_series'}",
        "artifacts": ["benchmarks/CAD-WIGLEY-EXPONENT-SERIES/results.json",
                      "benchmarks/CAD-WIGLEY-EXPONENT-SERIES/verdict.json"],
        "notes": (
            f"9 exponent pairs × {len(results['pair_results'][0]['quantity_results'])} quantities = "
            f"{results['total_comparisons']} comparisons. "
            f"Max abs rel error: {results['max_abs_relative_error']:.2e} at "
            f"n={results['max_error_location']['n']}, m={results['max_error_location']['m']}, "
            f"quantity={results['max_error_location']['quantity']}. "
            f"Reference values from tensorcad/wigley.py analytic_* closed forms."
        ),
    }

    if out_dir:
        out_path = Path(out_dir)
        out_path.mkdir(parents=True, exist_ok=True)
        with open(out_path / "verdict.json", "w") as f:
            json.dump(verdict, f, indent=2)

    return verdict


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="CAD-WIGLEY-EXPONENT-SERIES benchmark")
    parser.add_argument("--out", type=str, default=None, help="Output directory")
    args = parser.parse_args()

    print("Running CAD-WIGLEY-EXPONENT-SERIES benchmark...")
    results = run_benchmark(args.out)
    verdict = write_verdict(results, args.out)

    print(f"\n{'='*60}")
    print(f"VERDICT: {verdict['verdict']}")
    print(f"Max abs rel error: {verdict['max_abs_relative_error']:.2e}")
    print(f"Max error at: n={verdict['max_error_location']['n']}, "
          f"m={verdict['max_error_location']['m']}, "
          f"qty={verdict['max_error_location']['quantity']}")
    print(f"Total comparisons: {verdict['total_comparisons']}")
    print(f"{'='*60}")

    # Print per-quantity summary
    for pr in results["pair_results"]:
        fails = [qr for qr in pr["quantity_results"] if not qr["pass"]]
        if fails:
            print(f"  n={pr['n']}, m={pr['m']}: FAIL on {len(fails)} quantities")
            for f in fails:
                print(f"    {f['quantity']}: err={f['abs_rel_error']:.2e}")

    if args.out:
        print(f"\nArtifacts written to: {args.out}/")
