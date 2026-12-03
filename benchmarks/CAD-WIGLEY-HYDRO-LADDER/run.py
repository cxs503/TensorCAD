#!/usr/bin/env python3
"""Benchmark runner for CAD-WIGLEY-HYDRO-LADDER.

Runs the Wigley hull hydrostatics benchmark at three grid resolutions and
compares the mesh-integrated quantities against the exact rational closed forms.
"""
import argparse
import json
import math
import os
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent.parent

# Add the repo root to the path so we can import tensorcad
sys.path.insert(0, str(REPO_ROOT))

import tensorcad.wigley as wigley
from tensorcad.hydrostatics import compute_hydrostatics


#: How far the declared reference may sit from the closed form before the case
#: is called inconsistent. The declared values are rounded to ten decimals, so
#: 1e-8 is generous but far below any tolerance the benchmark cares about.
REF_CONSISTENCY_TOL = 1e-8


def analytic_hydrostatics(L, B, T, n=2, m=2):
    """Exact Wigley hydrostatics of the closed-form surface, for any n, m >= 1."""
    V = L * B * T * n * m / ((n + 1.0) * (m + 1.0))
    Awp = L * B * n / (n + 1.0)
    # VCB above keel: T - T(m+1)/(2(m+2)), i.e. 5T/8 at m = 2
    VCB = T - T * (m + 1.0) / (2.0 * (m + 2.0))
    Cb = n * m / ((n + 1.0) * (m + 1.0))
    Cm = m / (m + 1.0)
    Cp = n / (n + 1.0)
    return {
        "displacement_volume": V,
        "waterplane_area": Awp,
        "vertical_centre_buoyancy": VCB,
        "block_coefficient": Cb,
        "midship_coefficient": Cm,
        "prismatic_coefficient": Cp,
    }


def run_benchmark(out_dir):
    """Run the benchmark and write results."""
    case_path = Path(__file__).parent / "case.json"
    with open(case_path) as f:
        case = json.load(f)

    L = case["params"]["L"]
    B = case["params"]["B"]
    T = case["params"]["T"]
    n = case["params"]["n"]
    m = case["params"]["m"]
    grids = case["params"]["grids"]
    tolerance = case["params"]["tolerance"]

    closed_form = analytic_hydrostatics(L, B, T, n, m)

    # The reference the case declares is the reference the benchmark compares
    # against; the closed form computed above is only used to prove that the
    # declared values are the ones this hull form actually has. A declared
    # reference that disagrees with the closed form is a FAIL, not a warning.
    declared = case.get("ref") or {}
    reference_consistent = True
    reference_mismatch = {}
    for key, value in declared.items():
        closed = closed_form.get(key)
        if closed is None or abs(value - closed) > REF_CONSISTENCY_TOL * abs(closed):
            reference_consistent = False
            reference_mismatch[key] = {"declared": value, "closed_form": closed}
    ref = {key: float(value) for key, value in declared.items()} if declared else closed_form
    if declared:
        missing_from_closed = sorted(set(ref) - set(closed_form))
        if missing_from_closed:
            reference_consistent = False
            reference_mismatch["_missing_from_closed_form"] = missing_from_closed

    results = []
    all_pass = True
    unmeasured = []
    
    for nx, nz in grids:
        # Generate the Wigley hull
        params = wigley.WigleyParameters(
            length=L,
            beam=B,
            draft=T,
            nx=nx,
            nz=nz,
            longitudinal_exponent=n,
            vertical_exponent=m,
        )
        model = wigley.generate_wigley(params)
        hydro = model.hydrostatics
        
        # Compute relative errors
        rel_errors = {}
        for key in ref:
            got = None
            if key == "displacement_volume":
                got = hydro.displacement_volume
            elif key == "waterplane_area":
                got = hydro.waterplane_area
            elif key == "vertical_centre_buoyancy":
                # VCB in hydrostatics is relative to waterline (z=0), usually negative.
                # Reference VCB is "above keel".
                # VCB_above_keel = VCB_waterline - keel_z
                if hasattr(hydro, 'keel_z') and hydro.keel_z is not None:
                    got = hydro.vertical_centre_buoyancy - hydro.keel_z
                else:
                    got = hydro.vertical_centre_buoyancy
            elif key == "block_coefficient":
                got = hydro.block_coefficient
            elif key == "midship_coefficient":
                # Cm = Am / (B * T)
                if hasattr(hydro, 'maximum_section_area') and hydro.maximum_section_area is not None:
                    got = hydro.maximum_section_area / (B * T)
            elif key == "prismatic_coefficient":
                got = hydro.prismatic_coefficient
            
            if got is not None and math.isfinite(got):
                rel_err = abs(got - ref[key]) / abs(ref[key])
                rel_errors[key] = rel_err
            else:
                # A quantity the harness cannot measure is a failure, not a
                # silently skipped row: skipping it would let the rung pass
                # while measuring nothing.
                rel_errors[key] = None
                unmeasured.append(f"{key}@{nx}x{nz}")
        
        results.append({
            "grid": f"{nx}x{nz}",
            "measured": {
                "displacement_volume": hydro.displacement_volume,
                "waterplane_area": hydro.waterplane_area,
                "vertical_centre_buoyancy": hydro.vertical_centre_buoyancy - hydro.keel_z if hasattr(hydro, 'keel_z') and hydro.keel_z is not None else hydro.vertical_centre_buoyancy,
                "block_coefficient": hydro.block_coefficient,
                "midship_coefficient": hydro.maximum_section_area / (B * T) if hasattr(hydro, 'maximum_section_area') and hydro.maximum_section_area is not None else None,
                "prismatic_coefficient": hydro.prismatic_coefficient,
            },
            "relative_error": rel_errors,
        })
        
        # Check if all errors are within tolerance
        for key, err in rel_errors.items():
            if err is not None and err > tolerance:
                all_pass = False
                print(f"FAIL: Grid {nx}x{nz}, {key} rel_error={err:.6f} > {tolerance}")
    
    # Check monotonicity
    monotonic = True
    quantities = ["displacement_volume", "waterplane_area", "vertical_centre_buoyancy"]
    for key in quantities:
        errors = [r["relative_error"][key] for r in results if r["relative_error"][key] is not None]
        if len(errors) >= 2:
            for i in range(len(errors) - 1):
                if errors[i] < errors[i+1]:
                    monotonic = False
                    print(f"FAIL: Monotonicity violated for {key}: {errors[i]} -> {errors[i+1]}")
    
    if unmeasured:
        all_pass = False
    if not reference_consistent:
        all_pass = False
        print(f"FAIL: declared reference disagrees with the closed form: {reference_mismatch}")

    verdict = "PASS" if (all_pass and monotonic) else "FAIL"

    out_path = Path(out_dir)
    out_path.mkdir(parents=True, exist_ok=True)

    verdict_data = {
        "mission_id": "m29666",
        "round": 1,
        "verdict": verdict,
        "ref": ref,
        "got": {r["grid"]: r["measured"] for r in results},
        "rel_error": {r["grid"]: r["relative_error"] for r in results},
        "tolerance": tolerance,
        "monotonicity": monotonic,
        "reference_source": "case.json" if declared else "harness closed form",
        "reference_consistency": {
            "consistent": reference_consistent,
            "tolerance_rel": REF_CONSISTENCY_TOL,
            "mismatch": reference_mismatch,
        },
        "unmeasured": unmeasured,
        "repro_cmd": f"python {Path(__file__).name}",
        "artifacts": [
            _artifact_path(out_path / "results.json"),
            _artifact_path(out_path / "verdict.json"),
        ],
        "notes": f"Verdict: {verdict}. Monotonicity: {'PASS' if monotonic else 'FAIL'}. Tolerance: {tolerance}."
    }
    
    with open(out_path / "results.json", "w") as f:
        json.dump(results, f, indent=2)
    
    with open(out_path / "verdict.json", "w") as f:
        json.dump(verdict_data, f, indent=2)
    
    print(f"Verdict: {verdict}")
    print(f"Results written to {out_path}")
    
    return verdict


def _artifact_path(path):
    """Repo-root-relative path when possible, so verdict.json is machine-independent."""
    try:
        return str(Path(path).resolve().relative_to(REPO_ROOT))
    except ValueError:
        return str(path)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="CAD-WIGLEY-HYDRO-LADDER benchmark")
    parser.add_argument("--out", default=None,
                        help="output directory for results.json and verdict.json")
    parser.add_argument("out_positional", nargs="?", default=None,
                        help="output directory (positional form of the same option)")
    args = parser.parse_args()
    out_dir = args.out or args.out_positional or "runs/case_cad_wigley_hydro_ladder"
    run_benchmark(out_dir)
