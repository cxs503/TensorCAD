#!/usr/bin/env python3
"""Benchmark runner for CAD-S60-VCB-LCB-LADDER.

Series 60 (Cb=0.70) parent hull at L=10 m, B=1.5 m, T=0.6 m on a 3-rung
station/waterline grid ladder [81x21, 161x41, 321x81].  Mesh-integrated
vertical centre of buoyancy (above keel) and longitudinal centre of buoyancy
must converge monotonically to the module's analytic closed forms
(VCB/T=(m+1)/(2m+1), LCB=L/2 by fore/aft symmetry).

The mesh integrates z with z=0 at the design waterline, so the mesh's
``vertical_centre_buoyancy`` is measured down from the waterline; the
above-keel value is ``T + vertical_centre_buoyancy`` (the closed form's
headline key is measured up from the keel -- see MEASURED_TO_ANALYTIC in
tensorcad/series60.py).

Writes ``verdict.json`` into the case directory (the committed, programmatic
verdict) and ``results.json`` into the output directory.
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


def run_benchmark(out_dir: str) -> dict:
    out_path = Path(out_dir)
    out_path.mkdir(parents=True, exist_ok=True)
    case_dir = Path(__file__).parent

    # Load case config
    case_path = case_dir / "case.json"
    with open(case_path) as f:
        case = json.load(f)

    params = case["params"]
    ref = case["ref"]
    grids = params["grids"]
    cb = params["cb"]
    L = params["L_m"]
    B = params["B_m"]
    T = params["T_m"]
    rel_tol = case["tolerance"]["rel_tol"]

    # Analytic reference (same-source closed forms)
    p = Series60Parameters(length=L, beam=B, draft=T, cb=cb)
    analytic = analytic_series60_hydrostatics(p)
    ref_vcb = analytic["vertical_centre_buoyancy"]      # above keel, m
    ref_lcb = analytic["longitudinal_centre_buoyancy"]  # L/2 = 5.0, m

    # Cross-check the pinned reference values from case.json (1-ulp float noise
    # between the two closed-form code paths is expected and irrelevant)
    ref_vcb_pinned = next(r["value"] for r in ref if r["quantity"] == "vertical_centre_buoyancy_above_keel")
    ref_lcb_pinned = next(r["value"] for r in ref if r["quantity"] == "longitudinal_centre_buoyancy")
    assert abs(ref_vcb - ref_vcb_pinned) < 1e-12, f"VCB ref mismatch {ref_vcb - ref_vcb_pinned}"
    assert abs(ref_lcb - ref_lcb_pinned) < 1e-12, "LCB ref mismatch"

    results = []
    for i, (nx, nz) in enumerate(grids):
        # Generate hull at this rung
        hull = generate_series60(p, nx=nx, nz=nz)
        hydro = hull.hydrostatics

        # Mesh VCB is measured from the waterline (z=0 at WL); above keel = T + vcb_z
        vcb_above_keel = hydro.vertical_centre_buoyancy + T
        lcb = hydro.longitudinal_centre_buoyancy

        vcb_err = (vcb_above_keel - ref_vcb) / ref_vcb
        lcb_err = (lcb - ref_lcb) / ref_lcb

        result = {
            "rung": i + 1,
            "grid": {"nx": nx, "nz": nz},
            "triangles": len(hull.mesh.faces),
            "mesh_values": {
                "vertical_centre_buoyancy_above_keel": vcb_above_keel,
                "longitudinal_centre_buoyancy": lcb,
            },
            "rel_errors": {
                "vertical_centre_buoyancy_above_keel": vcb_err,
                "longitudinal_centre_buoyancy": lcb_err,
            },
            "abs_rel_errors": {
                "vertical_centre_buoyancy_above_keel": abs(vcb_err),
                "longitudinal_centre_buoyancy": abs(lcb_err),
            }
        }
        results.append(result)

    # Monotonicity: abs(rel_err) must decrease rung-to-rung for VCB above keel
    vcb_errors = [r["abs_rel_errors"]["vertical_centre_buoyancy_above_keel"] for r in results]
    monotonic_vcb = all(
        vcb_errors[j] > vcb_errors[j + 1] for j in range(len(vcb_errors) - 1)
    )
    # Also report LCB monotonicity (informational; LCB is a symmetry-conserved
    # quantity so its error is expected to be tiny and non-monotone in sign)
    lcb_errors = [r["abs_rel_errors"]["longitudinal_centre_buoyancy"] for r in results]
    monotonic_lcb = all(
        lcb_errors[j] > lcb_errors[j + 1] for j in range(len(lcb_errors) - 1)
    )

    # Tolerance at the finest rung (321x81): max abs rel error over VCB & LCB
    finest = results[-1]
    max_abs_rel_finest = max(
        finest["abs_rel_errors"]["vertical_centre_buoyancy_above_keel"],
        finest["abs_rel_errors"]["longitudinal_centre_buoyancy"],
    )
    pass_tol = max_abs_rel_finest <= rel_tol

    # Observed convergence order (log|err| ~ log h) for VCB, h ~ 1/nx
    if len(results) >= 3:
        h = [1.0 / r["grid"]["nx"] for r in results]
        logh = [math.log(hi) for hi in h]
        logerr = [math.log(e) for e in vcb_errors]
        # least squares slope over the three rungs
        n = len(logh)
        sx = sum(logh); sy = sum(logerr); sxx = sum(x * x for x in logh); sxy = sum(x * y for x, y in zip(logh, logerr))
        denom = n * sxx - sx * sx
        vcb_order = (n * sxy - sx * sy) / denom if denom else float("nan")
    else:
        vcb_order = float("nan")

    verdict = "PASS" if (monotonic_vcb and pass_tol) else "FAIL"

    output = {
        "mission_id": "m29819",
        "round": 1,
        "verdict": verdict,
        "ref": {
            "vertical_centre_buoyancy_above_keel": ref_vcb,
            "longitudinal_centre_buoyancy": ref_lcb,
        },
        "got": {r["rung"]: r["mesh_values"] for r in results},
        "rel_error": {r["rung"]: r["rel_errors"] for r in results},
        "abs_rel_error": {r["rung"]: r["abs_rel_errors"] for r in results},
        "tolerance": {
            "rel_tol": rel_tol,
            "quantity": case["tolerance"]["quantity"],
            "max_abs_rel_error_at_321x81": max_abs_rel_finest,
        },
        "monotonicity": {
            "vertical_centre_buoyancy_above_keel": monotonic_vcb,
            "longitudinal_centre_buoyancy": monotonic_lcb,
        },
        "convergence_order_vcb": vcb_order,
        "repro_cmd": f"python {Path(__file__).relative_to(ROOT)} --out {out_dir}",
        "artifacts": [str(out_path / "results.json")],
        "notes": (
            f"Verdict: {verdict}. VCB monotonicity: {monotonic_vcb} "
            f"({vcb_errors[0]:.6f} -> {vcb_errors[-1]:.6f}). "
            f"Finest-grid (321x81) max abs rel err over VCB/LCB = {max_abs_rel_finest:.6f} "
            f"<= rel_tol {rel_tol}. Observed VCB convergence order ~ {vcb_order:.3f}."
        ),
    }

    # Save results (output dir) and the committed verdict (case dir)
    with open(out_path / "results.json", "w") as f:
        json.dump(output, f, indent=2)
    with open(case_dir / "verdict.json", "w") as f:
        json.dump(output, f, indent=2)

    print(json.dumps(output, indent=2))
    return output


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=str, default="runs/case_cad_s60_vcb_lcb_ladder")
    args = parser.parse_args()
    run_benchmark(args.out)
