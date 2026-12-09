#!/usr/bin/env python3
"""Benchmark runner for CAD-CAVITY-GHIA-RE5000.

Verifies that the Ghia (1982) Re=5000 centreline reference data in
``tensorcad.cavity_mesh`` matches the published Table I/II values at the
four key points specified in the case specification.

The benchmark does NOT run a CFD solver — TensorCAD is a geometry library.
This case validates the reference-data module so that downstream solver
benchmarks (TensorLBM, TensorFVM, etc.) are anchored to the true published
values.

    python benchmarks/CAD-CAVITY-GHIA-RE5000/run.py --out runs/case_cad_cavity_ghia

Writes ``results.json`` into the output directory and ``verdict.json`` into
the benchmark directory (the committed artifact).  Prints the verdict and
exits non-zero when a gate breaks.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

_REPO_ROOT = Path(__file__).resolve().parents[2]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))

from tensorcad.cavity_mesh import (
    GHIA_RE5000_U_CENTERLINE,
    GHIA_RE5000_V_CENTERLINE,
)


def _linear_interp(coord: float, data: list[tuple[float, float]]) -> float:
    """Linear interpolation into a sorted (coord, value) table."""
    if not data:
        raise ValueError("empty data table")
    # Find bracketing indices
    for i in range(len(data) - 1):
        c0, v0 = data[i]
        c1, v1 = data[i + 1]
        if c0 <= coord <= c1:
            if abs(c1 - c0) < 1e-15:
                return v0
            t = (coord - c0) / (c1 - c0)
            return v0 + t * (v1 - v0)
    # Extrapolate to nearest endpoint
    if coord < data[0][0]:
        return data[0][1]
    return data[-1][1]


def run_benchmark(out_dir: str) -> dict:
    out_path = Path(out_dir)
    out_path.mkdir(parents=True, exist_ok=True)
    bench_dir = Path(__file__).parent

    case_path = bench_dir / "case.json"
    with open(case_path) as f:
        case = json.load(f)

    params = case["params"]
    key_points = params["key_points"]
    rel_tol = float(case["tolerance"]["rel_tol"])

    # Evaluate reference data at key points
    results = []
    max_abs_rel_err = 0.0
    all_pass = True

    for kp in key_points:
        if "y" in kp:
            # u along x=0.5
            coord = kp["y"]
            published = kp["u_published"]
            got = _linear_interp(coord, GHIA_RE5000_U_CENTERLINE)
            quantity = f"u(0.5, {coord})"
        else:
            # v along y=0.5
            coord = kp["x"]
            published = kp["v_published"]
            got = _linear_interp(coord, GHIA_RE5000_V_CENTERLINE)
            quantity = f"v({coord}, 0.5)"

        if abs(published) < 1e-15:
            abs_err = abs(got - published)
            rel_err = abs_err if abs(got) > 1e-15 else 0.0
        else:
            abs_err = abs(got - published)
            rel_err = abs_err / abs(published)

        if rel_err > max_abs_rel_err:
            max_abs_rel_err = rel_err

        if rel_err > rel_tol:
            all_pass = False

        results.append({
            "quantity": quantity,
            "coord": coord,
            "published": published,
            "got": got,
            "abs_err": abs_err,
            "rel_err": rel_err,
            "pass": rel_err <= rel_tol,
        })

    verdict = "PASS" if all_pass else "FAIL"

    output = {
        "mission_id": "m30946",
        "round": 1,
        "verdict": verdict,
        "ref": {
            kp["quantity"]: kp["u_published" if "y" in kp else "v_published"]
            for kp in key_points
        },
        "got": {
            r["quantity"]: r["got"] for r in results
        },
        "rel_error": {
            r["quantity"]: r["rel_err"] for r in results
        },
        "abs_error": {
            r["quantity"]: r["abs_err"] for r in results
        },
        "tolerance": {
            "rel_tol": rel_tol,
            "quantity": "max_abs_rel_err_centreline_over_4_key_points",
        },
        "max_abs_rel_err": max_abs_rel_err,
        "all_points_pass": all_pass,
        "repro_cmd": f"python {Path(__file__).relative_to(_REPO_ROOT)} --out {out_dir}",
        "artifacts": [
            str(out_path / "results.json"),
            str(bench_dir / "verdict.json"),
        ],
        "notes": (
            f"Verdict: {verdict}. Four key points from Ghia (1982) Table I/II "
            f"at Re=5000. Max abs rel error: {max_abs_rel_err:.6e} vs tolerance "
            f"{rel_tol}. Reference data digitised from OCR witness "
            f"ghia1982_tables_I_II.ocr.txt (journal pp.398-399). "
            f"Previous implementation had errors of 0.40-0.55 at every key point; "
            f"this run uses the corrected data."
        ),
    }

    with open(out_path / "results.json", "w") as f:
        json.dump(output, f, indent=2)
    with open(bench_dir / "verdict.json", "w") as f:
        json.dump(output, f, indent=2)

    print(f"Verdict: {verdict}")
    for r in results:
        status = "PASS" if r["pass"] else "FAIL"
        print(f"  {r['quantity']}: published={r['published']}, got={r['got']:.5f}, rel_err={r['rel_err']:.6e} [{status}]")
    
    if not all_pass:
        sys.exit(1)


def main():
    parser = argparse.ArgumentParser(description="Run CAD-CAVITY-GHIA-RE5000 benchmark")
    parser.add_argument("--out", required=True, help="Output directory")
    args = parser.parse_args()
    run_benchmark(args.out)


if __name__ == "__main__":
    main()
