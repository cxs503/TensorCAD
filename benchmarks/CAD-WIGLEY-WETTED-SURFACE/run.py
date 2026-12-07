#!/usr/bin/env python3
"""Benchmark runner for CAD-WIGLEY-WETTED-SURFACE.

Runs the Wigley hull wetted-surface-area benchmark on a 3-rung resolution
ladder and compares the mesh-integrated area against the analytic composite
Gauss-Legendre quadrature of the same surface (no elementary primitive, so
the reference is a quadrature, not a closed form -- same-source, not an
external anchor).

    python benchmarks/CAD-WIGLEY-WETTED-SURFACE/run.py --out runs/case_cad_wigley_wetted

Writes ``results.json`` (per-rung detail, the zero-hand-copy source) into the
output directory and ``verdict.json`` into the benchmark directory (the
committed artifact).  Prints the verdict and exits non-zero when the gate
breaks.

Gate (predeclared in case.json): |got - ref| / |ref| at the FINEST rung must
be <= tolerance.rel_tol (2 %).  Monotonicity of the ladder and the observed
convergence order are diagnostics, reported in the verdict notes.
"""
from __future__ import annotations

import argparse
import datetime
import json
import math
import platform
import subprocess
import sys
import time
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent.parent
sys.path.insert(0, str(REPO_ROOT))

import tensorcad.wigley as wigley

#: How far the declared reference may sit from the live quadrature before the
#: case is called inconsistent.  The declared value is rounded to nine
#: decimals, so 1e-8 is generous but far below any tolerance the benchmark
#: cares about.
REF_CONSISTENCY_TOL = 1e-8

BENCHMARK_ID = "tensorbench.geometry.wigley_wetted_surface"
BENCHMARK_VERSION = "1.0.0"
SCHEMA_VERSION = "1.0.0"


def _git_revision() -> str:
    try:
        out = subprocess.run(
            ["git", "rev-parse", "HEAD"],
            cwd=str(REPO_ROOT), capture_output=True, text=True, timeout=5,
        )
        if out.returncode == 0:
            return out.stdout.strip()
    except Exception:
        pass
    return "unknown"


def _git_dirty() -> bool | None:
    try:
        out = subprocess.run(
            ["git", "status", "--porcelain"],
            cwd=str(REPO_ROOT), capture_output=True, text=True, timeout=5,
        )
        return bool(out.stdout.strip())
    except Exception:
        return None


def _artifact_path(path: Path) -> str:
    """Repo-root-relative path when possible, so verdict.json is machine-independent."""
    try:
        return str(path.resolve().relative_to(REPO_ROOT))
    except ValueError:
        return str(path)


def run_benchmark(out_dir: Path) -> int:
    case_path = Path(__file__).parent / "case.json"
    with open(case_path) as f:
        case = json.load(f)

    L = float(case["params"]["L_m"])
    B = float(case["params"]["B_m"])
    T = float(case["params"]["T_m"])
    n = float(case["params"]["n"])
    m = float(case["params"]["m"])
    grids = [tuple(int(v) for v in g) for g in case["params"]["grids"]]
    rel_tol = float(case["tolerance"]["rel_tol"])
    declared_ref = float(case["ref"][0]["value"])

    # --- reference consistency: the declared number must be the number this
    # hull form actually has.  A declared reference that disagrees with the
    # live quadrature is a FAIL, not a warning.
    computed_ref = wigley.analytic_wetted_surface_area(L, B, T, n, m)
    ref_consistent = abs(declared_ref - computed_ref) <= REF_CONSISTENCY_TOL * abs(computed_ref)
    ref = declared_ref if ref_consistent else computed_ref

    started_at = datetime.datetime.now(datetime.timezone.utc).isoformat()
    t0 = time.monotonic()

    rungs = []
    for nx, nz in grids:
        params = wigley.WigleyParameters(
            length=L, beam=B, draft=T, nx=nx, nz=nz,
            longitudinal_exponent=n, vertical_exponent=m,
        )
        model = wigley.generate_wigley(params)
        got = float(model.hydrostatics.wetted_surface_area)
        rel_err = abs(got - ref) / abs(ref)
        signed = (got - ref) / ref
        rungs.append({
            "grid": f"{nx}x{nz}",
            "nx": nx,
            "nz": nz,
            "h": 1.0 / (nz - 1),
            "triangles": len(model.mesh.faces),
            "wetted_surface_area_m2": got,
            "signed_rel_error": signed,
            "abs_rel_error": rel_err,
        })
    wall_s = time.monotonic() - t0

    finest = rungs[-1]
    gate_ok = ref_consistent and math.isfinite(finest["abs_rel_error"]) and finest["abs_rel_error"] <= rel_tol

    # --- diagnostics (reported, not gated): monotonic ladder + observed order
    abs_errs = [r["abs_rel_error"] for r in rungs]
    monotonic = all(a > b for a, b in zip(abs_errs, abs_errs[1:]))
    orders = []
    for a, b in zip(rungs, rungs[1:]):
        if a["abs_rel_error"] > 0 and b["abs_rel_error"] > 0:
            orders.append(math.log(a["abs_rel_error"] / b["abs_rel_error"])
                          / math.log(a["h"] / b["h"]))
    observed_order = sum(orders) / len(orders) if orders else float("nan")

    verdict = "PASS" if gate_ok else "FAIL"
    notes = []
    if not ref_consistent:
        notes.append(
            f"declared ref {declared_ref} disagrees with live quadrature "
            f"{computed_ref:.12f} beyond {REF_CONSISTENCY_TOL:g} relative; "
            f"gate evaluated against the live value"
        )
    notes.append(
        f"ladder |err| = {[f'{e:.3e}' for e in abs_errs]} "
        f"({'monotone' if monotonic else 'NOT monotone'}); "
        f"observed order {observed_order:.2f} (h = 1/(nz-1)); "
        f"all signed errors negative as expected for a chord loft"
        if all(r["signed_rel_error"] < 0 for r in rungs) else
        f"ladder |err| = {[f'{e:.3e}' for e in abs_errs]} "
        f"({'monotone' if monotonic else 'NOT monotone'}); "
        f"observed order {observed_order:.2f}; SIGN FLIP in ladder -- investigate"
    )
    notes.append(
        "reference is same-source analytic quadrature (composite Gauss-Legendre, "
        "4 panels x 24 nodes), not an external anchor; 2% tolerance per case spec"
    )

    results = {
        "schema": f"tensorbench.result/{SCHEMA_VERSION}",
        "benchmark_id": BENCHMARK_ID,
        "benchmark_version": BENCHMARK_VERSION,
        "case_code": case["code"],
        "started_at": started_at,
        "wall_seconds": wall_s,
        "environment": {
            "python": platform.python_version(),
            "platform": platform.platform(),
            "git_revision": _git_revision(),
            "git_dirty": _git_dirty(),
        },
        "parameters": {"L_m": L, "B_m": B, "T_m": T, "n": n, "m": m, "grids": grids},
        "reference": {
            "quantity": "wetted_surface_area",
            "unit": "m^2",
            "declared": declared_ref,
            "computed_live": computed_ref,
            "consistent": ref_consistent,
            "source": case["ref"][0]["source"],
            "locator": case["ref"][0]["locator"],
        },
        "rungs": rungs,
        "gate": {
            "quantity": case["tolerance"]["quantity"],
            "rel_tol": rel_tol,
            "finest_rung": finest["grid"],
            "finest_abs_rel_error": finest["abs_rel_error"],
            "passed": gate_ok,
        },
        "diagnostics": {
            "monotone_ladder": monotonic,
            "observed_order": observed_order,
        },
        "verdict": verdict,
    }

    out_dir.mkdir(parents=True, exist_ok=True)
    results_path = out_dir / "results.json"
    with open(results_path, "w") as f:
        json.dump(results, f, indent=2)

    verdict_path = Path(__file__).parent / "verdict.json"
    verdict_doc = {
        "mission_id": 30554,
        "round": 1,
        "verdict": verdict,
        "ref": {"wetted_surface_area_m2": ref, "source": case["ref"][0]["source"]},
        "got": {
            f"wetted_surface_area_m2@{r['grid']}": r["wetted_surface_area_m2"]
            for r in rungs
        },
        "rel_error": {
            f"abs_rel_error@{r['grid']}": r["abs_rel_error"] for r in rungs
        },
        "tolerance": {
            "quantity": case["tolerance"]["quantity"],
            "rel_tol": rel_tol,
            "note": case["tolerance"]["note"],
        },
        "repro_cmd": "python benchmarks/CAD-WIGLEY-WETTED-SURFACE/run.py --out runs/case_cad_wigley_wetted",
        "artifacts": [
            _artifact_path(results_path),
            _artifact_path(verdict_path),
        ],
        "notes": " ".join(notes),
    }
    with open(verdict_path, "w") as f:
        json.dump(verdict_doc, f, indent=2)

    print(f"reference (declared)  = {ref:.9f} m^2")
    print(f"reference (live quad) = {computed_ref:.9f} m^2 (consistent={ref_consistent})")
    for r in rungs:
        print(
            f"grid {r['grid']:>8}: S = {r['wetted_surface_area_m2']:.9f} m^2 "
            f"signed_err = {100 * r['signed_rel_error']:+.5f} % "
            f"abs_err = {r['abs_rel_error']:.3e}"
        )
    print(
        f"gate: finest rung {finest['grid']} abs_rel_error = {finest['abs_rel_error']:.3e} "
        f"<= {rel_tol:g} -> {verdict}"
    )
    print(f"results: {results_path}")
    print(f"verdict: {verdict_path}")
    return 0 if gate_ok else 1


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", default="runs/case_cad_wigley_wetted",
                        help="output directory for results.json (default: runs/case_cad_wigley_wetted)")
    args = parser.parse_args()
    out_dir = Path(args.out)
    if not out_dir.is_absolute():
        out_dir = REPO_ROOT / out_dir
    return run_benchmark(out_dir)


if __name__ == "__main__":
    sys.exit(main())
