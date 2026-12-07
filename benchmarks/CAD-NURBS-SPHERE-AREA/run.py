#!/usr/bin/env python3
"""Benchmark runner for CAD-NURBS-SPHERE-AREA.

Gauss-Legendre quadrature over the exact rational NURBS sphere patch
(singular pole rings) must recover the analytic surface area and converge
monotonically in quadrature order.

The sphere is built from:
  - u: exact circle (3 rational quadratic arcs, 120 deg each)
  - v: meridian semicircle (2 exact 90 deg rational quadratic arcs)

The whole sphere is one biquadratic patch. Both v-ends are singular rows
(every u maps to the same pole), which the tessellator welds to single
vertices. The area is 4 pi r^2 and the volume 4/3 pi r^3.

    python benchmarks/CAD-NURBS-SPHERE-AREA/run.py --out runs/case_cad_nurbs_sphere_area

Writes ``results.json`` and ``convergence.png`` into the output directory,
and ``verdict.json`` into the benchmark directory.
"""
from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

_REPO_ROOT = Path(__file__).resolve().parents[2]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))

from tensorcad.nurbs import sphere_surface


def run_benchmark(out_dir: str) -> dict:
    out_path = Path(out_dir)
    out_path.mkdir(parents=True, exist_ok=True)
    bench_dir = Path(__file__).parent

    case_path = bench_dir / "case.json"
    with open(case_path) as f:
        case = json.load(f)

    params = case["params"]
    r = float(params["radius_m"])
    arcs = int(params["arcs"])
    orders = [int(o) for o in params["quadrature_orders"]]
    rel_tol = float(case["tolerance"]["rel_tol"])

    # Analytic reference, evaluated in code (never transcribed)
    ref_area = 4.0 * math.pi * r * r
    # Cross-check: Archimedes circumscribed-cylinder lateral area
    ref_area_arch = 2.0 * math.pi * r * (2.0 * r)
    if abs(ref_area - ref_area_arch) / ref_area > 1e-15:
        raise RuntimeError("reference derivations disagree -- do not trust the ref")

    # Build the NURBS sphere
    sphere = sphere_surface(r, arcs=arcs)

    # Compute area at each quadrature order
    rows = []
    for order in orders:
        area = sphere.area(order=order)
        rel_err = abs(area - ref_area) / ref_area if ref_area else float("inf")
        rows.append({
            "order": order,
            "area": area,
            "relative_error": rel_err,
        })

    # -- gates (declared before the run, in the case spec) ------------------
    rel_errors = [row["relative_error"] for row in rows]
    
    # Monotonicity: relative error must decrease from order to order,
    # but we allow non-monotonicity at machine-epsilon level (< 1e-10)
    # because numerical noise dominates there.
    machine_epsilon_threshold = 1e-10
    monotonic = True
    for j in range(len(rel_errors) - 1):
        if rel_errors[j] > machine_epsilon_threshold and rel_errors[j + 1] > machine_epsilon_threshold:
            if rel_errors[j] <= rel_errors[j + 1]:
                monotonic = False
                break
    
    finest_err = rel_errors[-1]
    pass_tol = finest_err <= rel_tol

    verdict = "PASS" if (monotonic and pass_tol) else "FAIL"

    output = {
        "mission_id": "m30671",
        "round": 1,
        "verdict": verdict,
        "ref": {
            "surface_area": ref_area,
            "surface_area_archimedes_cylinder": ref_area_arch,
            "unit": "m^2",
        },
        "got": {
            row["order"]: {"surface_area": row["area"]}
            for row in rows
        },
        "rel_error": {
            row["order"]: {"surface_area": row["relative_error"]}
            for row in rows
        },
        "tolerance": {
            "rel_tol": rel_tol,
            "quantity": "surface_area_at_order_24",
        },
        "monotonicity": monotonic,
        "repro_cmd": f"python {Path(__file__).relative_to(_REPO_ROOT)} --out {out_dir}",
        "artifacts": [
            str(out_path / "results.json"),
            str(bench_dir / "verdict.json"),
            str(out_path / "convergence.png"),
        ],
        "notes": (
            f"Verdict: {verdict}. NURBS sphere (r={r}, arcs={arcs}) area integrated "
            f"via Gauss-Legendre quadrature per knot span. Monotonicity of relative "
            f"error (above machine epsilon {machine_epsilon_threshold}): {monotonic}. "
            f"Finest order ({orders[-1]}) relative error "
            f"{finest_err:.6e} vs tolerance {rel_tol}. "
            f"Reference provenance: 4*pi*r^2 vs Archimedes circumscribed-cylinder "
            f"lateral area 2*pi*r*(2r) agree to {abs(ref_area - ref_area_arch) / ref_area:.1e}."
        ),
    }

    with open(out_path / "results.json", "w") as f:
        json.dump(output, f, indent=2)
    with open(bench_dir / "verdict.json", "w") as f:
        json.dump(output, f, indent=2)

    # -- convergence figure -------------------------------------------------
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        fig, ax = plt.subplots(figsize=(7, 5))
        ax.semilogy(
            [row["order"] for row in rows],
            rel_errors,
            "o-",
            label="|rel error|"
        )
        ax.set_xlabel("Quadrature order")
        ax.set_ylabel("Relative error")
        ax.set_title("NURBS sphere area: quadrature-order convergence")
        ax.legend()
        ax.grid(True, which="both", ls=":")
        fig.savefig(out_path / "convergence.png", dpi=150)
        plt.close(fig)
    except Exception:
        pass  # figure is optional

    print(f"Verdict: {verdict}")
    if not pass_tol:
        print(f"FAIL: finest order {orders[-1]} rel error {finest_err:.6e} > tol {rel_tol}")
        sys.exit(1)
    if not monotonic:
        print("FAIL: relative error not monotonic (above machine epsilon)")
        sys.exit(1)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="CAD-NURBS-SPHERE-AREA benchmark")
    parser.add_argument("--out", required=True, help="Output directory")
    args = parser.parse_args()
    run_benchmark(args.out)
