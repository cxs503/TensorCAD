#!/usr/bin/env python3
"""CAD-NURBS-CYLINDER-AREA: NURBS-exact rational cylinder lateral area.

The surface is the exact tensor-product rational NURBS cylinder from
``tensorcad.nurbs.cylinder_surface``: ``u`` is the exact circle (3 rational
quadratic arcs, 120 deg each), ``v`` is linear, so the patch is the true
cylinder (developable surface, one principal curvature = 0). Its lateral area
is the analytic ``2*pi*r*h`` to round-off.

Gates (predeclared in case.json):
  1. relative error must decrease from quadrature order to order
     (machine-epsilon noise < 1e-10 ignored, as in the sphere case);
  2. the finest order (24) must be within rel_tol = 0.01.

    python benchmarks/CAD-NURBS-CYLINDER-AREA/run.py --out runs/case_cad_nurbs_cylinder_area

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

from tensorcad.nurbs import circle_curve, cylinder_surface


def run_benchmark(out_dir: str) -> dict:
    out_path = Path(out_dir)
    out_path.mkdir(parents=True, exist_ok=True)
    bench_dir = Path(__file__).parent

    case_path = bench_dir / "case.json"
    with open(case_path) as f:
        case = json.load(f)

    params = case["params"]
    r = float(params["radius_m"])
    h = float(params["height_m"])
    arcs = int(params["arcs"])
    orders = [int(o) for o in params["quadrature_orders"]]
    rel_tol = float(case["tolerance"]["rel_tol"])

    # Analytic reference, evaluated in code (never transcribed)
    ref_area = 2.0 * math.pi * r * h
    # Cross-check: developable surface unrolls to a rectangle whose width is
    # the NURBS circle arc length and whose height is h.
    circle = circle_curve(r, z=0.0, arcs=arcs)
    circumference = circle.arc_length(order=24)
    ref_area_unroll = circumference * h
    if abs(ref_area - ref_area_unroll) / ref_area > 1e-9:
        raise RuntimeError("reference derivations disagree -- do not trust the ref")

    # Build the NURBS cylinder
    cyl = cylinder_surface(r, h, arcs=arcs)

    # Compute area at each quadrature order
    rows = []
    for order in orders:
        area = cyl.area(order=order)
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
        "mission_id": "m30818",
        "round": 1,
        "verdict": verdict,
        "ref": {
            "lateral_surface_area": ref_area,
            "lateral_surface_area_unroll_crosscheck": ref_area_unroll,
            "unit": "m^2",
        },
        "got": {
            str(row["order"]): {"lateral_surface_area": row["area"]}
            for row in rows
        },
        "rel_error": {
            str(row["order"]): {"lateral_surface_area": row["relative_error"]}
            for row in rows
        },
        "tolerance": {
            "rel_tol": rel_tol,
            "quantity": "abs_rel_error_lateral_area_at_order_24",
        },
        "monotonicity": monotonic,
        "repro_cmd": f"python {Path(__file__).relative_to(_REPO_ROOT)} --out {out_dir}",
        "artifacts": [
            str(out_path / "results.json"),
            str(bench_dir / "verdict.json"),
            str(out_path / "convergence.png"),
        ],
        "notes": (
            f"Verdict: {verdict}. NURBS cylinder (r={r}, h={h}, arcs={arcs}) lateral area "
            f"integrated by Gauss-Legendre quadrature at orders {orders}. "
            f"Finest-order relative error {finest_err:.3e} vs rel_tol {rel_tol}; "
            f"monotonic decrease {monotonic}. Developable-surface regime (one principal "
            f"curvature = 0) contrasts with the CAD-NURBS-SPHERE-AREA constant-curvature case."
        ),
    }

    with open(out_path / "results.json", "w") as f:
        json.dump(output, f, indent=2)
    with open(bench_dir / "verdict.json", "w") as f:
        json.dump(output, f, indent=2)

    # Convergence plot
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        fig, ax = plt.subplots(figsize=(7, 4.5))
        ax.loglog([row["order"] for row in rows],
                  [max(row["relative_error"], 1e-16) for row in rows],
                  "o-", label="cylinder (this case)")
        ax.axhline(rel_tol, color="r", ls="--", lw=1, label=f"rel_tol = {rel_tol}")
        ax.set_xlabel("Gauss-Legendre quadrature order")
        ax.set_ylabel("relative error vs 2*pi*r*h")
        ax.set_title("CAD-NURBS-CYLINDER-AREA: lateral area convergence")
        ax.grid(True, which="both", alpha=0.3)
        ax.legend()
        fig.tight_layout()
        fig.savefig(out_path / "convergence.png", dpi=150)
        plt.close(fig)
    except Exception as exc:  # plot is a report aid, not a gate
        print(f"[warn] convergence plot skipped: {exc}", file=sys.stderr)

    print(json.dumps({
        "verdict": verdict,
        "ref": ref_area,
        "finest_order": orders[-1],
        "finest_area": rows[-1]["area"],
        "finest_rel_error": finest_err,
        "monotonic": monotonic,
    }, indent=2))
    return output


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", default="runs/case_cad_nurbs_cylinder_area")
    args = parser.parse_args()
    run_benchmark(args.out)


if __name__ == "__main__":
    main()
