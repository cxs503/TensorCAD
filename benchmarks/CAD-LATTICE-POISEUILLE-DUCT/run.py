#!/usr/bin/env python3
"""One-shot runner for benchmark CAD-LATTICE-POISEUILLE-DUCT.

Usage (from worktree root /root/tp-agent/work/m35123):
    python3 benchmarks/CAD-LATTICE-POISEUILLE-DUCT/run.py
    python3 benchmarks/CAD-LATTICE-POISEUILLE-DUCT/run.py --out runs/case_cad_lattice_poiseuille_duct --resolutions 6,10,14
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

# Ensure tensorcad is importable from the worktree root
_worktree_root = Path(__file__).resolve().parent.parent.parent
sys.path.insert(0, str(_worktree_root))

from tensorcad.lattice_flow import run_lattice_flow_case


def main():
    parser = argparse.ArgumentParser(description="Run CAD-LATTICE-POISEUILLE-DUCT benchmark")
    parser.add_argument("--out", default="runs/case_cad_lattice_poiseuille_duct")
    parser.add_argument("--resolutions", default="6,10,14")
    parser.add_argument("--tau", type=float, default=0.8)
    parser.add_argument("--body-force", type=float, default=2e-5)
    parser.add_argument("--max-steps", type=int, default=40000)
    parser.add_argument("--radius", type=float, default=0.05)
    parser.add_argument("--axial-cells", type=int, default=4)
    args = parser.parse_args()

    resolutions = tuple(int(v) for v in args.resolutions.split(","))
    outdir = Path(args.out)

    print(f"=== CAD-LATTICE-POISEUILLE-DUCT benchmark ===")
    print(f"  resolutions: {resolutions}")
    print(f"  tau={args.tau}, nu={(args.tau-0.5)/3:.4f}")
    print(f"  body_force={args.body_force}, radius={args.radius}m")
    print(f"  axial_cells={args.axial_cells}, max_steps={args.max_steps}")
    print(f"  output: {outdir}")
    print()

    payload = run_lattice_flow_case(
        outdir,
        resolutions=resolutions,
        radius=args.radius,
        axial_cells=args.axial_cells,
        tau=args.tau,
        body_force=args.body_force,
        max_steps=args.max_steps,
    )

    print()
    print("=== Results ===")
    for case in payload["cases"]:
        metrics = case["result"]["metrics"]
        ref = case["reference"]
        Q = metrics["flow_rate_lattice"]
        Q_ref = ref["flow_rate"]
        Q_eq = metrics["reference_flow_rate_lattice"]
        u = metrics["u_max_lattice"]
        u_ref = ref["u_max"]
        u_eq = metrics["reference_u_max_lattice"]
        err_Q = abs(Q / Q_ref - 1.0) * 100
        err_Q_eq = abs(Q / Q_eq - 1.0) * 100
        err_u = abs(u / u_ref - 1.0) * 100
        err_u_eq = abs(u / u_eq - 1.0) * 100
        print(
            f"r={case['radial_cells']:>2}  h={case['cell_size_m']*1e3:7.3f}mm  "
            f"Q={Q:.6e}  ref={Q_ref:.6e}  Q_err={err_Q:5.2f}%  "
            f"Q_eq_err={err_Q_eq:5.2f}%  "
            f"u={u:.6e}  ref_u={u_ref:.6e}  u_err={err_u:5.2f}%  "
            f"u_eq_err={err_u_eq:5.2f}%  "
            f"steps={metrics['steps']}  time={metrics['solve_seconds']:.1f}s"
        )

    print()
    print("Gates failed:", payload["gates_failed"] or "none")
    print("stream3d_probe:", payload["stream3d_probe"])

    # Convergence info
    conv = payload["convergence"]
    print()
    print("Convergence (vs CAD radius):")
    for i, (res, err) in enumerate(zip(conv["resolutions"], conv["flow_rate_rel_error_vs_cad_radius"])):
        print(f"  r={res}: rel_error={err*100:.4f}%")
    orders = conv["order_vs_cad_radius"]["orders"]
    if len(orders) > 0 and orders[0] is not None:
        print(f"  order (r6->r10): {orders[0]:.3f}")
    if len(orders) > 1 and orders[1] is not None:
        print(f"  order (r10->r14): {orders[1]:.3f}")

    print()
    print("Convergence (vs area-equivalent):")
    for i, (res, err) in enumerate(zip(conv["resolutions"], conv["flow_rate_rel_error_vs_area_equivalent"])):
        print(f"  r={res}: rel_error={err*100:.4f}%")
    orders_eq = conv["order_vs_area_equivalent"]["orders"]
    if len(orders_eq) > 0 and orders_eq[0] is not None:
        print(f"  order (r6->r10): {orders_eq[0]:.3f}")
    if len(orders_eq) > 1 and orders_eq[1] is not None:
        print(f"  order (r10->r14): {orders_eq[1]:.3f}")

    # Write results.json path for downstream
    results_path = outdir / "results.json"
    print(f"\nResults written to: {results_path}")
    return 0 if not payload["gates_failed"] else 1


if __name__ == "__main__":
    sys.exit(main())
