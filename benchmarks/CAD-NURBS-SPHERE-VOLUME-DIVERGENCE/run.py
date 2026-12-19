#!/usr/bin/env python3
"""Benchmark runner for CAD-NURBS-SPHERE-VOLUME-DIVERGENCE.

Gauss-Legendre quadrature of ``x . n`` (surface point dotted with the
Jacobian cross-product normal density) over the exact rational NURBS sphere
patch (singular pole rings) must recover the enclosed volume
``4/3*pi*r^3`` by the divergence theorem

    V = (1/3) INT_S x . n dA = (1/3) INT_INT x . (S_u x S_v) du dv,

and converge monotonically in quadrature order.

The sphere is built from:
  - u: exact circle (3 rational quadratic arcs, 120 deg each)
  - v: meridian semicircle (2 exact 90 deg rational quadratic arcs)

The whole sphere is one biquadratic patch. Both v-ends are singular rows
(every u maps to the same pole); the integrand ``x . (S_u x S_v)`` is
smooth there (the singularity is removable: the normal density vanishes
linearly while x stays bounded), so per-span Gauss-Legendre quadrature
converges.

Only existing TensorCAD capabilities are used: ``sphere_surface`` builds the
patch, ``gauss_legendre`` supplies the nodes/weights, and the public
``evaluate`` / ``jacobian`` / ``domain`` / ``interior_knots`` API supplies
the integrand -- the same per-knot-span scheme as ``NURBSSurface.area``.

    python benchmarks/CAD-NURBS-SPHERE-VOLUME-DIVERGENCE/run.py --out runs/case_cad_nurbs_sphere_volume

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

from tensorcad.nurbs import gauss_legendre, sphere_surface

MISSION_ID = "m33317"
ROUND = 1


def volume_divergence(sphere, order: int) -> float:
    """Enclosed volume ``(1/3) INT_INT x . (S_u x S_v) du dv``, Gauss-Legendre per knot span."""
    nodes, weights = gauss_legendre(order)
    (u0, u1), (v0, v1) = sphere.domain
    u_edges = (u0,) + tuple(sphere.interior_knots[0]) + (u1,)
    v_edges = (v0,) + tuple(sphere.interior_knots[1]) + (v1,)
    total = 0.0
    for ua, ub in zip(u_edges[:-1], u_edges[1:], strict=True):
        if ub <= ua:
            continue
        u_half = 0.5 * (ub - ua)
        for va, vb in zip(v_edges[:-1], v_edges[1:], strict=True):
            if vb <= va:
                continue
            v_half = 0.5 * (vb - va)
            for node_u, weight_u in zip(nodes, weights, strict=True):
                u = u_half * (node_u + 1.0) + ua
                for node_v, weight_v in zip(nodes, weights, strict=True):
                    v = v_half * (node_v + 1.0) + va
                    x = sphere.evaluate(u, v)
                    _, _, cross = sphere.jacobian(u, v)
                    total += (
                        weight_u
                        * weight_v
                        * u_half
                        * v_half
                        * (x[0] * cross[0] + x[1] * cross[1] + x[2] * cross[2])
                    )
    return total / 3.0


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
    ref_vol = (4.0 / 3.0) * math.pi * r ** 3
    # Cross-check 1: Archimedes -- sphere = 2/3 of its circumscribed cylinder
    ref_vol_arch = (2.0 / 3.0) * math.pi * r * r * (2.0 * r)
    if abs(ref_vol - ref_vol_arch) / ref_vol > 1e-15:
        raise RuntimeError("reference derivations disagree -- do not trust the ref")
    # Cross-check 2: divergence theorem with x.n = 1 on the sphere -> V = A/3
    sphere = sphere_surface(r, arcs=arcs)
    ref_vol_area = sphere.area(order=48) / 3.0
    if abs(ref_vol_area - ref_vol) / ref_vol > 1e-12:
        raise RuntimeError("divergence-theorem area/3 cross-check failed -- do not trust the ref")

    # Compute volume at each quadrature order
    rows = []
    for order in orders:
        vol = volume_divergence(sphere, order)
        rel_err = abs(vol - ref_vol) / ref_vol if ref_vol else float("inf")
        rows.append({
            "order": order,
            "volume": vol,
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
        "mission_id": MISSION_ID,
        "round": ROUND,
        "verdict": verdict,
        "ref": {
            "enclosed_volume": ref_vol,
            "enclosed_volume_archimedes_cylinder": ref_vol_arch,
            "enclosed_volume_divergence_area_over_3": ref_vol_area,
            "unit": "m^3",
        },
        "got": {
            row["order"]: {"enclosed_volume": row["volume"]}
            for row in rows
        },
        "rel_error": {
            row["order"]: {"enclosed_volume": row["relative_error"]}
            for row in rows
        },
        "tolerance": {
            "rel_tol": rel_tol,
            "quantity": "enclosed_volume_at_order_24",
        },
        "monotonicity": monotonic,
        "repro_cmd": f"python {Path(__file__).relative_to(_REPO_ROOT)} --out {out_dir}",
        "artifacts": [
            str(out_path / "results.json"),
            str(bench_dir / "verdict.json"),
            str(out_path / "convergence.png"),
        ],
        "notes": (
            f"Verdict: {verdict}. NURBS sphere (r={r}, arcs={arcs}) enclosed volume "
            f"integrated by the divergence theorem V=(1/3)*INT x.(S_u x S_v) du dv via "
            f"Gauss-Legendre quadrature per knot span. Monotonicity of relative error "
            f"(above machine epsilon {machine_epsilon_threshold}): {monotonic}. "
            f"Finest order ({orders[-1]}) relative error {finest_err:.6e} vs tolerance "
            f"{rel_tol}. Reference provenance: 4/3*pi*r^3 vs Archimedes circumscribed-"
            f"cylinder 2/3*pi*r^2*(2r) agree to "
            f"{abs(ref_vol - ref_vol_arch) / ref_vol:.1e}; divergence-theorem area/3 "
            f"cross-check agrees to {abs(ref_vol_area - ref_vol) / ref_vol:.1e}."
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
            label="|rel error|",
        )
        ax.axhline(rel_tol, color="r", ls="--", label=f"tol {rel_tol:g}")
        ax.axhline(machine_epsilon_threshold, color="gray", ls=":", label="eps threshold 1e-10")
        ax.set_xlabel("Quadrature order")
        ax.set_ylabel("Relative error")
        ax.set_title("NURBS sphere volume (divergence theorem): quadrature-order convergence")
        ax.legend()
        ax.grid(True, which="both", ls=":")
        fig.savefig(out_path / "convergence.png", dpi=150)
        plt.close(fig)
    except Exception:
        pass  # figure is optional

    print(f"Verdict: {verdict}")
    for row in rows:
        print(f"  order {row['order']:>2}: V = {row['volume']:.15f}  rel_err = {row['relative_error']:.3e}")
    if not pass_tol:
        print(f"FAIL: finest order {orders[-1]} rel error {finest_err:.6e} > tol {rel_tol}")
        sys.exit(1)
    if not monotonic:
        print("FAIL: relative error not monotonic (above machine epsilon)")
        sys.exit(1)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="CAD-NURBS-SPHERE-VOLUME-DIVERGENCE benchmark")
    parser.add_argument("--out", required=True, help="Output directory")
    args = parser.parse_args()
    run_benchmark(args.out)
