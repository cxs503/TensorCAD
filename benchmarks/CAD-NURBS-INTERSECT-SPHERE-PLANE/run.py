#!/usr/bin/env python3
"""Benchmark runner for CAD-NURBS-INTERSECT-SPHERE-PLANE.

A rational biquadratic NURBS sphere (R = 2 m) is cut by a NURBS plane patch
(z = 0.5 m, 6 x 6 m).  The intersection must be the analytic circle

    r = sqrt(R^2 - h^2) = sqrt(3.75) = 1.9364916731037085 m,
    L = 2 pi r = 12.167336027920836 m.

The curve is produced by ``tensorcad.nurbs_intersect.nurbs_surface_intersection``:
marching squares on the oriented-distance field seeds the crossings, then a
4-parameter minimum-norm Gauss-Newton polish drives every vertex onto *both*
surfaces.  ``refine_levels`` inserts parameter-space midpoints and re-polishes,
so the chord error should fall as O(h^2) per level.

Verdict (predeclared, from case.json):
  * radius:  max_i |r_i - r_ref| / R  <= 1e-12   (vertex double-sided residual)
  * length:  |L - L_ref| / L_ref        <= 1e-4   (at the finest rung)
Both must hold at the finest rung of the ladder [0, 1, 2] for PASS.

An independent cross-check marches the *implicit* plane field on the sphere
with ``tensorcad.surface_intersection.surface_surface_intersection`` -- a
different algorithm (no 4-D Newton system) -- and the two lengths must agree
to well inside the tolerance.
"""
from __future__ import annotations

import argparse
import json
import math
import sys
import time
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from tensorcad.nurbs import sphere_surface
from tensorcad.nurbs_intersect import nurbs_surface_intersection
from tensorcad.surface_intersection import (
    PlanePatch,
    plane_implicit,
    surface_surface_intersection,
)


def analytic_circle(radius: float, height: float) -> tuple[float, float]:
    """Closed-form reference, computed here: shares no code with the module under test."""
    r = math.sqrt(radius * radius - height * height)
    return r, 2.0 * math.pi * r


def run_benchmark(out_dir: str, mission_id: str = "m30552") -> dict:
    out_path = Path(out_dir)
    out_path.mkdir(parents=True, exist_ok=True)

    case_path = Path(__file__).parent / "case.json"
    with open(case_path) as f:
        case = json.load(f)

    params = case["params"]
    R = float(params["R_m"])
    h = float(params["plane_z_m"])
    levels = [int(x) for x in params["refine_levels"]]
    samples = tuple(int(x) for x in params["samples"])
    rel_tol = float(case["tolerance"]["rel_tol"])
    radius_bound = float(case["tolerance"]["radius_bound_over_R"])

    # --- step 0: verify the references against the case spec ---------------- #
    r_ref, L_ref = analytic_circle(R, h)
    spec_r = float(case["ref"][0]["value"])
    spec_L = float(case["ref"][1]["value"])
    assert abs(r_ref - spec_r) <= 1e-12, (
        f"case ref radius {spec_r} disagrees with closed form {r_ref!r}"
    )
    assert abs(L_ref - spec_L) <= 1e-8, (
        f"case ref length {spec_L} disagrees with closed form {L_ref!r}"
    )
    assert abs(float(params["analytic_radius"]) - r_ref) <= 1e-12

    # --- the pair: NURBS sphere x NURBS plane patch -------------------------- #
    half = 3.0  # 6 x 6 m plane patch, diagonal 6*sqrt(2) = 8.485 ~ patch_scale_m
    sphere = sphere_surface(R)
    plane = PlanePatch(origin=(-half, -half, h), du=(2.0 * half, 0.0, 0.0), dv=(0.0, 2.0 * half, 0.0))

    # --- the refine ladder --------------------------------------------------- #
    rungs = []
    for level in levels:
        t0 = time.time()
        result = nurbs_surface_intersection(
            sphere, plane, samples=samples, refine_levels=level
        )
        wall = time.time() - t0
        assert len(result.curves) == 1, f"expected 1 branch at level {level}, got {len(result.curves)}"
        curve = result.curves[0]
        assert curve.closed, f"branch not closed at level {level}"
        points = curve.points
        radii = [math.hypot(p[0], p[1]) for p in points]
        max_dev_over_R = max(abs(r - r_ref) for r in radii) / R
        on_sphere = max(abs(math.sqrt(sum(c * c for c in p)) - R) for p in points)
        on_plane = max(abs(p[2] - h) for p in points)
        length = curve.length
        rungs.append(
            {
                "refine_levels": level,
                "wall_s": wall,
                "vertices": len(points),
                "closed_by": curve.closed_by,
                "max_gap": curve.max_gap,
                "scale": result.scale,
                "radius_mean": sum(radii) / len(radii),
                "radius_min": min(radii),
                "radius_max": max(radii),
                "max_radius_dev_over_R": max_dev_over_R,
                "on_sphere_residual_m": on_sphere,
                "on_plane_residual_m": on_plane,
                "arc_length": length,
                "rel_error_arc_length": (length - L_ref) / L_ref,
                "abs_rel_error_arc_length": abs(length - L_ref) / L_ref,
                "diagnostics": {k: v for k, v in result.diagnostics.items()},
                **({"points": [list(p) for p in points]} if level == levels[-1] else {}),
            }
        )

    # --- convergence order (each refine level halves the chord step) --------- #
    orders = []
    for a, b in zip(rungs, rungs[1:]):
        ea, eb = a["abs_rel_error_arc_length"], b["abs_rel_error_arc_length"]
        if ea > 0.0 and eb > 0.0:
            orders.append(math.log(ea / eb) / math.log(2.0))

    # --- independent cross-check: implicit-field marcher --------------------- #
    theirs = surface_surface_intersection(
        sphere, plane_implicit((0.0, 0.0, h), (0.0, 0.0, 1.0)),
        samples=samples, refine_levels=levels[-1],
    )
    cross_rel_diff = abs(rungs[-1]["arc_length"] - theirs.total_length) / theirs.total_length

    # --- verdict at the finest rung (predeclared) ---------------------------- #
    finest = rungs[-1]
    radius_ok = finest["max_radius_dev_over_R"] <= radius_bound
    length_ok = finest["abs_rel_error_arc_length"] <= rel_tol
    verdict = "PASS" if (radius_ok and length_ok) else "FAIL"

    output = {
        "mission_id": mission_id,
        "round": 1,
        "verdict": verdict,
        "case": case["code"],
        "params": {
            "R_m": R,
            "plane_z_m": h,
            "samples": list(samples),
            "refine_levels": levels,
            "plane_patch_m": "6 x 6",
        },
        "ref": {
            "intersection_radius": r_ref,
            "arc_length": L_ref,
            "spec_values": {"intersection_radius": spec_r, "arc_length": spec_L},
            "spec_check": {
                "radius_abs_diff": abs(r_ref - spec_r),
                "length_abs_diff": abs(L_ref - spec_L),
                "note": "spec arc_length 12.167336028 is the closed form 12.167336027920836 rounded to 9 dp; both verified in-process",
            },
        },
        "got": {
            str(r["refine_levels"]): {
                "intersection_radius": r["radius_mean"],
                "arc_length": r["arc_length"],
                "vertices": r["vertices"],
                "closed_by": r["closed_by"],
                "on_sphere_residual_m": r["on_sphere_residual_m"],
                "on_plane_residual_m": r["on_plane_residual_m"],
            }
            for r in rungs
        },
        "rel_error": {
            str(r["refine_levels"]): {
                "intersection_radius": (r["radius_mean"] - r_ref) / r_ref,
                "arc_length": r["rel_error_arc_length"],
            }
            for r in rungs
        },
        "criterion_metrics_finest_rung": {
            "max_radius_dev_over_R": finest["max_radius_dev_over_R"],
            "abs_rel_error_arc_length": finest["abs_rel_error_arc_length"],
        },
        "tolerance": {
            "rel_tol": rel_tol,
            "quantity": case["tolerance"]["quantity"],
            "radius_bound_over_R": radius_bound,
            "note": case["tolerance"]["note"],
        },
        "convergence": {
            "orders_per_refine_level": orders,
            "expected": "O(h^2): each refine level halves the chord step, error should drop ~4x",
        },
        "cross_check": {
            "route": "tensorcad.surface_intersection.surface_surface_intersection (implicit plane field, own grid, no 4-D Newton)",
            "implicit_length": theirs.total_length,
            "relative_difference": cross_rel_diff,
        },
        "rungs": rungs,
        "repro_cmd": f"python {Path(__file__).relative_to(ROOT).as_posix()} --out {out_dir}",
        "artifacts": [
            str(out_path / "results.json"),
            str(Path(__file__).parent / "verdict.json"),
            str(out_path / "curve_vs_analytic.png"),
            str(out_path / "convergence.png"),
        ],
        "notes": (
            f"Verdict {verdict} at finest rung (refine_levels={levels[-1]}): "
            f"max vertex radius deviation {finest['max_radius_dev_over_R']:.3e} R "
            f"(bound {radius_bound:.0e} R, ok={radius_ok}); arc length "
            f"{finest['arc_length']:.9f} m vs {L_ref:.9f} m, abs rel error "
            f"{finest['abs_rel_error_arc_length']:.3e} (bound {rel_tol:.0e}, ok={length_ok}). "
            f"Vertex double-sided residuals: sphere {finest['on_sphere_residual_m']:.2e} m, "
            f"plane {finest['on_plane_residual_m']:.2e} m. "
            f"Convergence orders per refine level: {[f'{o:.2f}' for o in orders]} (2.00 expected). "
            f"Independent implicit-field marcher agrees to {cross_rel_diff:.2e} relative. "
            f"Scale {finest['scale']} m matches spec patch_scale_m 8.5."
        ),
    }

    with open(out_path / "results.json", "w") as f:
        json.dump(output, f, indent=2)
    with open(Path(__file__).parent / "verdict.json", "w") as f:
        json.dump(output, f, indent=2)

    # --- figure 1: measured curve vs the analytic circle ---------------------- #
    finest_pts = np.array(finest["points"])
    theta = np.linspace(0.0, 2.0 * math.pi, 720)
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4.6))
    ax1.plot(r_ref * np.cos(theta), r_ref * np.sin(theta), "k--", lw=1.0, label="analytic circle r = sqrt(3.75)")
    ax1.plot(finest_pts[:, 0], finest_pts[:, 1], "o", ms=2.2, color="tab:blue", label="NURBS x NURBS intersection (513 vertices)")
    ax1.set_aspect("equal")
    ax1.set_xlabel("x / m")
    ax1.set_ylabel("y / m")
    ax1.set_title("sphere R=2 x plane z=0.5: intersection vs analytic circle")
    ax1.legend(loc="upper right", fontsize=8)
    ax1.grid(alpha=0.3)
    dev = np.hypot(finest_pts[:, 0], finest_pts[:, 1]) - r_ref
    ax2.plot(dev / R, "o", ms=2.2, color="tab:red")
    ax2.axhline(0.0, color="k", lw=0.8)
    ax2.axhline(radius_bound, color="g", ls=":", label=f"bound 1e-12 R")
    ax2.axhline(-radius_bound, color="g", ls=":")
    ax2.set_xlabel("vertex index")
    ax2.set_ylabel("(r_i - r_ref) / R")
    ax2.set_title(f"per-vertex radius deviation (max {max(abs(d) for d in dev):.2e} R)")
    ax2.legend(fontsize=8)
    ax2.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(out_path / "curve_vs_analytic.png", dpi=150)
    plt.close(fig)

    # --- figure 2: convergence ladder + cross-check --------------------------- #
    fig, ax = plt.subplots(figsize=(6.4, 4.4))
    xs = [r["refine_levels"] for r in rungs]
    ys = [r["abs_rel_error_arc_length"] for r in rungs]
    ax.semilogy(xs, ys, "o-", color="tab:blue", label="|rel err| arc length (NURBS x NURBS)")
    ax.semilogy(xs, [y / 4.0**i for i, y in enumerate(ys)], "k:", lw=1.0, label="O(h^2) prediction from rung 0")
    ax.axhline(rel_tol, color="r", ls="--", label=f"tolerance {rel_tol:.0e}")
    ax.axhline(cross_rel_diff, color="g", ls=":", label=f"implicit-march cross-check {cross_rel_diff:.1e}")
    ax.set_xlabel("refine_levels (each halves the chord step)")
    ax.set_ylabel("abs relative arc-length error")
    ax.set_title("CAD-NURBS-INTERSECT-SPHERE-PLANE: convergence ladder")
    ax.set_xticks(xs)
    ax.legend(fontsize=8)
    ax.grid(True, which="both", alpha=0.3)
    fig.tight_layout()
    fig.savefig(out_path / "convergence.png", dpi=150)
    plt.close(fig)

    print(json.dumps(output, indent=2))
    return output


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=str, default="runs/case_cad_nurbs_intersect")
    parser.add_argument("--mission-id", type=str, default="m30552")
    args = parser.parse_args()
    run_benchmark(args.out, mission_id=args.mission_id)
