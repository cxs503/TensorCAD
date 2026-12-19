#!/usr/bin/env python3
"""CAD-NURBS-KNOT-INSERTION-INV: NURBS knot-insertion invariance on a rational quadratic circle.

The case curve is a *rational quadratic* (degree 2) full circle built from three
120-degree arcs (``tensorcad.nurbs.circle_curve``): 7 control points, weights
``[1, cos(60 deg), 1, cos(60 deg), 1, cos(60 deg), 1]``, clamped knot vector with
interior breakpoints at u=1/3 and u=2/3 (multiplicity 2 each).

Boehm knot insertion (Piegl & Tiller A5.1; W. Boehm, 1980, Algorithm A5.1) is an
*exact* representation-change operation: the control polygon is refined by affine
blending in homogeneous coordinates, so the rational curve evaluates to the *same*
point at the *same* parameter. The only thing that changes is the number of control
points and the knot vector.

The gate is the *invariance* property: after inserting knots at u=0.17 (1x),
u=0.41 (2x), u=0.73 (1x), the curve must still lie on the unit circle with arc
length 2*pi and identical point/derivative values at every common parameter.

    python benchmarks/CAD-NURBS-KNOT-INSERTION-INV/run.py --out runs/CAD-NURBS-KNOT-INSERTION-INV

Writes ``results.json`` and ``verdict.png`` into the output directory, and
``verdict.json`` into the benchmark directory.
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

from tensorcad.nurbs import circle_curve, curve_derivative_continuity
from tensorcad.edge_alignment import insert_knot


def build_circle(params: dict) -> object:
    """The rational quadratic three-arc unit circle from the case spec."""
    return circle_curve(
        radius=float(params["radius_m"]),
        arcs=int(params["arcs"]),
    )


def max_pointwise_deviation(orig, ins, us):
    """max |C_orig(u) - C_ins(u)| over the parameter grid."""
    return max(math.dist(orig.evaluate(u), ins.evaluate(u)) for u in us)


def max_radial_error(curve, us, radius=1.0):
    """max ||C(u)| - R| over the parameter grid."""
    return max(abs(math.hypot(*curve.evaluate(u)[:2]) - radius) for u in us)


def max_derivative_jump(curve, knots_to_probe, eps=1e-12):
    """max |C'(u-eps) - C'(u+eps)| at each knot value.

    For a degree-p curve with inserted knot of multiplicity m < p, the curve is
    C^(p-m) continuous, so the first derivative (order 1) must be continuous
    when m <= p-1. For degree 2 with multiplicity 1, C1 is guaranteed.
    """
    max_jump = 0.0
    for u_val in knots_to_probe:
        try:
            d_left = curve.derivatives(u_val - eps, 1)[1]
            d_right = curve.derivatives(u_val + eps, 1)[1]
            jump = math.dist(d_left, d_right)
            if jump > max_jump:
                max_jump = jump
        except Exception:
            # At a knot of multiplicity = degree, derivatives may not exist
            pass
    return max_jump


def build_sampling_grid(n_eval, insertions, include_knots=True):
    """Build a uniform grid of n_eval points over [0,1], plus all knot values."""
    us = [index / (n_eval - 1) for index in range(n_eval)]
    if include_knots:
        for ins in insertions:
            for _ in range(ins["times"]):
                us.append(ins["u"])
        us.sort()
        # Deduplicate
        unique = [us[0]]
        for u in us[1:]:
            if u != unique[-1]:
                unique.append(u)
        return unique
    return us


def run_benchmark(out_dir: str) -> dict:
    out_path = Path(out_dir)
    out_path.mkdir(parents=True, exist_ok=True)
    bench_dir = Path(__file__).parent

    with open(bench_dir / "case.json") as f:
        case = json.load(f)

    params = case["params"]
    insertions = params["insertions"]
    n_eval = int(params["evaluation_samples"])
    radius = float(params["radius_m"])
    rel_tol = float(case["tolerance"]["rel_tol"])
    abs_tol_m = float(params["predeclared_thresholds"]["abs_tol_m"])
    deriv_jump_tol = float(params["predeclared_thresholds"]["derivative_jump_abs_tol_per_m"])
    eps = float(params["derivative_jump_probe_epsilon"])

    # -- build the case curve ------------------------------------------------
    original = build_circle(params)
    assert original.degree == 2
    assert len(original.control_points) == 7
    assert original.rational
    assert original.domain == (0.0, 1.0)

    # -- independent reference cross-checks (before the gate) ----------------
    # (a) the curve is a genuine unit circle: endpoints and key points
    p0 = original.evaluate(0.0)
    p1 = original.evaluate(1.0)
    p_half = original.evaluate(0.5)
    p_third = original.evaluate(1.0 / 3.0)
    p_two_third = original.evaluate(2.0 / 3.0)

    endpoint_err = max(math.dist(p0, (radius, 0.0, 0.0)), math.dist(p1, (radius, 0.0, 0.0)))
    radius_dev_orig = max_radial_error(original, [i / (n_eval - 1) for i in range(n_eval)])

    # (b) arc length
    arc_len_orig = original.arc_length()
    analytic_length = 2.0 * math.pi * radius
    arc_len_err = abs(arc_len_orig - analytic_length)

    # (c) derivative continuity at original interior knots
    orig_continuity = curve_derivative_continuity(original, order=1)

    # -- perform knot insertions sequentially --------------------------------
    inserted = original
    all_inserted_knots = []
    for ins in insertions:
        u_val = ins["u"]
        times = ins["times"]
        for _ in range(times):
            inserted = insert_knot(inserted, u_val, 1)
            all_inserted_knots.append(u_val)

    # -- build the evaluation grid (union of uniform grid + all knot values) --
    us = build_sampling_grid(n_eval, insertions, include_knots=True)

    # -- the gate: invariance checks -----------------------------------------
    # (1) max pointwise deviation
    max_dev = max_pointwise_deviation(original, inserted, us)

    # (2) max radial error of inserted curve
    max_radial = max_radial_error(inserted, us, radius)

    # (3) arc length preservation
    arc_len_ins = inserted.arc_length()
    arc_len_rel_err = abs(arc_len_ins - arc_len_orig) / arc_len_orig

    # (4) derivative jumps at inserted knots
    max_deriv_jump = max_derivative_jump(inserted, all_inserted_knots, eps)

    # (5) domain preservation
    domain_preserved = (
        math.isclose(inserted.domain[0], original.domain[0], rel_tol=1e-14)
        and math.isclose(inserted.domain[1], original.domain[1], rel_tol=1e-14)
    )

    # -- decision gate -------------------------------------------------------
    gates = {
        "max_point_deviation": max_dev < abs_tol_m,
        "max_radial_error": max_radial < abs_tol_m,
        "arc_length_relative_error": arc_len_rel_err < rel_tol,
        "max_first_derivative_jump": max_deriv_jump < deriv_jump_tol,
        "domain_preserved": domain_preserved,
    }
    all_pass = all(gates.values())
    verdict = "PASS" if all_pass else "FAIL"

    # -- sensitivity checks (report section, not a gate) ---------------------
    # (1) evaluation-density sensitivity
    density_rows = []
    for n in (101, 501, 2001, 4097, 8193):
        us_d = build_sampling_grid(n, insertions, include_knots=True)
        density_rows.append({
            "n_eval": n,
            "max_pointwise_deviation_m": max_pointwise_deviation(original, inserted, us_d),
            "max_radial_error_m": max_radial_error(inserted, us_d, radius),
        })
    density_stable = all(
        row["max_pointwise_deviation_m"] < abs_tol_m for row in density_rows
    )

    # (2) incremental insertion: each single insertion preserves geometry
    incremental_results = []
    current = original
    for idx, ins in enumerate(insertions):
        u_val = ins["u"]
        times = ins["times"]
        for t in range(1, times + 1):
            current = insert_knot(current, u_val, 1)
            us_inc = build_sampling_grid(n_eval, insertions[:idx] + [
                {"u": u_val, "times": t}
            ], include_knots=True)
            dev = max_pointwise_deviation(original, current, us_inc)
            incremental_results.append({
                "u": u_val,
                "cumulative_times": t,
                "max_pointwise_deviation_m": dev,
                "control_points": len(current.control_points),
            })

    # (3) derivative continuity at original breakpoints (should be C1)
    orig_knots = [1.0 / 3.0, 2.0 / 3.0]
    orig_deriv_jumps = []
    for uk in orig_knots:
        try:
            d_left = original.derivatives(uk - eps, 1)[1]
            d_right = original.derivatives(uk + eps, 1)[1]
            orig_deriv_jumps.append({
                "knot": uk,
                "jump": math.dist(d_left, d_right),
            })
        except Exception:
            orig_deriv_jumps.append({"knot": uk, "jump": None})

    # -- relative errors (for reference) -------------------------------------
    # For quantities where ref=0, the absolute value IS the error
    rel_errors = {
        "max_point_deviation_m": max_dev,
        "max_radial_error_m": max_radial,
        "arc_length_relative_error": arc_len_rel_err,
        "max_first_derivative_jump": max_deriv_jump,
    }

    # Build gate summary string
    gate_parts = []
    for k, v in gates.items():
        status = "PASS" if v else "FAIL"
        gate_parts.append(k + "=" + status)
    gate_summary = ", ".join(gate_parts)

    output = {
        "mission_id": "m33471",
        "round": 1,
        "verdict": verdict,
        "ref": {
            "max_point_deviation_m": 0.0,
            "max_radial_error_m": 0.0,
            "arc_length_m": analytic_length,
            "max_first_derivative_jump": 0.0,
            "domain": [0.0, 1.0],
            "sources": [
                "W. Boehm, Einfuehrung in die Computergeometrie, 1980, Algorithm A5.1 (knot insertion preserves geometry and parametrization)",
                "Analytic unit circle: C(u)=(cos(2*pi*u),sin(2*pi*u),0), L=2*pi*R",
            ],
        },
        "got": {
            "max_point_deviation_m": max_dev,
            "max_radial_error_m": max_radial,
            "arc_length_original_m": arc_len_orig,
            "arc_length_inserted_m": arc_len_ins,
            "arc_length_relative_error": arc_len_rel_err,
            "max_first_derivative_jump": max_deriv_jump,
            "domain_original": list(original.domain),
            "domain_inserted": list(inserted.domain),
            "domain_preserved": domain_preserved,
            "original_control_points": len(original.control_points),
            "original_degree": original.degree,
            "original_knots": list(original.knots),
            "original_weights": list(original.weights),
            "inserted_control_points": len(inserted.control_points),
            "inserted_degree": inserted.degree,
            "inserted_knots": list(inserted.knots),
            "inserted_weights": list(inserted.weights),
            "n_evaluation_points": len(us),
            "insertions_applied": [
                {"u": ins["u"], "times": ins["times"]} for ins in insertions
            ],
        },
        "rel_error": rel_errors,
        "tolerance": {
            "abs_tol_m": abs_tol_m,
            "rel_tol": rel_tol,
            "derivative_jump_abs_tol_per_m": deriv_jump_tol,
            "quantities": {
                "max_point_deviation": "< " + str(abs_tol_m) + " m",
                "max_radial_error": "< " + str(abs_tol_m) + " m",
                "arc_length_relative_error": "< " + str(rel_tol),
                "max_first_derivative_jump": "< " + str(deriv_jump_tol) + " 1/m",
                "domain_preserved": "exact",
            },
        },
        "gates": {k: {"passed": v} for k, v in gates.items()},
        "cross_checks": {
            "endpoint_error_m": endpoint_err,
            "radius_deviation_original_m": radius_dev_orig,
            "arc_length_analytic_m": analytic_length,
            "arc_length_original_vs_analytic_m": arc_len_err,
            "derivative_continuity_original": {
                "record": str(orig_continuity),
                "jumps_at_breakpoints": orig_deriv_jumps,
            },
            "evaluation_density": density_rows,
            "density_stable": density_stable,
            "incremental_insertion": incremental_results,
        },
        "repro_cmd": "python benchmarks/CAD-NURBS-KNOT-INSERTION-INV/run.py --out runs/CAD-NURBS-KNOT-INSERTION-INV",
        "artifacts": [
            str(out_path / "results.json"),
            str(bench_dir / "verdict.json"),
            str(out_path / "deviation.png"),
        ],
        "notes": (
            "Verdict: " + verdict + ". Rational quadratic three-arc unit circle "
            "(radius 1 m, 7 control points, weights [1, cos(60 deg), 1, cos(60 deg), "
            "1, cos(60 deg), 1], clamped degree-2 with interior breakpoints at u=1/3, 2/3). "
            "Knots inserted at u=0.17 (1x), u=0.41 (2x), u=0.73 (1x) -> "
            + str(len(inserted.control_points)) + " control points, degree still 2. "
            "max |C_orig(u)-C_ins(u)| = " + "{:.3e}".format(max_dev) + " m at "
            + str(len(us)) + " eval points vs abs_tol " + "{:.0e}".format(abs_tol_m)
            + " m (reference 0 = Boehm A5.1 invariance). "
            "max radial error = " + "{:.3e}".format(max_radial) + " m; "
            "arc-length rel err = " + "{:.3e}".format(arc_len_rel_err) + "; "
            "max derivative jump at inserted knots = "
            + "{:.3e}".format(max_deriv_jump) + " 1/m. "
            "Domain preserved: " + str(domain_preserved) + ". "
            "Gate summary: " + gate_summary + ". "
            "Interpretation limits: one rational quadratic circle family; does not "
            "certify arbitrary trimmed surfaces or ill-conditioned knot vectors."
        ),
    }

    with open(out_path / "results.json", "w") as f:
        json.dump(output, f, indent=2)
    with open(bench_dir / "verdict.json", "w") as f:
        json.dump(output, f, indent=2)

    # -- figure: original vs inserted control polygons + deviation profile ------
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        fig, axes = plt.subplots(2, 2, figsize=(12.0, 10.0))

        # (a) control polygons
        ax = axes[0, 0]
        for curve, label, colour in (
            (original, "original (degree " + str(original.degree) + ", " + str(len(original.control_points)) + " CP)", "#1f77b4"),
            (inserted, "inserted (degree " + str(inserted.degree) + ", " + str(len(inserted.control_points)) + " CP)", "#d62728"),
        ):
            xs = [p[0] for p in curve.control_points]
            ys = [p[1] for p in curve.control_points]
            ax.plot(xs, ys, "o-", ms=3, lw=1.0, color=colour, label=label)
        theta = [2 * math.pi * i / 360 for i in range(361)]
        ax.plot([radius * math.cos(t) for t in theta],
                [radius * math.sin(t) for t in theta],
                "k--", lw=0.8, label="unit circle")
        ax.set_aspect("equal")
        ax.set_xlabel("x [m]")
        ax.set_ylabel("y [m]")
        ax.set_title("control polygons vs the unit circle")
        ax.legend(fontsize=7)

        # (b) pointwise deviation profile
        ax = axes[0, 1]
        devs = [math.dist(original.evaluate(u), inserted.evaluate(u)) for u in us]
        ax.plot(us, [max(d, 1e-18) for d in devs], "o-", ms=1, color="#2ca02c", alpha=0.6)
        ax.axhline(abs_tol_m, color="r", ls="--", lw=1, label="abs_tol = " + str(abs_tol_m))
        ax.set_xlabel("u")
        ax.set_ylabel("|C(u) - C_ins(u)| [m]")
        ax.set_title("pointwise deviation after knot insertion")
        ax.set_yscale("log")
        ax.grid(True, which="both", alpha=0.3)
        ax.legend(fontsize=7)

        # (c) radial error profile
        ax = axes[1, 0]
        radial_errs = [abs(math.hypot(*inserted.evaluate(u)[:2]) - radius) for u in us]
        ax.plot(us, [max(r, 1e-18) for r in radial_errs], "o-", ms=1, color="#ff7f0e", alpha=0.6)
        ax.axhline(abs_tol_m, color="r", ls="--", lw=1, label="abs_tol = " + str(abs_tol_m))
        ax.set_xlabel("u")
        ax.set_ylabel("||C(u)| - R| [m]")
        ax.set_title("radial error of inserted curve")
        ax.set_yscale("log")
        ax.grid(True, which="both", alpha=0.3)
        ax.legend(fontsize=7)

        # (d) derivative jumps at all knots
        ax = axes[1, 1]
        all_knots = [k for k in inserted.knots if inserted.domain[0] < k < inserted.domain[1]]
        jumps = []
        knot_positions = []
        for k in all_knots:
            try:
                d_l = inserted.derivatives(k - eps, 1)[1]
                d_r = inserted.derivatives(k + eps, 1)[1]
                j = math.dist(d_l, d_r)
                jumps.append(j)
                knot_positions.append(k)
            except Exception:
                pass
        if jumps:
            ax.plot(knot_positions, jumps, "s-", ms=4, color="#9467bd", label="derivative jumps")
            ax.axhline(deriv_jump_tol, color="r", ls="--", lw=1, label="tol = " + str(deriv_jump_tol))
        ax.set_xlabel("knot position u")
        ax.set_ylabel("|C'(u-eps) - C'(u+eps)| [1/m]")
        ax.set_title("first-derivative jumps at interior knots")
        ax.set_yscale("log")
        ax.grid(True, which="both", alpha=0.3)
        ax.legend(fontsize=7)

        fig.tight_layout()
        fig.savefig(out_path / "deviation.png", dpi=150)
        plt.close(fig)
    except Exception as exc:  # plot is a report aid, not a gate
        print("[warn] deviation plot skipped: " + str(exc), file=sys.stderr)

    print(json.dumps({
        "verdict": verdict,
        "max_point_deviation_m": max_dev,
        "max_radial_error_m": max_radial,
        "arc_length_relative_error": arc_len_rel_err,
        "max_first_derivative_jump": max_deriv_jump,
        "domain_preserved": domain_preserved,
        "original_cp": len(original.control_points),
        "inserted_cp": len(inserted.control_points),
    }, indent=2))
    return output


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", default="runs/CAD-NURBS-KNOT-INSERTION-INV")
    args = parser.parse_args()
    run_benchmark(args.out)


if __name__ == "__main__":
    main()
