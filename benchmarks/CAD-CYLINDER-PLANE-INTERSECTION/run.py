#!/usr/bin/env python3
"""Reproduce CAD-CYLINDER-PLANE-INTERSECTION.

The tested route is TensorCAD's NURBS-by-NURBS surface intersector: an exact
rational cylinder is cut by a finite plane patch.  The runner measures the
returned ordered polyline, not an analytic reconstruction: chord perimeter,
Newell area, seam closure, and double-sided implicit residuals.  Four grids are
run at ``refine_levels=0`` exactly as predeclared in ``case.json``.
"""

from __future__ import annotations

import argparse
import json
import math
import sys
import time
from collections.abc import Sequence
from itertools import pairwise as iter_pairwise
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from tensorcad.nurbs import cylinder_surface  # noqa: E402
from tensorcad.nurbs_intersect import nurbs_surface_intersection  # noqa: E402
from tensorcad.surface_intersection import PlanePatch  # noqa: E402

Vec3 = tuple[float, float, float]


def _add(a: Vec3, b: Vec3) -> Vec3:
    return (a[0] + b[0], a[1] + b[1], a[2] + b[2])


def _sub(a: Vec3, b: Vec3) -> Vec3:
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def _scale(a: Vec3, s: float) -> Vec3:
    return (a[0] * s, a[1] * s, a[2] * s)


def _dot(a: Vec3, b: Vec3) -> float:
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def _cross(a: Vec3, b: Vec3) -> Vec3:
    return (
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    )


def _norm(a: Vec3) -> float:
    return math.sqrt(_dot(a, a))


def _unit(a: Vec3) -> Vec3:
    length = _norm(a)
    if length == 0.0:
        raise ValueError("cannot normalize a zero vector")
    return _scale(a, 1.0 / length)


def _chord(a: Sequence[float], b: Sequence[float]) -> float:
    return math.sqrt(sum((float(x) - float(y)) ** 2 for x, y in zip(a, b, strict=True)))


def complete_elliptic_e_second_kind(m: float, intervals: int = 65536) -> float:
    """Independent composite-Simpson evaluation of E(m), with m=k^2."""
    if not 0.0 <= m <= 1.0:
        raise ValueError(f"m must lie in [0, 1], got {m!r}")
    if intervals < 2 or intervals % 2:
        raise ValueError("intervals must be a positive even integer")
    upper = 0.5 * math.pi
    h = upper / intervals

    def integrand(theta: float) -> float:
        return math.sqrt(1.0 - m * math.sin(theta) ** 2)

    odd = math.fsum(integrand(i * h) for i in range(1, intervals, 2))
    even = math.fsum(integrand(i * h) for i in range(2, intervals, 2))
    return (h / 3.0) * (integrand(0.0) + integrand(upper) + 4.0 * odd + 2.0 * even)


def analytic_references(case: dict) -> tuple[dict, dict]:
    """Compute references from geometry and independently verify the supplied values."""
    params = case["params"]
    radius = float(params["radius_m"])
    normal_raw = tuple(float(x) for x in params["plane_normal"])
    normal_length = _norm(normal_raw)
    if abs(normal_length - 1.0) > 1e-14:
        raise ValueError(f"plane normal must be unit length, got {normal_length!r}")
    normal = _unit(normal_raw)
    cos_alpha = abs(normal[2])
    if cos_alpha <= 0.0:
        raise ValueError("the plane must cut the cylinder in a bounded ellipse")
    semi_major = radius / cos_alpha
    semi_minor = radius
    m = 1.0 - (semi_minor / semi_major) ** 2
    elliptic_e = complete_elliptic_e_second_kind(m)
    perimeter = 4.0 * semi_major * elliptic_e
    area = math.pi * semi_major * semi_minor
    checked = {
        "ellipse_semi_major": semi_major,
        "ellipse_semi_minor": semi_minor,
        "ellipse_perimeter": perimeter,
        "ellipse_area": area,
        "closure_defect": 0.0,
        "elliptic_parameter_m": m,
        "complete_elliptic_E": elliptic_e,
        "plane_angle_deg": math.degrees(math.acos(cos_alpha)),
    }
    spec = {item["quantity"]: float(item["value"]) for item in case["ref"]}
    diffs = {key: checked[key] - spec[key] for key in spec}
    match = all(abs(diffs[key]) <= 1e-12 * max(1.0, abs(spec[key])) for key in spec)
    verification = {
        "spec_values": spec,
        "checked_values": {key: checked[key] for key in spec},
        "signed_diff": diffs,
        "match_within_1e-12_relative": match,
        "method": "a=R/|n_z|, b=R, A=pi*a*b, P=4*a*E(m), E(m) by composite Simpson",
    }
    return checked, verification


def plane_basis(normal: Sequence[float]) -> tuple[Vec3, Vec3]:
    """Return orthonormal in-plane axes with e1 close to global x."""
    n = _unit(tuple(float(x) for x in normal))
    x_axis = (1.0, 0.0, 0.0)
    e1 = _unit(_sub(x_axis, _scale(n, _dot(x_axis, n))))
    e2 = _unit(_cross(n, e1))
    return e1, e2


def newell_area(points: Sequence[Sequence[float]]) -> float:
    """Area of the ordered planar polygon, including the implicit closing edge."""
    if len(points) < 3:
        return 0.0
    components: list[list[float]] = [[], [], []]
    for a, b in zip(points, points[1:] + points[:1], strict=True):
        cross = _cross(tuple(float(x) for x in a), tuple(float(x) for x in b))
        for axis in range(3):
            components[axis].append(cross[axis])
    twice_area = tuple(math.fsum(values) for values in components)
    return 0.5 * _norm(twice_area)


def chord_perimeter(points: Sequence[Sequence[float]]) -> float:
    if len(points) < 2:
        return 0.0
    return math.fsum(_chord(a, b) for a, b in zip(points, points[1:] + points[:1], strict=True))


def _least_squares_order(hs: Sequence[float], errors: Sequence[float]) -> float | None:
    if len(hs) < 2 or any(h <= 0.0 or e <= 0.0 for h, e in zip(hs, errors, strict=True)):
        return None
    x = [math.log(h) for h in hs]
    y = [math.log(e) for e in errors]
    xbar = math.fsum(x) / len(x)
    ybar = math.fsum(y) / len(y)
    denominator = math.fsum((value - xbar) ** 2 for value in x)
    if denominator == 0.0:
        return None
    return math.fsum((a - xbar) * (b - ybar) for a, b in zip(x, y, strict=True)) / denominator


def convergence_metrics(rows: Sequence[dict]) -> dict:
    valid = [row for row in rows if row.get("perimeter") is not None and row.get("enclosed_area") is not None]
    output: dict = {
        "pairwise_order_perimeter": [],
        "pairwise_order_area": [],
        "global_order_perimeter_h_u": None,
        "global_order_area_h_u": None,
        "global_order_perimeter_h_uv": None,
        "global_order_area_h_uv": None,
        "monotonic_perimeter": False,
        "monotonic_area": False,
        "observed_order": None,
    }
    if len(valid) < 2:
        return output
    hs = [1.0 / row["samples"][0] for row in valid]
    hs_uv = [1.0 / math.sqrt(row["samples"][0] * row["samples"][1]) for row in valid]
    for metric in ("perimeter", "area"):
        errors = [row[f"abs_rel_error_{metric}"] for row in valid]
        pairwise = []
        for i in range(len(valid) - 1):
            if errors[i] > 0.0 and errors[i + 1] > 0.0 and hs[i] != hs[i + 1]:
                pairwise.append(math.log(errors[i] / errors[i + 1]) / math.log(hs[i] / hs[i + 1]))
            else:
                pairwise.append(None)
        output[f"pairwise_order_{metric}"] = pairwise
        output[f"global_order_{metric}_h_u"] = _least_squares_order(hs, errors)
        output[f"global_order_{metric}_h_uv"] = _least_squares_order(hs_uv, errors)
        output[f"monotonic_{metric}"] = all(b < a for a, b in iter_pairwise(errors))
    candidates = [
        value
        for key in ("pairwise_order_perimeter", "pairwise_order_area")
        for value in output[key]
        if value is not None
    ]
    output["observed_order"] = min(candidates) if candidates else None
    return output


def _measure_grid(case: dict, cylinder, plane, samples: Sequence[int], refs: dict) -> dict:
    params = case["params"]
    radius = float(params["radius_m"])
    normal = tuple(float(x) for x in params["plane_normal"])
    plane_point = tuple(float(x) for x in params["plane_point_m"])
    started_wall = time.perf_counter()
    started_cpu = time.process_time()
    result = nurbs_surface_intersection(
        cylinder,
        plane,
        samples=(int(samples[0]), int(samples[1])),
        refine_levels=int(params["refine_levels"]),
    )
    wall = time.perf_counter() - started_wall
    cpu = time.process_time() - started_cpu
    curves = result.curves
    closed_count = sum(bool(curve.closed) for curve in curves)
    row: dict = {
        "samples": [int(samples[0]), int(samples[1])],
        "h_u": 1.0 / int(samples[0]),
        "h_uv": 1.0 / math.sqrt(int(samples[0]) * int(samples[1])),
        "wall_s": wall,
        "cpu_s": cpu,
        "branch_count": len(curves),
        "closed_curve_count": closed_count,
        "all_branches_closed": bool(curves) and closed_count == len(curves),
        "closed_by": [curve.closed_by for curve in curves],
        "diagnostics": {key: float(value) for key, value in result.diagnostics.items()},
        "closure_defect": None,
        "max_residual": None,
        "perimeter": None,
        "enclosed_area": None,
        "abs_rel_error_perimeter": None,
        "abs_rel_error_area": None,
        "rel_error_perimeter": None,
        "rel_error_area": None,
    }
    if len(curves) != 1:
        row["failure_reason"] = f"expected one branch, got {len(curves)}"
        return row
    curve = curves[0]
    points = curve.points
    closure = _chord(points[0], points[-1]) if points else 0.0
    perimeter = chord_perimeter(points)
    area = newell_area(points)
    cylinder_residual = max(abs(math.hypot(p[0], p[1]) - radius) for p in points)
    plane_residual = max(abs(_dot(normal, _sub(p, plane_point))) for p in points)
    max_residual = max(cylinder_residual, plane_residual)
    rel_perimeter = (perimeter - refs["ellipse_perimeter"]) / refs["ellipse_perimeter"]
    rel_area = (area - refs["ellipse_area"]) / refs["ellipse_area"]
    e1, e2 = plane_basis(normal)
    plane_coordinates = [[_dot(_sub(p, plane_point), e1), _dot(_sub(p, plane_point), e2)] for p in points]
    cylinder_residuals = [abs(math.hypot(p[0], p[1]) - radius) for p in points]
    plane_residuals = [abs(_dot(normal, _sub(p, plane_point))) for p in points]
    row.update(
        {
            "vertices": len(points),
            "closure_defect": closure,
            "max_residual": max_residual,
            "cylinder_residual_m": cylinder_residual,
            "plane_residual_m": plane_residual,
            "perimeter": perimeter,
            "enclosed_area": area,
            "reported_length": curve.length,
            "length_property_abs_delta": abs(perimeter - curve.length),
            "max_gap": curve.max_gap,
            "rel_error_perimeter": rel_perimeter,
            "rel_error_area": rel_area,
            "abs_rel_error_perimeter": abs(rel_perimeter),
            "abs_rel_error_area": abs(rel_area),
            "plane_coordinates": plane_coordinates,
            "cylinder_residuals": cylinder_residuals,
            "plane_residuals": plane_residuals,
        }
    )
    return row


def _write_figures(out_path: Path, rows: Sequence[dict], refs: dict, case: dict, verdict: str) -> list[str]:
    try:
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except Exception as exc:  # pragma: no cover - environment diagnostic
        print(f"[warn] matplotlib unavailable: {exc}", file=sys.stderr)
        return []

    written: list[str] = []
    valid = [row for row in rows if row.get("perimeter") is not None]
    if not valid:
        return written
    finest = valid[-1]
    coords = finest["plane_coordinates"]
    cylinder_residuals = finest["cylinder_residuals"]
    plane_residuals = finest["plane_residuals"]
    xs = [point[0] for point in coords]
    ys = [point[1] for point in coords]
    theta = [2.0 * math.pi * i / 512.0 for i in range(513)]
    analytic_x = [refs["ellipse_semi_minor"] * math.cos(t) for t in theta]
    analytic_y = [refs["ellipse_semi_major"] * math.sin(t) for t in theta]

    fig, axes = plt.subplots(1, 2, figsize=(11.0, 4.6))
    axes[0].plot(analytic_x, analytic_y, "k--", lw=1.4, label="analytic ellipse")
    axes[0].plot(xs, ys, "o-", ms=2.2, lw=0.8, label="returned ordered points")
    axes[0].set_aspect("equal", adjustable="box")
    axes[0].set_xlabel("in-plane coordinate e1 (m)")
    axes[0].set_ylabel("in-plane coordinate e2 (m)")
    axes[0].set_title(f"{case['code']}: finest grid {finest['samples'][0]}x{finest['samples'][1]}")
    axes[0].grid(alpha=0.25)
    axes[0].legend(fontsize=8)
    indices = list(range(len(coords)))
    axes[1].semilogy(
        indices,
        [max(value, 1e-16) for value in cylinder_residuals],
        "o-",
        ms=2.0,
        label="|cylinder implicit|",
    )
    axes[1].semilogy(
        indices, [max(value, 1e-16) for value in plane_residuals], "s-", ms=2.0, label="|plane implicit|"
    )
    axes[1].axhline(
        float(case["params"]["predeclared_thresholds"]["residual_abs_tol_m"]),
        color="r",
        ls="--",
        label="residual tolerance",
    )
    axes[1].set_xlabel("returned vertex index")
    axes[1].set_ylabel("absolute residual (m)")
    axes[1].set_title(f"max residual = {finest['max_residual']:.3e} m")
    axes[1].grid(True, which="both", alpha=0.25)
    axes[1].legend(fontsize=8)
    fig.tight_layout()
    curve_path = out_path / "curve_vs_analytic.png"
    fig.savefig(curve_path, dpi=160)
    plt.close(fig)
    written.append(str(curve_path))

    fig, axes = plt.subplots(1, 2, figsize=(11.0, 4.6))
    hs = [row["h_u"] for row in valid]
    for metric, label in (("perimeter", "perimeter"), ("area", "Newell area")):
        errors = [row[f"abs_rel_error_{metric}"] for row in valid]
        axes[0].loglog(hs, errors, "o-", label=f"|rel err| {label}")
    axes[0].loglog(
        [hs[0], hs[-1]],
        [valid[0]["abs_rel_error_perimeter"], valid[0]["abs_rel_error_perimeter"] * (hs[-1] / hs[0]) ** 2],
        "k--",
        lw=1.0,
        label="O(h^2) guide",
    )
    tolerance = float(case["tolerance"]["rel_tol"])
    axes[0].axhline(tolerance, color="r", ls=":", label=f"tolerance {tolerance:g}")
    axes[0].set_xlabel("h = 1/n_u")
    axes[0].set_ylabel("absolute relative error")
    axes[0].set_title("chord convergence")
    axes[0].grid(True, which="both", alpha=0.25)
    axes[0].legend(fontsize=8)
    convergence = finest["convergence"]
    x = list(range(len(valid) - 1))
    axes[1].bar(
        [value - 0.18 for value in x], convergence["pairwise_order_perimeter"], width=0.36, label="perimeter"
    )
    axes[1].bar([value + 0.18 for value in x], convergence["pairwise_order_area"], width=0.36, label="area")
    axes[1].axhline(2.0, color="k", ls="--", lw=1.0, label="second order")
    axes[1].axhline(
        float(case["params"]["predeclared_thresholds"]["min_observed_order"]),
        color="r",
        ls=":",
        label="minimum gate",
    )
    axes[1].set_xticks(
        x,
        [
            f"{a['samples'][0]}x{a['samples'][1]}→{b['samples'][0]}x{b['samples'][1]}"
            for a, b in iter_pairwise(valid)
        ],
        rotation=20,
        ha="right",
    )
    axes[1].set_ylabel("observed order")
    axes[1].set_title(f"minimum pairwise order = {convergence['observed_order']:.3f}")
    axes[1].grid(axis="y", alpha=0.25)
    axes[1].legend(fontsize=8)
    fig.tight_layout()
    convergence_path = out_path / "convergence.png"
    fig.savefig(convergence_path, dpi=160)
    plt.close(fig)
    written.append(str(convergence_path))
    return written


def run_benchmark(out_dir: str, mission_id: str = "m33502") -> dict:
    out_path = Path(out_dir)
    out_path.mkdir(parents=True, exist_ok=True)
    case_path = Path(__file__).with_name("case.json")
    with case_path.open() as handle:
        case = json.load(handle)
    refs, reference_check = analytic_references(case)
    params = case["params"]
    radius = float(params["radius_m"])
    height = float(params["height_m"])
    base_z = float(params["base_z_m"])
    normal = tuple(float(x) for x in params["plane_normal"])
    plane_point = tuple(float(x) for x in params["plane_point_m"])
    e1, e2 = plane_basis(normal)
    half = 3.0
    plane = PlanePatch(
        origin=_sub(_sub(plane_point, _scale(e1, half)), _scale(e2, half)),
        du=_scale(e1, 2.0 * half),
        dv=_scale(e2, 2.0 * half),
    )
    cylinder = cylinder_surface(radius, height, base_z=base_z, arcs=3)

    rows: list[dict] = []
    execution_errors: list[str] = []
    for samples in params["samples_u_v"]:
        try:
            row = _measure_grid(case, cylinder, plane, samples, refs)
        except Exception as exc:  # keep an honest FAIL artifact instead of losing the run
            execution_errors.append(f"samples={samples}: {type(exc).__name__}: {exc}")
            row = {
                "samples": [int(samples[0]), int(samples[1])],
                "h_u": 1.0 / int(samples[0]),
                "h_uv": 1.0 / math.sqrt(int(samples[0]) * int(samples[1])),
                "branch_count": None,
                "closed_curve_count": None,
                "closure_defect": None,
                "max_residual": None,
                "perimeter": None,
                "enclosed_area": None,
                "abs_rel_error_perimeter": None,
                "abs_rel_error_area": None,
                "execution_error": f"{type(exc).__name__}: {exc}",
            }
        rows.append(row)

    convergence = convergence_metrics(rows)
    for row in rows:
        row["convergence"] = convergence
    finest = rows[-1]
    thresholds = params["predeclared_thresholds"]
    gates = {
        "one_closed_branch_at_finest": finest.get("closed_curve_count") == 1,
        "closure_within_tolerance": finest.get("closure_defect") is not None
        and finest["closure_defect"] <= thresholds["closure_abs_tol_m"],
        "residual_within_tolerance": finest.get("max_residual") is not None
        and finest["max_residual"] <= thresholds["residual_abs_tol_m"],
        "perimeter_within_tolerance": finest.get("abs_rel_error_perimeter") is not None
        and finest["abs_rel_error_perimeter"] <= thresholds["finest_rel_tol"],
        "area_within_tolerance": finest.get("abs_rel_error_area") is not None
        and finest["abs_rel_error_area"] <= thresholds["finest_rel_tol"],
        "observed_order_at_least_minimum": convergence["observed_order"] is not None
        and convergence["observed_order"] >= thresholds["min_observed_order"],
        "errors_decrease_monotonically": convergence["monotonic_perimeter"] and convergence["monotonic_area"],
        "all_grids_executed": not execution_errors,
    }
    verdict = "PASS" if all(gates.values()) else "FAIL"
    failed = [name for name, passed in gates.items() if not passed]
    failure_reason = None
    fail_stage = None
    if verdict == "FAIL":
        fail_stage = "grid_execution" if execution_errors else "acceptance_gate"
        failure_reason = "; ".join(failed + execution_errors)

    verdict_relpath = Path("benchmarks") / Path(__file__).parent.name / "verdict.json"
    artifacts = [
        str(out_path / "results.json"),
        str(verdict_relpath),
        str(out_path / "curve_vs_analytic.png"),
        str(out_path / "convergence.png"),
    ]
    notes = [
        "Reference values independently recomputed; "
        f"spec match={reference_check['match_within_1e-12_relative']}.",
        "Order gate uses the minimum consecutive order over perimeter and area "
        "with h=1/n_u; both error sequences must decrease.",
        f"All branches closed on every grid={all(row.get('all_branches_closed') for row in rows)}.",
        "refine_levels=0 only; the known refine_levels>=1 oblique-seam NURBSError "
        "is outside this case and is not certified.",
        "Ecosystem friction: /tensor/knowledge_base, /tensor/negative_knowledge_ledger, "
        "and /tensor/oss_solutions returned HTTP 404 during the required opening check.",
    ]
    output = {
        "mission_id": mission_id,
        "round": 1,
        "verdict": verdict,
        "case": case["code"],
        "params": {
            "radius_m": radius,
            "height_m": height,
            "base_z_m": base_z,
            "plane_normal": list(normal),
            "plane_point_m": list(plane_point),
            "plane_patch_m": "6 x 6",
            "samples_u_v": params["samples_u_v"],
            "refine_levels": params["refine_levels"],
        },
        "ref": refs,
        "reference_check": reference_check,
        "got": {
            "closed_curve_count": finest.get("closed_curve_count"),
            "closure_defect": finest.get("closure_defect"),
            "max_residual": finest.get("max_residual"),
            "perimeter": finest.get("perimeter"),
            "enclosed_area": finest.get("enclosed_area"),
            "observed_order": convergence["observed_order"],
        },
        "rel_error": {
            "perimeter": finest.get("rel_error_perimeter"),
            "enclosed_area": finest.get("rel_error_area"),
        },
        "abs_rel_error": {
            "perimeter": finest.get("abs_rel_error_perimeter"),
            "enclosed_area": finest.get("abs_rel_error_area"),
        },
        "tolerance": {
            "rel_tol": case["tolerance"]["rel_tol"],
            "closure_abs_tol_m": thresholds["closure_abs_tol_m"],
            "residual_abs_tol_m": thresholds["residual_abs_tol_m"],
            "min_observed_order": thresholds["min_observed_order"],
            "quantity": case["tolerance"]["quantity"],
        },
        "gates": gates,
        "convergence": convergence,
        "rungs": rows,
        "repro_cmd": case["suggested_command"],
        "artifacts": artifacts,
        "notes": " ".join(notes),
    }
    if fail_stage is not None:
        output["fail_stage"] = fail_stage
        output["failure_reason"] = failure_reason

    figure_paths = _write_figures(out_path, rows, refs, case, verdict)
    if figure_paths:
        output["artifacts"] = artifacts[:2] + figure_paths
    with (out_path / "results.json").open("w") as handle:
        json.dump(output, handle, indent=2)
    verdict_output = {key: value for key, value in output.items() if key != "rungs"}
    summary_keys = (
        "samples",
        "wall_s",
        "cpu_s",
        "branch_count",
        "closed_curve_count",
        "closed_by",
        "closure_defect",
        "max_residual",
        "perimeter",
        "enclosed_area",
        "abs_rel_error_perimeter",
        "abs_rel_error_area",
    )
    verdict_output["rungs"] = [{key: row.get(key) for key in summary_keys} for row in rows]
    with Path(__file__).with_name("verdict.json").open("w") as handle:
        json.dump(verdict_output, handle, indent=2)
    print(json.dumps(verdict_output, indent=2))
    return output


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", default="runs/CAD-CYLINDER-PLANE-INTERSECTION")
    parser.add_argument("--mission-id", default="m33502")
    args = parser.parse_args()
    result = run_benchmark(args.out, mission_id=args.mission_id)
    sys.exit(0 if result["verdict"] == "PASS" else 1)
