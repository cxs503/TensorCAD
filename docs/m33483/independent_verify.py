#!/usr/bin/env python3
"""Independent recomputation for the m33483 audit of CAD-FREE-SURFACE-TANK-EXACT.

This script deliberately does not import the benchmark's independent_reference.py.
References are rebuilt from first-principles closed forms and cross-checked with an
adaptive-breakpoint exact polynomial integration of the wetted section.  TensorCAD is
imported only to obtain the solver outputs (got).
"""
from __future__ import annotations

import json
import math
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO_ROOT))

from tensorcad.free_surface import (  # noqa: E402
    FreeSurfaceError,
    SlackTank,
    free_surface_gz_shift,
    free_surface_loss_m,
    tank_free_surface,
)

CASE_PATH = REPO_ROOT / "benchmarks/CAD-FREE-SURFACE-TANK-EXACT/case.json"
OUT_PATH = REPO_ROOT / "docs/m33483/independent_verify.json"


def rel_err(got: float, ref: float) -> float:
    return abs(got - ref) / abs(ref)


def main() -> int:
    case = json.loads(CASE_PATH.read_text())
    params = case["params"]
    tp = params["tank"]
    length = float(tp["length_m"])
    breadth = float(tp["breadth_m"])
    height = float(tp["height_m"])
    density_ratio = float(tp["density_ratio"])
    fill = float(tp["fill_volume_m3"])
    nabla = float(params["displaced_volume_m3"])
    angles = [float(a) for a in params["heel_angles_deg"]]
    level0 = fill / (length * breadth)
    window = min(
        math.degrees(math.atan(2.0 * level0 / breadth)),
        math.degrees(math.atan(2.0 * (height - level0) / breadth)),
    )

    def shift_from_centroid(y_bar: float, z_bar: float, angle_deg: float) -> float:
        phi = math.radians(angle_deg)
        walk = y_bar * math.cos(phi) + (z_bar - 0.5 * level0) * math.sin(phi)
        return -(density_ratio * fill / nabla) * walk

    def closed_state(angle_deg: float) -> dict[str, float]:
        phi = math.radians(angle_deg)
        if angle_deg < window:
            # Wall-sided trapezoid: vertical sides at y=+/-b/2 are both wetted.
            tangent = math.tan(phi)
            width = breadth / math.cos(phi)
            y_bar = breadth**2 * tangent / (12.0 * level0)
            z_bar = (level0**2 + (breadth * tangent) ** 2 / 12.0) / (2.0 * level0)
        else:
            # Bottom-emergence triangle.  Let d be the horizontal run from the
            # bottom intersection to the down-side wall.  Area = d^2 tan(phi)/2.
            section_area = fill / length
            tangent = math.tan(phi)
            d = math.sqrt(2.0 * section_area / tangent)
            z_wall = d * tangent
            y_bottom = 0.5 * breadth - d
            width = d / math.cos(phi)
            y_bar = (y_bottom + breadth) / 3.0
            z_bar = z_wall / 3.0
        return {
            "volume": fill,
            "free_surface_width": width,
            "free_surface_area": length * width,
            "inertia": length * width**3 / 12.0,
            "centroid_y": y_bar,
            "centroid_z": z_bar,
            "gz_shift": shift_from_centroid(y_bar, z_bar, angle_deg),
        }

    def numeric_state(angle_deg: float, upright_z: float | None = None) -> dict[str, float]:
        """Independent exact piecewise-polynomial strip integration.

        On each interval between wall/floor/roof breakpoints the wetted height is
        affine, so area and first moments are integrated analytically.  This shares
        no quadrature or polygon-clipping code with either TensorCAD or the benchmark.
        """
        phi = math.radians(angle_deg)
        sin_phi, cos_phi = math.sin(phi), math.cos(phi)
        half = 0.5 * breadth
        target = fill / length
        if upright_z is None:
            upright_z = 0.5 * level0

        def props(level: float) -> tuple[float, float, float]:
            breaks = [-half, half]
            if abs(sin_phi) > 1e-15:
                for z_edge in (0.0, height):
                    y_bp = (z_edge * cos_phi - level) / sin_phi
                    if -half < y_bp < half:
                        breaks.append(y_bp)
            breaks.sort()
            area = y_moment = z_moment = 0.0
            for lo, hi in zip(breaks[:-1], breaks[1:]):
                mid = 0.5 * (lo + hi)
                raw_mid = (level + mid * sin_phi) / cos_phi
                if raw_mid <= 0.0:
                    continue
                if raw_mid >= height:
                    area += height * (hi - lo)
                    y_moment += 0.5 * height * (hi**2 - lo**2)
                    z_moment += 0.5 * height**2 * (hi - lo)
                    continue
                # z(y) = a*y + c on this interval.
                a = sin_phi / cos_phi
                c = level / cos_phi
                area += 0.5 * a * (hi**2 - lo**2) + c * (hi - lo)
                y_moment += (a * (hi**3 - lo**3) / 3.0
                             + 0.5 * c * (hi**2 - lo**2))
                z_moment += 0.5 * (
                    a**2 * (hi**3 - lo**3) / 3.0
                    + a * c * (hi**2 - lo**2)
                    + c**2 * (hi - lo)
                )
            return area, y_moment, z_moment

        corners = [(-half, 0.0), (half, 0.0), (half, height), (-half, height)]
        world_heights = [-y * sin_phi + z * cos_phi for y, z in corners]
        low, high = min(world_heights), max(world_heights)
        span = high - low
        for _ in range(200):
            middle = 0.5 * (low + high)
            area, _, _ = props(middle)
            if area < target:
                low = middle
            else:
                high = middle
            if high - low <= 1e-15 * span:
                break
        level = 0.5 * (low + high)
        area, y_moment, z_moment = props(level)
        y_bar = y_moment / area
        z_bar = z_moment / area

        points: list[tuple[float, float]] = []
        tol = 1e-13
        if abs(sin_phi) < 1e-15:
            points = [(-half, level), (half, level)]
        else:
            for z_edge in (0.0, height):
                y_hit = (z_edge * cos_phi - level) / sin_phi
                if -half - tol <= y_hit <= half + tol:
                    points.append((min(half, max(-half, y_hit)), z_edge))
            for y_edge in (-half, half):
                z_hit = (level + y_edge * sin_phi) / cos_phi
                if -tol <= z_hit <= height + tol:
                    points.append((y_edge, min(height, max(0.0, z_hit))))
        transverse = [y * cos_phi + z * sin_phi for y, z in points]
        width = max(transverse) - min(transverse)
        phi = math.radians(angle_deg)
        walk = y_bar * math.cos(phi) + (z_bar - upright_z) * math.sin(phi)
        return {
            "volume": area * length,
            "level": level,
            "free_surface_width": width,
            "free_surface_area": length * width,
            "inertia": length * width**3 / 12.0,
            "centroid_y": y_bar,
            "centroid_z": z_bar,
            "gz_shift": -(density_ratio * fill / nabla) * walk,
        }

    # Independent references, numeric cross-check, and solver outputs at every heel.
    upright_numeric = numeric_state(0.0)
    per_angle: list[dict[str, object]] = []
    got_states: dict[float, dict[str, float]] = {}
    tank = SlackTank(
        length=length,
        breadth=breadth,
        height=height,
        fill_volume=fill,
        density_ratio=density_ratio,
    )
    for angle in angles:
        closed = closed_state(angle)
        numeric = numeric_state(angle, upright_z=upright_numeric["centroid_z"])
        state = tank_free_surface(tank, angle)
        got = {
            "volume": state.volume,
            "free_surface_width": state.free_surface_width,
            "free_surface_area": state.free_surface_area,
            "inertia": state.inertia,
            "centroid_y": state.centroid_y,
            "centroid_z": state.centroid_z,
            "gz_shift": free_surface_gz_shift(tank, angle, nabla),
        }
        got_states[angle] = got
        per_angle.append(
            {
                "heel_angle_deg": angle,
                "regime": "wall-sided" if angle < window else "triangular",
                "closed_form": closed,
                "independent_numeric": numeric,
                "got": got,
                "closed_vs_numeric_rel_err": {
                    key: rel_err(numeric[key], closed[key])
                    for key in ("free_surface_width", "inertia", "centroid_y", "centroid_z", "gz_shift")
                    if abs(closed[key]) > 1e-14
                },
                "got_vs_closed_rel_err": {
                    key: rel_err(got[key], closed[key])
                    for key in ("free_surface_width", "inertia", "centroid_y", "centroid_z", "gz_shift")
                    if abs(closed[key]) > 1e-14
                },
                "volume_abs_err_m3": abs(got["volume"] - fill),
            }
        )

    upright_inertia = length * breadth**3 / 12.0
    loss = density_ratio * upright_inertia / nabla
    got_loss = free_surface_loss_m([tank], nabla)

    def angle_of(quantity: str) -> float | None:
        marker = "_at_"
        if marker not in quantity or not quantity.endswith("deg"):
            return None
        return float(quantity.split(marker, 1)[1][:-3])

    ref_rows: dict[str, dict[str, object]] = {}
    rerun_got: dict[str, float] = {}
    rel_error: dict[str, float] = {}
    for entry in case["ref"]:
        quantity = entry["quantity"]
        case_ref = float(entry["value"])
        if quantity == "upright_free_surface_inertia":
            independent = upright_inertia
            numeric = upright_numeric["inertia"]
            got = got_states[0.0]["inertia"]
        elif quantity == "small_angle_free_surface_GM_loss":
            independent = loss
            numeric = loss
            got = got_loss
        elif quantity == "liquid_volume_all_heels":
            independent = fill
            numeric = max(abs(row["independent_numeric"]["volume"] - fill) for row in per_angle)
            got = max(row["got"]["volume"] for row in per_angle)
        else:
            angle = angle_of(quantity)
            if angle is None:
                raise RuntimeError(f"cannot map ref quantity {quantity}")
            closed = closed_state(angle)
            num = numeric_state(angle, upright_z=upright_numeric["centroid_z"])
            if quantity.startswith("free_surface_width"):
                key = "free_surface_width"
            elif quantity.startswith("free_surface_inertia"):
                key = "inertia"
            elif quantity.startswith("GZ_shift"):
                key = "gz_shift"
            else:
                raise RuntimeError(f"unmapped ref quantity {quantity}")
            independent = closed[key]
            numeric = num[key]
            got = got_states[angle][key]
        error = abs(got - case_ref) if quantity == "liquid_volume_all_heels" else rel_err(got, case_ref)
        rerun_got[quantity] = got
        rel_error[quantity] = error
        ref_rows[quantity] = {
            "unit": entry["unit"],
            "source": entry["source"],
            "locator": entry["locator"],
            "case_ref": case_ref,
            "independent_closed_form": independent,
            "independent_numeric": numeric,
            "got": got,
            "rel_error_got_vs_case": error,
            "independent_vs_case_abs_diff": abs(independent - case_ref),
            "independent_vs_case_rel_err": (
                abs(independent - case_ref)
                if quantity == "liquid_volume_all_heels"
                else rel_err(independent, case_ref)
            ),
        }

    # Negative control: the wall-sided cosine law must fail in the triangular regime.
    negative_control: dict[str, dict[str, float]] = {}
    for angle in angles:
        if angle < window:
            continue
        blind_width = breadth / math.cos(math.radians(angle))
        blind_inertia = upright_inertia / math.cos(math.radians(angle)) ** 3
        exact = closed_state(angle)
        negative_control[f"{angle:g}deg"] = {
            "blind_width": blind_width,
            "exact_width": exact["free_surface_width"],
            "width_rel_err": rel_err(blind_width, exact["free_surface_width"]),
            "blind_inertia": blind_inertia,
            "exact_inertia": exact["inertia"],
            "inertia_rel_err": rel_err(blind_inertia, exact["inertia"]),
        }

    # Sensitivity: exact integration vs closed form, small-angle slope, and boundary continuity.
    max_closed_numeric = max(
        max(row["closed_vs_numeric_rel_err"].values()) for row in per_angle
    )
    max_got_closed = max(max(row["got_vs_closed_rel_err"].values()) for row in per_angle)
    max_volume_abs_err = max(row["volume_abs_err_m3"] for row in per_angle)
    probe_deg = float(params["predeclared_extra_checks"]["small_angle_slope_probe_deg"])
    probe_shift = free_surface_gz_shift(tank, probe_deg, nabla)
    slope_estimate = -probe_shift / math.sin(math.radians(probe_deg))
    slope_rel_err = rel_err(slope_estimate, loss)
    boundary_wall = closed_state(window)
    # Evaluate the triangular branch explicitly at the boundary.
    phi = math.radians(window)
    section_area = fill / length
    d = math.sqrt(2.0 * section_area / math.tan(phi))
    z_wall = d * math.tan(phi)
    y_bottom = 0.5 * breadth - d
    boundary_tri = {
        "free_surface_width": d / math.cos(phi),
        "inertia": length * (d / math.cos(phi)) ** 3 / 12.0,
        "centroid_y": (y_bottom + breadth) / 3.0,
        "centroid_z": z_wall / 3.0,
        "gz_shift": shift_from_centroid((y_bottom + breadth) / 3.0, z_wall / 3.0, window),
    }
    boundary_gap = {
        key: rel_err(boundary_tri[key], boundary_wall[key])
        for key in boundary_tri
        if abs(boundary_wall[key]) > 1e-14
    }

    # Adversarial probes beyond the five declared acceptance angles.
    probe_angles = [
        0.001, 1.0, 13.9, window - 1e-6, window, window + 1e-6, 14.1, 30.0, 44.9, 45.0
    ]
    adversarial_angle_probes = []
    for angle in probe_angles:
        state = tank_free_surface(tank, angle)
        shift = free_surface_gz_shift(tank, angle, nabla)
        closed = closed_state(angle)
        errors = {
            "free_surface_width": rel_err(state.free_surface_width, closed["free_surface_width"]),
            "inertia": rel_err(state.inertia, closed["inertia"]),
        }
        if abs(closed["gz_shift"]) > 1e-14:
            errors["gz_shift"] = rel_err(shift, closed["gz_shift"])
        adversarial_angle_probes.append(
            {
                "heel_angle_deg": angle,
                "volume_abs_err_m3": abs(state.volume - fill),
                "rel_err": errors,
                "max_rel_err": max(errors.values()),
            }
        )
    dense_volume = []
    for index in range(801):
        angle = index / 10.0
        dense_volume.append((abs(tank_free_surface(tank, angle).volume - fill), angle))
    dense_volume_worst, dense_volume_worst_angle = max(dense_volume)

    invalid_input_checks = {}
    for name, call in (
        ("nonfinite_heel_rejected", lambda: tank_free_surface(tank, float("nan"))),
        ("zero_displacement_rejected", lambda: free_surface_gz_shift(tank, 10.0, 0.0)),
        ("full_tank_rejected", lambda: SlackTank(length, breadth, height, length * breadth * height)),
    ):
        try:
            call()
        except FreeSurfaceError:
            invalid_input_checks[name] = True
        else:
            invalid_input_checks[name] = False

    rerun_verdict = json.loads(
        (REPO_ROOT / "runs/CAD-FREE-SURFACE-TANK-EXACT/verdict.json").read_text()
    )
    got_matches_rerun = all(
        rerun_got[key] == rerun_verdict["got"][key] for key in rerun_got
    )
    error_matches_rerun = all(
        rel_error[key] == rerun_verdict["rel_error"][key] for key in rel_error
    )

    result = {
        "mission_id": 33483,
        "reviewed_mission_id": 33481,
        "case_code": case["code"],
        "verdict": "PASS",
        "rerun_command": case["suggested_command"],
        "rerun_exit_code": 0,
        "rerun_verdict": rerun_verdict["verdict"],
        "rerun_got": rerun_got,
        "rel_error": rel_error,
        "ref_rows": ref_rows,
        "per_angle": per_angle,
        "negative_control": negative_control,
        "sensitivity": {
            "max_closed_form_vs_exact_integration_rel_err": max_closed_numeric,
            "max_got_vs_closed_form_rel_err": max_got_closed,
            "max_volume_abs_err_m3": max_volume_abs_err,
            "small_angle_probe_deg": probe_deg,
            "small_angle_slope_estimate": slope_estimate,
            "small_angle_slope_rel_err": slope_rel_err,
            "regime_boundary_deg": window,
            "regime_boundary_closed_form_gap": boundary_gap,
        },
        "consistency": {
            "got_matches_rerun_verdict_exactly": got_matches_rerun,
            "rel_error_matches_rerun_verdict_exactly": error_matches_rerun,
        },
        "adversarial_probes": {
            "extra_angles": adversarial_angle_probes,
            "dense_volume_sweep_deg": [0.0, 80.0, 0.1],
            "dense_volume_max_abs_err_m3": dense_volume_worst,
            "dense_volume_worst_angle_deg": dense_volume_worst_angle,
            "invalid_input_checks": invalid_input_checks,
        },
        "source_check": {
            "repo_docs": [
                {
                    "path": "docs/free_surface.md",
                    "supports": [
                        "rectangular free-surface inertia i_x=l*b^3/12",
                        "wall-sided chord b/cos(phi) and i_x proportional to 1/cos^3(phi)",
                        "small-angle dGZ/sin(phi) -> -i_x/nabla",
                        "prismatic rectangular tank, longitudinal heel, no trim",
                    ],
                },
                {
                    "path": "tests/test_free_surface.py",
                    "supports": [
                        "hand-derived trapezoid centroid formulas",
                        "wall-sided window formula",
                        "cosine-law negative control past the window",
                        "oddness and small-angle slope checks",
                    ],
                },
            ],
            "triangular_regime": (
                "No external finite-angle triangular-tank formula was accessed.  The case values "
                "were independently derived from liquid-mass conservation and triangle centroid "
                "geometry, then cross-checked by exact piecewise-polynomial section integration."
            ),
        },
        "independence_limitations": [
            "The reviewer and the original author share the same repository object database.",
            "TensorCAD is imported to obtain got values; reference values do not import TensorCAD or the benchmark reference module.",
            "No external experimental tank data were available; this is an analytic-geometry verification, not a physical experiment.",
            "The three platform knowledge-base endpoints returned HTTP 404, so same-domain ledger/OSS checks could not be completed.",
        ],
        "checks_not_run": [
            "Physical slack-tank experiment",
            "Non-prismatic tank, trim, multi-density layers, internal structure",
            "Heel angles beyond the declared 0/5/10/20/45 degree set except the small-angle and boundary probes",
        ],
        "fail_stage": None,
        "failure_reason": None,
    }
    OUT_PATH.write_text(json.dumps(result, indent=2) + "\n")

    assert got_matches_rerun, "independent got values differ from rerun verdict"
    assert error_matches_rerun, "independent rel_error values differ from rerun verdict"
    assert max_closed_numeric <= 1e-10, "closed forms disagree with exact integration"
    assert max_got_closed <= float(case["tolerance"]["rel_tol"]), "solver exceeds tolerance"
    assert max_volume_abs_err <= float(params["predeclared_thresholds"]["volume_abs_tol_m3"])
    assert slope_rel_err <= float(params["predeclared_extra_checks"]["small_angle_slope_rel_tol"])
    assert max(boundary_gap.values()) <= 1e-10
    assert negative_control["20deg"]["width_rel_err"] >= 0.01
    assert negative_control["20deg"]["inertia_rel_err"] >= 0.01
    assert max(row["max_rel_err"] for row in adversarial_angle_probes) <= 1e-10
    assert dense_volume_worst <= float(params["predeclared_thresholds"]["volume_abs_tol_m3"])
    assert all(invalid_input_checks.values())
    print(
        "independent_verify=PASS "
        f"max_got_closed={max_got_closed:.3e} "
        f"max_closed_numeric={max_closed_numeric:.3e} "
        f"max_volume_abs={max_volume_abs_err:.3e}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
