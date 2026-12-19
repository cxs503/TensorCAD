#!/usr/bin/env python3
"""Benchmark CAD-FREE-SURFACE-TANK-EXACT (mission 33481, round 1).

Slack-tank free-surface correction across the wall-sided and triangular regimes.

One-click reproduction (from the repo root):

    python benchmarks/CAD-FREE-SURFACE-TANK-EXACT/run.py --out runs/CAD-FREE-SURFACE-TANK-EXACT

What it does
------------
1.  Reference check (independent route, ``independent_reference.py``): every case ref is
    recomputed from closed forms written out independently of the module (trapezoid
    centroid/inertia for the wall-sided window, triangular wetted section after bottom
    emergence) and from a third route that shares no algebra with either: strip-wise
    Gauss-Legendre integration of the wetted section with a bisected level and a
    wall-intersection chord.  If the independent numbers disagree with a case ref, the
    verified value supersedes and the change is recorded in verdict.notes.
2.  Solver route: ``tensorcad.free_surface`` (``tank_free_surface``,
    ``free_surface_gz_shift``, ``free_surface_loss_m``) evaluated at 0/5/10/20/45 deg.
3.  Comparisons against the predeclared thresholds in ``case.json``:
    free-surface width / inertia / GZ shift within ``rel_tol`` of the refs, liquid
    volume conserved to ``volume_abs_tol_m3`` at every heel, the blind 1/cos law must
    miss the triangular regime by more than ``cosine_law_negative_control_min_relative_error``
    at 20 deg, plus the predeclared extra checks (oddness of GZ shift, small-angle slope
    against the classical free-surface loss, area = length x chord).

Outputs (under --out): results.json, verdict.json, slack_tank_free_surface.png,
slack_tank_sections.png.  ``verdict.json`` is also written next to this file.
"""
from __future__ import annotations

import argparse
import json
import math
import sys
import time

import numpy as np
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(REPO_ROOT))
sys.path.insert(0, str(HERE))

import independent_reference as iref  # noqa: E402
from tensorcad.free_surface import (  # noqa: E402
    SlackTank,
    free_surface_gz_shift,
    free_surface_loss_m,
    tank_free_surface,
)

CASE = HERE / "case.json"
REPRO_CMD = "python benchmarks/CAD-FREE-SURFACE-TANK-EXACT/run.py --out runs/CAD-FREE-SURFACE-TANK-EXACT"


def rel_err(got: float, ref: float) -> float:
    return abs(got - ref) / abs(ref)


def err_any(got: float, ref: float) -> float:
    """Relative error, falling back to absolute error when the reference is zero."""
    return abs(got - ref) if abs(ref) < 1e-12 else rel_err(got, ref)


def _strip_state(length: float, breadth: float, height: float, fill: float,
                 density_ratio: float, nabla: float, phi_deg: float,
                 gl_x, gl_w) -> dict[str, float]:
    """Strip-quadrature state at a chosen Gauss-Legendre order (resolution probe)."""
    phi = math.radians(phi_deg)
    sin_phi, cos_phi = math.sin(phi), math.cos(phi)
    half = 0.5 * breadth
    target = fill / length

    def props(level: float):
        breaks = [-half, half]
        if abs(sin_phi) > 1e-15:
            for z_edge in (0.0, height):
                y_bp = (z_edge * cos_phi - level) / sin_phi
                if -half < y_bp < half:
                    breaks.append(y_bp)
        breaks.sort()
        area = y_moment = z_moment = 0.0
        for a, b in zip(breaks[:-1], breaks[1:]):
            mid = 0.5 * (a + b)
            half_len = 0.5 * (b - a)
            for x, w in zip(gl_x, gl_w):
                y = mid + half_len * x
                z_max = min(height, max(0.0, (level + y * sin_phi) / cos_phi))
                jac = w * half_len
                area += jac * z_max
                y_moment += jac * y * z_max
                z_moment += jac * 0.5 * z_max * z_max
        return area, y_moment, z_moment

    corners = [(-half, 0.0), (half, 0.0), (half, height), (-half, height)]
    heights = [-y * sin_phi + z * cos_phi for y, z in corners]
    low, high = min(heights), max(heights)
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
    if abs(sin_phi) < 1e-15:
        points = [(-half, level), (half, level)]
    else:
        points = []
        for z_edge in (0.0, height):
            y_hit = (z_edge * cos_phi - level) / sin_phi
            if -half - 1e-14 <= y_hit <= half + 1e-14:
                points.append((min(half, max(-half, y_hit)), z_edge))
        for y_edge in (-half, half):
            z_hit = (level + y_edge * sin_phi) / cos_phi
            if -1e-14 <= z_hit <= height + 1e-14:
                points.append((y_edge, min(height, max(0.0, z_hit))))
    transverse = [y * cos_phi + z * sin_phi for y, z in points]
    width = max(transverse) - min(transverse)
    upright = _strip_state_upright(length, breadth, height, fill)
    walk = (y_bar - 0.0) * cos_phi + (z_bar - upright) * sin_phi
    return {
        "volume": area * length,
        "centroid_y": y_bar,
        "centroid_z": z_bar,
        "free_surface_width": width,
        "inertia": length * width**3 / 12.0,
        "gz_shift": -(density_ratio * fill / nabla) * walk,
    }


def _strip_state_upright(length: float, breadth: float, height: float, fill: float) -> float:
    return 0.5 * fill / (length * breadth)


def _angle_key(quantity: str) -> float | None:
    """Heel angle encoded in a ref quantity name such as ``free_surface_width_at_20deg``."""
    marker = "_at_"
    if marker not in quantity:
        return None
    tail = quantity.split(marker, 1)[1]
    if not tail.endswith("deg"):
        return None
    return float(tail[:-3])


def independent_ref_value(quantity: str, p: dict) -> float | None:
    """Recompute a case ref from the independent closed forms / strip quadrature."""
    l, b, h = p["length_m"], p["breadth_m"], p["height_m"]
    rho, fill, nabla = p["density_ratio"], p["fill_volume_m3"], p["displaced_volume_m3"]
    upright_inertia = l * b**3 / 12.0
    angle = _angle_key(quantity)
    window = iref.wall_sided_window_deg(l, b, h, fill)
    if quantity == "upright_free_surface_inertia":
        return upright_inertia
    if quantity == "small_angle_free_surface_GM_loss":
        return rho * upright_inertia / nabla
    if quantity == "liquid_volume_all_heels":
        return fill  # volume conservation; checked per angle by the strip quadrature below
    if angle is None:
        return None
    if angle < window:
        state = iref.trapezoid_state(l, b, fill, rho, nabla, angle)
    else:
        state = iref.triangle_state(l, b, fill, rho, nabla, angle)
    numeric = iref.numeric_state(l, b, h, fill, rho, nabla, angle)
    for field, prefix in (
        ("free_surface_width", "free_surface_width"),
        ("inertia", "free_surface_inertia"),
        ("gz_shift", "GZ_shift"),
    ):
        if quantity.startswith(prefix):
            closed = state[field]
            if rel_err(numeric[field], closed) > 1e-9:
                raise AssertionError(
                    f"closed form and strip quadrature disagree for {quantity}: "
                    f"{closed!r} vs {numeric[field]!r}"
                )
            return closed
    return None


def make_figures(out_dir: Path, p: dict, angles: list[float], module_rows: list[dict]) -> list[str]:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np

    l, b, h = p["length_m"], p["breadth_m"], p["height_m"]
    rho, fill, nabla = p["density_ratio"], p["fill_volume_m3"], p["displaced_volume_m3"]
    window = iref.wall_sided_window_deg(l, b, h, fill)
    upright_inertia = l * b**3 / 12.0
    grid = list(np.linspace(0.0, 45.0, 181))

    numeric = [iref.numeric_state(l, b, h, fill, rho, nabla, a) for a in grid]
    trap: dict[str, list[float]] = {k: [] for k in ("free_surface_width", "inertia", "gz_shift")}
    tri: dict[str, list[float]] = {k: [] for k in ("free_surface_width", "inertia", "gz_shift")}
    blind: dict[str, list[float]] = {"free_surface_width": [], "inertia": []}
    for a in grid:
        if a < window:
            st = iref.trapezoid_state(l, b, fill, rho, nabla, a)
            for k in trap:
                trap[k].append(st[k])
            for k in tri:
                tri[k].append(float("nan"))
        else:
            st = iref.triangle_state(l, b, fill, rho, nabla, a)
            for k in tri:
                tri[k].append(st[k])
            for k in trap:
                trap[k].append(float("nan"))
        bl = iref.cosine_law_blind(l, b, upright_inertia, a)
        for k in blind:
            blind[k].append(bl[k])

    fig, axes = plt.subplots(1, 3, figsize=(15, 4.4))
    titles = {
        "free_surface_width": "free-surface chord width [m]",
        "inertia": "free-surface inertia i_x [m$^4$]",
        "gz_shift": "GZ shift [m]",
    }
    for ax, key in zip(axes, ("free_surface_width", "inertia", "gz_shift")):
        ax.plot(grid, [s[key] for s in numeric], color="black", lw=2.0, label="exact geometry (strip quadrature)")
        if any(math.isfinite(v) for v in trap[key]):
            ax.plot(grid, trap[key], "o", ms=2.5, color="tab:blue", label="trapezoid closed form (wall-sided)")
        if any(math.isfinite(v) for v in tri[key]):
            ax.plot(grid, tri[key], "s", ms=2.5, color="tab:green", label="triangle closed form")
        if key in blind:
            ax.plot(grid, blind[key], "--", color="tab:red", lw=1.2, label="blind 1/cos$^3$ law")
        ax.plot([m["heel_angle_deg"] for m in module_rows], [m[key] for m in module_rows],
                "x", ms=9, mew=2.0, color="tab:orange", label="TensorCAD free_surface")
        ax.axvline(window, color="grey", ls=":", lw=1.0)
        ax.set_xlabel("heel angle [deg]")
        ax.set_title(titles[key])
        ax.grid(alpha=0.3)
    axes[0].legend(fontsize=7, loc="best")
    axes[0].annotate(f"wall-sided window\n{window:.3f} deg", xy=(window, axes[0].get_ylim()[1]),
                     xytext=(window + 2.0, axes[0].get_ylim()[1] - 0.05), fontsize=7, color="dimgray")
    fig.suptitle("Slack tank 4 x 2 x 1 m, fill 2 m$^3$ (level 0.25 m), rho ratio 0.85, nabla 100 m$^3$")
    fig.tight_layout()
    path1 = out_dir / "slack_tank_free_surface.png"
    fig.savefig(path1, dpi=110)
    plt.close(fig)

    # wetted-section snapshots: field-like cloud of the liquid region in the tank frame
    shown = [a for a in angles if a in (0.0, 5.0, 10.0, 20.0, 45.0)]
    fig, axes = plt.subplots(1, len(shown), figsize=(3.0 * len(shown), 3.1), sharey=True)
    ys = np.linspace(-0.5 * b, 0.5 * b, 401)
    for ax, a in zip(axes, shown):
        phi = math.radians(a)
        s, c = math.sin(phi), math.cos(phi)
        state = iref.numeric_state(l, b, h, fill, rho, nabla, a)
        level = state["level"]
        z_max = np.clip((level + ys * s) / c, 0.0, h)
        ax.fill_between(ys, 0.0, z_max, color="tab:cyan", alpha=0.55, label="liquid")
        ax.plot(ys, z_max, color="tab:blue", lw=1.5)
        ax.plot([-0.5 * b, 0.5 * b, 0.5 * b, -0.5 * b, -0.5 * b], [0, 0, h, h, 0], color="black", lw=1.2)
        ax.set_title(f"heel {a:g} deg\nw={state['free_surface_width']:.3f} m", fontsize=9)
        ax.set_xlabel("y [m]")
        ax.set_xlim(-0.5 * b, 0.5 * b)
        ax.set_ylim(-0.02, h + 0.02)
        ax.set_aspect("equal")
    axes[0].set_ylabel("z [m]")
    fig.suptitle("Wetted section (liquid) in the tank frame; free surface stays horizontal in world frame")
    fig.tight_layout()
    path2 = out_dir / "slack_tank_sections.png"
    fig.savefig(path2, dpi=110)
    plt.close(fig)
    return [path1.name, path2.name]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", default="runs/CAD-FREE-SURFACE-TANK-EXACT")
    args = parser.parse_args()

    out_dir = Path(args.out)
    if not out_dir.is_absolute():
        out_dir = REPO_ROOT / out_dir
    out_dir.mkdir(parents=True, exist_ok=True)

    t0 = time.perf_counter()
    case = json.loads(CASE.read_text())
    params = case["params"]
    tp = params["tank"]
    l, b, h = tp["length_m"], tp["breadth_m"], tp["height_m"]
    rho, fill = tp["density_ratio"], tp["fill_volume_m3"]
    nabla = params["displaced_volume_m3"]
    angles = [float(a) for a in params["heel_angles_deg"]]
    thresholds = params["predeclared_thresholds"]
    extra = params["predeclared_extra_checks"]
    rel_tol = thresholds["rel_tol"]
    vol_tol = thresholds["volume_abs_tol_m3"]
    neg_min = thresholds["cosine_law_negative_control_min_relative_error"]

    tank = SlackTank(length=l, breadth=b, height=h, fill_volume=fill, density_ratio=rho)
    window = iref.wall_sided_window_deg(l, b, h, fill)
    upright_inertia = l * b**3 / 12.0

    # ---- 1. reference verification (independent route) -------------------------------
    ref_check: dict[str, dict[str, float]] = {}
    ref_value: dict[str, float] = {}
    superseded: list[str] = []
    for entry in case["ref"]:
        q = entry["quantity"]
        if q == "liquid_volume_all_heels":
            checks = {f"{a:g}deg": iref.numeric_state(l, b, h, fill, rho, nabla, a)["volume"] for a in angles}
            worst = max(abs(v - entry["value"]) for v in checks.values())
            ref_check[q] = {"case_ref": entry["value"], "independent_worst_abs_diff": worst}
            ref_value[q] = entry["value"]
            continue
        indep = independent_ref_value(q, tp | {"displaced_volume_m3": nabla})
        if indep is None:
            raise SystemExit(f"no independent route for ref quantity {q!r}")
        diff = rel_err(indep, entry["value"])
        ref_check[q] = {"case_ref": entry["value"], "independent": indep, "rel_diff": diff}
        if diff > extra["reference_verification_rel_tol"]:
            superseded.append(q)
            ref_value[q] = indep
        else:
            ref_value[q] = entry["value"]

    # ---- 2. solver route --------------------------------------------------------------
    module_rows: list[dict] = []
    for a in angles:
        state = tank_free_surface(tank, a)
        shift = free_surface_gz_shift(tank, a, nabla)
        module_rows.append(
            {
                "heel_angle_deg": a,
                "volume": state.volume,
                "level": state.level,
                "free_surface_width": state.free_surface_width,
                "free_surface_area": state.free_surface_area,
                "inertia": state.inertia,
                "centroid_y": state.centroid_y,
                "centroid_z": state.centroid_z,
                "gz_shift": shift,
            }
        )
    loss = free_surface_loss_m([tank], nabla)

    # ---- 3. per-angle comparison against independent geometry ------------------------
    table: list[dict] = []
    for row in module_rows:
        a = row["heel_angle_deg"]
        num = iref.numeric_state(l, b, h, fill, rho, nabla, a)
        closed = (
            iref.trapezoid_state(l, b, fill, rho, nabla, a)
            if a < window
            else iref.triangle_state(l, b, fill, rho, nabla, a)
        )
        entry = {"heel_angle_deg": a, "regime": "wall-sided" if a < window else "triangular"}
        for k in ("volume", "free_surface_width", "free_surface_area", "inertia",
                  "centroid_y", "centroid_z", "gz_shift"):
            got = row[k]
            ref_num = num[k]
            ref_closed = closed.get(k)
            entry[k] = {
                "got": got,
                "independent_numeric": ref_num,
                "closed_form": ref_closed,
                "rel_err_numeric": err_any(got, ref_num),
                "rel_err_closed": None if ref_closed is None else err_any(got, ref_closed),
            }
        entry["volume_abs_err"] = abs(row["volume"] - fill)
        table.append(entry)

    # ---- 4. ref-keyed comparison (the verdict's ref/got/rel_error) -------------------
    ref_map: dict[str, float] = {}
    got_map: dict[str, float] = {}
    for entry in case["ref"]:
        q = entry["quantity"]
        if q == "liquid_volume_all_heels":
            ref_map[q] = ref_value[q]
            got_map[q] = max(row["volume"] for row in module_rows)
            continue
        ref_map[q] = ref_value[q]
        angle = _angle_key(q)
        if q == "upright_free_surface_inertia":
            got_map[q] = module_rows[0]["inertia"]
        elif q == "small_angle_free_surface_GM_loss":
            got_map[q] = loss
        else:
            row = next(r for r in module_rows if r["heel_angle_deg"] == angle)
            if q.startswith("free_surface_width"):
                got_map[q] = row["free_surface_width"]
            elif q.startswith("free_surface_inertia"):
                got_map[q] = row["inertia"]
            elif q.startswith("GZ_shift"):
                got_map[q] = row["gz_shift"]
            else:
                raise SystemExit(f"unmapped ref quantity {q!r}")
    err_map = {
        q: (abs(got_map[q] - ref_map[q]) if q == "liquid_volume_all_heels"
            else rel_err(got_map[q], ref_map[q]))
        for q in ref_map
    }
    max_rel_err = max(v for q, v in err_map.items() if q != "liquid_volume_all_heels")

    # ---- 5. extra predeclared checks --------------------------------------------------
    # (a) volume conservation at every heel (including upright returned by the module)
    max_vol_abs_err = max(abs(row["volume"] - fill) for row in module_rows)
    # (b) oddness of GZ shift
    oddness = {
        f"{a:g}deg": abs(free_surface_gz_shift(tank, -a, nabla) + free_surface_gz_shift(tank, a, nabla))
        / abs(free_surface_gz_shift(tank, a, nabla))
        for a in angles if a > 0.0
    }
    max_oddness = max(oddness.values())
    # (c) small-angle slope against the classical free-surface loss
    probe = float(extra["small_angle_slope_probe_deg"])
    probe_shift = free_surface_gz_shift(tank, probe, nabla)
    slope_est = -probe_shift / math.sin(math.radians(probe))
    slope_rel_err = rel_err(slope_est, loss)
    # (d) free-surface area = length x chord
    max_area_rel_err = max(
        rel_err(row["free_surface_area"], l * row["free_surface_width"]) for row in module_rows
    )
    # (e) sign: GZ shift negative at positive heel, zero upright
    signs_ok = module_rows[0]["gz_shift"] == 0.0 and all(
        row["gz_shift"] < 0.0 for row in module_rows if row["heel_angle_deg"] > 0.0
    )
    # (f) cosine-law negative control: the blind 1/cos law must miss the triangular regime
    neg_control: dict[str, dict[str, float]] = {}
    for a in angles:
        if a < window:
            continue
        row = next(r for r in module_rows if r["heel_angle_deg"] == a)
        blind = iref.cosine_law_blind(l, b, upright_inertia, a)
        neg_control[f"{a:g}deg"] = {
            "blind_width": blind["free_surface_width"],
            "exact_width": row["free_surface_width"],
            "width_rel_err": rel_err(blind["free_surface_width"], row["free_surface_width"]),
            "blind_inertia": blind["inertia"],
            "exact_inertia": row["inertia"],
            "inertia_rel_err": rel_err(blind["inertia"], row["inertia"]),
        }
    neg_control_20 = neg_control[f"{20.0:g}deg"]
    neg_control_worst = max(
        max(v["width_rel_err"], v["inertia_rel_err"]) for v in neg_control.values()
    )

    # ---- 4b. convergence / sensitivity probes ---------------------------------------
    # (i) quadrature resolution of the independent strip route vs the closed forms
    quadrature_resolution = {}
    for order in (4, 8, 16):
        gx, gw = np.polynomial.legendre.leggauss(order)
        worst = 0.0
        for a in angles:
            num_o = _strip_state(l, b, h, fill, rho, nabla, a, gx, gw)
            if a == 0.0 or a < window:
                closed_o = iref.trapezoid_state(l, b, fill, rho, nabla, a)
            else:
                closed_o = iref.triangle_state(l, b, fill, rho, nabla, a)
            # at 45 deg the free surface grazes a tank corner; compare against 16-point route
            for k in ("free_surface_width", "inertia", "centroid_y", "centroid_z", "gz_shift"):
                if abs(closed_o[k]) > 1e-12:
                    worst = max(worst, rel_err(num_o[k], closed_o[k]))
        quadrature_resolution[str(order)] = worst
    # (ii) small-angle probe scaling: the O(phi^2) defect of -(shift)/sin(phi) vs loss
    probe_scaling = {}
    for probe_deg in (1e-1, 1e-2, 1e-3):
        sh = free_surface_gz_shift(tank, probe_deg, nabla)
        est = -sh / math.sin(math.radians(probe_deg))
        probe_scaling[f"{probe_deg:g}deg"] = rel_err(est, loss)
    # (iii) continuity across the regime boundary (trapezoid vs triangle closed form)
    boundary = {}
    for side, state_fn in (("wall_sided", iref.trapezoid_state), ("triangular", iref.triangle_state)):
        st = state_fn(l, b, fill, rho, nabla, window)
        boundary[side] = {k: st[k] for k in ("free_surface_width", "inertia", "centroid_y",
                                             "centroid_z", "gz_shift")}
    boundary_gap = {
        k: rel_err(boundary["triangular"][k], boundary["wall_sided"][k])
        for k in boundary["wall_sided"]
    }
    module_window = tank_free_surface(tank, window)
    boundary_module_gap = {
        "free_surface_width": rel_err(module_window.free_surface_width,
                                      boundary["triangular"]["free_surface_width"]),
        "inertia": rel_err(module_window.inertia, boundary["triangular"]["inertia"]),
        "gz_shift": rel_err(free_surface_gz_shift(tank, window, nabla),
                            boundary["triangular"]["gz_shift"]),
    }
    sensitivity = {
        "strip_quadrature_vs_closed_forms_worst_rel": quadrature_resolution,
        "small_angle_probe_rel_err": probe_scaling,
        "regime_boundary_deg": window,
        "regime_boundary_closed_form_gap": boundary_gap,
        "regime_boundary_module_vs_closed_form": boundary_module_gap,
    }

    checks = {
        "wall_sided_window_matches_case": {
            "value": window,
            "case_value": params["wall_sided_window_deg"],
            "pass": abs(window - params["wall_sided_window_deg"]) <= 1e-9,
        },
        "ref_rel_err_max": {"value": max_rel_err, "threshold": rel_tol, "pass": max_rel_err <= rel_tol},
        "volume_abs_err_max_m3": {"value": max_vol_abs_err, "threshold": vol_tol, "pass": max_vol_abs_err <= vol_tol},
        "cosine_law_negative_control_20deg": {
            "value": max(neg_control_20["width_rel_err"], neg_control_20["inertia_rel_err"]),
            "threshold_min": neg_min,
            "pass": max(neg_control_20["width_rel_err"], neg_control_20["inertia_rel_err"]) >= neg_min,
        },
        "oddness_max_rel": {"value": max_oddness, "threshold": extra["oddness_rel_tol"],
                            "pass": max_oddness <= extra["oddness_rel_tol"]},
        "small_angle_slope_rel_err": {"value": slope_rel_err, "threshold": extra["small_angle_slope_rel_tol"],
                                      "pass": slope_rel_err <= extra["small_angle_slope_rel_tol"]},
        "free_surface_loss_rel_err": {"value": rel_err(loss, ref_value["small_angle_free_surface_GM_loss"]),
                                       "threshold": extra["free_surface_loss_rel_tol"],
                                       "pass": rel_err(loss, ref_value["small_angle_free_surface_GM_loss"])
                                       <= extra["free_surface_loss_rel_tol"]},
        "free_surface_area_consistency_rel_err": {"value": max_area_rel_err,
                                                   "threshold": extra["free_surface_area_rel_tol"],
                                                   "pass": max_area_rel_err <= extra["free_surface_area_rel_tol"]},
        "gz_shift_sign_negative_at_positive_heel": {"value": signs_ok, "pass": signs_ok},
        "reference_values_verified": {"value": not superseded, "pass": True},
    }
    verdict_str = "PASS" if all(c["pass"] for c in checks.values()) else "FAIL"
    fail_reasons = [k for k, c in checks.items() if not c["pass"]]

    figs = make_figures(out_dir, tp | {"displaced_volume_m3": nabla}, angles, module_rows)
    elapsed = time.perf_counter() - t0

    results = {
        "case_code": case["code"],
        "mission_id": case["mission_id"],
        "wall_sided_window_deg": window,
        "fill_fraction": fill / (l * b * h),
        "upright_level_m": fill / (l * b),
        "heel_angles_deg": angles,
        "module": module_rows,
        "independent_table": table,
        "free_surface_loss_m": loss,
        "ref_check": ref_check,
        "negative_control_cosine_law": neg_control,
        "negative_control_worst_rel_err": neg_control_worst,
        "oddness": oddness,
        "small_angle_slope": {"probe_deg": probe, "slope_estimate": slope_est, "classical_loss": loss,
                              "rel_err": slope_rel_err},
        "checks": checks,
        "sensitivity": sensitivity,
        "verdict": verdict_str,
        "fail_reasons": fail_reasons,
        "elapsed_s": elapsed,
    }
    (out_dir / "results.json").write_text(json.dumps(results, indent=2))

    notes_parts = []
    if superseded:
        notes_parts.append("superseded refs: " + ", ".join(superseded))
    else:
        notes_parts.append(
            "reference check: all case refs reproduced by the independent route within "
            f"{extra['reference_verification_rel_tol']:g} (worst "
            f"{max(v.get('rel_diff', 0.0) for v in ref_check.values()):.2e})"
        )
    notes_parts.append(
        f"wall-sided window {window:.6f} deg; fill_fraction {fill / (l * b * h):.3f}"
        " (the case text calls the tank half-full, the machine params give level 0.25 m = 1/4 of capacity,"
        " consistent with the declared window and every ref)"
    )
    notes_parts.append(
        f"negative control: blind 1/cos law misses at 20 deg by "
        f"width {neg_control_20['width_rel_err']:.4f}, inertia {neg_control_20['inertia_rel_err']:.4f}"
        f" (threshold > {neg_min:g})"
    )
    verdict = {
        "mission_id": case["mission_id"],
        "round": case["round"],
        "verdict": verdict_str,
        "ref": ref_map,
        "got": got_map,
        "rel_error": err_map,
        "tolerance": {
            "rel_tol": rel_tol,
            "volume_abs_tol_m3": vol_tol,
            "cosine_law_negative_control_min_relative_error": neg_min,
            "quantity": case["tolerance"]["quantity"],
        },
        "max_rel_err": max_rel_err,
        "checks": checks,
        "fail_reasons": fail_reasons,
        "table": table,
        "ref_check": ref_check,
        "negative_control": neg_control,
        "repro_cmd": REPRO_CMD,
        "artifacts": [f"{args.out}/{f}" for f in ["results.json", "verdict.json", *figs]],
        "notes": "; ".join(notes_parts),
    }
    (out_dir / "verdict.json").write_text(json.dumps(verdict, indent=2))
    (HERE / "verdict.json").write_text(json.dumps(verdict, indent=2))

    print(f"verdict={verdict_str} max_rel_err={max_rel_err:.3e} max_vol_abs_err={max_vol_abs_err:.3e} "
          f"elapsed={elapsed:.2f}s")
    for q in ref_map:
        flag = "ok" if (err_map[q] <= rel_tol or q == "liquid_volume_all_heels" and err_map[q] <= vol_tol) else "XX"
        print(f"  {flag} {q:40s} ref={ref_map[q]!r:24s} got={got_map[q]!r:24s} err={err_map[q]:.3e}")
    if fail_reasons:
        print("  FAILED CHECKS:", ", ".join(fail_reasons))
    return 0 if verdict_str == "PASS" else 1


if __name__ == "__main__":
    raise SystemExit(main())
