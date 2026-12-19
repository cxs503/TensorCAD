#!/usr/bin/env python3
"""CAD-DAMAGE-BOX-GZ-ORACLE: damaged box GZ vs an exact closed-form oracle.

One-click reproduction:
    python benchmarks/CAD-DAMAGE-BOX-GZ-ORACLE/run.py --out runs/case_cad_damage_box_gz

The route under test is ``tensorcad.damage.flooded_righting_arm_curve``.  The
reference is ``tests/damage_gz_oracle.py::exact_damaged_arm``: for a box and a
midships full-breadth compartment the heeled waterline is independent of x, so
net buoyancy and its moments reduce to closed-form integrals of piecewise-linear
functions of y.  There is no grid to refine.
"""
from __future__ import annotations

import argparse
from decimal import Decimal
import importlib.util
import json
import math
import platform
import re
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))

from tensorcad.damage import Compartment, flooded_righting_arm_curve  # noqa: E402
from tensorcad.geometry import Mesh  # noqa: E402


def load_oracle():
    """Load the repository's exact oracle without making tests a package."""
    path = REPO / "tests" / "damage_gz_oracle.py"
    spec = importlib.util.spec_from_file_location("cad_damage_gz_oracle", path)
    if spec is None or spec.loader is None:  # pragma: no cover - defensive
        raise RuntimeError(f"cannot load oracle from {path}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def box_mesh(length: float, beam: float, draft: float, freeboard: float) -> Mesh:
    """Watertight box, x=[0,L], y=[-B/2,B/2], z=[-T,freeboard]."""
    xs = [0.0, length]
    ys = [-0.5 * beam, 0.5 * beam]
    zs = [-draft, freeboard]
    vertices: list[tuple[float, float, float]] = []
    index: dict[tuple[float, float, float], int] = {}
    faces: list[tuple[int, int, int]] = []

    def vid(point):
        if point not in index:
            index[point] = len(vertices)
            vertices.append(point)
        return index[point]

    def quad(a, b, c, d):
        faces.append((vid(a), vid(b), vid(c)))
        faces.append((vid(a), vid(c), vid(d)))

    quad((xs[0], ys[0], zs[0]), (xs[0], ys[1], zs[0]), (xs[1], ys[1], zs[0]), (xs[1], ys[0], zs[0]))
    quad((xs[0], ys[0], zs[1]), (xs[1], ys[0], zs[1]), (xs[1], ys[1], zs[1]), (xs[0], ys[1], zs[1]))
    quad((xs[0], ys[0], zs[0]), (xs[1], ys[0], zs[0]), (xs[1], ys[0], zs[1]), (xs[0], ys[0], zs[1]))
    quad((xs[1], ys[1], zs[0]), (xs[0], ys[1], zs[0]), (xs[0], ys[1], zs[1]), (xs[1], ys[1], zs[1]))
    quad((xs[0], ys[1], zs[0]), (xs[0], ys[0], zs[0]), (xs[0], ys[0], zs[1]), (xs[0], ys[1], zs[1]))
    quad((xs[1], ys[0], zs[0]), (xs[1], ys[1], zs[0]), (xs[1], ys[1], zs[1]), (xs[1], ys[0], zs[1]))
    return Mesh(vertices=tuple(vertices), faces=tuple(faces))


def heel_from_quantity(quantity: str) -> int:
    match = re.search(r"heel_(\d+)deg$", quantity)
    if not match:
        raise ValueError(f"cannot parse heel from reference quantity {quantity!r}")
    return int(match.group(1))


def relative_error(got: float, ref: float) -> float:
    """Relative error, with the predeclared absolute-error policy at ref=0."""
    return abs(got - ref) / abs(ref) if ref != 0.0 else abs(got - ref)


def exact_point(oracle, heel: float, p: dict, compartment: tuple[float, float, float, float, float]):
    return oracle.exact_damaged_arm(
        heel_deg=float(heel),
        displacement_volume=float(p["displacement_m3"]),
        length=float(p["L_m"]),
        beam=float(p["B_m"]),
        keel_z=-float(p["T_m"]),
        deck_z=float(p["freeboard_m"]),
        kg=float(p["KG_m"]),
        compartment=compartment,
    )


def make_figure(out: Path, rows: list[dict], p: dict, oracle) -> None:
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from matplotlib.patches import Rectangle
    except Exception as exc:  # figure is evidence, not the numerical gate
        print(f"figure skipped: {exc!r}", file=sys.stderr)
        return

    heels = [r["heel_deg"] for r in rows]
    got = [r["got_GZ_m"] for r in rows]
    ref = [r["ref_GZ_m"] for r in rows]
    residual = [max(r["abs_error_m"], 1e-18) for r in rows]
    base = [r["got_waterline_base_z_m"] for r in rows]
    kb = [r["got_KB_m"] for r in rows]

    fig, axs = plt.subplots(2, 2, figsize=(12, 8.2))
    ax = axs[0, 0]
    L, B, T, fb = p["L_m"], p["B_m"], p["T_m"], p["freeboard_m"]
    x0, x1, z0, z1, mu = p["compartment"]
    ax.add_patch(Rectangle((0, -T), L, T + fb, fill=False, lw=2, ec="black"))
    ax.add_patch(Rectangle((x0, z0), x1 - x0, z1 - z0, facecolor="tomato", alpha=0.55, edgecolor="darkred"))
    ax.axhline(0, color="navy", ls="--", lw=1.2, label="calm waterline z=0")
    ax.text((x0 + x1) / 2, (z0 + z1) / 2, f"flooded\nmu={mu}", ha="center", va="center", fontsize=9)
    ax.set_xlim(-0.3, L + 0.3)
    ax.set_ylim(-T - 0.15, fb + 0.15)
    ax.set_aspect("equal", adjustable="box")
    ax.set_xlabel("x (m)")
    ax.set_ylabel("z (m)")
    ax.set_title("A. Box and midships flooded compartment")
    ax.legend(loc="upper right", fontsize=8)
    ax.grid(alpha=0.25)

    ax = axs[0, 1]
    gm0 = 0.5 * T + B * B / (12.0 * T) - p["KG_m"]
    bm0 = B * B / (12.0 * T)
    wall = [oracle.wall_sided_arm(h, gm=gm0, bm=bm0) for h in heels]
    ax.plot(heels, ref, "-", lw=2, label="exact oracle")
    ax.plot(heels, got, "o", ms=4, label="TensorCAD")
    ax.plot(heels, wall, "--", lw=1.2, label="intact wall-sided (invalid past limit)")
    ax.axvline(p["wall_sided_limit_deg"], color="gray", ls=":", lw=1, label="wall-sided limit")
    ax.set_xlabel("heel (deg)")
    ax.set_ylabel("GZ (m)")
    ax.set_title("B. Damaged righting arm vs oracle")
    ax.grid(alpha=0.3)
    ax.legend(fontsize=8)

    ax = axs[1, 0]
    ax.semilogy(heels, residual, "o-", color="darkgreen")
    ax.axhline(p["_rel_tol"], color="red", ls=":", label=f"rel_tol={p['_rel_tol']:.0e}")
    ax.set_xlabel("heel (deg)")
    ax.set_ylabel("|got-ref| (m; zero ref uses abs)")
    ax.set_title("C. Oracle residual (round-off scale)")
    ax.grid(alpha=0.3, which="both")
    ax.legend(fontsize=8)

    ax = axs[1, 1]
    ax.plot(heels, base, "o-", label="waterline base z")
    ax.plot(heels, kb, "s-", label="KB above keel")
    ax.set_xlabel("heel (deg)")
    ax.set_ylabel("z / KB (m)")
    ax.set_title("D. Re-solved equilibrium state")
    ax.grid(alpha=0.3)
    ax.legend(fontsize=8)

    fig.suptitle("CAD-DAMAGE-BOX-GZ-ORACLE", fontsize=14)
    fig.tight_layout(rect=(0, 0, 1, 0.96))
    fig.savefig(out / "damage_gz_comparison.png", dpi=120)
    plt.close(fig)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=str(HERE / "runs" / "case_cad_damage_box_gz"))
    args = ap.parse_args()
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)

    case = json.loads((HERE / "case.json").read_text())
    p = dict(case["params"])
    rel_tol = float(case["tolerance"]["rel_tol"])
    p["_rel_tol"] = rel_tol
    oracle = load_oracle()
    compartment = tuple(float(v) for v in p["compartment"])
    mesh = box_mesh(p["L_m"], p["B_m"], p["T_m"], p["freeboard_m"])
    comp = Compartment(
        compartment[0], compartment[1], y0=-0.5 * p["B_m"], y1=0.5 * p["B_m"],
        z0=compartment[2], z1=compartment[3], permeability=compartment[4], name="midship",
    )

    # Reference check: the design values are rounded to 10 decimals; compare them
    # to a fresh full-precision oracle evaluation before using the oracle values.
    exact = {float(h): exact_point(oracle, h, p, compartment) for h in p["heels_deg"]}
    ref_check = []
    for item in case["ref"]:
        heel = float(heel_from_quantity(item["quantity"]))
        checked = exact[heel].righting_arm
        diff = abs(float(item["value"]) - checked)
        # Respect the decimal precision actually supplied in case.json.  The
        # 60-degree design value is rounded to 8 decimals; the others to 10.
        decimals = max(0, -Decimal(str(item["value"])).as_tuple().exponent)
        rounding_tol = 0.5 * 10.0 ** (-decimals)
        ref_check.append({
            "heel_deg": heel,
            "quantity": item["quantity"],
            "design_value_m": float(item["value"]),
            "checked_value_m": checked,
            "abs_diff_m": diff,
            "design_decimal_places": decimals,
            "rounding_tolerance_m": rounding_tol,
            "within_design_rounding": diff <= rounding_tol,
            "source": item["source"],
            "locator": item["locator"],
        })
    refs_ok = all(r["within_design_rounding"] for r in ref_check)

    t0 = time.perf_counter()
    curve = flooded_righting_arm_curve(
        mesh, comp, p["displacement_m3"], kg=p["KG_m"], heels_deg=p["heels_deg"], panels=12,
    )
    wall_s = time.perf_counter() - t0

    rows = []
    for point in curve.points:
        ref = exact[float(point.heel_deg)]
        err = abs(point.righting_arm - ref.righting_arm)
        rel = relative_error(point.righting_arm, ref.righting_arm)
        rows.append({
            "heel_deg": point.heel_deg,
            "ref_GZ_m": ref.righting_arm,
            "got_GZ_m": point.righting_arm,
            "abs_error_m": err,
            "rel_error": rel,
            "within_tol": rel <= rel_tol,
            "converged": point.converged,
            "iterations": point.iterations,
            "volume_m3": point.volume,
            "volume_rel_error": abs(point.volume - p["displacement_m3"]) / p["displacement_m3"],
            "lcb_m": point.lcb,
            "tcb_m": point.tcb,
            "got_KB_m": point.kb,
            "ref_KB_m": ref.kb,
            "got_waterline_base_z_m": point.waterline.base_z,
            "ref_waterline_base_z_m": ref.base_z,
            "lost_buoyancy_volume_m3": point.lost_buoyancy_volume,
        })

    max_abs = max(r["abs_error_m"] for r in rows)
    max_rel = max(r["rel_error"] for r in rows)
    unconverged = sum(not r["converged"] for r in rows)
    volume_ok = all(r["volume_rel_error"] <= 1e-9 for r in rows)
    passed = refs_ok and max_rel <= rel_tol and unconverged == 0 and volume_ok
    verdict = "PASS" if passed else "FAIL"

    # Sensitivity 1: panel-count ladder.  A box is exactly representable, so this
    # checks that the production route is not accidentally grid-sensitive.
    panel_ladder = []
    for panels in (4, 8, 12, 16, 24):
        c = flooded_righting_arm_curve(
            mesh, comp, p["displacement_m3"], kg=p["KG_m"], heels_deg=p["heels_deg"], panels=panels,
        )
        errs = [relative_error(pt.righting_arm, exact[float(pt.heel_deg)].righting_arm) for pt in c.points]
        panel_ladder.append({"panels": panels, "max_abs_rel_error": max(errs), "all_converged": all(pt.converged for pt in c.points)})

    # Sensitivity 2: dense 1-degree heel sweep, still against the same exact oracle.
    dense_heels = tuple(float(h) for h in range(0, 61, 1))
    dense = flooded_righting_arm_curve(
        mesh, comp, p["displacement_m3"], kg=p["KG_m"], heels_deg=dense_heels, panels=12,
    )
    dense_errs = [relative_error(pt.righting_arm, exact_point(oracle, pt.heel_deg, p, compartment).righting_arm) for pt in dense.points]
    dense_summary = {
        "heel_step_deg": 1.0,
        "point_count": len(dense.points),
        "max_abs_rel_error": max(dense_errs),
        "all_converged": all(pt.converged for pt in dense.points),
    }

    # Sensitivity 3: permeability changes the physics; the oracle must track each.
    permeability_sensitivity = []
    for mu in (0.0, 0.3, 0.6, 0.9):
        comp_mu = tuple(compartment[:4]) + (mu,)
        c = flooded_righting_arm_curve(
            mesh,
            Compartment(compartment[0], compartment[1], y0=-0.5 * p["B_m"], y1=0.5 * p["B_m"], z0=compartment[2], z1=compartment[3], permeability=mu),
            p["displacement_m3"], kg=p["KG_m"], heels_deg=p["heels_deg"], panels=12,
        )
        errs = [relative_error(pt.righting_arm, exact_point(oracle, pt.heel_deg, p, comp_mu).righting_arm) for pt in c.points]
        permeability_sensitivity.append({"permeability": mu, "max_abs_rel_error": max(errs), "all_converged": all(pt.converged for pt in c.points)})

    make_figure(out, rows, p, oracle)

    repro_cmd = "python benchmarks/CAD-DAMAGE-BOX-GZ-ORACLE/run.py --out runs/case_cad_damage_box_gz"
    artifact_paths = [
        "benchmarks/CAD-DAMAGE-BOX-GZ-ORACLE/case.json",
        "benchmarks/CAD-DAMAGE-BOX-GZ-ORACLE/spec.json",
        "benchmarks/CAD-DAMAGE-BOX-GZ-ORACLE/run.py",
        "benchmarks/CAD-DAMAGE-BOX-GZ-ORACLE/build_report.py",
        "benchmarks/CAD-DAMAGE-BOX-GZ-ORACLE/audit_independent.py",
        "benchmarks/CAD-DAMAGE-BOX-GZ-ORACLE/README.md",
        "benchmarks/CAD-DAMAGE-BOX-GZ-ORACLE/audit.json",
        "docs/m33313/report.md",
        "docs/m33313/damage_gz_comparison.png",
        "docs/m33313/report_receipt.json",
        "runs/case_cad_damage_box_gz/results.json",
        "runs/case_cad_damage_box_gz/result.json",
        "runs/case_cad_damage_box_gz/damage_gz_comparison.png",
        "benchmarks/CAD-DAMAGE-BOX-GZ-ORACLE/verdict.json",
    ]
    failure_reason = None
    fail_stage = None
    if not refs_ok:
        fail_stage = "reference_check"
        failure_reason = "one or more design reference values disagree with a fresh exact-oracle evaluation beyond the decimal rounding implied by case.json"
    elif unconverged:
        fail_stage = "equilibrium_solve"
        failure_reason = f"{unconverged} prescribed-heel equilibria did not converge"
    elif not volume_ok:
        fail_stage = "invariant_check"
        failure_reason = "at least one displaced volume misses 16 m^3 by more than 1e-9 relative"
    elif max_rel > rel_tol:
        fail_stage = "accuracy_gate"
        failure_reason = f"max abs rel error {max_rel:.3e} exceeds rel_tol {rel_tol:.3e}"

    notes = (
        f"Reference values checked against a fresh full-precision exact-oracle evaluation: "
        f"{'PASS' if refs_ok else 'FAIL'}. Zero-reference policy: absolute error at 0 deg. "
        f"Max |got-ref|={max_abs:.3e} m; max abs rel error={max_rel:.3e} vs rel_tol={rel_tol:.3e}. "
        f"Panel ladder max error={max(x['max_abs_rel_error'] for x in panel_ladder):.3e}; "
        f"1-deg sweep max error={dense_summary['max_abs_rel_error']:.3e}; "
        f"permeability sweep max error={max(x['max_abs_rel_error'] for x in permeability_sensitivity):.3e}. "
        "The wall-sided formula is shown only as a baseline and is not used past atan(2T/B)=38.65980825409009 deg."
    )
    verdict_doc = {
        "mission_id": 33313,
        "round": 1,
        "verdict": verdict,
        "headline": (
            f"{verdict} - damaged box GZ matches the exact oracle at all 13 heels; "
            f"max abs rel error {max_rel:.3e} <= {rel_tol:.3e}."
            if passed else f"{verdict} - {failure_reason}."
        ),
        "ref": {f"heel_{int(h)}deg_GZ_m": exact[float(h)].righting_arm for h in p["heels_deg"]},
        "got": {f"heel_{int(r['heel_deg'])}deg_GZ_m": r["got_GZ_m"] for r in rows},
        "rel_error": {f"heel_{int(r['heel_deg'])}deg": r["rel_error"] for r in rows},
        "max_abs_error_m": max_abs,
        "max_abs_rel_error": max_rel,
        "tolerance": case["tolerance"],
        "repro_cmd": repro_cmd,
        "artifacts": artifact_paths,
        "notes": notes,
        "fail_stage": fail_stage,
        "failure_reason": failure_reason,
        "reference_check": ref_check,
        "sensitivity": {
            "panel_count_ladder": panel_ladder,
            "dense_heel_sweep": dense_summary,
            "permeability_sweep": permeability_sensitivity,
        },
    }
    results_doc = {
        "mission_id": 33313,
        "round": 1,
        "benchmark": case["code"],
        "verdict": verdict,
        "params": case["params"],
        "reference_check": ref_check,
        "rows": rows,
        "summary": {
            "point_count": len(rows),
            "max_abs_error_m": max_abs,
            "max_abs_rel_error": max_rel,
            "rel_tol": rel_tol,
            "unconverged_points": unconverged,
            "volume_invariant_pass": volume_ok,
            "wall_time_s": wall_s,
        },
        "sensitivity": verdict_doc["sensitivity"],
        "environment": {
            "python": platform.python_version(),
            "platform": platform.platform(),
            "route": "tensorcad.damage.flooded_righting_arm_curve",
            "reference": "tests/damage_gz_oracle.py::exact_damaged_arm",
        },
        "repro_cmd": repro_cmd,
        "artifacts": artifact_paths,
        "notes": notes,
        "fail_stage": fail_stage,
        "failure_reason": failure_reason,
    }
    for name in ("results.json", "result.json"):
        (out / name).write_text(json.dumps(results_doc, indent=2) + "\n")
    (HERE / "verdict.json").write_text(json.dumps(verdict_doc, indent=2) + "\n")

    print(json.dumps({
        "verdict": verdict,
        "headline": verdict_doc["headline"],
        "max_abs_error_m": max_abs,
        "max_abs_rel_error": max_rel,
        "rel_tol": rel_tol,
        "wall_time_s": wall_s,
        "out": str(out),
    }, indent=2))
    return 0 if passed else 1


if __name__ == "__main__":
    raise SystemExit(main())
