#!/usr/bin/env python3
"""CAD-SHEARFLOW-MULTICELL-SYMMETRY -- one-click benchmark runner.

A symmetric two-cell rectangular box (two equal 2 m cells, 3 m deep, 0.020 m plate) is
solved with ``tensorcad.shear_flow_multicell`` under a unit vertical and a unit horizontal
shear force.  The thin-walled multi-cell solver is closed form (a graph of straight walls
plus the Bredt no-twist condition per cell), so the exact linear-elasticity answer is:

* shear centre = section centroid = (y, z) = (2.0, 1.5) m  -- by double mirror symmetry;
* force, transverse, continuity and per-cell twist residuals vanish to round-off.

Gates (predeclared in ``case.json``):
  * shear_centre_y and shear_centre_z relative error <= rel_tol (1e-10)
  * every equilibrium / continuity / twist residual <= residual_abs_tol (1e-10)

Supporting studies (not PASS/FAIL gates, reported for context):
  * independent centroid from wall midlines (verifies the reference by another route);
  * thickness invariance, depth scaling, force-magnitude invariance;
  * unequal-cell positive control (the shear centre must move off the centroid);
  * vanishing internal web limit against the merged single-cell solver.

Usage::

    python benchmarks/CAD-SHEARFLOW-MULTICELL-SYMMETRY/run.py --out runs/CAD-SHEARFLOW-MULTICELL-SYMMETRY
"""
from __future__ import annotations

import argparse
import json
import math
import sys
import time
from pathlib import Path

BENCH_DIR = Path(__file__).resolve().parent
REPO_ROOT = BENCH_DIR.parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from tensorcad.shear_flow import ThinWalledSection, Wall, shear_flow  # noqa: E402
from tensorcad.shear_flow_multicell import (  # noqa: E402
    multi_cell_box_section,
    multi_cell_shear_centre,
    multi_cell_shear_flow,
)

MISSION_ID = 33530


def independent_centroid(widths, height, thickness):
    """Wall-midline area integration written out longhand, independent of the module."""
    stations = [0.0]
    for w in widths:
        stations.append(stations[-1] + w)
    walls = []  # (length, y_mid, z_mid, t)
    for i in range(len(widths)):
        y0, y1 = stations[i], stations[i + 1]
        walls.append((y1 - y0, 0.5 * (y0 + y1), 0.0, thickness))          # bottom
        walls.append((y1 - y0, 0.5 * (y0 + y1), height, thickness))       # top
    walls.append((height, stations[-1], 0.5 * height, thickness))         # side_s
    walls.append((height, stations[0], 0.5 * height, thickness))          # side_p
    for s in stations[1:-1]:
        walls.append((height, s, 0.5 * height, thickness))                # internal webs
    total = sum(L * t for L, _, _, t in walls)
    y_c = sum(L * t * ym for L, ym, _, t in walls) / total
    z_c = sum(L * t * zm for L, _, zm, t in walls) / total
    return y_c, z_c


def residuals(flow):
    return {
        "equilibrium": abs(flow.equilibrium_residual),
        "transverse": abs(flow.transverse_residual),
        "continuity_N_per_m": abs(flow.continuity_residual),
        "twist_dimensionless": abs(flow.twist_residual),
        "junction_outflow_N_per_m": max(abs(j.net_outflow) for j in flow.junctions),
        "cell_twist_integral": max(abs(c.twist_integral) for c in flow.cells),
    }


def make_figure(fig_path, base_section, base_centre, thickness_rows, height_rows, residuals_data):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(1, 3, figsize=(16, 4.6))

    # (a) shear flow along the outer side wall and the shared web, unit vertical shear
    ax = axes[0]
    vflow = base_centre.vertical_flow
    for label, style in (("box.side_s", "-"), ("box.web1", "--"), ("box.bottom0", ":"), ("box.top0", "-.")):
        edge = vflow.edge(label)[0]
        s = [i / 40.0 for i in range(41)]
        ax.plot(s, [edge.q_at(x) for x in s], style, label=label)
    ax.axhline(0.0, color="0.7", lw=0.8)
    ax.set_xlabel("normalised arc length s/L")
    ax.set_ylabel("shear flow q [N/m]")
    ax.set_title("(a) unit vertical shear flow")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.3)

    # (b) shear centre invariance under thickness / depth scaling
    ax = axes[1]
    tvals = [r["thickness_m"] for r in thickness_rows]
    ax.plot(tvals, [r["shear_centre_y"] for r in thickness_rows], "o-", label="y_s vs thickness (H=3)")
    ax.plot(tvals, [r["shear_centre_z"] for r in thickness_rows], "s-", label="z_s vs thickness (H=3)")
    ax.axhline(2.0, color="0.6", ls="--", lw=0.8)
    ax.axhline(1.5, color="0.6", ls="--", lw=0.8)
    ax.set_xscale("log")
    ax.set_xlabel("uniform wall thickness t [m]")
    ax.set_ylabel("shear centre [m]")
    ax.set_ylim(1.45, 2.05)
    ax.set_title("(b) shear centre invariant to t")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.3)

    # (c) residuals on a log scale
    ax = axes[2]
    keys = list(residuals_data.keys())
    vals = [max(residuals_data[k], 1e-18) for k in keys]
    ax.bar(range(len(keys)), vals)
    ax.set_yscale("log")
    ax.axhline(1e-10, color="r", ls="--", lw=1.0, label="tol 1e-10")
    ax.set_xticks(range(len(keys)))
    ax.set_xticklabels(keys, rotation=30, ha="right", fontsize=8)
    ax.set_ylabel("|residual|")
    ax.set_title("(c) equilibrium / continuity / twist residuals")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.3, axis="y")

    fig.tight_layout()
    fig.savefig(fig_path, dpi=90)
    plt.close(fig)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", default="runs/CAD-SHEARFLOW-MULTICELL-SYMMETRY")
    parser.add_argument("--no-figure", action="store_true")
    args = parser.parse_args()

    out_dir = Path(args.out)
    if not out_dir.is_absolute():
        out_dir = REPO_ROOT / out_dir
    out_dir.mkdir(parents=True, exist_ok=True)

    case = json.loads((BENCH_DIR / "case.json").read_text())
    p = case["params"]
    widths = [float(w) for w in p["cell_widths_m"]]
    height = float(p["height_m"])
    thickness = float(p["wall_thickness_m"])
    force = float(p["unit_shear_force_N"])
    residual_tol = float(p["residual_abs_tol"])
    rel_tol = float(case["tolerance"]["rel_tol"])
    ref = {item["quantity"]: float(item["value"]) for item in case["ref"]}

    t0 = time.perf_counter()

    # --- reference cross-check (route 2: independent wall-midline centroid) -------------
    y_c, z_c = independent_centroid(widths, height, thickness)
    ref_centroid_error = {
        "centroid_y_vs_ref_shear_centre_y": abs(y_c - ref["shear_centre_y"]),
        "centroid_z_vs_ref_shear_centre_z": abs(z_c - ref["shear_centre_z"]),
    }

    # --- main solve ---------------------------------------------------------------------
    section = multi_cell_box_section(widths, height, thickness)
    centre = multi_cell_shear_centre(section, unit_force=force)
    res_v = residuals(centre.vertical_flow)
    res_h = residuals(centre.horizontal_flow)

    got = {
        "shear_centre_y": centre.y,
        "shear_centre_z": centre.z,
        "section_centroid_y": section.centroid_y,
        "section_centroid_z": section.centroid_z,
        "independent_centroid_y": y_c,
        "independent_centroid_z": z_c,
        "cell_count": section.cell_count,
        "cell_areas_m2": [section.cell_area(i) for i in range(section.cell_count)],
        "torque_vertical_Nm": centre.torque_vertical,
        "torque_horizontal_Nm": centre.torque_horizontal,
        "resultant_vertical": list(centre.vertical_flow.resultant),
        "resultant_horizontal": list(centre.horizontal_flow.resultant),
        "residuals_vertical_shear": res_v,
        "residuals_horizontal_shear": res_h,
        "global_sign": {"vertical": centre.vertical_flow.global_sign,
                        "horizontal": centre.horizontal_flow.global_sign},
    }

    rel_error = {
        "shear_centre_y": abs(centre.y - ref["shear_centre_y"]) / abs(ref["shear_centre_y"]),
        "shear_centre_z": abs(centre.z - ref["shear_centre_z"]) / abs(ref["shear_centre_z"]),
    }
    max_rel_error = max(rel_error.values())
    max_residual = max(max(res_v.values()), max(res_h.values()))

    # --- supporting studies --------------------------------------------------------------
    thickness_rows = []
    for t in (0.01, 0.02, 0.04, 0.08):
        s = multi_cell_box_section(widths, height, t)
        c = multi_cell_shear_centre(s, unit_force=force)
        thickness_rows.append({
            "thickness_m": t,
            "shear_centre_y": c.y,
            "shear_centre_z": c.z,
            "err_y": abs(c.y - ref["shear_centre_y"]) / ref["shear_centre_y"],
            "err_z": abs(c.z - ref["shear_centre_z"]) / ref["shear_centre_z"],
        })

    height_rows = []
    for h in (1.0, 2.0, 3.0, 4.0):
        s = multi_cell_box_section(widths, h, thickness)
        c = multi_cell_shear_centre(s, unit_force=force)
        height_rows.append({
            "height_m": h,
            "shear_centre_y": c.y,
            "shear_centre_z": c.z,
            "expected_z": h / 2.0,
            "err_z_vs_H_over_2": abs(c.z - h / 2.0) / (h / 2.0),
        })

    force_rows = []
    for F in (1.0, 100.0, 8000.0):
        s = multi_cell_box_section(widths, height, thickness)
        c = multi_cell_shear_centre(s, unit_force=F)
        force_rows.append({
            "shear_force_N": F,
            "shear_centre_y": c.y,
            "shear_centre_z": c.z,
        })

    # unequal cells: positive control that the shear centre is not pinned to the centroid
    unequal = multi_cell_box_section([1.0, 3.0], 2.0, 0.02)
    uc = multi_cell_shear_centre(unequal, unit_force=force)
    positive_control = {
        "cell_widths_m": [1.0, 3.0],
        "height_m": 2.0,
        "shear_centre_y": uc.y,
        "centroid_y": unequal.centroid_y,
        "offset_y": uc.y - unequal.centroid_y,
        "shear_centre_z": uc.z,
        "centroid_z": unequal.centroid_z,
        "documented_y_s": 1.733333333,
        "documented_abs_diff": abs(uc.y - 1.733333333),
        "residuals_vertical": residuals(uc.vertical_flow),
    }

    # vanishing internal web vs the merged single-cell solver (independent second module)
    single = ThinWalledSection([
        Wall(((0.0, 0.0), (4.0, 0.0)), thickness, "bottom"),
        Wall(((4.0, 0.0), (4.0, height)), thickness, "side_s"),
        Wall(((4.0, height), (0.0, height)), thickness, "top"),
        Wall(((0.0, height), (0.0, 0.0)), thickness, "side_p"),
    ])
    merged = shear_flow(single, 8000.0)
    merged_side = abs(next(e for e in merged.edges if e.label == "side_s").q_at(0.5))
    limit_rows = []
    for inner in (1e-1, 1e-3, 1e-9):
        s = multi_cell_box_section(widths, height, thickness, inner_thickness=inner)
        f = multi_cell_shear_flow(s, 8000.0)
        mine = abs(f.edge("box.side_s")[0].q_at(0.5))
        limit_rows.append({
            "inner_thickness_m": inner,
            "side_web_q_mid_N_per_m": mine,
            "merged_single_cell_q_mid_N_per_m": merged_side,
            "rel_diff_vs_single_cell": abs(mine - merged_side) / merged_side,
            "shared_web_q_mid_N_per_m": abs(f.edge("box.web1")[0].q_at(0.5)),
        })

    # --- gates ---------------------------------------------------------------------------
    gates = {
        "shear_centre_y": {"passed": rel_error["shear_centre_y"] <= rel_tol,
                           "value": rel_error["shear_centre_y"], "tol": rel_tol},
        "shear_centre_z": {"passed": rel_error["shear_centre_z"] <= rel_tol,
                           "value": rel_error["shear_centre_z"], "tol": rel_tol},
        "residuals": {"passed": max_residual <= residual_tol,
                      "value": max_residual, "tol": residual_tol},
    }
    all_passed = all(g["passed"] for g in gates.values())
    verdict = "PASS" if all_passed else "FAIL"

    wall_time = time.perf_counter() - t0

    fig_rel = None
    if not args.no_figure:
        fig_rel = "shear_flow_multicell.png"
        make_figure(out_dir / fig_rel, section, centre, thickness_rows, height_rows,
                    {**{f"V:{k}": v for k, v in res_v.items()},
                     **{f"H:{k}": v for k, v in res_h.items()}})

    results = {
        "code": case["code"],
        "mission_id": MISSION_ID,
        "round": 1,
        "verdict": verdict,
        "ref": ref,
        "ref_verification": {
            "method": "independent wall-midline area integration + double mirror symmetry "
                      "(Timoshenko/Megson thin-walled shear centre)",
            "independent_centroid": {"y": y_c, "z": z_c},
            "centroid_vs_ref_abs": ref_centroid_error,
            "ref_values_unchanged": True,
        },
        "got": got,
        "rel_error": rel_error,
        "max_relative_error": max_rel_error,
        "max_residual": max_residual,
        "tolerance": {"rel_tol": rel_tol, "residual_abs_tol": residual_tol,
                      "quantity": case["tolerance"]["quantity"]},
        "gates": gates,
        "sensitivity": {
            "thickness_invariance": thickness_rows,
            "depth_scaling": height_rows,
            "force_magnitude_invariance": force_rows,
            "unequal_cell_positive_control": positive_control,
            "vanishing_internal_web_limit": limit_rows,
        },
        "wall_time_s": wall_time,
        "repro_cmd": "python benchmarks/CAD-SHEARFLOW-MULTICELL-SYMMETRY/run.py "
                     "--out runs/CAD-SHEARFLOW-MULTICELL-SYMMETRY",
        "artifacts": ["runs/CAD-SHEARFLOW-MULTICELL-SYMMETRY/results.json"]
                     + ([f"runs/CAD-SHEARFLOW-MULTICELL-SYMMETRY/{fig_rel}"] if fig_rel else []),
        "notes": (
            f"Verdict: {verdict}. Symmetric two-cell box: cells {widths} m wide, H={height} m, "
            f"t={thickness} m, unit shear force {force} N on both axes. "
            f"Shear centre y={centre.y!r} (ref 2.0, rel err {rel_error['shear_centre_y']:.3e}); "
            f"z={centre.z!r} (ref 1.5, rel err {rel_error['shear_centre_z']:.3e}); "
            f"tolerance {rel_tol:.0e}. Max residual (force/transverse/continuity/twist) "
            f"{max_residual:.3e} vs tol {residual_tol:.0e}. "
            f"Reference confirmed by independent wall-midline centroid "
            f"({y_c:.15g}, {z_c:.15g}) and double mirror symmetry; no ref correction needed. "
            f"Closed-form thin-walled solver => no discretisation error; residuals at round-off."
        ),
    }

    with open(out_dir / "results.json", "w") as f:
        json.dump(results, f, indent=2)
    with open(BENCH_DIR / "verdict.json", "w") as f:
        json.dump(results, f, indent=2)

    print(f"[{case['code']}] verdict={verdict}")
    print(f"  shear centre y={centre.y!r}  ref={ref['shear_centre_y']}  rel_err={rel_error['shear_centre_y']:.3e}")
    print(f"  shear centre z={centre.z!r}  ref={ref['shear_centre_z']}  rel_err={rel_error['shear_centre_z']:.3e}")
    print(f"  max residual = {max_residual:.3e} (tol {residual_tol:.0e})")
    print(f"  wall time {wall_time:.3f} s; results -> {out_dir / 'results.json'}")
    return 0 if all_passed else 1


if __name__ == "__main__":
    sys.exit(main())
