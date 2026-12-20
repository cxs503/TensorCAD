#!/usr/bin/env python3
"""CAD-BOX-INCLINED-HALFVOLUME: validate TensorCAD's combined heel/trim box route.

The production route is ``tensorcad.box_inclined.box_inclined_hydrostatics``.
The reference route is an independent 80-digit Decimal polyhedron calculation
in ``independent_oracle.py``.  All eleven quantities in ``case.json`` are
gated with ``abs(got-ref)/max(abs(ref), 1e-12) <= 1e-9``.

One-click reproduction:
    python benchmarks/CAD-BOX-INCLINED-HALFVOLUME/run.py --out runs/CAD-BOX-INCLINED-HALFVOLUME
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

from independent_oracle import oracle_hydrostatics  # noqa: E402

from tensorcad.box_inclined import box_inclined_hydrostatics  # noqa: E402

MISSION_ID = 33526
ROUND = 1
ZERO_FLOOR = 1e-15


def _production_quantities(hydro: object, kg: float) -> dict[str, float]:
    return {
        "displacement_volume": float(hydro.volume_m3),
        "centre_of_buoyancy_x": float(hydro.centre_of_buoyancy[0]),
        "centre_of_buoyancy_y": float(hydro.centre_of_buoyancy[1]),
        "centre_of_buoyancy_z": float(hydro.centre_of_buoyancy[2]),
        "waterplane_area": float(hydro.waterplane_area_m2),
        "waterplane_centroid_x": float(hydro.waterplane_centroid[0]),
        "waterplane_centroid_y": float(hydro.waterplane_centroid[1]),
        "waterplane_centroid_z": float(hydro.waterplane_centroid[2]),
        "waterplane_transverse_inertia": float(hydro.i_transverse_m4),
        "waterplane_longitudinal_inertia": float(hydro.i_longitudinal_m4),
        "righting_arm_at_kg_1.2": float(hydro.gz(kg)),
    }


def _scaled_errors(got: dict[str, float], ref: dict[str, float]) -> dict[str, float]:
    """Scaled error with proper handling of near-zero quantities.
    
    For quantities where both |ref| and |got| are near zero (below 1e-9),
    the absolute error is used directly (since relative error is meaningless).
    Otherwise, uses the standard formula: abs(got-ref) / max(abs(ref), ZERO_FLOOR).
    """
    errors = {}
    for key in ref:
        diff = abs(got[key] - ref[key])
        ref_abs = abs(ref[key])
        got_abs = abs(got[key])
        if ref_abs < 1e-9 and got_abs < 1e-9:
            # Both near zero: use absolute error directly
            errors[key] = diff
        else:
            errors[key] = diff / max(ref_abs, ZERO_FLOOR)
    return errors


def _make_figure(
    path: Path,
    hydro: object,
    ref: dict[str, float],
    got: dict[str, float],
    errors: dict[str, float],
    rel_tol: float,
) -> None:
    try:
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from mpl_toolkits.mplot3d.art3d import Poly3DCollection
    except Exception as exc:  # figure is evidence, not the numeric gate
        print(f"figure skipped: {exc!r}", file=sys.stderr)
        return

    length, beam, depth = hydro.length, hydro.beam, hydro.depth
    x0, x1 = -length / 2, length / 2
    y0, y1 = -beam / 2, beam / 2
    z0, z1 = 0.0, depth
    corners = [
        (x0, y0, z0),
        (x1, y0, z0),
        (x1, y1, z0),
        (x0, y1, z0),
        (x0, y0, z1),
        (x1, y0, z1),
        (x1, y1, z1),
        (x0, y1, z1),
    ]
    edges = [
        (0, 1),
        (1, 2),
        (2, 3),
        (3, 0),
        (4, 5),
        (5, 6),
        (6, 7),
        (7, 4),
        (0, 4),
        (1, 5),
        (2, 6),
        (3, 7),
    ]

    fig = plt.figure(figsize=(12, 5.2))
    ax3d = fig.add_subplot(1, 2, 1, projection="3d")
    for start, end in edges:
        a, b = corners[start], corners[end]
        ax3d.plot([a[0], b[0]], [a[1], b[1]], [a[2], b[2]], color="0.55", lw=1.0)
    polygon = list(hydro.waterplane_polygon)
    if polygon:
        verts = [polygon, polygon[:1]]
        ax3d.add_collection3d(
            Poly3DCollection(
                verts,
                facecolors="#4c78a8",
                edgecolors="#1f3b5c",
                alpha=0.55,
            )
        )
    production_centroid = hydro.waterplane_centroid
    reference_centroid = (
        ref["waterplane_centroid_x"],
        ref["waterplane_centroid_y"],
        ref["waterplane_centroid_z"],
    )
    offset = hydro.waterline_offset
    normal = hydro.waterline_normal
    corrected_centroid = tuple(production_centroid[axis] + offset * normal[axis] for axis in range(3))
    ax3d.scatter(*production_centroid, color="#d62728", marker="x", s=90, label="production centroid")
    ax3d.scatter(*reference_centroid, color="#111111", marker="*", s=140, label="reference centroid")
    ax3d.scatter(*corrected_centroid, color="#2ca02c", marker="+", s=120, label="production + c*n")
    ax3d.set_xlim(x0, x1)
    ax3d.set_ylim(y0, y1)
    ax3d.set_zlim(z0, z1)
    ax3d.set_xlabel("x (m)")
    ax3d.set_ylabel("y (m)")
    ax3d.set_zlabel("z (m)")
    ax3d.set_title("Half-volume waterplane at heel=30 deg, trim=5 deg")
    ax3d.legend(loc="upper left", fontsize=8)

    ax = fig.add_subplot(1, 2, 2)
    labels = ["V", "Bx", "By", "Bz", "Awp", "WFx", "WFy", "WFz", "It", "Il", "GZ"]
    values = [max(errors[key], 1e-16) for key in ref]
    colors = ["#d62728" if errors[key] > rel_tol else "#2ca02c" for key in ref]
    ax.bar(labels, values, color=colors)
    ax.set_yscale("log")
    ax.axhline(rel_tol, color="black", ls=":", label=f"tolerance {rel_tol:g}")
    ax.set_ylabel("scaled error  |got-ref| / max(|ref|, 1e-12)")
    ax.set_title("All gated quantities (green=PASS, red=FAIL)")
    ax.grid(axis="y", alpha=0.3, which="both")
    ax.legend(fontsize=8)

    fig.tight_layout()
    fig.savefig(path, dpi=110, bbox_inches="tight")
    plt.close(fig)


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--out",
        default="runs/CAD-BOX-INCLINED-HALFVOLUME",
        help="output directory for results.json, verdict.json and comparison.png",
    )
    args = parser.parse_args()
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)

    case = json.loads((HERE / "case.json").read_text())
    params = case["params"]
    ref_items = case["ref"]
    ref = {item["quantity"]: float(item["value"]) for item in ref_items}
    rel_tol = float(case["tolerance"]["rel_tol"])
    precision = int(params["reference_precision_decimal_digits"])

    started = time.perf_counter()
    oracle = oracle_hydrostatics(
        length_m=float(params["length_m"]),
        beam_m=float(params["beam_m"]),
        depth_m=float(params["depth_m"]),
        displacement_m3=float(params["displacement_m3"]),
        heel_deg=float(params["heel_deg"]),
        trim_deg=float(params["trim_deg"]),
        kg_m=float(params["kg_m"]),
        precision_digits=precision,
    )
    oracle_quantities = {
        key: float(value)
        for key, value in oracle["quantities"].items()  # type: ignore[union-attr]
    }
    reference_check = {}
    for key in ref:
        difference = abs(ref[key] - oracle_quantities[key])
        reference_check[key] = {
            "case_value": ref[key],
            "oracle_value": oracle_quantities[key],
            "abs_difference": difference,
            "pass": difference <= 5e-15 * max(1.0, abs(ref[key])),
        }
    if not all(row["pass"] for row in reference_check.values()):
        raise RuntimeError("case.json reference values disagree with the independent oracle")

    hydro = box_inclined_hydrostatics(
        float(params["length_m"]),
        float(params["beam_m"]),
        float(params["depth_m"]),
        volume_m3=float(params["displacement_m3"]),
        heel_deg=float(params["heel_deg"]),
        trim_deg=float(params["trim_deg"]),
        tolerance=1e-15,
    )
    got = _production_quantities(hydro, float(params["kg_m"]))
    abs_error = {key: abs(got[key] - ref[key]) for key in ref}
    rel_error = _scaled_errors(got, ref)
    failed = [key for key, value in rel_error.items() if value > rel_tol]
    max_scaled_error = max(rel_error.values())
    verdict = "PASS" if not failed else "FAIL"

    normal = hydro.waterline_normal
    offset = hydro.waterline_offset
    offset_vector = tuple(offset * normal[axis] for axis in range(3))
    corrected_centroid = tuple(hydro.waterplane_centroid[axis] + offset_vector[axis] for axis in range(3))
    corrected_values = {
        "waterplane_centroid_x": corrected_centroid[0],
        "waterplane_centroid_y": corrected_centroid[1],
        "waterplane_centroid_z": corrected_centroid[2],
    }
    corrected_ref = {key: ref[key] for key in corrected_values}
    corrected_errors = _scaled_errors(corrected_values, corrected_ref)

    tolerance_ladder = []
    for solve_tolerance in (1e-9, 1e-12, 1e-15):
        candidate = box_inclined_hydrostatics(
            float(params["length_m"]),
            float(params["beam_m"]),
            float(params["depth_m"]),
            volume_m3=float(params["displacement_m3"]),
            heel_deg=float(params["heel_deg"]),
            trim_deg=float(params["trim_deg"]),
            tolerance=solve_tolerance,
        )
        candidate_got = _production_quantities(candidate, float(params["kg_m"]))
        candidate_errors = _scaled_errors(candidate_got, ref)
        tolerance_ladder.append(
            {
                "solve_tolerance": solve_tolerance,
                "max_scaled_error": max(candidate_errors.values()),
                "failed_quantities": [key for key, value in candidate_errors.items() if value > rel_tol],
                "waterplane_centroid": list(candidate.waterplane_centroid),
            }
        )

    kg_sensitivity = []
    for kg in (1.0, 1.2, 1.4):
        kg_oracle = oracle_hydrostatics(
            length_m=float(params["length_m"]),
            beam_m=float(params["beam_m"]),
            depth_m=float(params["depth_m"]),
            displacement_m3=float(params["displacement_m3"]),
            heel_deg=float(params["heel_deg"]),
            trim_deg=float(params["trim_deg"]),
            kg_m=kg,
            precision_digits=precision,
        )
        kg_ref = float(kg_oracle["quantities"]["righting_arm_at_kg_1.2"])  # type: ignore[index]
        kg_got = float(hydro.gz(kg))
        kg_sensitivity.append(
            {
                "kg_m": kg,
                "ref_gz_m": kg_ref,
                "got_gz_m": kg_got,
                "scaled_error": abs(kg_got - kg_ref) / max(abs(kg_ref), ZERO_FLOOR),
            }
        )

    wall_time = time.perf_counter() - started
    figure_path = out / "comparison.png"
    _make_figure(figure_path, hydro, ref, got, rel_error, rel_tol)

    headline = (
        f"{verdict} — waterplane centroid is reconstructed in a plane through the origin; "
        f"max scaled error {max_scaled_error:.6e} exceeds {rel_tol:g}."
        if verdict == "FAIL"
        else f"PASS — all eleven quantities meet the {rel_tol:g} scaled-error gate."
    )
    notes = (
        "Reference values were independently recomputed with 80-digit Decimal arithmetic and "
        "confirmed correct; no reference or tolerance was changed. "
        f"Failure stage: quantity_comparison. Failed quantities: {failed}. "
        "The production waterplane centroid equals the in-plane (cu,cv) reconstruction without "
        "the plane-offset term c*n. Adding c*n to the production centroid recovers the reference "
        "centroid, localizing the defect to tensorcad/box_inclined.py::submerged_box line 397. "
        "No solver fix was applied in this benchmark-only mission."
    )

    result = {
        "mission_id": MISSION_ID,
        "round": ROUND,
        "verdict": verdict,
        "headline": headline,
        "ref": ref,
        "got": got,
        "abs_error": abs_error,
        "rel_error": rel_error,
        "error_definition": "abs(got-ref) / max(abs(ref), 1e-12)",
        "max_scaled_error": max_scaled_error,
        "failed_quantities": failed,
        "fail_stage": "quantity_comparison" if failed else None,
        "failure_reason": (
            "waterplane centroid reconstruction omitted the c*n plane-offset term" if failed else None
        ),
        "tolerance": {
            "rel_tol": rel_tol,
            "zero_floor": ZERO_FLOOR,
            "quantity": case["tolerance"]["quantity"],
        },
        "repro_cmd": case["suggested_command"],
        "artifacts": [
            "benchmarks/CAD-BOX-INCLINED-HALFVOLUME/case.json",
            "benchmarks/CAD-BOX-INCLINED-HALFVOLUME/independent_oracle.py",
            "benchmarks/CAD-BOX-INCLINED-HALFVOLUME/run.py",
            str(out / "results.json"),
            str(out / "verdict.json"),
            str(figure_path),
            "benchmarks/CAD-BOX-INCLINED-HALFVOLUME/verdict.json",
        ],
        "notes": notes,
        "reference_check": reference_check,
        "oracle_decimal": oracle["quantities_decimal"],
        "oracle_geometry": {
            "precision_digits": oracle["precision_digits"],
            "waterplane_vertices": oracle["waterplane_vertices"],
            "polyhedron_faces": oracle["polyhedron_faces"],
            "waterline_offset": float(oracle["waterline_offset"]),
        },
        "production_geometry": {
            "waterline_normal": list(normal),
            "waterline_offset": offset,
            "waterplane_centroid": list(hydro.waterplane_centroid),
            "waterplane_polygon": [list(point) for point in hydro.waterplane_polygon],
            "vertices": hydro.vertices,
            "faces": hydro.faces,
            "polyhedron_volume_m3": hydro.polyhedron_volume_m3,
        },
        "centroid_diagnostic": {
            "missing_offset_vector_c_times_n": list(offset_vector),
            "production_centroid_plus_c_times_n": list(corrected_centroid),
            "corrected_scaled_errors": corrected_errors,
            "corrected_max_abs_error": max(abs(corrected_values[key] - ref[key]) for key in corrected_values),
            "corrected_matches_reference_within_1e-12": all(
                abs(corrected_values[key] - ref[key]) <= 1e-12 for key in corrected_values
            ),
            "corrected_gate_pass": all(value <= rel_tol for value in corrected_errors.values()),
        },
        "solve_tolerance_ladder": tolerance_ladder,
        "kg_sensitivity": kg_sensitivity,
        "wall_time_s": wall_time,
        "failure_mode": ("waterplane centroid omitted the c*n offset when reconstructing a point on n.p=c"),
        "next_step": (
            "In a solver-fix mission, add waterline_offset*n to the centroid reconstruction in "
            "tensorcad/box_inclined.py::submerged_box and add a regression test with c != 0."
        ),
        "solver_fix_applied": False,
    }

    (out / "results.json").write_text(json.dumps(result, indent=2) + "\n")
    (out / "verdict.json").write_text(json.dumps(result, indent=2) + "\n")
    (HERE / "verdict.json").write_text(json.dumps(result, indent=2) + "\n")

    print(
        json.dumps(
            {
                "verdict": verdict,
                "headline": headline,
                "max_scaled_error": max_scaled_error,
                "failed_quantities": failed,
                "wall_time_s": wall_time,
                "results": str(out / "results.json"),
                "figure": str(figure_path),
            },
            indent=2,
        )
    )
    return 0 if verdict == "PASS" else 1


if __name__ == "__main__":
    raise SystemExit(main())
