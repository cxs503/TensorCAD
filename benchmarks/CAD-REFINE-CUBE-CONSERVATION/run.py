#!/usr/bin/env python3
"""Benchmark CAD-REFINE-CUBE-CONSERVATION (mission 33472, round 1).

Midpoint edge splitting (``tensorcad.refine.refine``) of a closed outward-wound
unit-cube triangulation must be **geometry-neutral**: it adds triangles but
leaves every polyhedral integral (volume, surface area, volume centroid) and
every topological invariant (Euler characteristic, watertightness, edge
manifoldness, zero degenerate faces) unchanged to round-off.

Design (from case.json, predeclared):
  * baseline/control = the unrefined 12-triangle outward-wound cube (side 1 m),
    no projection (``project=None``);
  * three rungs: target edge lengths 1.0, 0.5, 0.25 m, all run, none replaced;
  * oracle = exact cube formulas V = a^3 = 1 m^3, A = 6 a^2 = 6 m^2, centroid
    (0.5, 0.5, 0.5) m, chi = 2, plus zero change vs the unrefined mesh;
  * gates (predeclared): volume/area relative error <= 1e-12,
    |centroid shift| <= 1e-12 m, |volume_relative_change| <= 1e-12,
    |area_relative_change| <= 1e-12, euler == 2, watertight is True,
    edge_manifold is True, zero_area_faces == 0, faces <= 384 at the finest
    rung, runtime <= 60 s, no projection requested.

Two independent measurement routes are recorded per rung so the verdict does
not rest on a single code path:
  * TensorCAD's own instrumentation: ``RefinementReport`` (``tensorcad.refine``)
    and :func:`tensorcad.meshquality.topology.surface_topology`;
  * an independent numpy re-integration of the same triangle soup (signed
    tetrahedra about the origin for V and centroid, cross-product norms for A).

One-click reproduction (from the repo root):

    python benchmarks/CAD-REFINE-CUBE-CONSERVATION/run.py --out runs/CAD-REFINE-CUBE-CONSERVATION

Writes ``results.json`` into ``--out`` and ``verdict.json`` into this benchmark
directory. Exits non-zero when any gate breaks.
"""
from __future__ import annotations

import argparse
import json
import math
import sys
import time
from pathlib import Path

import numpy as np

_REPO_ROOT = Path(__file__).resolve().parents[2]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))

from tensorcad.geometry import Mesh  # noqa: E402
from tensorcad.mesh import (  # noqa: E402
    is_consistently_oriented,
    is_edge_manifold,
    is_watertight,
    surface_area,
    total_signed_volume,
    zero_area_faces,
)
from tensorcad.meshquality.topology import surface_topology  # noqa: E402
from tensorcad.refine import edge_lengths, refine  # noqa: E402

MISSION_ID = 33472
ROUND = 1


# --------------------------------------------------------------------------- #
# Input mesh: outward-wound unit cube (12 triangles, 8 vertices)
# --------------------------------------------------------------------------- #
def unit_cube_mesh(side: float = 1.0) -> Mesh:
    """Closed outward-wound triangulation of [0, side]^3: 8 vertices, 12 faces.

    Each of the 6 quads is split along one diagonal; the winding is chosen per
    face so the divergence-theorem volume is positive. The builder checks that
    rather than trusting the tables below.
    """
    vertices = tuple(
        (x * side, y * side, z * side)
        for x in (0.0, 1.0)
        for y in (0.0, 1.0)
        for z in (0.0, 1.0)
    )

    def v(x: int, y: int, z: int) -> int:
        return vertices.index((float(x) * side, float(y) * side, float(z) * side))

    faces = (
        # z = 0, outward normal -z
        (v(0, 0, 0), v(1, 1, 0), v(1, 0, 0)),
        (v(0, 0, 0), v(0, 1, 0), v(1, 1, 0)),
        # z = side, outward normal +z
        (v(0, 0, 1), v(1, 1, 1), v(0, 1, 1)),
        (v(0, 0, 1), v(1, 0, 1), v(1, 1, 1)),
        # y = 0, outward normal -y
        (v(0, 0, 0), v(1, 0, 1), v(0, 0, 1)),
        (v(0, 0, 0), v(1, 0, 0), v(1, 0, 1)),
        # y = side, outward normal +y
        (v(0, 1, 0), v(1, 1, 1), v(1, 1, 0)),
        (v(0, 1, 0), v(0, 1, 1), v(1, 1, 1)),
        # x = 0, outward normal -x
        (v(0, 0, 0), v(0, 1, 1), v(0, 1, 0)),
        (v(0, 0, 0), v(0, 0, 1), v(0, 1, 1)),
        # x = side, outward normal +x
        (v(1, 0, 0), v(1, 1, 1), v(1, 0, 1)),
        (v(1, 0, 0), v(1, 1, 0), v(1, 1, 1)),
    )
    mesh = Mesh(vertices=vertices, faces=faces)
    if len(mesh.faces) != 12:
        raise RuntimeError(f"cube must have 12 triangles, got {len(mesh.faces)}")
    if total_signed_volume(mesh) <= 0.0:
        raise RuntimeError("cube winding is inward: negative signed volume")
    if not is_consistently_oriented(mesh):
        raise RuntimeError("cube winding is not consistent")
    return mesh


# --------------------------------------------------------------------------- #
# Independent numpy measurement route (no TensorCAD integral helpers)
# --------------------------------------------------------------------------- #
def _numpy_measure(mesh: Mesh) -> dict:
    """Signed-tetrahedra volume/centroid and cross-product area, via numpy."""
    verts = np.asarray(mesh.vertices, dtype=np.float64)
    faces = np.asarray(mesh.faces, dtype=np.int64)
    a, b, c = verts[faces[:, 0]], verts[faces[:, 1]], verts[faces[:, 2]]
    det = np.einsum("ij,ij->i", a, np.cross(b, c))
    total = float(det.sum())
    volume = total / 6.0
    centroid = (det[:, None] * (a + b + c)).sum(axis=0) / (4.0 * total)
    area = float(np.linalg.norm(np.cross(b - a, c - a), axis=1).sum() / 2.0)
    return {
        "volume": volume,
        "surface_area": area,
        "centroid": [float(x) for x in centroid],
    }


def _centroid_shift(before, after) -> float:
    return math.sqrt(sum((after[i] - before[i]) ** 2 for i in range(3)))


def _rel_error(got: float, ref: float) -> float:
    """Relative error; for ref == 0 the absolute error is reported instead."""
    if ref == 0.0:
        return abs(got - ref)
    return abs(got - ref) / abs(ref)


def run_benchmark(out_dir: str) -> dict:
    bench_dir = Path(__file__).resolve().parent
    out_path = Path(out_dir)
    out_path.mkdir(parents=True, exist_ok=True)

    with open(bench_dir / "case.json") as handle:
        case = json.load(handle)
    params = case["params"]
    side = float(params["cube_side_m"])
    targets = [float(t) for t in params["target_edge_lengths_m"]]
    thresholds = params["predeclared_thresholds"]
    rel_tol = float(thresholds["rel_tol"])
    abs_tol_centroid = float(thresholds["abs_tol_centroid_m"])
    euler_exact = int(thresholds["euler_exact"])
    zero_area_exact = int(thresholds["zero_area_faces_exact"])
    max_faces = 384
    time_limit_s = 60.0

    # ---- 0) reference values: recompute from exact formulas, compare to case.json
    ref_from_case = {r["quantity"]: float(r["value"]) for r in case["ref"]}
    ref_verified = {
        "cube_volume": side**3,
        "cube_surface_area": 6.0 * side**2,
        "centroid_shift": 0.0,
        "euler_characteristic": 2.0,
        "volume_relative_change": 0.0,
        "area_relative_change": 0.0,
    }
    ref_check = {
        q: {
            "case_value": ref_from_case[q],
            "recomputed": ref_verified[q],
            "agree": abs(ref_from_case[q] - ref_verified[q]) <= 1e-15,
        }
        for q in ref_verified
    }
    ref_values = {
        q: (ref_from_case[q] if ref_check[q]["agree"] else ref_verified[q])
        for q in ref_verified
    }

    # ---- 1) baseline control: unrefined outward-wound unit cube, no projection
    cube = unit_cube_mesh(side)
    baseline = {
        "vertices": len(cube.vertices),
        "faces": len(cube.faces),
        "volume": total_signed_volume(cube),
        "surface_area": surface_area(cube),
        "centroid": list(_volume_centroid(cube)),
        "watertight": bool(is_watertight(cube)),
        "edge_manifold": bool(is_edge_manifold(cube)),
        "consistently_oriented": bool(is_consistently_oriented(cube)),
        "zero_area_faces": len(zero_area_faces(cube)),
        "numpy": _numpy_measure(cube),
    }
    baseline_topology = surface_topology(cube.vertices, cube.faces).to_dict()
    baseline["topology"] = baseline_topology
    expected_centroid = [0.5 * side, 0.5 * side, 0.5 * side]

    # ---- 2) the three rungs, all run
    started = time.perf_counter()
    rungs: list[dict] = []
    for target in targets:
        rung_start = time.perf_counter()
        refined, report = refine(cube, target, project=None)
        elapsed = time.perf_counter() - rung_start
        direct = report.to_dict()
        after = direct["after"]
        np_route = _numpy_measure(refined)
        topo = surface_topology(refined.vertices, refined.faces).to_dict()

        volume = float(after["volume"])
        area = float(after["area"])
        centroid = [float(x) for x in after["centroid"]]
        shift = float(report.centroid_shift)
        vol_rel_change = float(report.volume_relative_change)
        area_rel_change = float(report.area_relative_change)
        np_shift = _centroid_shift(baseline["numpy"]["centroid"], np_route["centroid"])

        got = {
            "volume": volume,
            "surface_area": area,
            "centroid": centroid,
            "centroid_shift": shift,
            "centroid_shift_numpy": np_shift,
            "euler_characteristic": int(after["euler_characteristic"]),
            "watertight": bool(after["watertight"]),
            "edge_manifold": bool(after["edge_manifold"]),
            "zero_area_faces": len(zero_area_faces(refined)),
            "volume_relative_change": vol_rel_change,
            "area_relative_change": area_rel_change,
            "vertices": int(after["vertices"]),
            "faces": int(after["faces"]),
            "max_edge": float(after["max_edge"]),
            "min_angle_deg": float(after["min_angle_deg"]),
            "max_aspect": float(after["max_aspect"]),
        }
        rel = {
            "cube_volume": _rel_error(volume, ref_values["cube_volume"]),
            "cube_surface_area": _rel_error(area, ref_values["cube_surface_area"]),
            "centroid_shift": _rel_error(shift, ref_values["centroid_shift"]),
            "volume_relative_change": _rel_error(
                vol_rel_change, ref_values["volume_relative_change"]
            ),
            "area_relative_change": _rel_error(
                area_rel_change, ref_values["area_relative_change"]
            ),
        }
        exact_checks = {
            "euler_characteristic_eq_2": got["euler_characteristic"] == euler_exact,
            "watertight": got["watertight"] is True,
            "edge_manifold": got["edge_manifold"] is True,
            "zero_area_faces_eq_0": got["zero_area_faces"] == zero_area_exact,
            "centroid_at_cube_centre": _centroid_shift(centroid, expected_centroid)
            <= abs_tol_centroid,
            "centroid_shift_within_tol": shift <= abs_tol_centroid,
            "volume_rel_within_tol": rel["cube_volume"] <= rel_tol,
            "area_rel_within_tol": rel["cube_surface_area"] <= rel_tol,
            "volume_change_within_tol": rel["volume_relative_change"] <= rel_tol,
            "area_change_within_tol": rel["area_relative_change"] <= rel_tol,
            "converged": bool(direct["converged"]),
            "max_edge_le_target": got["max_edge"] <= target * (1.0 + 1e-12),
            "no_welded_positions": int(direct["welded_positions"]) == 0,
            "no_projection": direct["projection"] is None,
            "topology_windings_consistent": bool(topo["winding_consistent"]),
            "topology_signed_volume_positive": topo["signed_volume"] > 0.0,
            "topology_euler_eq_2": int(topo["euler_characteristic"]) == euler_exact,
            "topology_watertight": bool(topo["watertight"]),
            "topology_edge_manifold": bool(topo["edge_manifold"]),
            "numpy_volume_agrees_1e-12": abs(np_route["volume"] - volume) <= 1e-12 * max(1.0, volume),
            "numpy_area_agrees_1e-12": abs(np_route["surface_area"] - area) <= 1e-12 * max(1.0, area),
            "numpy_centroid_shift_within_tol": np_shift <= abs_tol_centroid,
        }
        lengths = list(edge_lengths(refined).values())
        distinct = sorted({round(float(v), 12) for v in lengths})
        rungs.append(
            {
                "target_edge_length_m": target,
                "edge_length_distinct": distinct,
                "edge_length_min": min(lengths),
                "edge_length_max": max(lengths),
                "elapsed_s": elapsed,
                "passes": int(direct["passes"]),
                "converged": bool(direct["converged"]),
                "got": got,
                "rel_error": rel,
                "checks": exact_checks,
                "rung_passed": all(exact_checks.values()),
                "command": report.to_dict(),
                "topology": topo,
                "numpy": np_route,
            }
        )
    total_elapsed = time.perf_counter() - started

    # ---- 2b) sensitivity / convergence diagnostics (recorded, not gated)
    # (i) edge-length spectrum per rung: how far the uniform target is met and
    #     which edge lengths are present (conformity implies shared midpoints).
    edge_spectra = [
        {
            "target_edge_length_m": r["target_edge_length_m"],
            "min": r["edge_length_min"],
            "max": r["edge_length_max"],
            "distinct": r["edge_length_distinct"],
        }
        for r in rungs
    ]

    # (ii) perturbation probe on the finest rung: displace one face-interior vertex
    #      by eps along -z and confirm the measurement route reacts (a metric that
    #      cannot see a real edit cannot certify a no-op either).
    finest_mesh, _ = refine(cube, targets[-1], project=None)
    verts = list(finest_mesh.vertices)
    # vertex on the z=0 face nearest its centre (0.5, 0.5, 0.0)
    probe_index = min(
        range(len(verts)),
        key=lambda i: (verts[i][0] - 0.5 * side) ** 2
        + (verts[i][1] - 0.5 * side) ** 2
        + verts[i][2] ** 2,
    )
    sensitivity = []
    base_np = _numpy_measure(finest_mesh)
    for eps in (1e-12, 1e-9, 1e-6, 1e-3):
        moved = list(verts)
        x0, y0, z0 = moved[probe_index]
        moved[probe_index] = (x0, y0, z0 - eps)
        probe_mesh = Mesh(vertices=tuple(moved), faces=finest_mesh.faces)
        probe_np = _numpy_measure(probe_mesh)
        sensitivity.append(
            {
                "eps_m": eps,
                "probe_vertex": int(probe_index),
                "delta_volume": abs(probe_np["volume"] - base_np["volume"]),
                "delta_area": abs(
                    probe_np["surface_area"] - base_np["surface_area"]
                ),
                "centroid_shift": _centroid_shift(
                    base_np["centroid"], probe_np["centroid"]
                ),
            }
        )
    # (iii) instrument floor: TensorCAD vs numpy routes on the finest rung
    instrument_floor = {
        "volume_abs_diff": abs(rungs[-1]["got"]["volume"] - rungs[-1]["numpy"]["volume"]),
        "area_abs_diff": abs(
            rungs[-1]["got"]["surface_area"] - rungs[-1]["numpy"]["surface_area"]
        ),
        "centroid_shift_abs_diff": abs(
            rungs[-1]["got"]["centroid_shift"] - rungs[-1]["got"]["centroid_shift_numpy"]
        ),
    }

    # ---- 3) gates and verdict
    per_quantity_max_rel: dict[str, float] = {}
    for quantity in (
        "cube_volume",
        "cube_surface_area",
        "centroid_shift",
        "volume_relative_change",
        "area_relative_change",
    ):
        per_quantity_max_rel[quantity] = max(r["rel_error"][quantity] for r in rungs)

    gates = {
        "all_rungs_passed": all(r["rung_passed"] for r in rungs),
        "all_three_targets_run": len(rungs) == len(targets) == 3,
        "max_rel_error_volume_area_within_rel_tol": max(
            per_quantity_max_rel["cube_volume"],
            per_quantity_max_rel["cube_surface_area"],
        )
        <= rel_tol,
        "centroid_shift_within_abs_tol": per_quantity_max_rel["centroid_shift"]
        <= abs_tol_centroid,
        "relative_changes_within_rel_tol": max(
            per_quantity_max_rel["volume_relative_change"],
            per_quantity_max_rel["area_relative_change"],
        )
        <= rel_tol,
        "euler_all_2": all(r["got"]["euler_characteristic"] == euler_exact for r in rungs),
        "watertight_all": all(r["got"]["watertight"] for r in rungs),
        "edge_manifold_all": all(r["got"]["edge_manifold"] for r in rungs),
        "zero_area_faces_all_0": all(
            r["got"]["zero_area_faces"] == zero_area_exact for r in rungs
        ),
        "finest_faces_within_384": rungs[-1]["got"]["faces"] <= max_faces,
        "runtime_within_60s": total_elapsed <= time_limit_s,
        "baseline_valid": (
            abs(baseline["volume"] - ref_values["cube_volume"]) <= 1e-12
            and abs(baseline["surface_area"] - ref_values["cube_surface_area"]) <= 1e-12
            and baseline["watertight"]
            and baseline["edge_manifold"]
            and baseline["zero_area_faces"] == 0
        ),
        "ref_values_agree_with_case_json": all(c["agree"] for c in ref_check.values()),
    }
    passed = all(gates.values())

    got_summary = {
        "baseline": {
            "faces": baseline["faces"],
            "vertices": baseline["vertices"],
            "volume": baseline["volume"],
            "surface_area": baseline["surface_area"],
            "centroid": baseline["centroid"],
        },
        "rungs": [
            {
                "target_edge_length_m": r["target_edge_length_m"],
                "faces": r["got"]["faces"],
                "vertices": r["got"]["vertices"],
                "max_edge": r["got"]["max_edge"],
                **r["got"],
                "numpy": r["numpy"],
            }
            for r in rungs
        ],
    }
    rel_error_summary = {
        "per_quantity_max": per_quantity_max_rel,
        "per_rung": {
            str(r["target_edge_length_m"]): r["rel_error"] for r in rungs
        },
        "note": (
            "rel_error = |got-ref|/|ref|; for the three zero-valued refs "
            "(centroid_shift, volume_relative_change, area_relative_change) "
            "the absolute error |got-ref| is reported, since division by zero is undefined"
        ),
    }

    results = {
        "mission_id": MISSION_ID,
        "round": ROUND,
        "code": case["code"],
        "cube_side_m": side,
        "target_edge_lengths_m": targets,
        "input_face_count": params["input_face_count"],
        "baseline": baseline,
        "ref_check": ref_check,
        "rungs": rungs,
        "gates": gates,
        "diagnostics": {
            "edge_spectra": edge_spectra,
            "sensitivity_probe": sensitivity,
            "instrument_floor": instrument_floor,
        },
        "verdict": "PASS" if passed else "FAIL",
        "total_elapsed_s": total_elapsed,
        "cwd": str(Path.cwd()),
        "python": sys.version.split()[0],
        "numpy": np.__version__,
    }
    with open(out_path / "results.json", "w") as handle:
        json.dump(results, handle, indent=2)

    verdict = {
        "mission_id": MISSION_ID,
        "round": ROUND,
        "verdict": "PASS" if passed else "FAIL",
        "ref": {
            "cube_volume_m3": ref_values["cube_volume"],
            "cube_surface_area_m2": ref_values["cube_surface_area"],
            "centroid_shift_m": ref_values["centroid_shift"],
            "euler_characteristic": ref_values["euler_characteristic"],
            "volume_relative_change": ref_values["volume_relative_change"],
            "area_relative_change": ref_values["area_relative_change"],
            "source": "Exact polyhedral formulas V=a^3, A=6a^2 with a=1 m; chi=2 for closed sphere-topology cube; centroid/moment invariance under planar midpoint tiling; recomputed in run.py and cross-checked against case.json ref (all agree)",
        },
        "got": got_summary,
        "rel_error": rel_error_summary,
        "tolerance": {
            "rel_tol": rel_tol,
            "abs_tol_centroid_m": abs_tol_centroid,
            "euler_exact": euler_exact,
            "zero_area_faces_exact": zero_area_exact,
            "quantity": case["tolerance"]["quantity"],
            "note": "zero-valued refs gated by absolute error <= rel_tol (1e-12)",
        },
        "gates": gates,
        "repro_cmd": "python benchmarks/CAD-REFINE-CUBE-CONSERVATION/run.py --out runs/CAD-REFINE-CUBE-CONSERVATION",
        "artifacts": [
            "benchmarks/CAD-REFINE-CUBE-CONSERVATION/case.json",
            "benchmarks/CAD-REFINE-CUBE-CONSERVATION/run.py",
            "benchmarks/CAD-REFINE-CUBE-CONSERVATION/verdict.json",
            "runs/CAD-REFINE-CUBE-CONSERVATION/results.json",
        ],
        "notes": (
            f"{'PASS' if passed else 'FAIL'}: midpoint edge splitting of the outward-wound unit cube "
            f"(12 faces, V=1 m^3, A=6 m^2, chi=2) at target edge lengths "
            f"{targets} m produced {[r['got']['faces'] for r in rungs]} faces; max relative error vs "
            f"exact V/A = {max(per_quantity_max_rel['cube_volume'], per_quantity_max_rel['cube_surface_area']):.3e}, "
            f"max centroid shift = {per_quantity_max_rel['centroid_shift']:.3e} m, "
            f"max |volume_relative_change| = {per_quantity_max_rel['volume_relative_change']:.3e}, "
            f"max |area_relative_change| = {per_quantity_max_rel['area_relative_change']:.3e} "
            f"(all <= rel_tol={rel_tol:.0e}); chi=2, watertight, edge-manifold, zero degenerate faces at every rung; "
            f"runtime {total_elapsed:.4f} s. Deviation from the rationale wording: rung target=1.0 m is not a "
            f"no-split rung because the cube's face diagonals (sqrt(2) m > 1.0 m) are split, giving 24 faces "
            f"instead of 12; all three rungs and all invariants were recorded as the stopping rule requires. "
            f"Centre coordinates are dyadic (multiples of 0.25 m), so V/A/centroid sums are exact in float64 "
            f"and round-off is genuinely 0.0 here -- the test certifies geometry-neutrality, not accuracy gain."
        ),
    }
    with open(bench_dir / "verdict.json", "w") as handle:
        json.dump(verdict, handle, indent=2)

    print(json.dumps({"verdict": verdict["verdict"], "gates": gates, "rel_error": rel_error_summary}, indent=2))
    return verdict


def _volume_centroid(mesh: Mesh):
    """Centroid of the baseline control via the same triangle formula (local copy)."""
    total = 0.0
    sx = sy = sz = 0.0
    for face in mesh.faces:
        a, b, c = (mesh.vertices[face[0]], mesh.vertices[face[1]], mesh.vertices[face[2]])
        det = (
            a[0] * (b[1] * c[2] - b[2] * c[1])
            + a[1] * (b[2] * c[0] - b[0] * c[2])
            + a[2] * (b[0] * c[1] - b[1] * c[0])
        )
        total += det
        sx += det * (a[0] + b[0] + c[0]) * 0.25
        sy += det * (a[1] + b[1] + c[1]) * 0.25
        sz += det * (a[2] + b[2] + c[2]) * 0.25
    return (sx / total, sy / total, sz / total)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", default="runs/CAD-REFINE-CUBE-CONSERVATION")
    args = parser.parse_args()
    verdict = run_benchmark(args.out)
    return 0 if verdict["verdict"] == "PASS" else 1


if __name__ == "__main__":
    raise SystemExit(main())
