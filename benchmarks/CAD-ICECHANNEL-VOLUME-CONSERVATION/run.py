#!/usr/bin/env python3
"""Benchmark CAD-ICECHANNEL-VOLUME-CONSERVATION (mission 35133, round 2 - solver correction).

Ice-channel corridor: 3-D mesh volume vs 2-D plan volume.

The mitered ice-channel corridor solid (great-circle centreline, walls offset
width/2 and mitered at turns), built as a 3-D mesh, must have a signed mesh
volume that conserves with the 2-D plan (polygon-area x depth) volume to
machine precision. The two are independent integration paths:

* 3-D route: divergence theorem over the closed triangle mesh
  (:func:`tensorcad.mesh.total_signed_volume`).
* 2-D route: planar quadrature -- the shoelace formula over the corridor
  polygon (left wall + reversed right wall) times the depth.

Their agreement is a conservation invariant of the corridor builder. The
mitered plan formula ``plan_length x width x depth`` is checked as a second,
closed-form reference: for a mitered offset the polygon area equals
``plan_length x width`` to machine precision, so the two 2-D routes must agree
as well.

One-click reproduction (from the repo root):

    python benchmarks/CAD-ICECHANNEL-VOLUME-CONSERVATION/run.py --out runs/case_cad_icechannel_volume_conservation

Outputs (under --out): results.json, verdict.json.  The verdict is also
mirrored into the benchmark directory as ``verdict.json``.
"""
from __future__ import annotations

import argparse
import json
import math
import sys
import time
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO_ROOT))

from tensorcad.icechannel import (  # noqa: E402
    DE_LONG_PEVEK_ROUTE,
    DEFAULT_WIDTH_M,
    DEFAULT_DEPTH_M,
    ice_channel,
    build_channel_mesh,
    channel_measurements,
)
from tensorcad.mesh import (  # noqa: E402
    total_signed_volume,
    is_watertight,
    is_edge_manifold,
    edge_face_counts,
)
from tensorcad.geometry import Mesh  # noqa: E402
from tensorcad.geometry_audit import audit_watertightness  # noqa: E402

CASE = Path(__file__).resolve().parent / "case.json"


def rel_diff(got: float, ref: float) -> float:
    """Relative difference: |got - ref| / |ref|."""
    return abs(got - ref) / abs(ref)


def shoelace_area(points: list[tuple[float, float]]) -> float:
    """2-D planar quadrature: polygon area by the shoelace formula."""
    s = 0.0
    for i in range(len(points)):
        x1, y1 = points[i]
        x2, y2 = points[(i + 1) % len(points)]
        s += x1 * y2 - x2 * y1
    return abs(s) / 2.0


def _translate(mesh: Mesh, dx: float, dy: float, dz: float) -> Mesh:
    return Mesh(
        vertices=tuple((x + dx, y + dy, z + dz) for x, y, z in mesh.vertices),
        faces=mesh.faces,
        units=mesh.units,
        coordinate_frame=mesh.coordinate_frame,
    )


def _rotate_z(mesh: Mesh, angle_deg: float) -> Mesh:
    theta = math.radians(angle_deg)
    c, s = math.cos(theta), math.sin(theta)
    return Mesh(
        vertices=tuple((c * x - s * y, s * x + c * y, z) for x, y, z in mesh.vertices),
        faces=mesh.faces,
        units=mesh.units,
        coordinate_frame=mesh.coordinate_frame,
    )


def _move_vertex(mesh: Mesh, index: int, delta: tuple[float, float, float]) -> Mesh:
    vertices = list(mesh.vertices)
    x, y, z = vertices[index]
    vertices[index] = (x + delta[0], y + delta[1], z + delta[2])
    return Mesh(
        vertices=tuple(vertices),
        faces=mesh.faces,
        units=mesh.units,
        coordinate_frame=mesh.coordinate_frame,
    )


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=str, default="runs/case_cad_icechannel_volume_conservation")
    args = parser.parse_args()

    t0 = time.time()
    out_dir = Path(args.out)
    if not out_dir.is_absolute():
        out_dir = REPO_ROOT / out_dir
    out_dir.mkdir(parents=True, exist_ok=True)

    case = json.loads(CASE.read_text())
    params = case["params"]
    width = float(params["width_m"])
    depth = float(params["depth_m"])
    rel_tol = float(case["tolerance"]["rel_tol"])
    ref_doc = case["ref"][0]
    ref_value = float(ref_doc["value"])

    # ------------------------------------------------------------------ #
    # 1. Build the corridor and the mesh
    # ------------------------------------------------------------------ #
    ch = ice_channel(DE_LONG_PEVEK_ROUTE, width=width, depth=depth)
    mesh = build_channel_mesh(ch)

    # ------------------------------------------------------------------ #
    # 2. 2-D plan volume: two independent planar routes
    # ------------------------------------------------------------------ #
    # Route A: mitered plan formula  plan_length x width x depth
    plan_length = sum(
        math.hypot(ch.centre[i + 1][0] - ch.centre[i][0],
                   ch.centre[i + 1][1] - ch.centre[i][1])
        for i in range(len(ch.centre) - 1)
    )
    plan_vol_formula = plan_length * width * depth

    # Route B: 2-D planar quadrature -- shoelace over the corridor polygon
    # (left wall forward, right wall reversed) times the depth.
    polygon = list(ch.left) + list(reversed(ch.right))
    polygon_area = shoelace_area(polygon)
    plan_vol_quadrature = polygon_area * depth

    # The two 2-D routes must agree: the mitered offset preserves area.
    plan_route_rel = rel_diff(plan_vol_quadrature, plan_vol_formula)

    # Reference check: the case ref is the mitered plan formula.
    ref_match = rel_diff(plan_vol_formula, ref_value) < 1e-9
    notes = []
    if not ref_match:
        notes.append(
            f"Reference {ref_value} differs from code-evaluated plan volume "
            f"{plan_vol_formula}; using code value."
        )
        ref_value = plan_vol_formula

    # ------------------------------------------------------------------ #
    # 3. 3-D mesh volume: divergence theorem
    # ------------------------------------------------------------------ #
    mesh_vol = total_signed_volume(mesh)

    # ------------------------------------------------------------------ #
    # 4. Topology audit
    # ------------------------------------------------------------------ #
    audit = audit_watertightness(mesh, length=plan_length)
    edges = edge_face_counts(mesh)
    euler = len(mesh.vertices) - len(edges) + len(mesh.faces)
    watertight_ok = (
        audit.passed
        and audit.open_edges == 0
        and audit.nonmanifold_edges == 0
        and audit.duplicate_faces == 0
        and audit.winding_conflicts == 0
        and euler == 2
    )

    # ------------------------------------------------------------------ #
    # 5. Invariance controls: the divergence-theorem volume is invariant
    #    under rigid motions of the closed surface.
    # ------------------------------------------------------------------ #
    translated = total_signed_volume(_translate(mesh, 100.0, 200.0, 300.0))
    rotated = total_signed_volume(_rotate_z(mesh, 17.0))
    translation_rel = rel_diff(translated, mesh_vol)
    rotation_rel = rel_diff(rotated, mesh_vol)
    inv_ok = translation_rel < 1e-9 and rotation_rel < 1e-9

    # ------------------------------------------------------------------ #
    # 6. Falsification control: a broken mesh must not pass.  Moving one
    #    vertex by 1 % of the corridor width changes the enclosed volume by
    #    far more than the tolerance, so the measurement is not hard-coded.
    # ------------------------------------------------------------------ #
    perturbed = total_signed_volume(_move_vertex(mesh, 0, (width * 0.01, 0.0, 0.0)))
    perturb_rel = rel_diff(perturbed, mesh_vol)
    falsify_ok = perturb_rel > rel_tol

    # ------------------------------------------------------------------ #
    # 7. Verdict
    # ------------------------------------------------------------------ #
    mesh_vs_plan_rel = rel_diff(mesh_vol, plan_vol_quadrature)
    pass_volume = mesh_vs_plan_rel <= rel_tol
    criteria = {
        "volume_within_tol": {
            "value": mesh_vs_plan_rel,
            "limit": rel_tol,
            "ok": pass_volume,
        },
        "ref_check_ok": {
            "value": rel_diff(plan_vol_formula, ref_value),
            "limit": 1e-9,
            "ok": ref_match,
        },
        "plan_route_agreement": {
            "value": plan_route_rel,
            "limit": 1e-9,
            "ok": plan_route_rel < 1e-9,
        },
        "watertight_ok": {
            "ok": watertight_ok,
            "euler_characteristic": euler,
            "open_edges": int(audit.open_edges),
            "nonmanifold_edges": int(audit.nonmanifold_edges),
            "duplicate_faces": int(audit.duplicate_faces),
            "winding_conflicts": int(audit.winding_conflicts),
            "audit_passed": bool(audit.passed),
        },
        "invariance_controls_ok": {
            "ok": inv_ok,
            "translation_rel": translation_rel,
            "rotation_rel": rotation_rel,
        },
        "falsification_control_ok": {
            "ok": falsify_ok,
            "perturb_rel": perturb_rel,
        },
    }
    verdict = "PASS" if all(v["ok"] for v in criteria.values()) else "FAIL"

    # ------------------------------------------------------------------ #
    # 8. Results
    # ------------------------------------------------------------------ #
    results = {
        "case": case["code"],
        "mission_id": 35133,
        "round": 2,
        "params": {
            "width_m": width,
            "depth_m": depth,
            "plan_length_m": plan_length,
            "great_circle_length_km": ch.total_km,
        },
        "reference": {
            "volume_from_plan_m3": plan_vol_formula,
            "source": ref_doc["source"],
            "ref_match": ref_match,
        },
        "routes": {
            "plan_formula_m3": plan_vol_formula,
            "plan_quadrature_m3": plan_vol_quadrature,
            "plan_route_rel": plan_route_rel,
            "mesh_divergence_m3": mesh_vol,
            "mesh_vs_plan_rel": mesh_vs_plan_rel,
        },
        "mesh": {
            "vertices": len(mesh.vertices),
            "faces": len(mesh.faces),
            "edges": len(edges),
            "euler_characteristic": euler,
            "watertight": is_watertight(mesh),
            "edge_manifold": is_edge_manifold(mesh),
        },
        "audit": {
            "passed": bool(audit.passed),
            "open_edges": int(audit.open_edges),
            "nonmanifold_edges": int(audit.nonmanifold_edges),
            "duplicate_faces": int(audit.duplicate_faces),
            "winding_conflicts": int(audit.winding_conflicts),
            "signed_volume_m3": float(audit.signed_volume),
        },
        "controls": {
            "translation_rel": translation_rel,
            "rotation_rel": rotation_rel,
            "perturb_rel": perturb_rel,
        },
        "rel_error": {
            "mesh_vs_plan": mesh_vs_plan_rel,
        },
        "tolerance": {
            "rel_tol": rel_tol,
        },
        "criteria": criteria,
        "verdict": verdict,
        "repro_cmd": f"python3 benchmarks/CAD-ICECHANNEL-VOLUME-CONSERVATION/run.py --out {args.out}",
        "notes": notes,
        "elapsed_s": time.time() - t0,
    }

    (out_dir / "results.json").write_text(json.dumps(results, indent=2))

    # ------------------------------------------------------------------ #
    # 9. Verdict document (mirrored into the benchmark directory)
    # ------------------------------------------------------------------ #
    verdict_doc = {
        "mission_id": 35133,
        "round": 2,
        "verdict": verdict,
        "ref": {
            "volume_from_plan_m3": plan_vol_formula,
        },
        "got": {
            "signed_volume_m3": mesh_vol,
        },
        "rel_error": {
            "mesh_vs_plan": mesh_vs_plan_rel,
        },
        "tolerance": {
            "rel_tol": rel_tol,
        },
        "criteria": criteria,
        "repro_cmd": results["repro_cmd"],
        "artifacts": ["results.json"],
        "notes": "; ".join(notes) if notes else (
            f"2-D plan routes agree to {plan_route_rel:.1e} (mitered area preservation); "
            f"3-D divergence-theorem mesh volume conserves with the 2-D shoelace "
            f"quadrature to {mesh_vs_plan_rel:.1e}; "
            f"mesh watertight (open_edges=0, Euler chi={euler}); "
            f"invariance controls (translation {translation_rel:.1e}, "
            f"rotation {rotation_rel:.1e}) stay within 1e-9; "
            f"1% vertex perturbation shifts volume by {perturb_rel:.2e} (> tol {rel_tol:g})"
        ),
    }

    (out_dir / "verdict.json").write_text(json.dumps(verdict_doc, indent=2))
    (Path(__file__).resolve().parent / "verdict.json").write_text(
        json.dumps(verdict_doc, indent=2)
    )

    # ------------------------------------------------------------------ #
    # 10. Console summary
    # ------------------------------------------------------------------ #
    print(f"Verdict: {verdict}")
    print(f"Plan volume (formula): {plan_vol_formula:.6f} m^3")
    print(f"Plan volume (shoelace): {plan_vol_quadrature:.6f} m^3")
    print(f"Mesh volume: {mesh_vol:.6f} m^3")
    print(f"Mesh vs plan rel error: {mesh_vs_plan_rel:.2e} (tol {rel_tol:.2e})")
    print(f"Plan route agreement: {plan_route_rel:.2e}")
    print(f"Watertight: {watertight_ok}  Euler chi: {euler}")
    print(f"Controls: translation {translation_rel:.2e}, rotation {rotation_rel:.2e}")
    print(f"Falsification: perturb rel {perturb_rel:.2e}")
    print(f"Results written to {out_dir}")

    return 0 if verdict == "PASS" else 1


if __name__ == "__main__":
    sys.exit(main())
