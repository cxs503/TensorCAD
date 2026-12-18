#!/usr/bin/env python3
"""Benchmark CAD-HEXPRISM-VOLUME (mission 32992, round 1).

Regular hexagonal prism mesh volume vs the closed form V = (3*sqrt(3)/2) * s^2 * h.

One-click reproduction (from the repo root):

    python benchmarks/CAD-HEXPRISM-VOLUME/run.py --out runs/case_cad_hexprism_volume

What it does
------------
1.  Reference check (independent routes): the closed form is evaluated in code as
    (3*sqrt(3)/2)*s^2*h and re-derived three independent ways -- 6 equilateral
    triangles of side s, the shoelace area of the *actual* section vertices
    returned by :func:`tensorcad.section_gz.regular_polygon_section`, and the
    measured edge lengths of that section.  If these disagree with the case ref,
    the verified value supersedes and is recorded in verdict.notes.
2.  Mesh route: the closed, outward-oriented prism mesh from
    :func:`tensorcad.section_gz.prism_mesh` (6 side quads + 2 hexagonal caps
    fanned from vertex 0) is measured by
      * the divergence-theorem integrator :func:`tensorcad.mesh.total_signed_volume`;
      * a second summation route, :func:`tensorcad.mesh_volume.volume_by_tet_centroid`
        (signed tetrahedra from the mesh centroid);
      * the watertightness audit :func:`tensorcad.geometry_audit.audit_watertightness`
        plus the Euler characteristic.
3.  Controls: rotation (17 deg), section translation, x0 offset and reversed input
    winding must leave the volume unchanged; a 1 % radial perturbation of one
    section vertex must *change* the volume (falsification control: a
    geometry-blind integrator would keep reporting the hexagon answer).
4.  Verdict against the predeclared criteria in case.json (rel_tol = 1e-9).

Outputs (under --out): results.json, verdict.json, geometry.png, error_comparison.png.
"""
from __future__ import annotations

import argparse
import json
import math
import sys
import time
from pathlib import Path

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO_ROOT))

from tensorcad.geometry_audit import audit_watertightness  # noqa: E402
from tensorcad.mesh import total_signed_volume  # noqa: E402
from tensorcad.mesh_formats import TriMesh  # noqa: E402
from tensorcad.mesh_volume import volume_by_tet_centroid  # noqa: E402
from tensorcad.section_gz import prism_mesh, regular_polygon_section  # noqa: E402

CASE = Path(__file__).resolve().parent / "case.json"


def shoelace_area(section) -> float:
    """Signed area of a 2-D polygon by the shoelace rule."""
    total = 0.0
    n = len(section)
    for i in range(n):
        y1, z1 = section[i]
        y2, z2 = section[(i + 1) % n]
        total += y1 * z2 - y2 * z1
    return 0.5 * total


def euler_characteristic(mesh) -> int:
    edges = set()
    for a, b, c in mesh.faces:
        for u, v in ((a, b), (b, c), (c, a)):
            edges.add((u, v) if u < v else (v, u))
    return len(mesh.vertices) - len(edges) + len(mesh.faces)


def rel_diff(got: float, ref: float) -> float:
    return abs(got - ref) / abs(ref)


def make_figures(out_dir: Path, section, n_sides: int, height: float,
                 mesh, error_rows: list[tuple[str, float]], rel_tol: float) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    # ---- geometry.png: section with cap fan + 3-D prism wireframe ----------
    fig = plt.figure(figsize=(9.4, 4.2), dpi=88)
    ax1 = fig.add_subplot(1, 2, 1)
    ys = [p[0] for p in section] + [section[0][0]]
    zs = [p[1] for p in section] + [section[0][1]]
    ax1.plot(ys, zs, "k-", lw=1.6)
    # cap fan from vertex 0
    for i in range(2, n_sides - 1):
        ax1.plot([section[0][0], section[i][0]], [section[0][1], section[i][1]],
                 color="0.55", lw=0.9, ls="--")
    ax1.plot([p[0] for p in section], [p[1] for p in section], "ko", ms=5)
    for i, (y, z) in enumerate(section):
        ax1.annotate(f"v{i}", (y, z), textcoords="offset points", xytext=(5, 4), fontsize=8)
    ax1.set_aspect("equal", adjustable="datalim")
    ax1.set_xlabel("y (m)")
    ax1.set_ylabel("z (m)")
    ax1.set_title(f"Regular {n_sides}-gon section + cap fan from v0")
    ax1.grid(alpha=0.3)

    ax2 = fig.add_subplot(1, 2, 2, projection="3d")
    verts = mesh.vertices
    for a, b, c in mesh.faces:
        tri = np.array([verts[a], verts[b], verts[c], verts[a]])
        ax2.plot(tri[:, 0], tri[:, 1], tri[:, 2], color="tab:blue", lw=0.7)
    ax2.set_xlabel("x (m)")
    ax2.set_ylabel("y (m)")
    ax2.set_zlabel("z (m)")
    ax2.set_title(f"Prism mesh ({len(mesh.vertices)} v, {len(mesh.faces)} f)")
    fig.tight_layout()
    fig.savefig(out_dir / "geometry.png", bbox_inches="tight", pil_kwargs={"optimize": True})
    plt.close(fig)

    # ---- error_comparison.png: log-scale relative errors vs tolerance -------
    labels = [r[0] for r in error_rows]
    values = [max(r[1], 1e-17) for r in error_rows]
    fig, ax = plt.subplots(figsize=(7.8, 4.2), dpi=110)
    colors = ["tab:red" if v > rel_tol else "tab:green" for v in values]
    y = np.arange(len(labels))
    ax.barh(y, values, color=colors, alpha=0.85)
    ax.set_xscale("log")
    ax.axvline(rel_tol, color="k", ls=":", lw=1.4, label=f"rel_tol = {rel_tol:g}")
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=8)
    ax.invert_yaxis()
    ax.set_xlabel("|relative error|  (values floored at 1e-17 for log scale)")
    ax.set_title("Volume error vs exact closed form and controls")
    for yi, v in zip(y, values):
        ax.text(v * 1.4, yi, f"{v:.1e}", va="center", fontsize=7)
    ax.set_xlim(right=max(max(values) * 30.0, rel_tol * 30.0))
    ax.legend(loc="lower right")
    ax.grid(alpha=0.3, which="both", axis="x")
    fig.tight_layout()
    fig.savefig(out_dir / "error_comparison.png", bbox_inches="tight", pil_kwargs={"optimize": True})
    plt.close(fig)


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=str, default="runs/case_cad_hexprism_volume")
    args = parser.parse_args()

    t0 = time.time()
    out_dir = Path(args.out)
    if not out_dir.is_absolute():
        out_dir = REPO_ROOT / out_dir
    out_dir.mkdir(parents=True, exist_ok=True)

    case = json.loads(CASE.read_text())
    params = case["params"]
    s = float(params["side_m"])
    n_sides = int(params["n_sides"])
    height = float(params["height_m"])
    rel_tol = float(case["tolerance"]["rel_tol"])
    ref_doc = case["ref"][0]
    case_ref = float(ref_doc["value"])

    # --- 1. reference checks (independent derivations, evaluated in code) ----
    # closed form from the regular-polygon apothem/circumradius expression:
    # area = (n/2) * R^2 * sin(2 pi / n) with R = s / (2 sin(pi/n)); for n=6 this
    # collapses to (3*sqrt(3)/2)*s^2.
    circumradius = s / (2.0 * math.sin(math.pi / n_sides))
    area_general = 0.5 * n_sides * circumradius**2 * math.sin(2.0 * math.pi / n_sides)
    v_closed_general = area_general * height
    # explicit closed form stated by the case spec
    area_spec = (3.0 * math.sqrt(3.0) / 2.0) * s**2
    v_closed_spec = area_spec * height
    # 6 equilateral triangles of side s
    area_triangles = 6.0 * (math.sqrt(3.0) / 4.0) * s**2
    v_triangles = area_triangles * height

    section = regular_polygon_section(n_sides, circumradius)
    sides_measured = [
        math.hypot(section[(i + 1) % n_sides][0] - section[i][0],
                   section[(i + 1) % n_sides][1] - section[i][1])
        for i in range(n_sides)
    ]
    max_side_err = max(abs(sl - s) for sl in sides_measured) / s
    area_shoelace = shoelace_area(section)
    v_shoelace = area_shoelace * height

    ref_check = {
        "case_ref": case_ref,
        "closed_form_spec": v_closed_spec,
        "closed_form_general_polygon": v_closed_general,
        "six_equilateral_triangles": v_triangles,
        "shoelace_of_section_times_h": v_shoelace,
        "rel_diff_spec_vs_case_ref": rel_diff(v_closed_spec, case_ref),
        "rel_diff_general_vs_case_ref": rel_diff(v_closed_general, case_ref),
        "rel_diff_triangles_vs_case_ref": rel_diff(v_triangles, case_ref),
        "rel_diff_shoelace_vs_case_ref": rel_diff(v_shoelace, case_ref),
        "max_side_length_rel_error": max_side_err,
        "circumradius_m": circumradius,
        "hexagon_area_m2": area_spec,
    }
    ref_ok = (
        max(ref_check["rel_diff_spec_vs_case_ref"],
            ref_check["rel_diff_general_vs_case_ref"],
            ref_check["rel_diff_triangles_vs_case_ref"],
            ref_check["rel_diff_shoelace_vs_case_ref"],
            max_side_err) <= 1e-12
    )
    notes = []
    if not ref_ok:
        notes.append(
            "case ref disagreed with independent derivations; verified closed-form "
            f"value {v_closed_spec!r} supersedes case value {case_ref!r}"
        )
    v_ref = v_closed_spec

    # --- 2. mesh route -------------------------------------------------------
    mesh = prism_mesh(section, height)
    gamma = total_signed_volume(mesh)
    tri = TriMesh(
        points=np.asarray(mesh.vertices, dtype=float),
        faces=np.asarray(mesh.faces, dtype=np.int64),
    )
    gamma_tet = volume_by_tet_centroid(tri)
    rel_err_volume = rel_diff(gamma, v_ref)
    route_rel = rel_diff(gamma, gamma_tet)

    audit = audit_watertightness(mesh, length=height)
    euler = euler_characteristic(mesh)
    watertight_ok = (
        bool(audit.passed)
        and audit.open_edges == 0
        and audit.nonmanifold_edges == 0
        and audit.duplicate_faces == 0
        and audit.winding_conflicts == 0
        and euler == 2
    )

    # --- 3. invariance and falsification controls ----------------------------
    sec_rot = regular_polygon_section(n_sides, circumradius, rotation_deg=17.0)
    vol_rot = total_signed_volume(prism_mesh(sec_rot, height))
    dy, dz = 3.7, 12.5
    sec_shift = tuple((y + dy, z + dz) for (y, z) in section)
    vol_shift = total_signed_volume(prism_mesh(sec_shift, height))
    vol_x0 = total_signed_volume(prism_mesh(section, height, x0=5.0))
    vol_rev = total_signed_volume(prism_mesh(tuple(reversed(section)), height))

    # falsification: push vertex 0 outward by 1 % along its radial direction
    cy = sum(p[0] for p in section) / n_sides
    cz = sum(p[1] for p in section) / n_sides
    v0y, v0z = section[0]
    perturbed = tuple(
        ((cy + 1.01 * (y - cy), cz + 1.01 * (z - cz)) if i == 0 else (y, z))
        for i, (y, z) in enumerate(section)
    )
    vol_pert = total_signed_volume(prism_mesh(perturbed, height))
    v_pert_exact = shoelace_area(perturbed) * height
    pert_rel_vs_hexagon = rel_diff(vol_pert, v_ref)
    pert_rel_vs_own_area = rel_diff(vol_pert, v_pert_exact)

    controls = {
        "rotation_17deg_rel_diff": rel_diff(vol_rot, gamma),
        "translation_rel_diff": rel_diff(vol_shift, gamma),
        "x0_offset_rel_diff": rel_diff(vol_x0, gamma),
        "reversed_winding_rel_diff": rel_diff(vol_rev, gamma),
        "falsification_perturbed_volume": vol_pert,
        "falsification_perturbed_vs_hexagon_rel_diff": pert_rel_vs_hexagon,
        "falsification_perturbed_vs_own_shoelace_rel_diff": pert_rel_vs_own_area,
    }
    inv_ok = max(
        controls["rotation_17deg_rel_diff"],
        controls["translation_rel_diff"],
        controls["x0_offset_rel_diff"],
        controls["reversed_winding_rel_diff"],
    ) <= 1e-12
    falsify_ok = pert_rel_vs_hexagon > rel_tol and pert_rel_vs_own_area <= 1e-12

    # --- 4. verdict ----------------------------------------------------------
    pass_volume = rel_err_volume <= rel_tol
    route_ok = route_rel <= 1e-12
    criteria = {
        "volume_within_tol": {"value": rel_err_volume, "limit": rel_tol, "ok": pass_volume},
        "ref_check_ok": {"value": max(
            ref_check["rel_diff_spec_vs_case_ref"],
            ref_check["rel_diff_general_vs_case_ref"],
            ref_check["rel_diff_triangles_vs_case_ref"],
            ref_check["rel_diff_shoelace_vs_case_ref"],
            max_side_err), "limit": 1e-12, "ok": ref_ok},
        "route_agreement": {"value": route_rel, "limit": 1e-12, "ok": route_ok},
        "watertight_ok": {"ok": watertight_ok, "euler_characteristic": euler,
                          "open_edges": int(audit.open_edges),
                          "nonmanifold_edges": int(audit.nonmanifold_edges),
                          "duplicate_faces": int(audit.duplicate_faces),
                          "winding_conflicts": int(audit.winding_conflicts),
                          "audit_passed": bool(audit.passed)},
        "invariance_controls_ok": {"ok": inv_ok},
        "falsification_control_ok": {"ok": falsify_ok},
    }
    verdict = "PASS" if all(v["ok"] for v in criteria.values()) else "FAIL"

    results = {
        "case": case["code"],
        "mission_id": case["mission_id"],
        "round": case["round"],
        "params": params,
        "reference": ref_check,
        "verified_ref_volume_m3": v_ref,
        "mesh": {
            "n_vertices": len(mesh.vertices),
            "n_faces": len(mesh.faces),
            "face_makeup": "6 side quads * 2 tris + 2 hexagonal caps * 4 tris = 20 tris",
            "bounding_box": mesh.bounding_box().to_dict(),
        },
        "routes": {
            "divergence_theorem_volume_m3": gamma,
            "centroid_tet_volume_m3": gamma_tet,
            "route_rel_diff": route_rel,
        },
        "audit": {
            "passed": bool(audit.passed),
            "open_edges": int(audit.open_edges),
            "nonmanifold_edges": int(audit.nonmanifold_edges),
            "duplicate_faces": int(audit.duplicate_faces),
            "winding_conflicts": int(audit.winding_conflicts),
            "signed_volume": float(audit.signed_volume),
            "euler_characteristic": euler,
        },
        "controls": controls,
        "rel_error_volume": rel_err_volume,
        "criteria": criteria,
        "verdict": verdict,
        "wall_time_s": round(time.time() - t0, 3),
    }
    (out_dir / "results.json").write_text(json.dumps(results, indent=2) + "\n")

    verdict_doc = {
        "mission_id": case["mission_id"],
        "round": case["round"],
        "verdict": verdict,
        "ref": {"volume": v_ref},
        "got": {"volume": gamma},
        "rel_error": {"volume": rel_err_volume},
        "tolerance": case["tolerance"],
        "criteria": criteria,
        "repro_cmd": "python benchmarks/CAD-HEXPRISM-VOLUME/run.py --out runs/case_cad_hexprism_volume",
        "artifacts": [
            "runs/case_cad_hexprism_volume/results.json",
            "runs/case_cad_hexprism_volume/geometry.png",
            "runs/case_cad_hexprism_volume/error_comparison.png",
        ],
        "notes": "; ".join(notes) if notes else (
            f"Independent derivations agree with the case ref to "
            f"{max(ref_check['rel_diff_spec_vs_case_ref'], ref_check['rel_diff_triangles_vs_case_ref'], ref_check['rel_diff_shoelace_vs_case_ref']):.1e}; "
            f"section side length matches s={s} to {max_side_err:.1e}; "
            f"divergence-theorem and centroid-tet routes agree to {route_rel:.1e}; "
            f"mesh watertight (open_edges=0, Euler chi={euler}); "
            f"invariance controls (rotation/translation/x0/reversed winding) stay within 1e-12; "
            f"1% vertex perturbation shifts volume by {pert_rel_vs_hexagon:.2e} while still matching "
            f"the perturbed polygon's own area to {pert_rel_vs_own_area:.1e}"
        ),
    }
    (out_dir / "verdict.json").write_text(json.dumps(verdict_doc, indent=2) + "\n")
    (Path(__file__).resolve().parent / "verdict.json").write_text(
        json.dumps(verdict_doc, indent=2) + "\n"
    )

    # --- 5. figures ----------------------------------------------------------
    error_rows = [
        ("volume vs closed form", rel_err_volume),
        ("divergence vs centroid-tet", route_rel),
        ("rotation 17 deg", controls["rotation_17deg_rel_diff"]),
        ("translation", controls["translation_rel_diff"]),
        ("x0 offset", controls["x0_offset_rel_diff"]),
        ("reversed winding", controls["reversed_winding_rel_diff"]),
        ("1% vertex perturb vs hexagon", pert_rel_vs_hexagon),
        ("1% perturb vs own shoelace", pert_rel_vs_own_area),
    ]
    make_figures(out_dir, section, n_sides, height, mesh, error_rows, rel_tol)

    # --- 6. console summary ---------------------------------------------------
    print(f"verdict: {verdict}")
    print(f"ref (m^3): {v_ref:.16g}  got: {gamma:.16g}  rel_err: {rel_err_volume:.3e} "
          f"(tol {rel_tol:g})")
    print(f"route agreement (divergence vs centroid-tet): {route_rel:.3e}")
    print(f"watertight: {watertight_ok}  euler chi: {euler}")
    print(f"controls: rotation {controls['rotation_17deg_rel_diff']:.2e}, "
          f"translation {controls['translation_rel_diff']:.2e}, "
          f"x0 {controls['x0_offset_rel_diff']:.2e}, "
          f"reversed {controls['reversed_winding_rel_diff']:.2e}")
    print(f"falsification: perturbed rel diff vs hexagon "
          f"{pert_rel_vs_hexagon:.2e}, vs own shoelace {pert_rel_vs_own_area:.2e}")
    print(f"wall time {results['wall_time_s']} s; artifacts in {out_dir}")
    return 0 if verdict == "PASS" else 1


if __name__ == "__main__":
    raise SystemExit(main())
