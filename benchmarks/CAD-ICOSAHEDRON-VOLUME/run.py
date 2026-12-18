#!/usr/bin/env python3
"""CAD-ICOSAHEDRON-VOLUME: regular icosahedron mesh volume vs closed form.

The ``subdivisions=0`` icosphere is the *regular* icosahedron (12 vertices,
20 faces, all faces congruent and non-axis-aligned).  Its volume is exactly
``V = (5/12)(3+sqrt(5)) a^3`` with ``a = 4R/sqrt(10+2*sqrt(5))``, so the
divergence-theorem triangle sum must reproduce the closed form to
floating-point round-off -- the general (non-rectangular, non-symmetric)
triangle-volume regime a box cannot reach.

Reference is evaluated in code (never transcribed); the mesh edge length is
cross-checked against the closed-form edge as a geometry gate (Cb/L/B rule:
geometry must be verified before trusting a volume).
"""
from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

_REPO_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(_REPO_ROOT))

from tensorcad.mesh_formats import icosphere  # noqa: E402
from tensorcad.mesh_volume import (  # noqa: E402
    analytic_icosahedron_volume,
    check_closed_body,
    mean_edge_length,
    volume_by_tet_centroid,
)


def run_benchmark(out_dir: str = "runs/case_cad_icosahedron_volume") -> dict:
    bench_dir = Path(__file__).resolve().parent
    out_path = (_REPO_ROOT / out_dir).resolve()
    out_path.mkdir(parents=True, exist_ok=True)

    # -- spec (machine-inserted; the run reads it, never re-types it) ------
    spec = json.loads((bench_dir / "case.json").read_text())
    params = spec["params"]
    radius = float(params["circumradius_m"])
    subdivisions = int(params["subdivisions"])
    rel_tol = float(spec["tolerance"]["rel_tol"])

    # -- reference, evaluated in code (two independent derivations) --------
    ref_volume = analytic_icosahedron_volume(radius)
    # independent closed form: V = (5/12)(3+sqrt(5)) a^3, a = 4R/sqrt(10+2 sqrt(5))
    edge_closed = 4.0 * radius / math.sqrt(10.0 + 2.0 * math.sqrt(5.0))
    ref_volume_indep = (5.0 / 12.0) * (3.0 + math.sqrt(5.0)) * edge_closed**3
    if abs(ref_volume - ref_volume_indep) / ref_volume > 1e-15:
        raise RuntimeError("reference derivations disagree -- do not trust the ref")

    # -- build the mesh and measure ----------------------------------------
    mesh = icosphere(radius=radius, subdivisions=subdivisions)
    n_verts = len(mesh.points)
    n_faces = len(mesh.faces)
    edge_mesh = mean_edge_length(mesh)

    # geometry gate: the mesh must actually be the regular icosahedron
    # (12 vertices, 20 faces, all edges equal to the closed-form edge).
    edge_rel = abs(edge_mesh - edge_closed) / edge_closed
    if n_verts != 12 or n_faces != 20 or edge_rel > 1e-12:
        raise RuntimeError(
            f"mesh is not the regular icosahedron: V={n_verts} F={n_faces} "
            f"edge_rel={edge_rel:.3e}"
        )

    # divergence-theorem volume (primary route) + centroid-tet route
    got_volume = mesh.volume()
    got_tet = volume_by_tet_centroid(mesh)
    route_diff = abs(got_volume - got_tet) / abs(ref_volume)

    # full closed-body audit (topology + watertightness + area)
    check = check_closed_body(
        mesh,
        name=f"icosahedron_r{radius:g}_sub{subdivisions}",
        family="icosahedron",
        reference_volume=ref_volume,
        reference_area=0.0,  # area not gated in this case; topology is
        length=2.0 * radius,
    )

    rel_error = (got_volume - ref_volume) / ref_volume
    abs_rel_error = abs(rel_error)
    verdict = "PASS" if abs_rel_error <= rel_tol else "FAIL"

    output = {
        "mission_id": "m32991",
        "round": 1,
        "verdict": verdict,
        "ref": {
            "volume": ref_volume,
            "edge_m": edge_closed,
            "source": (
                "exact closed form V=(5/12)(3+sqrt(5))a^3 with "
                "a=4R/sqrt(10+2*sqrt(5)) at R=1.0, evaluated in code "
                "(analytic_icosahedron_volume); independent closed-form "
                "derivation agrees to 1e-15"
            ),
        },
        "got": {
            "volume": got_volume,
            "tet_volume": got_tet,
            "vertices": n_verts,
            "faces": n_faces,
            "edge_m": edge_mesh,
            "area": check.measured_area,
            "topology": {
                "open_edges": check.open_edges,
                "euler": check.euler_characteristic,
                "watertight": check.watertight,
                "topologically_closed": check.topologically_closed,
                "defects": list(check.audit_defects),
            },
        },
        "rel_error": {
            "volume": rel_error,
            "edge": edge_rel,
        },
        "abs_rel_error": {
            "volume": abs_rel_error,
        },
        "tolerance": {
            "rel_tol": rel_tol,
            "quantity": "abs_rel_error_volume",
        },
        "route_difference": route_diff,
        "repro_cmd": f"python {Path(__file__).relative_to(_REPO_ROOT)} --out {out_dir}",
        "artifacts": [
            str(out_path / "results.json"),
            str(bench_dir / "verdict.json"),
        ],
        "notes": (
            f"Verdict: {verdict}. Regular icosahedron (subdivisions=0 icosphere): "
            f"{n_verts} vertices, {n_faces} faces, all edges equal to the closed-form "
            f"edge a={edge_closed:.16f} (mesh edge {edge_mesh:.16f}, rel {edge_rel:.2e}). "
            f"Divergence-theorem volume {got_volume:.16f} vs closed form "
            f"{ref_volume:.16f}: abs rel error {abs_rel_error:.2e} "
            f"(tolerance {rel_tol:.0e}). Centroid-tet route agrees to "
            f"{route_diff:.2e}. No face is axis-aligned, so this exercises the "
            f"general non-rectangular triangle-volume regime a box cannot reach."
        ),
    }

    with open(out_path / "results.json", "w") as f:
        json.dump(output, f, indent=2)
    with open(bench_dir / "verdict.json", "w") as f:
        json.dump(output, f, indent=2)

    print(json.dumps(output, indent=2))
    return output


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=str, default="runs/case_cad_icosahedron_volume")
    args = parser.parse_args()
    run_benchmark(args.out)
