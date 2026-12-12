#!/usr/bin/env python3
"""Benchmark runner for CAD-CAPSULE-VOLUME-LADDER.

Generates a capsule mesh (cylinder + 2 tangent hemispheres) at 3 resolution
rungs, computes mesh volume and surface area via divergence theorem / facet
summation, and compares against the exact closed-form values.

Usage:
    python benchmarks/CAD-CAPSULE-VOLUME-LADDER/run.py [--out DIR]
"""
from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

import numpy as np


# ---------------------------------------------------------------------------
# Analytical references (evaluated here, never transcribed)
# ---------------------------------------------------------------------------
def analytic_capsule_volume(radius: float, length: float) -> float:
    """V = pi r^2 h + 4/3 pi r^3."""
    return math.pi * radius ** 2 * length + 4.0 / 3.0 * math.pi * radius ** 3


def analytic_capsule_area(radius: float, length: float) -> float:
    """A = 2 pi r h + 4 pi r^2."""
    return 2.0 * math.pi * radius * length + 4.0 * math.pi * radius ** 2


# ---------------------------------------------------------------------------
# Mesh generator
# ---------------------------------------------------------------------------
def capsule_mesh(radius: float, length: float, n_theta: int, n_axial: int):
    """Closed capsule mesh (cylinder + 2 hemispheres).

    Parameters
    ----------
    radius : float
        Radius of the cylinder and hemispheres.
    length : float
        Length of the cylindrical part (excluding hemispheres).
    n_theta : int
        Number of circumferential divisions.
    n_axial : int
        Number of axial divisions per hemisphere (and per cylinder segment).

    Returns
    -------
    vertices : (N, 3) float64
    faces : (M, 3) int64

    Notes
    -----
    Ring order is left-to-right: left pole -> left hemisphere (seam at
    ``x = -length/2``) -> cylinder -> right hemisphere (seam at
    ``x = +length/2``) -> right pole.  All rings use the same CCW theta
    direction so every quad strip is a consistently oriented band; the two
    pole fans use the vertex order that makes their outward normal point
    along ``-x`` (left) / ``+x`` (right).  This is the fix for the m31544
    failure, where the right hemisphere was built pole-to-seam (missing its
    pole and leaving the mesh open) and the left hemisphere rings were
    reversed, inverting the whole left cap.
    """
    rings: list[np.ndarray] = []

    # Left hemisphere: n_axial segments, pole (x=-length/2-radius) -> seam.
    # Outward normal points in -x direction; CCW rings make the pole fan and
    # the quad strips point outward (verified by signed-volume sign).
    for i in range(n_axial + 1):
        phi = (math.pi / 2) * i / n_axial
        x = -length / 2 - radius * math.cos(phi)
        r = radius * math.sin(phi)
        if r < 1e-12:
            rings.append(np.array([[x, 0.0, 0.0]]))
        else:
            theta = np.linspace(0, 2 * math.pi, n_theta, endpoint=False)
            rings.append(np.column_stack([
                np.full(n_theta, x),
                r * np.cos(theta),
                r * np.sin(theta)
            ]))

    # Cylinder: n_axial-1 interior rings (seam rings come from the caps).
    for i in range(1, n_axial):
        z = -length / 2 + (length / n_axial) * i
        theta = np.linspace(0, 2 * math.pi, n_theta, endpoint=False)
        rings.append(np.column_stack([
            np.full(n_theta, z),
            radius * np.cos(theta),
            radius * np.sin(theta)
        ]))

    # Right hemisphere: n_axial segments, seam (x=+length/2) -> pole
    # (x=+length/2+radius).  Iterate phi from pi/2 down to 0 so the first ring
    # is the tangent seam with the cylinder and the last is the pole -- this
    # closes the mesh (the m31544 build stopped at the seam and was open).
    for i in range(n_axial, -1, -1):
        phi = (math.pi / 2) * i / n_axial
        x = length / 2 + radius * math.cos(phi)
        r = radius * math.sin(phi)
        if r < 1e-12:
            rings.append(np.array([[x, 0.0, 0.0]]))
        else:
            theta = np.linspace(0, 2 * math.pi, n_theta, endpoint=False)
            rings.append(np.column_stack([
                np.full(n_theta, x),
                r * np.cos(theta),
                r * np.sin(theta)
            ]))

    # Flatten vertices and build faces
    vertices: list[np.ndarray] = []
    face_map: list[int] = []  # start index of each ring in vertices
    offset = 0
    for ring in rings:
        face_map.append(offset)
        vertices.append(ring)
        offset += len(ring)
    vertices = np.vstack(vertices)

    faces: list[np.ndarray] = []
    for i in range(len(rings) - 1):
        v0_start = face_map[i]
        v1_start = face_map[i + 1]
        n0 = len(rings[i])
        n1 = len(rings[i + 1])

        if n0 == 1 and n1 == 1:
            continue
        elif n0 == 1:
            # Left pole to first ring: [P, R_{k+1}, R_k] -- outward (-x).
            for k in range(n1):
                faces.append(np.array([v0_start, v1_start + (k + 1) % n1, v1_start + k]))
        elif n1 == 1:
            # Last ring to right pole: [R_{k+1}, P, R_k] -- outward (+x).
            # (The m31544 order [R_k, P, R_{k+1}] pointed -x, i.e. inward.)
            for k in range(n0):
                faces.append(np.array([v0_start + (k + 1) % n0, v1_start, v0_start + k]))
        else:
            # Quad strip -> 2 triangles (both rings CCW: consistent band).
            for k in range(n0):
                v0 = v0_start + k
                v1 = v0_start + (k + 1) % n0
                v2 = v1_start + (k + 1) % n1
                v3 = v1_start + k
                faces.append(np.array([v0, v1, v2]))
                faces.append(np.array([v0, v2, v3]))

    return vertices, np.vstack(faces)


# ---------------------------------------------------------------------------
# Mesh metrics
# ---------------------------------------------------------------------------
def mesh_volume(vertices: np.ndarray, faces: np.ndarray) -> float:
    """Signed volume by divergence theorem, origin-independent.
    
    Uses the centroid of the mesh as the reference point to avoid cancellation
    errors when the origin lies outside or on the boundary of the mesh.
    """
    centroid = vertices.mean(axis=0)
    a = vertices[faces[:, 0]] - centroid
    b = vertices[faces[:, 1]] - centroid
    c = vertices[faces[:, 2]] - centroid
    return float(np.einsum("ij,ij->i", a, np.cross(b, c)).sum() / 6.0)


def mesh_area(vertices: np.ndarray, faces: np.ndarray) -> float:
    """Surface area by summing triangle areas."""
    a = vertices[faces[:, 0]]
    b = vertices[faces[:, 1]]
    c = vertices[faces[:, 2]]
    cross = np.cross(b - a, c - a)
    return float(np.linalg.norm(cross, axis=1).sum() / 2.0)


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def main():
    parser = argparse.ArgumentParser(description="CAD-CAPSULE-VOLUME-LADDER benchmark")
    parser.add_argument("--out", type=str, default="runs/case_cad_capsule_volume_ladder",
                        help="Output directory")
    parser.add_argument("--mission-id", type=str, default="m31690",
                        help="Mission id stamped into verdict.json")
    parser.add_argument("--round", type=int, default=2,
                        help="Benchmark round stamped into verdict.json")
    args = parser.parse_args()
    mission_id = args.mission_id
    round_no = args.round
    out_dir = Path(args.out)
    out_dir.mkdir(parents=True, exist_ok=True)

    # Parameters
    r_m = 1.0
    h_m = 2.0
    grids = [[32, 8], [64, 16], [128, 32]]
    rel_tol = 0.02

    # Analytical references
    ref_vol = analytic_capsule_volume(r_m, h_m)
    ref_area = analytic_capsule_area(r_m, h_m)

    results = []
    vol_errors = []
    area_errors = []
    monotonic_vol = True

    for n_theta, n_axial in grids:
        verts, faces = capsule_mesh(r_m, h_m, n_theta, n_axial)
        got_vol = mesh_volume(verts, faces)
        got_area = mesh_area(verts, faces)

        rel_err_vol = abs(got_vol - ref_vol) / abs(ref_vol)
        rel_err_area = abs(got_area - ref_area) / abs(ref_area)

        results.append({
            "grid": [n_theta, n_axial],
            "n_vertices": len(verts),
            "n_faces": len(faces),
            "got_volume": got_vol,
            "got_area": got_area,
            "rel_error_volume": rel_err_vol,
            "rel_error_area": rel_err_area,
        })

        vol_errors.append(rel_err_vol)
        area_errors.append(rel_err_area)

        # Check monotonicity for volume
        if len(vol_errors) > 1:
            if rel_err_vol >= vol_errors[-2]:
                monotonic_vol = False

    # Verdict
    finest_err_vol = vol_errors[-1]
    pass_vol = finest_err_vol <= rel_tol
    pass_area = all(e <= rel_tol for e in area_errors)
    verdict = "PASS" if (pass_vol and pass_area and monotonic_vol) else "FAIL"

    verdict_data = {
        "mission_id": mission_id,
        "round": round_no,
        "verdict": verdict,
        "ref": {
            "volume": ref_vol,
            "surface_area": ref_area,
        },
        "got": {
            "volume": results[-1]["got_volume"],
            "surface_area": results[-1]["got_area"],
        },
        "rel_error": {
            "volume": finest_err_vol,
            "surface_area": area_errors[-1],
        },
        "tolerance": {
            "rel_tol": rel_tol,
            "quantity": "abs_rel_error_volume_at_finest_rung",
        },
        "monotonicity_volume": monotonic_vol,
        "all_grids": results,
        "repro_cmd": f"python benchmarks/CAD-CAPSULE-VOLUME-LADDER/run.py --out {out_dir}",
        "artifacts": [str(out_dir / "results.json"), str(out_dir / "verdict.json")],
        "notes": f"Finest rung volume rel_err={finest_err_vol:.6e} {'<= ' if pass_vol else '> '} {rel_tol}; "
                 f"monotonicity={'YES' if monotonic_vol else 'NO'}; "
                 f"area rel_err={area_errors[-1]:.6e}"
    }

    # Write outputs
    (out_dir / "results.json").write_text(json.dumps(results, indent=2))
    (out_dir / "verdict.json").write_text(json.dumps(verdict_data, indent=2))

    print(json.dumps(verdict_data, indent=2))
    if verdict == "FAIL":
        sys.exit(1)


if __name__ == "__main__":
    main()
