#!/usr/bin/env python3
"""Independent cross-check of the unified surface-area ladder.

This file imports **nothing** from TensorCAD.  It re-derives, from scratch:

* the four meshes of the ladder (its own geodesic-sphere and parametric-grid
  builders),
* the surface areas (its own Heron-formula triangle sum, a different formula
  from the cross-product sum the ladder uses),
* the four closed-form reference areas (its own code, its own constants).

and compares them with ``data/surface_ladder.json``.  A check that shares
code with the thing it checks proves nothing, so nothing is shared here.

What is compared
----------------
1. every vertex of every rebuilt mesh lies on the exact analytic surface
   (the maximum deviation is reported, not just a pass/fail);
2. the rebuilt total and lateral areas agree with the recorded ones;
3. the rebuilt closed-form references agree with the recorded ones.

    python papers/tensorcad-surface-ladder/independent_check.py

Writes ``data/independent_check.json`` and exits non-zero on a mismatch.
"""
from __future__ import annotations

import hashlib
import json
import math
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[1]
DATA = HERE / "data" / "surface_ladder.json"
OUT = HERE / "data" / "independent_check.json"

#: Relative tolerance of the area agreement between the two implementations.
AREA_TOLERANCE = 1.0e-12
#: Relative tolerance of the closed-form agreement.
REFERENCE_TOLERANCE = 1.0e-14
#: Geometric tolerance of the "vertex on the exact surface" check.
SURFACE_TOLERANCE = 1.0e-12


# ---------------------------------------------------------------------------
# independent mesh builders
# ---------------------------------------------------------------------------
def icosphere(radius: float, subdivisions: int):
    """Geodesic sphere from the golden-ratio icosahedron, subdivided in place."""
    phi = (1.0 + 5.0**0.5) / 2.0
    raw = [
        (-1, phi, 0), (1, phi, 0), (-1, -phi, 0), (1, -phi, 0),
        (0, -1, phi), (0, 1, phi), (0, -1, -phi), (0, 1, -phi),
        (phi, 0, -1), (phi, 0, 1), (-phi, 0, -1), (-phi, 0, 1),
    ]
    points = [np.array(v, dtype=np.float64) / math.sqrt(v[0] ** 2 + v[1] ** 2 + v[2] ** 2) for v in raw]
    faces = [
        (0, 11, 5), (0, 5, 1), (0, 1, 7), (0, 7, 10), (0, 10, 11),
        (1, 5, 9), (5, 11, 4), (11, 10, 2), (10, 7, 6), (7, 1, 8),
        (3, 9, 4), (3, 4, 2), (3, 2, 6), (3, 6, 8), (3, 8, 9),
        (4, 9, 5), (2, 4, 11), (6, 2, 10), (8, 6, 7), (9, 8, 1),
    ]
    for _ in range(int(subdivisions)):
        cache: dict[tuple[int, int], int] = {}

        def midpoint(i: int, j: int) -> int:
            key = (min(i, j), max(i, j))
            if key not in cache:
                m = points[i] + points[j]
                points.append(m / math.sqrt(m[0] ** 2 + m[1] ** 2 + m[2] ** 2))
                cache[key] = len(points) - 1
            return cache[key]

        new_faces = []
        for a, b, c in faces:
            ab, bc, ca = midpoint(a, b), midpoint(b, c), midpoint(c, a)
            new_faces.extend([(a, ab, ca), (b, bc, ab), (c, ca, bc), (ab, bc, ca)])
        faces = new_faces
    return np.array(points) * radius, np.array(faces, dtype=np.int64)


def torus_mesh(major: float, minor: float, nu: int, nv: int):
    points = []
    for i in range(nu):
        u = 2.0 * math.pi * i / nu
        for j in range(nv):
            v = 2.0 * math.pi * j / nv
            radial = major + minor * math.cos(v)
            points.append((radial * math.cos(u), radial * math.sin(u), minor * math.sin(v)))
    faces = []
    for i in range(nu):
        for j in range(nv):
            a = i * nv + j
            b = ((i + 1) % nu) * nv + j
            c = ((i + 1) % nu) * nv + (j + 1) % nv
            d = i * nv + (j + 1) % nv
            faces.append((a, b, c))
            faces.append((a, c, d))
    return np.array(points, dtype=np.float64), np.array(faces, dtype=np.int64)


def cylinder_mesh(radius: float, height: float, n_radial: int, n_axial: int):
    points = []
    for k in range(n_axial + 1):
        z = -height / 2.0 + height * k / n_axial
        for i in range(n_radial):
            angle = 2.0 * math.pi * i / n_radial
            points.append((radius * math.cos(angle), radius * math.sin(angle), z))
    top = len(points)
    points.append((0.0, 0.0, height / 2.0))
    bottom = len(points)
    points.append((0.0, 0.0, -height / 2.0))
    faces = []
    for k in range(n_axial):
        for i in range(n_radial):
            j = (i + 1) % n_radial
            v0 = k * n_radial + i
            v1 = k * n_radial + j
            v2 = (k + 1) * n_radial + j
            v3 = (k + 1) * n_radial + i
            faces.append((v0, v1, v2))
            faces.append((v0, v2, v3))
    for i in range(n_radial):
        j = (i + 1) % n_radial
        faces.append((top, n_axial * n_radial + i, n_axial * n_radial + j))
        faces.append((bottom, j, i))
    return np.array(points, dtype=np.float64), np.array(faces, dtype=np.int64)


def cone_mesh(radius: float, height: float, n_radial: int):
    points = []
    for i in range(n_radial):
        angle = 2.0 * math.pi * i / n_radial
        points.append((radius * math.cos(angle), radius * math.sin(angle), -height / 2.0))
    apex = len(points)
    points.append((0.0, 0.0, height / 2.0))
    centre = len(points)
    points.append((0.0, 0.0, -height / 2.0))
    faces = []
    for i in range(n_radial):
        j = (i + 1) % n_radial
        faces.append((apex, i, j))
        faces.append((centre, j, i))
    return np.array(points, dtype=np.float64), np.array(faces, dtype=np.int64)


# ---------------------------------------------------------------------------
# independent measures
# ---------------------------------------------------------------------------
def heron_area(points: np.ndarray, faces: np.ndarray) -> float:
    """Total area by Heron's formula -- a different formula from the ladder's."""
    total = 0.0
    for face in faces:
        a = points[face[0]]
        b = points[face[1]]
        c = points[face[2]]
        la = math.dist(b, c)
        lb = math.dist(c, a)
        lc = math.dist(a, b)
        s = 0.5 * (la + lb + lc)
        area = s * (s - la) * (s - lb) * (s - lc)
        total += math.sqrt(area) if area > 0.0 else 0.0
    return total


def lateral_mask(geometry: str, points: np.ndarray, faces: np.ndarray) -> np.ndarray:
    if geometry in ("sphere", "torus"):
        return np.ones(len(faces), dtype=bool)
    if geometry == "cylinder":
        z = points[:, 2]
        return (z[faces].max(axis=1) - z[faces].min(axis=1)) > 1.0e-12
    if geometry == "cone":
        apex = int(np.argmax(points[:, 2]))
        return np.isin(faces, apex).any(axis=1)
    raise ValueError(geometry)


def surface_deviation(geometry: str, points: np.ndarray, params: dict) -> float:
    """Max distance of the vertices from the exact analytic surface."""
    if geometry == "sphere":
        r = params["r"]
        return float(np.abs(np.linalg.norm(points, axis=1) - r).max())
    if geometry == "torus":
        R, r = params["R"], params["r"]
        rho = np.hypot(points[:, 0], points[:, 1])
        return float(np.abs(np.hypot(rho - R, points[:, 2]) - r).max())
    if geometry == "cylinder":
        r, h = params["r"], params["h"]
        rho = np.hypot(points[:, 0], points[:, 1])
        lateral = r - rho
        cap = h / 2.0 - np.abs(points[:, 2])
        return float(np.minimum(lateral, cap).max())
    if geometry == "cone":
        r, h = params["r"], params["h"]
        rho = np.hypot(points[:, 0], points[:, 1])
        z = points[:, 2]
        d = np.array([r, -h])
        w = np.stack([rho, z - h / 2.0], axis=1)
        t = np.clip((w @ d) / float(d @ d), 0.0, 1.0)
        lateral = np.linalg.norm(w - t[:, None] * d[None, :], axis=1)
        # the base is a filled disc: a vertex above it is closest to the disc
        # only when it is over the disc, otherwise to the rim
        over = rho <= r
        base = np.where(over, np.abs(z + h / 2.0), np.hypot(rho - r, z + h / 2.0))
        return float(np.maximum(np.minimum(lateral, base), 0.0).max())
    raise ValueError(geometry)


def closed_form(geometry: str, params: dict) -> dict:
    """The four closed forms, written out again in this file."""
    if geometry == "sphere":
        r = params["r"]
        area = 4.0 * math.pi * r**2
        return {"total": area, "lateral": area}
    if geometry == "torus":
        R, r = params["R"], params["r"]
        area = 4.0 * math.pi**2 * R * r
        return {"total": area, "lateral": area}
    if geometry == "cylinder":
        r, h = params["r"], params["h"]
        lateral = 2.0 * math.pi * r * h
        return {"total": lateral + 2.0 * math.pi * r**2, "lateral": lateral}
    if geometry == "cone":
        r, h = params["r"], params["h"]
        lateral = math.pi * r * math.sqrt(r**2 + h**2)
        return {"total": lateral + math.pi * r**2, "lateral": lateral}
    raise ValueError(geometry)


#: Which ladder level the independent check rebuilds.  The torus is checked
#: one level below the finest because the finest one is 131072 faces and the
#: independent Heron sum is pure Python; the statement made here is about the
#: implementation agreeing, not about the finest level.
CHECK_LEVEL = {"sphere": 5, "torus": 3, "cylinder": 4, "cone": 4}


def main() -> int:
    document = json.loads(DATA.read_text())
    rows = document["ladder"]
    summaries = {item["geometry"]: item for item in document["summaries"]}
    results = []

    for geometry, level_index in CHECK_LEVEL.items():
        params = document["geometry_specs"][geometry]["params"]
        recorded = [
            row
            for row in rows
            if row["geometry"] == geometry and row["level"] == level_index
        ][0]
        # the recorded row carries the refinement parameter of its level, so
        # the independent builder is driven by the artifact and not by an
        # assumption about how the levels are numbered
        refinement = int(recorded["refinement_parameter"])
        if geometry == "sphere":
            points, faces = icosphere(params["r"], level_index)
        elif geometry == "torus":
            points, faces = torus_mesh(params["R"], params["r"], refinement, refinement)
        elif geometry == "cylinder":
            n_axial = max(1, int(round(refinement * params["h"] / (2.0 * math.pi * params["r"]))))
            points, faces = cylinder_mesh(params["r"], params["h"], refinement, n_axial)
        elif geometry == "cone":
            points, faces = cone_mesh(params["r"], params["h"], refinement)
        else:
            raise ValueError(geometry)

        mask = lateral_mask(geometry, points, faces)
        area_total = heron_area(points, faces)
        area_lateral = heron_area(points, faces[mask])
        reference = closed_form(geometry, params)
        deviation = surface_deviation(geometry, points, params)

        total_rel = abs(area_total - recorded["area_total_m2"]) / abs(recorded["area_total_m2"])
        lateral_rel = abs(area_lateral - recorded["area_lateral_m2"]) / abs(recorded["area_lateral_m2"])
        ref_total_rel = abs(reference["total"] - recorded["area_total_reference_m2"]) / abs(
            recorded["area_total_reference_m2"]
        )
        ref_lateral_rel = abs(reference["lateral"] - recorded["area_lateral_reference_m2"]) / abs(
            recorded["area_lateral_reference_m2"]
        )
        ok = bool(
            total_rel <= AREA_TOLERANCE
            and lateral_rel <= AREA_TOLERANCE
            and ref_total_rel <= REFERENCE_TOLERANCE
            and ref_lateral_rel <= REFERENCE_TOLERANCE
            and deviation <= SURFACE_TOLERANCE
        )
        results.append(
            {
                "geometry": geometry,
                "level": level_index,
                "label": recorded["label"],
                "faces_independent": int(len(faces)),
                "faces_recorded": int(recorded["faces"]),
                "area_total_independent_m2": area_total,
                "area_total_recorded_m2": recorded["area_total_m2"],
                "area_total_rel_diff": total_rel,
                "area_lateral_rel_diff": lateral_rel,
                "reference_total_rel_diff": ref_total_rel,
                "reference_lateral_rel_diff": ref_lateral_rel,
                "max_vertex_deviation_from_exact_surface": deviation,
                "verdict": "PASS" if ok else "FAIL",
            }
        )
        print(
            f"{geometry:<9} {recorded['label']:<22} "
            f"total rel diff {total_rel:.3e}  lateral {lateral_rel:.3e}  "
            f"surface deviation {deviation:.3e}  {'PASS' if ok else 'FAIL'}"
        )

    document_out = {
        "schema": "tensorcad.surface_ladder.independent_check/1",
        "mission_id": 30391,
        "independence": "this file imports no TensorCAD code; meshes, areas and references are rebuilt here",
        "area_tolerance": AREA_TOLERANCE,
        "reference_tolerance": REFERENCE_TOLERANCE,
        "surface_tolerance": SURFACE_TOLERANCE,
        "results": results,
        "verdict": "PASS" if all(item["verdict"] == "PASS" for item in results) else "FAIL",
        "artifact_sha256": hashlib.sha256(DATA.read_bytes()).hexdigest(),
    }
    OUT.write_text(json.dumps(document_out, indent=2, ensure_ascii=False) + "\n")
    print(f"verdict: {document_out['verdict']}")
    return 0 if document_out["verdict"] == "PASS" else 1


if __name__ == "__main__":
    sys.exit(main())
