#!/usr/bin/env python3
"""Independent recomputation for the CAD-CONICAL-SHELL-AREA audit.

This script deliberately does not import TensorCAD or the subject runner.  It
rebuilds the specified triangular frustum from the ticket parameters, sums
triangle areas with scalar vector algebra, and evaluates the MathWorld closed
form directly.  Its purpose is to test the subject's reported ``got`` and
``rel_error`` rather than to reuse the subject's implementation.
"""
from __future__ import annotations

import json
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
DOC = ROOT / "docs" / "m33237"
CASE = ROOT / "benchmarks" / "CAD-CONICAL-SHELL-AREA" / "case.json"
RERUN = DOC / "rerun_results.json"
SOURCE = DOC / "ref_source_mathworld.json"

EXPECTED = {
    "R_m": 1.0,
    "h_m": 1.0,
    "r_m": 0.5,
    "grid": [65, 33],
    "convergence_ladder": [[33, 17], [65, 33], [129, 65]],
}
EXPECTED_TOL = 0.02
TICKET_REF = 5.263789084341391


def sub(a, b):
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def cross(a, b):
    return (
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    )


def norm(a):
    return math.sqrt(a[0] * a[0] + a[1] * a[1] + a[2] * a[2])


def tri_area(points, face):
    a, b, c = (points[i] for i in face)
    return 0.5 * norm(cross(sub(b, a), sub(c, a)))


def build_frustum(R, r, h, nr, na):
    """Build the same ring/quad/cap topology described by the case contract."""
    if nr < 3 or na < 1:
        raise ValueError("invalid grid")
    theta = [2.0 * math.pi * i / nr for i in range(nr)]
    ct = [math.cos(t) for t in theta]
    st = [math.sin(t) for t in theta]
    points = []
    for iz in range(na + 1):
        z = h * iz / na
        rho = R + (r - R) * iz / na
        for x, y in zip(ct, st):
            points.append((rho * x, rho * y, z))
    top_idx = len(points)
    points.append((0.0, 0.0, h))
    bot_idx = len(points)
    points.append((0.0, 0.0, 0.0))

    faces = []
    for iz in range(na):
        for it in range(nr):
            itn = (it + 1) % nr
            v0 = iz * nr + it
            v1 = iz * nr + itn
            v2 = (iz + 1) * nr + itn
            v3 = (iz + 1) * nr + it
            faces.append((v0, v1, v2))
            faces.append((v0, v2, v3))
    top_start = na * nr
    for it in range(nr):
        itn = (it + 1) % nr
        faces.append((top_idx, top_start + it, top_start + itn))
    for it in range(nr):
        itn = (it + 1) % nr
        faces.append((bot_idx, itn, it))
    return points, faces


def lateral_mask(points, faces):
    # Same geometric definition as the contract: cap faces are z-planar.
    return [
        not all(abs(points[i][2] - points[face[0]][2]) <= 1.0e-14 for i in face)
        for face in faces
    ]


def area(points, faces, mask=None):
    if mask is None:
        return math.fsum(tri_area(points, f) for f in faces)
    return math.fsum(tri_area(points, f) for f, keep in zip(faces, mask) if keep)


def volume(points, faces):
    # Independent scalar divergence-theorem sum, used only as a cross-check.
    terms = []
    for face in faces:
        a, b, c = (points[i] for i in face)
        bc = cross(b, c)
        terms.append((a[0] * bc[0] + a[1] * bc[1] + a[2] * bc[2]) / 6.0)
    return math.fsum(terms)


def main():
    case = json.loads(CASE.read_text())
    rerun = json.loads(RERUN.read_text())
    source = json.loads(SOURCE.read_text())
    p = case["params"]

    config_matches = all(p[k] == v for k, v in EXPECTED.items())
    tol = float(case["tolerance"]["rel_tol"])
    R, r, h = float(p["R_m"]), float(p["r_m"]), float(p["h_m"])

    # MathWorld, "Conical Frustum", equations (1)-(3).
    slant = math.sqrt((R - r) ** 2 + h**2)
    ref = math.pi * (R + r) * slant
    ref_volume = math.pi * h * (R * R + R * r + r * r) / 3.0

    points, faces = build_frustum(R, r, h, *p["grid"])
    mask = lateral_mask(points, faces)
    got = area(points, faces, mask)
    got_total = area(points, faces)
    got_volume = volume(points, faces)
    rel = (got - ref) / ref

    ladder = []
    for nr, na in p["convergence_ladder"]:
        pts, fs = build_frustum(R, r, h, nr, na)
        m = lateral_mask(pts, fs)
        val = area(pts, fs, m)
        ladder.append({
            "n_radial": nr,
            "n_axial": na,
            "triangles": len(fs),
            "side_triangles": sum(m),
            "lateral_area": val,
            "rel_error": (val - ref) / ref,
            "abs_rel_error": abs((val - ref) / ref),
        })
    orders = []
    for lo, hi in zip(ladder, ladder[1:]):
        orders.append(math.log(lo["abs_rel_error"] / hi["abs_rel_error"]) / math.log(2.0))

    subject_got = float(rerun["got"]["lateral_surface_area"])
    subject_rel = float(rerun["rel_error"]["lateral_surface_area"])
    subject_ref = float(rerun["ref"]["lateral_surface_area"])
    deltas = {
        "got_minus_subject": got - subject_got,
        "rel_minus_subject": rel - subject_rel,
        "ref_minus_subject": ref - subject_ref,
    }
    match = max(abs(deltas["got_minus_subject"]), abs(deltas["rel_minus_subject"]), abs(deltas["ref_minus_subject"])) <= 1.0e-12
    source_match = (
        source["http_status"] == 200
        and source["title"].startswith("Conical Frustum")
        and "A = pi(R_1+R_2)s" in source["quote"]
        and "sqrt((R_1-R_2)^2+h^2)" in source["quote"]
    )
    ticket_ref_rel = (TICKET_REF - ref) / ref
    verdict = "PASS" if (
        config_matches
        and tol == EXPECTED_TOL
        and source_match
        and match
        and abs(rel) <= tol
    ) else "FAIL"

    out = {
        "mission_id": "m33237",
        "subject_mission_id": "m33228",
        "verdict": verdict,
        "independence": "No import of tensorcad or benchmarks/CAD-CONICAL-SHELL-AREA/run.py; scalar mesh reconstruction and scalar vector area sum.",
        "config_check": {
            "expected": EXPECTED,
            "case_params": p,
            "matches_ticket": config_matches,
            "tolerance": tol,
            "tolerance_matches_ticket": tol == EXPECTED_TOL,
        },
        "ref_check": {
            "formula": "A = pi*(R+r)*sqrt(h^2+(R-r)^2)",
            "value": ref,
            "slant_height": slant,
            "source": source,
            "source_matches_formula": source_match,
            "ticket_design_value": TICKET_REF,
            "ticket_design_value_rel_error": ticket_ref_rel,
            "ticket_design_value_consistent_with_its_slant_height": abs(TICKET_REF - ref) / ref <= 1.0e-12,
        },
        "rerun_got": {
            "lateral_surface_area": got,
            "total_surface_area": got_total,
            "volume": got_volume,
            "triangles": len(faces),
            "side_triangles": sum(mask),
        },
        "rel_error": {
            "lateral_surface_area": rel,
            "volume": (got_volume - ref_volume) / ref_volume,
        },
        "tolerance": {"rel_tol": tol, "quantity": "lateral_surface_area"},
        "gate": {"abs_rel_error": abs(rel), "pass": abs(rel) <= tol},
        "subject_rerun_comparison": {
            "subject_got": subject_got,
            "subject_rel_error": subject_rel,
            "subject_ref": subject_ref,
            "deltas": deltas,
            "match_within_1e_12": match,
        },
        "convergence_ladder": ladder,
        "observed_order_vs_2x_refinement": orders,
        "checks_not_run": [
            "No second geometry kernel (OpenCASCADE/Gmsh) mesh was generated; the audit independently rebuilds the specified triangle topology but does not validate a B-rep route.",
            "No invalid-input fuzzing of the subject runner was performed because this review is scoped to the fixed benchmark contract.",
        ],
    }
    (DOC / "independent_recompute.json").write_text(json.dumps(out, indent=2) + "\n")
    print(json.dumps(out, indent=2))
    return 0 if verdict == "PASS" else 1


if __name__ == "__main__":
    raise SystemExit(main())
