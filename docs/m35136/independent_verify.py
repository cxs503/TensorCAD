#!/usr/bin/env python3
"""Independent re-verification of CAD-FILLET-SOLID-VOLUME (mission m35136, R1 review).

Independence chain (deliberately does NOT reuse tensorcad.mesh.total_signed_volume
nor tensorcad.fillet.FilletSolid.volume_exact / .volume_mesh):

  ref  <- textbook closed form  V = (w*h - (4-pi)*r^2) * L
         + independent dense Green's-theorem quadrature of the filleted section
  got  <- my own divergence-theorem sum over the module's mesh triangles
         + my own watertightness / edge-manifold check

Only tensorcad.fillet is used to *build* the geometry (the implementation under
test); every number reported here is computed by code written for this review.
"""

import json
import math
import sys

sys.path.insert(0, "/root/tp-agent/work/m35136")

from tensorcad.fillet import fillet_solid, rectangle_section  # noqa: E402

W, H, L, R = 2.0, 1.0, 4.0, 0.25
RINGS = [8, 16, 32]
REF = 7.785398163397448  # from case.json (m35125)


# ---------------------------------------------------------------- my own math
def my_mesh_volume(mesh):
    """Divergence theorem: V = sum_faces a.(b x c)/6, written from scratch."""
    verts = mesh.vertices
    total = 0.0
    for f in mesh.faces:
        ax, ay, az = verts[f[0]]
        bx, by, bz = verts[f[1]]
        cx, cy, cz = verts[f[2]]
        total += (
            ax * (by * cz - bz * cy)
            + ay * (bz * cx - bx * cz)
            + az * (bx * cy - by * cx)
        )
    return total / 6.0


def my_watertight(mesh):
    """My own edge-count check: every undirected edge shared by exactly 2 faces."""
    counts = {}
    for f in mesh.faces:
        for i in range(3):
            e = tuple(sorted((f[i], f[(i + 1) % 3])))
            counts[e] = counts.get(e, 0) + 1
    bad = {e: c for e, c in counts.items() if c != 2}
    return len(bad) == 0, len(bad), len(counts), len(mesh.faces)


def closed_form_volume(w, h, L, r):
    """Textbook: rounded-rectangle area = w*h - (4-pi)*r^2 (four corners, each
    removes (1 - pi/4)*r^2).  V = A * L for a constant section."""
    return (w * h - (4.0 - math.pi) * r * r) * L


def green_area_dense(w, h, r, n_arc=20000):
    """Independent area of the filleted rectangle via Green's theorem on a
    densely sampled boundary (chords so fine the error is ~1e-9 relative).
    Boundary (CCW): 4 straight runs + 4 quarter arcs, each arc sampled with
    n_arc points.  This uses no closed form at all."""
    pts = []
    # corner arc centres for a rectangle [0,w]x[0,h] with CCW orientation
    # (corners at (0,0),(w,0),(w,h),(0,h)); arc from tangent point to tangent point
    def arc(cu, cv, a0, a1, n):
        for k in range(n + 1):
            a = a0 + (a1 - a0) * k / n
            pts.append((cu + r * math.cos(a), cv + r * math.sin(a)))

    # bottom edge: (r,0) -> (w-r,0); corner (w,0): centre (w-r, r), angle -pi/2 -> 0
    pts.append((r, 0.0))
    pts.append((w - r, 0.0))
    arc(w - r, r, -math.pi / 2, 0.0, n_arc)
    # right edge: (w, r) -> (w, h-r); corner (w,h): centre (w-r, h-r), 0 -> pi/2
    pts.append((w, r))
    pts.append((w, h - r))
    arc(w - r, h - r, 0.0, math.pi / 2, n_arc)
    # top edge: (w-r, h) -> (r, h); corner (0,h): centre (r, h-r), pi/2 -> pi
    pts.append((w - r, h))
    pts.append((r, h))
    arc(r, h - r, math.pi / 2, math.pi, n_arc)
    # left edge: (0, h-r) -> (0, r); corner (0,0): centre (r, r), pi -> 3pi/2
    pts.append((0.0, h - r))
    pts.append((0.0, r))
    arc(r, r, math.pi, 1.5 * math.pi, n_arc)

    area = 0.0
    n = len(pts)
    for i in range(n):
        u0, v0 = pts[i]
        u1, v1 = pts[(i + 1) % n]
        area += u0 * v1 - u1 * v0
    return area / 2.0


def main():
    out = {
        "params": {"w": W, "h": H, "L": L, "r": R, "rungs": RINGS},
        "ref_case_json": REF,
    }

    # --- reference side -------------------------------------------------
    v_cf = closed_form_volume(W, H, L, R)
    a_dense = green_area_dense(W, H, R)
    v_dense = a_dense * L
    out["ref_check"] = {
        "closed_form_textbook": v_cf,
        "dense_green_quadrature_area": a_dense,
        "dense_green_quadrature_volume": v_dense,
        "ref_vs_closed_form_rel": abs(REF - v_cf) / v_cf,
        "ref_vs_dense_rel": abs(REF - v_dense) / v_dense,
        "closed_form_vs_dense_rel": abs(v_cf - v_dense) / v_dense,
    }

    # --- got side -------------------------------------------------------
    rows = []
    for n in RINGS:
        solid = fillet_solid(rectangle_section(W, H), L, R, arc_points=n)
        wm, nbad, nedges, nfaces = my_watertight(solid.mesh)
        v_mine = my_mesh_volume(solid.mesh)
        rows.append({
            "arc_points": n,
            "mesh_watertight": wm,
            "bad_edges": nbad,
            "n_edges": nedges,
            "n_faces": nfaces,
            "volume_my_divergence": v_mine,
            "volume_module_reported": solid.volume_mesh,
            "my_vs_module_rel": abs(v_mine - solid.volume_mesh) / v_mine,
            "rel_error_vs_ref": abs(v_mine - REF) / REF,
            "rel_error_vs_my_closed_form": abs(v_mine - v_cf) / v_cf,
        })
    out["rungs"] = rows

    errs = [r["rel_error_vs_ref"] for r in rows]
    out["monotone_decrease"] = all(errs[i] > errs[i + 1] for i in range(len(errs) - 1))
    out["finest_rel_error"] = errs[-1]
    out["tolerance"] = 1e-4
    out["pass_tolerance"] = errs[-1] <= 1e-4
    out["verdict_independent"] = (
        "PASS"
        if (out["pass_tolerance"] and out["monotone_decrease"]
            and all(r["mesh_watertight"] for r in rows)
            and out["ref_check"]["ref_vs_closed_form_rel"] < 1e-12)
        else "FAIL"
    )

    with open("/root/tp-agent/work/m35136/docs/m35136/independent_verify.json", "w") as f:
        json.dump(out, f, indent=2)
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
