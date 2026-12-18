#!/usr/bin/env python3
"""Independent re-verification of CAD-PRISM-VOLUME-CONSERVATION (audit m33233).

Fully standalone: NO tensorcad imports.  Rebuilds both meshes (fan and strip
side-quad triangulations) from scratch, computes the divergence-theorem
volume with an independent implementation, checks the reference value at
50-digit precision, and cross-checks the volume with an independent
grid-integration (point-in-polyhedron) method.

Writes independent_check.json next to this file.
"""
from __future__ import annotations

import json
import math
from pathlib import Path

OUT = Path(__file__).resolve().parent / "independent_check.json"

# ---------------- geometry (from case.json params) ----------------
a = 1.0          # base side, m
h = 2.0          # extrusion height along +x, m
case_ref = 0.8660254037844386
rel_tol = 0.02

# equilateral-triangle section (y, z), CCW viewed from +x
sec = [(0.0, 0.0), (a / 2.0, a * math.sqrt(3.0) / 2.0), (-a / 2.0, a * math.sqrt(3.0) / 2.0)]
near = [(0.0, y, z) for (y, z) in sec]
far = [(h, y, z) for (y, z) in sec]
verts = near + far  # 0,1,2 near ; 3,4,5 far


def tri_vol(p, q, r) -> float:
    """Signed tetrahedron volume with the origin: p . (q x r) / 6."""
    return (p[0] * (q[1] * r[2] - q[2] * r[1])
            + p[1] * (q[2] * r[0] - q[0] * r[2])
            + p[2] * (q[0] * r[1] - q[1] * r[0])) / 6.0


def mesh_volume(faces) -> float:
    return sum(tri_vol(verts[i], verts[j], verts[k]) for (i, j, k) in faces)


def side_faces(diag: str):
    """Side-quad triangulation. diag='ac' -> (a,b,c)+(a,c,d) [fan/prism_mesh];
    diag='bd' -> (a,b,d)+(b,c,d) [strip]."""
    faces = []
    for i in range(3):
        n = (i + 1) % 3
        A, B = i, n          # near edge
        C, D = 3 + n, 3 + i  # far edge
        if diag == "ac":
            faces += [(A, B, C), (A, C, D)]
        else:
            faces += [(A, B, D), (B, C, D)]
    return faces


# caps: far (3,4,5) outward +x ; near (0,2,1) outward -x  (same in both schemes)
caps = [(3, 4, 5), (0, 2, 1)]

V_fan = mesh_volume(side_faces("ac") + caps)
V_strip = mesh_volume(side_faces("bd") + caps)

# ---------------- reference value, independent derivations ----------------
# 1) closed form V = (sqrt(3)/4) a^2 h at 50-digit precision
try:
    from mpmath import mp, sqrt
    mp.dps = 50
    ref_hp = sqrt(3) / 4 * a**2 * h
    ref_hp_str = str(ref_hp)
    have_mpmath = True
except ImportError:
    ref_hp = math.sqrt(3) / 4 * a**2 * h
    ref_hp_str = repr(ref_hp)
    have_mpmath = False

# 2) shoelace area of the actual section vertices * h
twice = 0.0
for i in range(3):
    y0, z0 = sec[i]
    y1, z1 = sec[(i + 1) % 3]
    twice += y0 * z1 - y1 * z0
V_shoelace = 0.5 * twice * h

# 3) base * height / 2 * h  (area = 1/2 * base * tri-height)
V_baseh = 0.5 * a * (a * math.sqrt(3.0) / 2.0) * h

# ---------------- independent numerical cross-check ----------------
# grid integration: count sample points inside the prism (x in [0,h],
# (y,z) inside the triangle) on a fine grid; volume = count * cell volume.
N = 400  # per axis in yz; x is exact (prism is translation-invariant in x)
# triangle: keel (apex) at (y,z)=(0,0), top edge at z=zmax from y=-a/2..a/2.
# at height z the half-width is (a/2)*(z/zmax).
zmax = a * math.sqrt(3.0) / 2.0
ny = nz = N
dy = a / ny
dz = zmax / nz
inside = 0
for j in range(ny):
    y = -a / 2.0 + (j + 0.5) * dy
    for k in range(nz):
        z = (k + 0.5) * dz
        if abs(y) <= (a / 2.0) * (z / zmax):  # inside equilateral triangle
            inside += 1
V_grid = inside * dy * dz * h
rel_grid = abs(V_grid - V_fan) / abs(V_fan)

# ---------------- verdict ----------------
rel_fan = abs(V_fan - case_ref) / abs(case_ref)
rel_strip = abs(V_strip - case_ref) / abs(case_ref)
rel_inv = abs(V_fan - V_strip) / abs(case_ref)
rel_ref_hp = abs(float(ref_hp) - case_ref) / abs(case_ref)

result = {
    "audit_mission": 33233,
    "case": "CAD-PRISM-VOLUME-CONSERVATION",
    "independent_of_tensorcad": True,
    "got": {
        "volume_fan_m3": V_fan,
        "volume_strip_m3": V_strip,
        "volume_grid_integration_m3": V_grid,
    },
    "reference": {
        "case_ref_m3": case_ref,
        "closed_form_50dp": ref_hp_str,
        "shoelace_section_times_h_m3": V_shoelace,
        "base_height_over_2_times_h_m3": V_baseh,
        "rel_case_ref_vs_50dp": rel_ref_hp,
        "mpmath_available": have_mpmath,
    },
    "rel_error": {
        "fan_vs_case_ref": rel_fan,
        "strip_vs_case_ref": rel_strip,
        "invariance_fan_vs_strip": rel_inv,
        "grid_vs_fan": rel_grid,
    },
    "checks": {
        "fan_within_tol": rel_fan <= rel_tol,
        "strip_within_tol": rel_strip <= rel_tol,
        "invariance_le_1e-10": rel_inv <= 1e-10,
        "case_ref_matches_50dp_le_1e-12": rel_ref_hp <= 1e-12,
        "grid_crosscheck_le_1pct": rel_grid <= 0.01,
    },
}
OUT.write_text(json.dumps(result, indent=2))
print(json.dumps(result, indent=2))
ok = all(result["checks"].values())
print("INDEPENDENT_CHECK:", "PASS" if ok else "FAIL")
