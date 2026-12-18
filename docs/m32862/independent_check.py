#!/usr/bin/env python3
"""Independent re-verification for CAD-ICOSA-VOLUME-EXACT (mission m32862, R1).

Deliberately independent of tensorcad's volume machinery:

1. Closed-form reference evaluated with mpmath at 50 digits (own code path),
   cross-checked against the tabulated edge=1 value 2.181694990624913
   (Wikipedia "Icosahedron": V = (5/12)(3+sqrt(5)) a^3,
   R = (a/4) sqrt(10+2 sqrt(5))).
2. Mesh regularity audit of the object under test (tensorcad icosphere,
   subdivisions=0): 12 vertices on the unit sphere, 20 faces, all 30 edges
   equal, all faces equilateral.
3. Volume by TWO own implementations (no tensorcad volume code):
   a. signed divergence-theorem sum  V = (1/6) sum v0.(v1 x v2)
      (requires consistent outward orientation -- checked separately);
   b. origin-tetrahedron absolute sum V = (1/6) sum |v0.(v1 x v2)|
      (orientation-agnostic, valid because the origin is interior).
4. Comparison of all routes against the 50-digit reference.

Writes docs/m32862/independent_check.json.
"""
from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import numpy as np
from mpmath import mp, mpf, sqrt

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

mp.dps = 50
R = mpf(1)

# ---------------------------------------------------------------- 1. reference
# closed form, own evaluation at 50 digits
edge = 4 * R / sqrt(10 + 2 * sqrt(5))
ref_mp = (mpf(5) / 12) * (3 + sqrt(5)) * edge**3
ref = float(ref_mp)

# cross-check: tabulated edge=1 volume (Wikipedia icosahedron)
ref_edge1 = float((mpf(5) / 12) * (3 + sqrt(5)))
# and the circumradius relation R = (a/4) sqrt(10+2 sqrt(5))
R_of_a1 = float((mpf(1) / 4) * sqrt(10 + 2 * sqrt(5)))
# consistency: ref_edge1 / R_of_a1^3 must equal ref (volume scales as a^3)
consistency = ref_edge1 / R_of_a1**3

# ---------------------------------------------------------------- 2. mesh audit
from tensorcad.mesh_xval import icosphere  # object under test: mesh generator only

mesh = icosphere(radius=1.0, subdivisions=0)
P = np.asarray(mesh.points, dtype=float)
F = np.asarray(mesh.faces, dtype=int)

n_v, n_f = len(P), len(F)
on_sphere = float(np.max(np.abs(np.linalg.norm(P, axis=1) - 1.0)))

# edge multiset from faces
edges = set()
for a, b, c in F:
    for x, y in ((a, b), (b, c), (c, a)):
        edges.add((min(x, y), max(x, y)))
L = np.array([np.linalg.norm(P[i] - P[j]) for i, j in sorted(edges)])
edge_spread = float(L.max() - L.min())
face_side_spread = float(
    max(np.linalg.norm(P[f[1]] - P[f[0]]) for f in F)
    - min(np.linalg.norm(P[f[1]] - P[f[0]]) for f in F)
)
# every vertex degree 5 (regular icosahedron: 5 edges per vertex)
deg = np.zeros(n_v, dtype=int)
for i, j in edges:
    deg[i] += 1
    deg[j] += 1

# ---------------------------------------------------------------- 3. own volume
V = P[F]  # (20, 3, 3)
cross = np.cross(V[:, 1], V[:, 2])
signed = np.einsum("ij,ij->i", V[:, 0], cross)
v_div_signed = float(signed.sum() / 6.0)          # needs outward orientation
v_tet_abs = float(np.abs(signed).sum() / 6.0)     # orientation-agnostic

# orientation audit: signed sum positive => outward (right-hand rule)
outward = v_div_signed > 0

# ---------------------------------------------------------------- 4. compare
def rel(x, y):
    return (x - y) / y

out = {
    "reference": {
        "closed_form_50d": str(ref_mp),
        "closed_form_float": ref,
        "case_json_ref": 2.5361507101204097,
        "ref_vs_case_json_abs_diff": abs(ref - 2.5361507101204097),
        "edge1_volume_50d": str(ref_edge1),
        "edge1_tabulated_wikipedia": 2.181694990624913,
        "edge1_abs_diff": abs(ref_edge1 - 2.181694990624913),
        "circumradius_of_edge1": R_of_a1,
        "circumradius_tabulated_wikipedia": 0.9510565162951535,
        "circumradius_abs_diff": abs(R_of_a1 - 0.9510565162951535),
        "scaling_consistency_ref_edge1_over_R_cubed": consistency,
        "scaling_consistency_abs_diff": abs(consistency - ref),
    },
    "mesh_audit": {
        "n_vertices": n_v,
        "n_faces": n_f,
        "n_edges": len(edges),
        "max_dev_from_unit_sphere": on_sphere,
        "edge_length_spread": edge_spread,
        "face_side_spread": face_side_spread,
        "vertex_degrees": [int(d) for d in deg],
        "is_regular_icosahedron": (
            n_v == 12 and n_f == 20 and len(edges) == 30
            and on_sphere < 1e-12 and edge_spread < 1e-12
            and all(d == 5 for d in deg)
        ),
    },
    "volume": {
        "own_divergence_signed": v_div_signed,
        "own_tet_abs": v_tet_abs,
        "orientation_outward": outward,
        "rel_own_div_vs_ref": rel(v_div_signed, ref),
        "rel_own_tet_vs_ref": rel(v_tet_abs, ref),
        "rel_own_div_vs_case_ref": rel(v_div_signed, 2.5361507101204097),
    },
}
out["gates"] = {
    "ref_matches_case_json": out["reference"]["ref_vs_case_json_abs_diff"] < 1e-12,
    "ref_matches_wikipedia_edge1": out["reference"]["edge1_abs_diff"] < 1e-12,
    "ref_matches_wikipedia_circumradius": out["reference"]["circumradius_abs_diff"] < 1e-12,
    "mesh_is_regular_icosahedron": out["mesh_audit"]["is_regular_icosahedron"],
    "own_div_within_1e-9_of_ref": abs(out["volume"]["rel_own_div_vs_ref"]) <= 1e-9,
    "own_tet_within_1e-9_of_ref": abs(out["volume"]["rel_own_tet_vs_ref"]) <= 1e-9,
}
out["verdict"] = "PASS" if all(out["gates"].values()) else "FAIL"

here = Path(__file__).resolve().parent
(here / "independent_check.json").write_text(json.dumps(out, indent=2) + "\n")
print(json.dumps(out, indent=2))
