#!/usr/bin/env python3
"""Independent re-verification of BENCH-CAD-HYPERBOLOID-VOLUME-LADDER (m35390).

Independence:
- reference volume: closed form re-derived here + 2001-node Gauss-Legendre
  quadrature of A(z)=pi*a^2*(1+(z/c)^2) (independent of the 400-node check
  cited in case.json)
- reference area: Gauss-Legendre quadrature of the lateral integrand
  (independent of the 8000-node trapezoid cited in case.json) + closed-form caps
- mesh volume: hand-rolled divergence-theorem sum (independent of
  tensorcad.mesh_volume) + trimesh if importable
- mesh area: hand-rolled 0.5*|cross| sum
"""
import json, math, sys
import numpy as np
from pathlib import Path

_REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(_REPO))
from tensorcad.mesh_xval import hyperboloid  # only the mesh GENERATOR is reused

a, c, h = 1.0, 1.5, 2.0
grids = [[16, 24], [32, 48], [64, 96]]

# ---- reference volume ------------------------------------------------------
V_closed = 2.0 * math.pi * a * a * h * (1.0 + h * h / (3.0 * c * c))
n = 2001
x, w = np.polynomial.legendre.leggauss(n)
z = h * x                         # map [-1,1] -> [-h,h]
A = math.pi * a * a * (1.0 + (z / c) ** 2)
V_gl = float(h * np.sum(w * A))
print(f"V_closed={V_closed!r}  V_gauss2001={V_gl!r}  rel_diff={abs(V_gl-V_closed)/V_closed:.3e}")

# ---- reference area --------------------------------------------------------
def lat_integrand(z):
    rz = a * math.sqrt(1.0 + (z / c) ** 2)
    drdz = a * z / (c * c * math.sqrt(1.0 + (z / c) ** 2))
    return 2.0 * math.pi * rz * math.sqrt(1.0 + drdz ** 2)

z2 = h * x
lat_gl = float(h * np.sum(w * np.array([lat_integrand(t) for t in z2])))
r_h = a * math.sqrt(1.0 + (h / c) ** 2)
caps = 2.0 * math.pi * r_h * r_h
A_total = lat_gl + caps
print(f"A_lateral_gl={lat_gl!r}  caps={caps!r}  A_total={A_total!r}")

# ---- independent mesh measurement ------------------------------------------
def div_volume(pts, faces):
    p0 = pts[faces[:, 0]]; p1 = pts[faces[:, 1]]; p2 = pts[faces[:, 2]]
    return float(np.einsum("ij,ij->i", p0, np.cross(p1, p2)).sum() / 6.0)

def tri_area(pts, faces):
    p0 = pts[faces[:, 0]]; p1 = pts[faces[:, 1]]; p2 = pts[faces[:, 2]]
    return float(0.5 * np.linalg.norm(np.cross(p1 - p0, p2 - p0), axis=1).sum())

def open_edges(faces):
    e = np.vstack([faces[:, [0, 1]], faces[:, [1, 2]], faces[:, [2, 0]]])
    e = np.sort(e, axis=1)
    u, cnt = np.unique(e, axis=0, return_counts=True)
    return int((cnt != 2).sum())

try:
    import trimesh
    HAVE_TRIMESH = True
except Exception:
    HAVE_TRIMESH = False
print("trimesh available:", HAVE_TRIMESH)

out = {"ref": {"volume_closed": V_closed, "volume_gauss2001": V_gl,
               "area_gauss2001": A_total, "area_lateral_gl": lat_gl, "area_caps": caps},
       "case_json_ref": {"volume": 20.013108756201646, "area": 50.99440810729425},
       "rungs": []}
for na, nc in grids:
    m = hyperboloid(a, c, h, n_axial=na, n_circumferential=nc)
    V = div_volume(m.points, m.faces)
    Ar = tri_area(m.points, m.faces)
    oe = open_edges(m.faces)
    row = {"grid": [na, nc], "faces": len(m.faces), "open_edges": oe,
           "vol_divergence": V, "area_tri": Ar,
           "vol_rel_err": (V - V_closed) / V_closed,
           "area_rel_err": (Ar - A_total) / A_total}
    if HAVE_TRIMESH:
        tm = trimesh.Trimesh(vertices=m.points, faces=m.faces, process=False)
        row["vol_trimesh"] = float(tm.volume)
        row["area_trimesh"] = float(tm.area)
        row["trimesh_watertight"] = bool(tm.is_watertight)
    out["rungs"].append(row)
    print(json.dumps(row))

# ref provenance check vs case.json
out["ref_check"] = {
    "volume_case_vs_closed": abs(20.013108756201646 - V_closed) / V_closed,
    "area_case_vs_gauss": abs(50.99440810729425 - A_total) / A_total,
}
print("ref_check:", json.dumps(out["ref_check"]))
out_path = _REPO / "runs" / "case_cad_hyperboloid_volume_ladder" / "audit_independent.json"
out_path.parent.mkdir(parents=True, exist_ok=True)
json.dump(out, open(out_path, "w"), indent=2)
print("WROTE", out_path)
