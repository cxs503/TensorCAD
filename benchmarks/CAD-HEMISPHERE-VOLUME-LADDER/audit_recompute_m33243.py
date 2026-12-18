#!/usr/bin/env python3
"""Independent recompute for CAD-HEMISPHERE-VOLUME-LADDER (audit mission m33243).

Independence: imports NOTHING from tensorcad. Every number is produced by code
written from the case spec alone:

  geometry   hemisphere r=1.0 m: spherical cap (theta 0..pi/2, n_lat+1 rows;
             phi 0..2pi, n_lon cols) + planar disk base (fan from center)
  volume     V = (1/6) * sum_tri a.(b x c)   (divergence theorem, own code)
  reference  (a) closed form (2/3)*pi*r^3
             (b) own composite Simpson of cross-section area pi*(r^2 - z^2)
                 on 200001 nodes (integrand quadratic in z -> exact to roundoff)
             (c) own Monte Carlo in bounding box [-r,r]^3, fixed seed
"""
import json, math
import numpy as np

R = 1.0
GRIDS = [(33, 17), (65, 33), (129, 65)]
CASE_REF = 2.0943951023931953
REPORTED_GOT = {"33x17": 2.077323469520384,
                "65x33": 2.089950679835591,
                "129x65": 2.093261445226663}

def build_hemisphere(r, n_lon, n_lat):
    th = np.linspace(0.0, math.pi / 2.0, n_lat + 1)
    ph = np.linspace(0.0, 2.0 * math.pi, n_lon, endpoint=False)
    TH, PH = np.meshgrid(th, ph, indexing='ij')
    x = r * np.sin(TH) * np.cos(PH)
    y = r * np.sin(TH) * np.sin(PH)
    z = r * np.cos(TH)
    pts = np.column_stack([x.ravel(), y.ravel(), z.ravel()])
    ncap = len(pts)
    faces = []
    for i in range(n_lat):
        for j in range(n_lon):
            i00 = i * n_lon + j
            i01 = i * n_lon + (j + 1) % n_lon
            i10 = (i + 1) * n_lon + j
            i11 = (i + 1) * n_lon + (j + 1) % n_lon
            faces.append([i00, i10, i01])
            faces.append([i01, i10, i11])
    c = ncap
    eq = n_lon * n_lat
    for j in range(n_lon):
        faces.append([c, eq + j, eq + (j + 1) % n_lon])
    pts = np.vstack([pts, [[0.0, 0.0, 0.0]]])
    return pts, np.array(faces)

def vol_div(pts, faces):
    a = pts[faces[:, 0]]; b = pts[faces[:, 1]]; c = pts[faces[:, 2]]
    return float(np.einsum('ij,ij->i', a, np.cross(b, c)).sum() / 6.0)

def ref_closed_form(r):
    return (2.0 / 3.0) * math.pi * r ** 3

def ref_simpson(r, n=200001):
    z = np.linspace(0.0, 1.0, n)
    f = math.pi * (r * r - z * z)
    h = z[1] - z[0]
    return float(h / 3.0 * (f[0] + f[-1] + 4.0 * f[1:-1:2].sum() + 2.0 * f[2:-2:2].sum()))

def ref_monte_carlo(r, seed=20261218, n=4_000_000):
    rng = np.random.default_rng(seed)
    u = rng.random((n, 3)) * 2.0 * r - r
    inside = (u[:, 0] ** 2 + u[:, 1] ** 2 + u[:, 2] ** 2 <= r * r) & (u[:, 2] >= 0.0)
    return float(inside.mean() * (2.0 * r) ** 3)

out = {}
ref_cf = ref_closed_form(R)
ref_sp = ref_simpson(R)
ref_mc = ref_monte_carlo(R)
out["ref"] = {
    "closed_form_2pi_r3_over_3": ref_cf,
    "simpson_200001_nodes": ref_sp,
    "monte_carlo_4M_seed20261218": ref_mc,
    "case_json_ref": CASE_REF,
    "case_json_vs_closed_form_rel": (CASE_REF - ref_cf) / ref_cf,
    "simpson_vs_closed_form_rel": (ref_sp - ref_cf) / ref_cf,
    "mc_vs_closed_form_rel": (ref_mc - ref_cf) / ref_cf,
}
out["grids"] = {}
for n_lon, n_lat in GRIDS:
    pts, faces = build_hemisphere(R, n_lon, n_lat)
    v = vol_div(pts, faces)
    out["grids"][f"{n_lon}x{n_lat}"] = {
        "n_vertices": int(len(pts)),
        "n_triangles": int(len(faces)),
        "volume_independent": v,
        "rel_error_vs_closed_form": abs(v - ref_cf) / ref_cf,
    }
out["agreement_with_reported_got"] = {
    k: out["grids"][k]["volume_independent"] - REPORTED_GOT[k] for k in REPORTED_GOT
}
print(json.dumps(out, indent=2))
with open("/tmp/m33243_independent_recompute.json", "w") as f:
    json.dump(out, f, indent=2)
