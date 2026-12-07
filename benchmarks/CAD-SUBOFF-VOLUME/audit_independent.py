#!/usr/bin/env python3
"""Independent R1 audit for BENCH-CAD-SUBOFF-VOLUME (mission m30568).

Independence rules honoured here:
  * The reference quadrature does NOT import tensorcad.suboff: the offset-table
    constants are re-declared below from the published source (Groves, Huang &
    Chang 1989, DTRC/SHD-1298-01) and integrated with a Simpson rule that the
    benchmark's own code path (trapezoid, 1e6 samples) does not use.
  * The mesh volume/area are recomputed with the divergence theorem (signed
    tetrahedra) and the flat triangle-area sum, independent of
    tensorcad.highorder.quadrature.mesh_area_and_volume.
  * The only repo code touched is the mesh *generation* (to_mesh +
    SuboffHullField), which is the object under test, not the measurement.
"""
import json
import math
import sys
from pathlib import Path

import numpy as np

# --------------------------------------------------------------------------- #
# 1. Reference values: independent Simpson quadrature of the published table
# --------------------------------------------------------------------------- #
L_FT = 14.291667
R_FT = 0.8333333
BOW_END = 3.333333
MID_END = 10.645833
STERN_END = 13.979167
C1, C2, EXP = 1.126395101, 0.442874707, 1.0 / 2.1
TAPER_R1, TAPER_K0, TAPER_K1 = 0.1175, 10.0, 44.6244
TAIL_C, TAIL_K, TAIL_SCALE = 44.733333, 3.2, 0.1175
FT = 0.3048  # international foot, exact


def r_frac(x_ft: float) -> float:
    """Normalised radius r(x)/R_max, four published segments (feet)."""
    if x_ft < BOW_END:
        t = 0.3 * x_ft - 1.0
        s = t * t
        f4 = s * s
        poly = C1 * x_ft * f4 + C2 * x_ft * x_ft * (s * t) + 1.0 - f4 * (1.2 * x_ft + 1.0)
        return max(poly, 0.0) ** EXP
    if x_ft <= MID_END:
        return 1.0
    if x_ft <= STERN_END:
        k = (STERN_END - x_ft) / 3.333333
        r1 = TAPER_R1
        poly = (
            r1 * r1
            + r1 * TAPER_K0 * k**2
            + (20.0 - 20.0 * r1 * r1 - 4.0 * r1 * TAPER_K0 - TAPER_K1 / 3.0) * k**3
            + (-45.0 + 45.0 * r1 * r1 + 6.0 * r1 * TAPER_K0 + TAPER_K1) * k**4
            + (36.0 - 36.0 * r1 * r1 - 4.0 * r1 * TAPER_K0 - TAPER_K1) * k**5
            + (-10.0 + 10.0 * r1 * r1 + r1 * TAPER_K0 + TAPER_K1 / 3.0) * k**6
        )
        return math.sqrt(max(poly, 0.0))
    return math.sqrt(max(1.0 - (TAIL_K * x_ft - TAIL_C) ** 2, 0.0)) * TAIL_SCALE


def simpson_ref(n_panels: int):
    """V = pi*int r^2 dx, A = 2*pi*int r ds, Simpson on n_panels (even)."""
    xs = np.linspace(0.0, L_FT, n_panels + 1)
    r = np.array([r_frac(x) for x in xs]) * R_FT * FT  # metres
    x = xs * FT
    h = x[1] - x[0]  # metres (xs is in feet; r is in metres)

    def simp(f):
        return h / 3.0 * (f[0] + f[-1] + 4.0 * f[1:-1:2].sum() + 2.0 * f[2:-1:2].sum())

    vol = math.pi * simp(r**2)
    drdx = np.gradient(r, x)
    area = 2.0 * math.pi * simp(r * np.sqrt(1.0 + drdx**2))
    return vol, area


# --------------------------------------------------------------------------- #
# 2. Mesh integration: divergence theorem, independent of the benchmark code
# --------------------------------------------------------------------------- #
def mesh_divergence_volume(vertices: np.ndarray, faces: np.ndarray):
    """V = (1/6) sum_tri det(v1, v2, v3); A = sum flat triangle areas."""
    v = vertices[faces]  # (ntri, 3, 3)
    vol = np.einsum("ij,ij->i", v[:, 0], np.cross(v[:, 1], v[:, 2])).sum() / 6.0
    area = 0.5 * np.linalg.norm(np.cross(v[:, 1] - v[:, 0], v[:, 2] - v[:, 0]), axis=1).sum()
    return abs(vol), float(area)


def main():
    base = Path(__file__).resolve().parent
    case = json.loads((base / "case.json").read_text())
    results = json.loads((base / "runs" / "results.json").read_text())
    ref_vol = case["ref"]["displacement_volume_m3"]
    ref_area = case["ref"]["wetted_area_m2"]

    # --- reference quadrature, three independent resolutions ---
    ref_runs = {}
    for n in (10_000, 100_000, 1_000_000):
        v, a = simpson_ref(n)
        ref_runs[f"simpson_n{n}"] = {"volume_m3": v, "wetted_area_m2": a}
    fine = ref_runs["simpson_n1000000"]

    # --- regenerate the finest mesh exactly as run.py does, measure it myself ---
    sys.path.insert(0, str(base.parent.parent))
    from tensorcad.geometry_field import to_mesh
    from tensorcad.suboff import SuboffHullField

    n_axial, n_radial = results[-1]["grid"]
    sampled = to_mesh(SuboffHullField(), resolution=(n_axial, n_radial, n_radial), validate=False)
    mesh = sampled.mesh
    verts = np.asarray(mesh.vertices, dtype=np.float64)
    faces = np.asarray(mesh.faces, dtype=np.int64)
    my_vol, my_area = mesh_divergence_volume(verts, faces)

    # --- compare against the rerun's numbers ---
    rerun = results[-1]
    out = {
        "reference_independent": {
            "method": "Simpson quadrature of the published offset table (constants re-declared from Groves et al. 1989; no tensorcad import)",
            "runs": ref_runs,
            "ref_used_by_benchmark": {"volume_m3": ref_vol, "wetted_area_m2": ref_area},
            "delta_vs_benchmark_ref": {
                "volume_m3": fine["volume_m3"] - ref_vol,
                "wetted_area_m2": fine["wetted_area_m2"] - ref_area,
            },
        },
        "mesh_independent": {
            "method": "divergence theorem (signed tetrahedra) + flat triangle areas on the regenerated finest mesh",
            "grid": rerun["grid"],
            "volume_m3": my_vol,
            "wetted_area_m2": my_area,
            "delta_vs_rerun": {
                "volume_m3": my_vol - rerun["volume_m3"],
                "wetted_area_m2": my_area - rerun["wetted_area_m2"],
            },
        },
        "rel_error_vs_ref": {
            "displacement_volume": abs(my_vol - ref_vol) / ref_vol,
            "wetted_area": abs(my_area - ref_area) / ref_area,
        },
        "tolerance": case["tolerance"],
    }
    (base / "audit_independent.json").write_text(json.dumps(out, indent=2))
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
