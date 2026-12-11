#!/usr/bin/env python3
"""Independent re-computation for the R1 audit (mission m31585).

Deliberately shares NO code with run.py / mesh_volume.py:

* volume: hand-rolled divergence-theorem loop (no einsum, no numpy cross);
* reference: Gauss-Legendre quadrature of pi*r(z)^2 dz (n=400), a third route
  independent of both the closed form and the composite-Simpson route used by
  the benchmark;
* area: hand-rolled triangle-area loop vs Gauss-Legendre surface integral;
* geometry: every vertex must lie on r(z)=R*sqrt(z/H) (curved surface) or on
  the base disc z=H (mesh generator is verified, not trusted).

Writes audit_recompute_m31585.json next to this file.
"""
from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import numpy as np

_REPO_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(_REPO_ROOT))

from tensorcad.mesh_volume import paraboloid_mesh  # mesh generator under test

R, H = 1.0, 2.0
GRIDS = [(32, 16), (64, 32), (128, 64)]
TOL = 0.02


def _py(o):
    if isinstance(o, dict):
        return {k: _py(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [_py(v) for v in o]
    if hasattr(o, "item"):
        return o.item()
    return o


def gauss_legendre_volume(n: int = 400) -> float:
    """V = int_0^H pi r(z)^2 dz, r(z)=R*sqrt(z/H), via n-point Gauss-Legendre."""
    x, w = np.polynomial.legendre.leggauss(n)
    z = 0.5 * H * (x + 1.0)
    r2 = (R * np.sqrt(z / H)) ** 2
    return float(0.5 * H * np.sum(w * math.pi * r2))


def gauss_legendre_side_area(n: int = 400) -> float:
    """Curved side A = int_0^H 2 pi r(z) sqrt(1 + r'(z)^2) dz, r' = R^2/(2 r H)."""
    x, w = np.polynomial.legendre.leggauss(n)
    z = 0.5 * H * (x + 1.0)
    r = R * np.sqrt(z / H)
    drdz = R * R / (2.0 * r * H)
    return float(0.5 * H * np.sum(w * 2.0 * math.pi * r * np.sqrt(1.0 + drdz * drdz)))


def my_divergence_volume(pts: np.ndarray, faces: np.ndarray) -> float:
    """V = 1/6 sum_f a . (b x c), pure-python loop (independent implementation)."""
    total = 0.0
    for f in faces:
        a = pts[f[0]]
        b = pts[f[1]]
        c = pts[f[2]]
        bx, by, bz = float(b[0]), float(b[1]), float(b[2])
        cx, cy, cz = float(c[0]), float(c[1]), float(c[2])
        total += (float(a[0]) * (by * cz - bz * cy)
                  + float(a[1]) * (bz * cx - bx * cz)
                  + float(a[2]) * (bx * cy - by * cx))
    return total / 6.0


def my_triangle_area(pts: np.ndarray, faces: np.ndarray) -> float:
    total = 0.0
    for f in faces:
        a, b, c = pts[f[0]], pts[f[1]], pts[f[2]]
        ux, uy, uz = float(b[0] - a[0]), float(b[1] - a[1]), float(b[2] - a[2])
        vx, vy, vz = float(c[0] - a[0]), float(c[1] - a[1]), float(c[2] - a[2])
        total += 0.5 * math.sqrt((uy * vz - uz * vy) ** 2
                                 + (uz * vx - ux * vz) ** 2
                                 + (ux * vy - uy * vx) ** 2)
    return total


def main() -> None:
    ref_gl = gauss_legendre_volume()
    ref_closed = 0.5 * math.pi * R * R * H
    ref_case = 3.141592653589793  # value in case.json / task spec
    ref_area_gl = gauss_legendre_side_area() + math.pi * R * R  # side + base disc

    out = {
        "mission_id": "m31585",
        "case": "CAD-PARABOLOID-VOLUME-LADDER",
        "reference": {
            "gauss_legendre_n400": ref_gl,
            "closed_form_0_5_pi_R2_H": ref_closed,
            "case_json_value": ref_case,
            "gl_vs_closed_rel_diff": abs(ref_gl - ref_closed) / ref_closed,
            "case_vs_closed_rel_diff": abs(ref_case - ref_closed) / ref_closed,
            "area_gl_side_plus_base": ref_area_gl,
        },
        "rungs": [],
    }

    for na, nc in GRIDS:
        mesh = paraboloid_mesh(R, H, n_axial=na, n_circumferential=nc)
        pts, faces = mesh.points, mesh.faces

        # geometry verification of the generator (independent of its code)
        curved = pts[faces].reshape(-1, 3)
        z = curved[:, 2]
        r = np.hypot(curved[:, 0], curved[:, 1])
        curved_mask = z < H - 1e-9          # curved-surface vertices
        base_mask = ~curved_mask            # base-disc vertices (z == H)
        max_geom_dev = float(np.abs(r[curved_mask] - R * np.sqrt(z[curved_mask] / H)).max())
        base_ok = bool(base_mask.any() and np.all(np.abs(z[base_mask] - H) < 1e-12)
                       and np.all(r[base_mask] <= R + 1e-12))
        apex_ok = bool(np.any(z < 1e-12))

        vol = my_divergence_volume(pts, faces)
        area = my_triangle_area(pts, faces)
        out["rungs"].append({
            "grid": f"{na}x{nc}",
            "faces": int(faces.shape[0]),
            "got_volume": vol,
            "got_area": area,
            "rel_error_volume": (vol - ref_closed) / ref_closed,
            "rel_error_area": (area - ref_area_gl) / ref_area_gl,
            "max_vertex_dev_from_paraboloid": max_geom_dev,
            "base_disc_at_z_H": base_ok,
            "apex_at_z_0": apex_ok,
        })

    # compare against the benchmark's own rerun results
    bench = json.loads((_REPO_ROOT / "runs/case_cad_paraboloid_volume_ladder/results.json").read_text())
    for rung in out["rungs"]:
        key = rung["grid"]
        b = bench["got"][key]
        rung["bench_volume"] = b["volume"]
        rung["bench_area"] = b["area"]
        rung["my_vs_bench_vol_rel_diff"] = abs(rung["got_volume"] - b["volume"]) / b["volume"]
        rung["my_vs_bench_area_rel_diff"] = abs(rung["got_area"] - b["area"]) / b["area"]

    finest = out["rungs"][-1]
    out["gate"] = {
        "finest_abs_rel_error_volume": abs(finest["rel_error_volume"]),
        "tolerance": TOL,
        "pass": abs(finest["rel_error_volume"]) <= TOL,
        "monotonic_abs_err": all(
            out["rungs"][i]["rel_error_volume"] < 0
            and abs(out["rungs"][i]["rel_error_volume"]) > abs(out["rungs"][i + 1]["rel_error_volume"])
            for i in range(len(out["rungs"]) - 1)
        ),
    }

    dest = Path(__file__).resolve().parent / "audit_recompute_m31585.json"
    dest.write_text(json.dumps(_py(out), indent=2))
    print(json.dumps(_py(out), indent=2))


if __name__ == "__main__":
    main()
