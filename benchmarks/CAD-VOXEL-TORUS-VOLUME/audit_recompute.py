#!/usr/bin/env python3
"""Independent recompute for the m32608 R1 audit of CAD-VOXEL-TORUS-VOLUME.

Deliberately shares NO code path with run.py / tensorcad.voxel_solid:

1. Reference value: numerical quadrature of the Pappus integral
   V = ∫∫_D 2*pi*sqrt(x^2+y^2) dA over the generating disk
   D = {(x,y): (x-R)^2 + y^2 <= r^2} (midpoint rule, N x N grid).
   This is independent of the closed form 2*pi^2*R*r^2 and of
   tensorcad.mesh_volume.analytic_torus_volume.

2. Voxel volume: direct cell-centre test against the *analytic* torus
   surface  (sqrt(cx^2+cy^2) - R)^2 + cz^2 <= r^2  on the same grid
   (same lo/shape/actual spacing) that solid_lattice used for rungs 1
   and 3.  No ray casting, no parity fill, no mesh, no spatial index.

3. rel_error computed here from the values above and the spec ref.

Writes audit_recompute.json next to this file.
"""
from __future__ import annotations

import json
import math
import sys
import time
from pathlib import Path

import numpy as np

_REPO_ROOT = Path(__file__).resolve().parents[2]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))

R = 2.0
r = 0.8
SPEC_REF = 25.266187266788762
REL_TOL = 0.02


def ref_quadrature(n: int = 4000) -> tuple[float, float]:
    """Midpoint-rule quadrature of the shell-method integral for the torus.

    The generating disk D = {(x,y): (x-R)^2 + y^2 <= r^2} is revolved about
    the y-axis; a point (x,y) sweeps a circle of radius x (distance to the
    axis), so  V = ∫∫_D 2*pi*x dA.  (NOT 2*pi*sqrt(x^2+y^2) -- that is the
    distance to the origin, a different axis.)  Independent of the closed
    form 2*pi^2*R*r^2 and of tensorcad.mesh_volume.analytic_torus_volume.
    Returns (V, rel_err_vs_closed_form)."""
    x0, x1 = R - r, R + r
    y0, y1 = -r, r
    dx = (x1 - x0) / n
    dy = (y1 - y0) / n
    xs = x0 + (np.arange(n) + 0.5) * dx
    ys = y0 + (np.arange(n) + 0.5) * dy
    X, Y = np.meshgrid(xs, ys, indexing="ij")
    inside = (X - R) ** 2 + Y ** 2 <= r * r
    vol = float(np.sum(2.0 * math.pi * X[inside]) * dx * dy)
    closed = 2.0 * math.pi ** 2 * R * r ** 2
    return vol, abs(vol - closed) / closed


def voxel_direct(shape: tuple[int, int, int], spacing: tuple[float, float, float],
                 lo: tuple[float, float, float]) -> tuple[float, int, int]:
    """Direct cell-centre occupancy test vs the analytic torus surface."""
    nx, ny, nz = shape
    sx, sy, sz = spacing
    cx = lo[0] + (np.arange(nx) + 0.5) * sx
    cy = lo[1] + (np.arange(ny) + 0.5) * sy
    cz = lo[2] + (np.arange(nz) + 0.5) * sz
    # chunk over z to bound memory
    total = 0
    for k0 in range(0, nz, 16):
        k1 = min(k0 + 16, nz)
        C, Y = np.meshgrid(cx, cy, indexing="ij")
        rad2 = C ** 2 + Y ** 2
        for k in range(k0, k1):
            z = cz[k]
            total += int(np.sum((np.sqrt(rad2) - R) ** 2 + z * z <= r * r))
    cell_vol = sx * sy * sz
    return total * cell_vol, total, nx * ny * nz


def main() -> int:
    # mesh bounds (spec mesh, same generator as run.py)
    from tensorcad.mesh_volume import torus_mesh
    tri = torus_mesh(major=R, minor=r, nu=128, nv=64)
    pts = np.asarray(tri.points, dtype=float)
    lo = tuple(float(v) for v in pts.min(axis=0))
    hi = tuple(float(v) for v in pts.max(axis=0))
    print(f"mesh bounds lo={lo} hi={hi}")

    # grid shapes/actual spacings exactly as reported by the rerun (results.json)
    grids = {
        "rung1_spacing_0.0583": ((96, 96, 27), (0.05833333333333333, 0.05833333333333333, 0.05925925925925926)),
        "rung3_spacing_0.0146": ((384, 384, 110), (0.014583333333333332, 0.014583333333333332, 0.014545454545454545)),
    }

    t0 = time.perf_counter()
    ref_num, ref_num_vs_closed = ref_quadrature(4000)
    closed = 2.0 * math.pi ** 2 * R * r ** 2
    print(f"ref quadrature (N=4000): {ref_num!r} m^3; closed form {closed!r}; "
          f"rel diff {ref_num_vs_closed:.3e}; spec ref {SPEC_REF!r}; "
          f"quadrature-vs-spec rel {abs(ref_num - SPEC_REF) / SPEC_REF:.3e}")

    out = {
        "R_m": R, "r_m": r,
        "ref": {
            "spec_value": SPEC_REF,
            "closed_form_2pi2Rr2": closed,
            "closed_form_vs_spec_rel": abs(closed - SPEC_REF) / SPEC_REF,
            "quadrature_N4000": ref_num,
            "quadrature_vs_closed_form_rel": ref_num_vs_closed,
            "quadrature_vs_spec_rel": abs(ref_num - SPEC_REF) / SPEC_REF,
        },
        "voxel_direct_analytic_surface": {},
    }
    for name, (shape, spacing) in grids.items():
        t1 = time.perf_counter()
        vol, solid, cells = voxel_direct(shape, spacing, lo)
        rel = (vol - SPEC_REF) / SPEC_REF
        out["voxel_direct_analytic_surface"][name] = {
            "shape": list(shape),
            "solid_cells": solid,
            "cells": cells,
            "volume_m3": vol,
            "rel_error_vs_spec": rel,
            "abs_rel_error": abs(rel),
            "seconds": time.perf_counter() - t1,
        }
        print(f"{name}: V={vol!r} m^3 rel={rel:+.6e} ({time.perf_counter() - t1:.1f} s)")

    out["seconds_total"] = time.perf_counter() - t0
    out_path = Path(__file__).resolve().parent / "audit_recompute.json"
    out_path.write_text(json.dumps(out, indent=2) + "\n")
    print(f"wrote {out_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
