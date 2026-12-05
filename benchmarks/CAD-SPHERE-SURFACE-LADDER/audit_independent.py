#!/usr/bin/env python3
"""Independent R1 audit for BENCH-CAD-SPHERE-SURFACE-LADDER (m30374).

Recomputes, WITHOUT importing any tensorcad code:
  1. the UV-sphere meshes (own construction, same [n_theta, n_phi] spec),
  2. the triangle-area sum (own vectorised cross-product sum),
  3. the reference A = 4*pi*r^2 three independent ways:
       a) mpmath high-precision 4*pi,
       b) numerical surface integral  int_0^{2pi} int_0^pi r^2 sin(t) dt dphi,
       c) Archimedes circumscribed-cylinder lateral area 2*pi*r*(2r),
  4. rel_error per rung, monotonicity, and the O(h^2) order estimate.

Writes audit_independent.json. Exit 0 iff all cross-checks agree.
"""
from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import numpy as np

try:
    import mpmath as mp
    HAVE_MP = True
except ImportError:
    HAVE_MP = False

R = 1.0
GRIDS = [(32, 64), (64, 128), (128, 256)]
TOL = 0.02


def uv_sphere_independent(r: float, nt: int, np_: int):
    """Own UV-sphere construction (independent of tensorcad)."""
    verts = [(0.0, 0.0, r)]
    for i in range(1, nt):
        th = math.pi * i / nt
        st, ct = math.sin(th), math.cos(th)
        for k in range(np_):
            ph = 2.0 * math.pi * k / np_
            verts.append((r * st * math.cos(ph), r * st * math.sin(ph), r * ct))
    verts.append((0.0, 0.0, -r))
    south = len(verts) - 1
    faces = []
    for k in range(np_):
        k2 = (k + 1) % np_
        faces.append((0, 1 + k, 1 + k2))
    for i in range(1, nt - 1):
        base = 1 + (i - 1) * np_
        nxt = 1 + i * np_
        for k in range(np_):
            k2 = (k + 1) % np_
            a, b = base + k, base + k2
            c, d = nxt + k2, nxt + k
            faces.append((a, c, b))
            faces.append((a, d, c))
    last = 1 + (nt - 2) * np_
    for k in range(np_):
        k2 = (k + 1) % np_
        faces.append((south, last + k2, last + k))
    return np.array(verts), np.array(faces)


def tri_area_sum(verts, faces):
    a = verts[faces[:, 0]]
    b = verts[faces[:, 1]]
    c = verts[faces[:, 2]]
    return float(0.5 * np.linalg.norm(np.cross(b - a, c - a), axis=1).sum())


def ref_surface_integral(r: float) -> float:
    """Numerical double integral of the surface element r^2 sin(t) dt dphi."""
    # Gauss-Legendre 200x200 quadrature -- independent of any closed form.
    x_t, w_t = np.polynomial.legendre.leggauss(200)
    x_p, w_p = np.polynomial.legendre.leggauss(200)
    t = 0.5 * (math.pi * x_t + math.pi)          # map [-1,1] -> [0, pi]
    p = 0.5 * (2.0 * math.pi * x_p)               # map [-1,1] -> [0, 2pi]
    wt = 0.5 * math.pi * w_t
    wp = math.pi * w_p
    # integrand r^2 sin(t) is separable: (sum w_t r^2 sin t) * (sum w_p)
    return float((r * r * (wt * np.sin(t)).sum()) * wp.sum())


def main() -> int:
    out = Path(__file__).parent
    report: dict = {
        "mission_id": "m30374",
        "case": "CAD-SPHERE-SURFACE-LADDER",
        "r_m": R,
        "grids": GRIDS,
        "tolerance": TOL,
    }

    # ---- reference, three independent routes -------------------------------
    ref_closed = 4.0 * math.pi * R * R
    ref_arch = 2.0 * math.pi * R * (2.0 * R)
    ref_quad = ref_surface_integral(R)
    if HAVE_MP:
        mp.mp.dps = 50
        ref_mp = float(mp.mpf(4) * mp.pi * mp.mpf(R) ** 2)
    else:
        ref_mp = None
    report["ref"] = {
        "closed_4pi_r2": ref_closed,
        "archimedes_cylinder": ref_arch,
        "gauss_quadrature_surface_integral": ref_quad,
        "mpmath_50dps": ref_mp,
        "spec_value": 12.566370614359172,
        "max_pairwise_rel_diff": max(
            abs(a - b) / ref_closed
            for a in (ref_closed, ref_arch, ref_quad, ref_mp)
            for b in (ref_closed, ref_arch, ref_quad, ref_mp)
            if a is not None and b is not None
        ),
        "spec_matches_closed": abs(ref_closed - 12.566370614359172) < 1e-12,
    }

    # ---- per-rung independent measurement ----------------------------------
    rungs = []
    for rung, (nt, np_) in enumerate(GRIDS, start=1):
        verts, faces = uv_sphere_independent(R, nt, np_)
        area = tri_area_sum(verts, faces)
        # all vertices on the sphere? (inscribed-polyhedron premise)
        on_sphere = bool(np.allclose(np.linalg.norm(verts, axis=1), R, atol=1e-12))
        # watertight: every edge appears exactly twice
        from collections import Counter
        ec = Counter()
        for a, b, c in faces:
            for u, v in ((a, b), (b, c), (c, a)):
                ec[(min(u, v), max(u, v))] += 1
        watertight = all(v == 2 for v in ec.values()) and len(ec) == 3 * len(faces) // 2
        rel = (area - ref_closed) / ref_closed
        rungs.append({
            "rung": rung,
            "grid": [nt, np_],
            "triangles": int(len(faces)),
            "vertices": int(len(verts)),
            "surface_area": area,
            "rel_error": rel,
            "abs_rel_error": abs(rel),
            "all_vertices_on_sphere": on_sphere,
            "watertight_edge_count": watertight,
        })
    report["rungs"] = rungs

    errs = [r["abs_rel_error"] for r in rungs]
    report["monotonic_decreasing"] = all(errs[i] > errs[i + 1] for i in range(len(errs) - 1))
    report["finest_abs_rel_error"] = errs[-1]
    report["finest_within_tolerance"] = errs[-1] <= TOL

    # observed order vs mean edge length (independent h estimate)
    hs = []
    for r_ in rungs:
        nt, np_ = r_["grid"]
        # mean edge length recomputed from own mesh
        verts, faces = uv_sphere_independent(R, nt, np_)
        e = []
        for a, b, c in faces:
            for u, v in ((a, b), (b, c), (c, a)):
                e.append(np.linalg.norm(verts[u] - verts[v]))
        hs.append(float(np.mean(e)))
    log_h = np.log(hs)
    log_e = np.log(errs)
    A = np.vstack([log_h, np.ones_like(log_h)]).T
    slope = np.linalg.lstsq(A, log_e, rcond=None)[0][0]
    report["observed_order_vs_mean_h"] = float(slope)

    ok = (
        report["ref"]["spec_matches_closed"]
        and report["ref"]["max_pairwise_rel_diff"] < 1e-10
        and report["monotonic_decreasing"]
        and report["finest_within_tolerance"]
        and all(r["all_vertices_on_sphere"] and r["watertight_edge_count"] for r in rungs)
    )
    report["independent_verdict"] = "PASS" if ok else "FAIL"

    with open(out / "audit_independent.json", "w") as f:
        json.dump(report, f, indent=2)
    print(json.dumps(report, indent=2))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
