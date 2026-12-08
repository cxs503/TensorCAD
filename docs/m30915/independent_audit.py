#!/usr/bin/env python3
"""m30915 independent re-audit of CAD-ELLIPSOID-SURFACE-LADDER.

All code here is written from scratch for this audit; it shares NO code with
tensorcad/ (no imports from tensorcad). Two independent questions:

1. REF: is 13.984244729192397 m^2 the exact surface area of the triaxial
   ellipsoid (a=1.5, b=1.0, c=0.7)?
   - Route A: 2D Gauss-Legendre quadrature of |r_th x r_ph| (numpy leggauss, n=256)
   - Route B: scipy.integrate.dblquad (adaptive, different algorithm)
   - Route C: mpmath quad, 50-digit working precision
   - Validator: Route A applied to oblate spheroid a=b=1.5, c=1.0 must hit the
     elementary closed form 2*pi*a^2*(1 + (1-e^2)/e*atanh(e)) to ~1e-12.

2. GOT: recompute the 6-rung mesh areas with my own icosphere construction
   (canonical golden-ratio icosahedron, midpoint subdivision + renormalize,
   axis scaling) and compare against the rerun's got values.
"""
import json
import math

import numpy as np

A, B, C = 1.5, 1.0, 0.7
SPEC_REF = 13.984244729192397
SPEC_TOL = 0.02


# ---------------------------------------------------------------- ref routes
def area_element(th, ph, a, b, c):
    """|r_th x r_ph| for r(th,ph) = (a sin th cos ph, b sin th sin ph, c cos th)."""
    s, co = math.sin(th), math.cos(th)
    cp, sp = math.cos(ph), math.sin(ph)
    x = a * b * s * co
    y = b * c * s * s * cp
    z = a * c * s * s * sp
    return math.sqrt(x * x + y * y + z * z)


def ref_route_a(a, b, c, n=256):
    """2D Gauss-Legendre quadrature, tensor product, order n x n."""
    x, w = np.polynomial.legendre.leggauss(n)
    th = 0.5 * math.pi * (x + 1.0)          # map [-1,1] -> [0,pi]
    ph = math.pi * (x + 1.0)                # map [-1,1] -> [0,2pi]
    TH, PH = np.meshgrid(th, ph, indexing="ij")
    st, ct = np.sin(TH), np.cos(TH)
    cp, sp = np.cos(PH), np.sin(PH)
    integrand = np.sqrt((a * b * st * ct) ** 2
                        + (b * c * st * st * cp) ** 2
                        + (a * c * st * st * sp) ** 2)
    return float(0.5 * math.pi * math.pi * np.sum(w[:, None] * w[None, :] * integrand))


def ref_route_b(a, b, c):
    """scipy adaptive double quadrature (different algorithm family)."""
    from scipy.integrate import dblquad
    val, _err = dblquad(
        lambda ph, th: area_element(th, ph, a, b, c),
        0.0, math.pi, lambda th: 0.0, lambda th: 2.0 * math.pi, epsabs=1e-12, epsrel=1e-12)
    return val


def ref_route_c(a, b, c):
    """mpmath high-precision adaptive quadrature."""
    import mpmath as mp
    mp.mp.dps = 50
    f = lambda th, ph: mp.sqrt((a * b * mp.sin(th) * mp.cos(th)) ** 2
                               + (b * c * mp.sin(th) ** 2 * mp.cos(ph)) ** 2
                               + (a * c * mp.sin(th) ** 2 * mp.sin(ph)) ** 2)
    return float(mp.quad(f, [0, mp.pi], [0, 2 * mp.pi]))


def oblate_closed_form(a, c):
    """Oblate spheroid (a=b) elementary closed form."""
    e2 = 1.0 - c * c / (a * a)
    e = math.sqrt(e2)
    return 2.0 * math.pi * a * a * (1.0 + (1.0 - e2) / e * math.atanh(e))


# ---------------------------------------------------------------- got route
def my_icosphere(subdivisions):
    """Canonical icosphere, written from scratch for this audit."""
    t = (1.0 + math.sqrt(5.0)) / 2.0
    verts = [(-1, t, 0), (1, t, 0), (-1, -t, 0), (1, -t, 0),
             (0, -1, t), (0, 1, t), (0, -1, -t), (0, 1, -t),
             (t, 0, -1), (t, 0, 1), (-t, 0, -1), (-t, 0, 1)]
    faces = [(0, 11, 5), (0, 5, 1), (0, 1, 7), (0, 7, 10), (0, 10, 11),
             (1, 5, 9), (5, 11, 4), (11, 10, 2), (10, 7, 6), (7, 1, 8),
             (3, 9, 4), (3, 4, 2), (3, 2, 6), (3, 6, 8), (3, 8, 9),
             (4, 9, 5), (2, 4, 11), (6, 2, 10), (8, 6, 7), (9, 8, 1)]
    P = [np.array(v, dtype=float) / np.linalg.norm(v) for v in verts]
    F = list(faces)
    for _ in range(subdivisions):
        cache = {}

        def mid(i, j):
            key = (min(i, j), max(i, j))
            if key not in cache:
                m = (P[i] + P[j]) / 2.0
                P.append(m / np.linalg.norm(m))
                cache[key] = len(P) - 1
            return cache[key]

        nf = []
        for a_, b_, c_ in F:
            ab, bc, ca = mid(a_, b_), mid(b_, c_), mid(c_, a_)
            nf += [(a_, ab, ca), (b_, bc, ab), (c_, ca, bc), (ab, bc, ca)]
        F = nf
    return np.array(P), np.array(F)


def my_mesh_area(level, a, b, c):
    P, F = my_icosphere(level)
    P = P * np.array([a, b, c])
    v0, v1, v2 = P[F[:, 0]], P[F[:, 1]], P[F[:, 2]]
    return float(0.5 * np.sum(np.linalg.norm(np.cross(v1 - v0, v2 - v0), axis=1)))


def main():
    out = {}

    # --- ref
    ra = ref_route_a(A, B, C, 256)
    rb = ref_route_b(A, B, C)
    rc = ref_route_c(A, B, C)
    ob_mine = ref_route_a(1.5, 1.5, 1.0, 256)
    ob_cf = oblate_closed_form(1.5, 1.0)
    out["ref"] = {
        "route_a_gl256": ra,
        "route_b_dblquad": rb,
        "route_c_mpmath50": rc,
        "max_pairwise_rel_diff": max(abs(ra - rb), abs(ra - rc), abs(rb - rc)) / ra,
        "oblate_validator": {
            "my_gl_on_oblate": ob_mine,
            "closed_form": ob_cf,
            "rel_diff": abs(ob_mine - ob_cf) / ob_cf,
        },
        "spec_ref": SPEC_REF,
        "rel_diff_vs_spec": {
            "route_a": abs(ra - SPEC_REF) / SPEC_REF,
            "route_b": abs(rb - SPEC_REF) / SPEC_REF,
            "route_c": abs(rc - SPEC_REF) / SPEC_REF,
        },
    }

    # --- got (my own mesh) vs rerun got
    rerun = json.load(open("runs/case_cad_ellipsoid_surface_ladder/results.json"))
    got_cmp = {}
    for lvl in range(6):
        mine = my_mesh_area(lvl, A, B, C)
        theirs = rerun["got"][str(lvl)]["surface_area"]
        got_cmp[str(lvl)] = {
            "my_area": mine,
            "rerun_area": theirs,
            "rel_diff": abs(mine - theirs) / theirs,
        }
    out["got"] = got_cmp

    # --- rel_error at finest level, computed by me
    g5 = rerun["got"]["5"]["surface_area"]
    out["finest"] = {
        "rerun_got": g5,
        "my_got": got_cmp["5"]["my_area"],
        "ref": SPEC_REF,
        "rel_error_rerun": (g5 - SPEC_REF) / SPEC_REF,
        "rel_error_mine": (got_cmp["5"]["my_area"] - SPEC_REF) / SPEC_REF,
        "tol": SPEC_TOL,
        "pass": abs((g5 - SPEC_REF) / SPEC_REF) <= SPEC_TOL,
    }

    # --- monotonicity check on rerun got
    areas = [rerun["got"][str(l)]["surface_area"] for l in range(6)]
    out["monotonic_increasing"] = all(b > a for a, b in zip(areas, areas[1:]))
    out["all_errors_negative"] = all(x < SPEC_REF for x in areas)

    json.dump(out, open("docs/m30915/independent_audit.json", "w"), indent=1)
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
