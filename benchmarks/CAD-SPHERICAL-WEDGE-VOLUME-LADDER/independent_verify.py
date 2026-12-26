#!/usr/bin/env python3
"""Independent re-verification for CAD-SPHERICAL-WEDGE-VOLUME-LADDER (m35409).

Deliberately shares NO code with run.py / tensorcad.mesh_volume /
tensorcad.mesh_xval:

* the wedge mesh is rebuilt here from scratch (own vertex/face construction);
* the volume is integrated with an own divergence-theorem (signed-tet)
  implementation and cross-checked by Monte Carlo point-in-body counting;
* the area is summed from own triangle areas;
* the references are re-derived three ways:
    R1  closed forms  V=(2/3) theta r^3,  A=2 theta r^2 + pi r^2
    R2  numerical: composite Simpson on the sector cross-section area
        (theta/2)(r^2-z^2) over z in [-r, r]
    R3  Monte Carlo volume in the bounding cube (independent of R1/R2)
  plus a fine independent surface quadrature for the curved lune.

Output: independent_verify.json with all numbers (zero hand-copy).
"""
from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np

R = 1.0
THETA = math.pi / 2.0
LADDER = [(12, 8), (24, 16), (48, 32)]


# ---------------------------------------------------------------------------
# own mesh construction (independent of tensorcad.mesh_xval.spherical_wedge)
# ---------------------------------------------------------------------------
def build_wedge_mesh(r: float, theta: float, n_polar: int, n_dihedral: int):
    """Own construction: poles + grid + centre; curved patch + two cut fans."""
    pts = [(0.0, 0.0, r), (0.0, 0.0, -r)]  # 0=N, 1=S
    a = np.linspace(0.0, math.pi, n_polar + 1)
    p = np.linspace(0.0, theta, n_dihedral + 1)

    def gid(i: int, j: int) -> int:
        return 2 + (i - 1) * (n_dihedral + 1) + j

    for i in range(1, n_polar):
        sa, ca = math.sin(a[i]), math.cos(a[i])
        for j in range(n_dihedral + 1):
            cp, sp = math.cos(p[j]), math.sin(p[j])
            pts.append((r * sa * cp, r * sa * sp, r * ca))
    c = len(pts)
    pts.append((0.0, 0.0, 0.0))

    F = []
    for j in range(n_dihedral):  # north fan
        F.append((0, gid(1, j), gid(1, j + 1)))
    for i in range(1, n_polar - 1):  # bands
        for j in range(n_dihedral):
            v0, v1 = gid(i, j), gid(i, j + 1)
            v2, v3 = gid(i + 1, j + 1), gid(i + 1, j)
            F.append((v0, v2, v1))
            F.append((v0, v3, v2))
    for j in range(n_dihedral):  # south fan
        F.append((gid(n_polar - 1, j), 1, gid(n_polar - 1, j + 1)))
    for k in range(n_polar):  # cut face phi=0, fan from centre
        q0 = 0 if k == 0 else (1 if k == n_polar else gid(k, 0))
        q1 = 0 if k + 1 == 0 else (1 if k + 1 == n_polar else gid(k + 1, 0))
        F.append((c, q1, q0))
    for k in range(n_polar):  # cut face phi=theta
        q0 = 0 if k == 0 else (1 if k == n_polar else gid(k, n_dihedral))
        q1 = 0 if k + 1 == 0 else (1 if k + 1 == n_polar else gid(k + 1, n_dihedral))
        F.append((c, q0, q1))
    return np.array(pts, dtype=np.float64), np.array(F, dtype=np.int64)


def own_volume(pts: np.ndarray, faces: np.ndarray) -> float:
    """Divergence theorem: V = (1/6) sum_tri (v0 . (v1 x v2)), origin inside."""
    t = pts[faces]
    return float(np.einsum("ij,ij->i", t[:, 0], np.cross(t[:, 1], t[:, 2])).sum()) / 6.0


def own_area(pts: np.ndarray, faces: np.ndarray) -> float:
    t = pts[faces]
    return float(0.5 * np.linalg.norm(np.cross(t[:, 1] - t[:, 0], t[:, 2] - t[:, 0]), axis=1).sum())


def own_watertight(faces: np.ndarray) -> bool:
    """Edge-pairing check: every directed edge has exactly one opposite."""
    edges = {}
    for f in faces:
        for u, v in ((f[0], f[1]), (f[1], f[2]), (f[2], f[0])):
            edges[(u, v)] = edges.get((u, v), 0) + 1
    for (u, v), n in edges.items():
        if n != 1 or edges.get((v, u), 0) != 1:
            return False
    return True


# ---------------------------------------------------------------------------
# references, three independent routes
# ---------------------------------------------------------------------------
def ref_volume_closed(r: float, theta: float) -> float:
    return (2.0 / 3.0) * theta * r**3


def ref_volume_simpson(r: float, theta: float, n: int = 1 << 20) -> float:
    z = np.linspace(-r, r, n + 1)
    f = (theta / 2.0) * (r * r - z * z)
    dz = 2.0 * r / n
    return float(dz / 3.0 * (f[0] + f[-1] + 4.0 * f[1:-1:2].sum() + 2.0 * f[2:-2:2].sum()))


def ref_volume_monte_carlo(r: float, theta: float, n: int = 40_000_000, seed: int = 35409) -> float:
    # numpy Generator with fixed seed (independent of repo code)
    gen = np.random.default_rng(seed)
    inside = 0
    chunk = 2_000_000
    done = 0
    while done < n:
        m = min(chunk, n - done)
        x = gen.uniform(-r, r, m)
        y = gen.uniform(-r, r, m)
        z = gen.uniform(-r, r, m)
        on_sphere = x * x + y * y + z * z <= r * r
        ang = np.arctan2(y, x)
        in_wedge = (ang >= 0.0) & (ang <= theta)
        inside += int((on_sphere & in_wedge).sum())
        done += m
    return inside / n * (2.0 * r) ** 3


def ref_area_curved_gl(r: float, theta: float, m: int = 200) -> float:
    """2-D Gauss-Legendre of r^2 sin(a) da dphi (own quadrature, own nodes)."""
    g, w = np.polynomial.legendre.leggauss(m)
    a = 0.5 * math.pi * (1.0 + g)
    wa = 0.5 * math.pi * w
    p = 0.5 * theta * (1.0 + g)
    wp = 0.5 * theta * w
    return float(np.sum(wa * np.sin(a)) * np.sum(wp) * r * r)


def ref_area_total_closed(r: float, theta: float) -> float:
    return 2.0 * theta * r * r + math.pi * r * r


# ---------------------------------------------------------------------------
def main() -> None:
    out = Path(__file__).resolve().parent
    ref_v = {
        "closed_form_2_3_theta_r3": ref_volume_closed(R, THETA),
        "simpson_sector_cross_sections": ref_volume_simpson(R, THETA),
        "monte_carlo_n40M_seed35409": ref_volume_monte_carlo(R, THETA),
        "exact_pi_over_3": math.pi / 3.0,
    }
    ref_a = {
        "closed_form_2theta_r2_plus_pi_r2": ref_area_total_closed(R, THETA),
        "curved_gl_plus_2_half_disks": ref_area_curved_gl(R, THETA) + math.pi * R * R,
        "exact_2_pi": 2.0 * math.pi,
    }
    v0 = ref_v["closed_form_2_3_theta_r3"]
    a0 = ref_a["closed_form_2theta_r2_plus_pi_r2"]

    ladder = []
    for npol, ndih in LADDER:
        pts, faces = build_wedge_mesh(R, THETA, npol, ndih)
        v = own_volume(pts, faces)
        ar = own_area(pts, faces)
        wt = own_watertight(faces)
        # vertex-on-sphere check (inscribed polyhedron property)
        d = np.linalg.norm(pts, axis=1)
        on_sphere = np.allclose(d[d > 1e-12], R, atol=1e-12)
        ladder.append({
            "rung": f"{npol}x{ndih}",
            "n_polar": npol,
            "n_dihedral": ndih,
            "vertices": int(len(pts)),
            "faces": int(len(faces)),
            "watertight_own_check": wt,
            "all_vertices_on_sphere_or_centre": bool(on_sphere),
            "volume_own": v,
            "total_area_own": ar,
            "rel_error_volume_own": (v - v0) / v0,
            "rel_error_total_area_own": (ar - a0) / a0,
        })

    # compare against the committed verdict.json got values
    verdict = json.loads((out / "verdict.json").read_text())
    comparison = []
    for row in ladder:
        g = verdict["got"][row["rung"]]
        comparison.append({
            "rung": row["rung"],
            "volume": {"own": row["volume_own"], "verdict": g["volume"],
                       "abs_diff": abs(row["volume_own"] - g["volume"])},
            "total_surface_area": {"own": row["total_area_own"],
                                   "verdict": g["total_surface_area"],
                                   "abs_diff": abs(row["total_area_own"] - g["total_surface_area"])},
        })

    result = {
        "mission_id": "m35409",
        "case": "CAD-SPHERICAL-WEDGE-VOLUME-LADDER",
        "params": {"r": R, "theta": THETA, "ladder": LADDER},
        "ref_volume_routes": ref_v,
        "ref_area_routes": ref_a,
        "ref_volume_max_pairwise_rel_diff": max(
            abs(ref_v[x] - ref_v[y]) / v0 for x in ref_v for y in ref_v if x < y
        ),
        "ref_area_max_pairwise_rel_diff": max(
            abs(ref_a[x] - ref_a[y]) / a0 for x in ref_a for y in ref_a if x < y
        ),
        "ladder_own": ladder,
        "own_vs_verdict_got": comparison,
        "max_abs_diff_own_vs_verdict_volume": max(c["volume"]["abs_diff"] for c in comparison),
        "max_abs_diff_own_vs_verdict_area": max(c["total_surface_area"]["abs_diff"] for c in comparison),
    }
    (out / "independent_verify.json").write_text(json.dumps(result, indent=2))
    print(json.dumps({
        "ref_volume_routes": {k: f"{v:.12f}" for k, v in ref_v.items()},
        "ref_area_routes": {k: f"{v:.12f}" for k, v in ref_a.items()},
        "max_abs_diff_own_vs_verdict_volume": result["max_abs_diff_own_vs_verdict_volume"],
        "max_abs_diff_own_vs_verdict_area": result["max_abs_diff_own_vs_verdict_area"],
        "finest_own_rel_err_volume": ladder[-1]["rel_error_volume_own"],
        "finest_own_rel_err_area": ladder[-1]["rel_error_total_area_own"],
    }, indent=2))


if __name__ == "__main__":
    main()
