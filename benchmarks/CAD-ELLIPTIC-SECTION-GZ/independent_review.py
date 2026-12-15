#!/usr/bin/env python3
"""Independent review of CAD-ELLIPTIC-SECTION-GZ (mission 32309, round 1).

This is a *separate* verification written by the independent reviewer (m32313),
deliberately NOT reusing the benchmark's own run.py internals:

1. Closed form re-derived from first principles (centroid of a half-ellipse cut by
   a line through the centre), no reference to tensorcad.elliptic_section.
2. Independent numerical reference by *direct 2-D integration* of the immersed
   half-ellipse region on a fine Cartesian grid (a completely different method
   from the benchmark's Gauss-Legendre arc quadrature).
3. Cross-check against the case.json reference values and the benchmark's own
   independent quadrature (read from runs/.../results.json).
"""
from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[2]
CASE = Path(__file__).resolve().parent / "case.json"
BENCH_RESULTS = REPO_ROOT / "runs" / "case_cad_elliptic_section_gz" / "results.json"

A, B, KG = 1.0, 0.5, 0.4
HEELS = (20.0, 40.0)


# ---------------------------------------------------------------------------
# 1. closed form, re-derived independently
# ---------------------------------------------------------------------------
def closed_kn(a: float, b: float, heel_deg: float) -> float:
    """KN(phi) = horizontal distance keel-vertical -> B-vertical, world frame.

    Derivation (independent): the immersed region is the half-ellipse on the side
    of the line n.(y,z)=0 through the centre, n = (-sin phi, cos phi).  Its centroid
    in the body frame is
        y_B = (4 a^2 / (3 pi)) sin(phi) / D,   z_B = -(4 b^2 / (3 pi)) cos(phi) / D,
        D = sqrt(a^2 sin^2(phi) + b^2 cos^2(phi))
    (standard half-ellipse centroid, verified below by direct 2-D integration).
    Rotating to the world frame (R_x(-phi)): y_B^w = y_B cos + z_B sin =
        (4/(3 pi)) (a^2 - b^2) sin cos / D.
    The keel (body (0,-b)) sits at world y = -b sin(phi), so
        KN = y_B^w - y_keel^w = b sin(phi) + (4/(3 pi)) (a^2 - b^2) sin cos / D.
    """
    phi = math.radians(heel_deg)
    s, c = math.sin(phi), math.cos(phi)
    D = math.sqrt(a * a * s * s + b * b * c * c)
    return b * s + (4.0 / (3.0 * math.pi)) * (a * a - b * b) * s * c / D


def closed_gz(a: float, b: float, heel_deg: float, kg: float) -> float:
    return closed_kn(a, b, heel_deg) - kg * math.sin(math.radians(heel_deg))


def closed_gm0(a: float, b: float, kg: float) -> float:
    """dGZ/dphi at upright: b - kg + (4/(3 pi)) (a^2 - b^2)/b (coupled-term slope)."""
    return b - kg + (4.0 / (3.0 * math.pi)) * (a * a - b * b) / b


# ---------------------------------------------------------------------------
# 2. independent numerical reference: direct 2-D grid integration (vectorised)
# ---------------------------------------------------------------------------
def grid_gz(a: float, b: float, kg: float, heel_deg: float, n: int = 4000) -> float:
    """GZ by direct 2-D integration of the immersed half-ellipse on a fine grid.

    The heeled body is the ellipse rotated by -phi (masthead -> +y).  The waterline
    is the horizontal line through the centre (half immersion + central symmetry),
    so the immersed region is the part of the *rotated* ellipse with z_w < 0
    (below the waterline).  We integrate the area and first moments of that region
    on a uniform grid over the bounding box, then GZ = y_B^w - y_G^w with
    y_G^w = (KG - b) sin(phi) (G at height KG above the keel; keel at body z = -b).
    """
    phi = math.radians(heel_deg)
    s, c = math.sin(phi), math.cos(phi)
    r = math.hypot(a, b)
    ys = np.linspace(-r, r, n)
    zs = np.linspace(-r, 0.0, n // 2 + 1)  # immersed side only (z_w < 0)
    dy = ys[1] - ys[0]
    dz = zs[1] - zs[0]
    # body coords of the grid: y = y_w c - z_w s, z = y_w s + z_w c
    YW, ZW = np.meshgrid(ys, zs, indexing="ij")
    Y = YW * c - ZW * s
    Z = YW * s + ZW * c
    inside = (Y / a) ** 2 + (Z / b) ** 2 <= 1.0
    area = float(np.sum(inside)) * dy * dz
    my = float(np.sum(YW[inside])) * dy * dz
    yb_w = my / area
    yg_w = (kg - b) * s
    return yb_w - yg_w


def main() -> int:
    case = json.loads(CASE.read_text())
    refs = {r["quantity"]: r["value"] for r in case["ref"]}

    print("=== 1. closed form (independent re-derivation) vs case refs ===")
    closed = {
        "righting_arm_at_20_deg": closed_gz(A, B, 20.0, KG),
        "righting_arm_at_40_deg": closed_gz(A, B, 40.0, KG),
        "gm0": closed_gm0(A, B, KG),
    }
    for key in refs:
        rel = abs(closed[key] - refs[key]) / abs(refs[key])
        print(f"  {key:26s} closed={closed[key]:.12f}  ref={refs[key]:.12f}  rel={rel:.2e}")

    print("\n=== 2. direct 2-D grid integration vs case refs (grid convergence) ===")
    grid_best = {}
    for n in (1000, 2000, 4000, 8000):
        g20 = grid_gz(A, B, KG, 20.0, n)
        g40 = grid_gz(A, B, KG, 40.0, n)
        d = math.radians(0.5)
        gm0 = (grid_gz(A, B, KG, 0.5, n) - grid_gz(A, B, KG, -0.5, n)) / (2.0 * d)
        rels = {
            "righting_arm_at_20_deg": abs(g20 - refs["righting_arm_at_20_deg"])
            / abs(refs["righting_arm_at_20_deg"]),
            "righting_arm_at_40_deg": abs(g40 - refs["righting_arm_at_40_deg"])
            / abs(refs["righting_arm_at_40_deg"]),
            "gm0": abs(gm0 - refs["gm0"]) / abs(refs["gm0"]),
        }
        print(f"  n={n:5d}  rel20={rels['righting_arm_at_20_deg']:.2e}  "
              f"rel40={rels['righting_arm_at_40_deg']:.2e}  relgm0={rels['gm0']:.2e}")
        grid_best[n] = {"g20": g20, "g40": g40, "gm0": gm0, "rels": rels}

    print("\n=== 3. benchmark's own independent quadrature (from results.json) ===")
    if BENCH_RESULTS.exists():
        res = json.loads(BENCH_RESULTS.read_text())
        for key, rc in res["ref_check"].items():
            rel = rc["numeric_vs_case_rel_diff"]
            print(f"  {key:26s} bench_quad={rc['independent_numeric']:.12f} "
                  f"vs_case_rel={rel:.2e}")
        print(f"  circular_limit_rel_diff = {res['circular_limit_check']['rel_diff']:.2e}")
    else:
        print("  (results.json not found -- run the benchmark first)")

    print("\n=== 4. mesh-route got (from benchmark rerun) vs refs ===")
    if BENCH_RESULTS.exists():
        mesh = res["mesh"]["192"]
        for key in refs:
            got = mesh[key]
            rel = abs(got - refs[key]) / abs(refs[key])
            print(f"  {key:26s} got={got:.12f}  ref={refs[key]:.12f}  rel={rel:.2e}")
        print(f"  volume_residual@20deg = {mesh.get('volume_residual_20_deg', 'n/a')}")

    # verdict: closed form must match to machine precision; grid must converge
    # toward the refs (rel error decreasing with n, < 1e-3 at n=8000)
    max_rel = max(abs(closed[k] - refs[k]) / abs(refs[k]) for k in refs)
    g8 = grid_best[8000]["rels"]
    max_rel_grid = max(g8.values())
    mono_grid = all(g8[k] < grid_best[4000]["rels"][k] for k in refs)
    ok = max_rel < 1e-9 and max_rel_grid < 1e-3 and mono_grid
    print(f"\n=== verdict: closed-form max rel {max_rel:.2e}, "
          f"grid@8000 max rel {max_rel_grid:.2e}, grid monotone {mono_grid} "
          f"-> {'OK' if ok else 'CHECK'} ===")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
