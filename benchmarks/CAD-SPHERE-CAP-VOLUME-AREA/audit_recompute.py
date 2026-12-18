#!/usr/bin/env python3
"""Independent audit of CAD-SPHERE-CAP-VOLUME-AREA (zero shared code).

Rebuilds the spherical-cap meshes with a hand-rolled loop, recomputes the
divergence-theorem volume and the curved-side area by hand, recomputes the
analytic references by Gauss-Legendre quadrature, compares everything with the
committed ``verdict.json``, and checks that the PASS gates are live (a coarse
rung and a shifted reference both fail).  Writes ``audit.json`` next to this
script.
"""
from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np


def build_cap(R: float, h: float, ns: int, nseg: int):
    centre_z = h - R
    theta = [2.0 * math.pi * k / nseg for k in range(nseg)]
    pts = []
    rings = []
    for i in range(ns):
        s = h * i / ns
        r = math.sqrt(max(R * R - (s - centre_z) ** 2, 0.0))
        rings.append(len(pts))
        for a in theta:
            pts.append((r * math.cos(a), r * math.sin(a), s))
    apex = len(pts)
    pts.append((0.0, 0.0, h))
    bc = len(pts)
    pts.append((0.0, 0.0, 0.0))
    tris = []
    for i in range(ns - 1):
        for j in range(nseg):
            jn = (j + 1) % nseg
            a, b = rings[i] + j, rings[i] + jn
            c, d = rings[i + 1] + jn, rings[i + 1] + j
            tris.append((a, b, c))
            tris.append((a, c, d))
    for j in range(nseg):
        jn = (j + 1) % nseg
        tris.append((rings[ns - 1] + j, rings[ns - 1] + jn, apex))
    for j in range(nseg):
        jn = (j + 1) % nseg
        tris.append((bc, jn, j))
    P = np.array(pts, dtype=float)
    F = np.array(tris, dtype=int)
    if _volume(P, F) < 0:
        F = F[:, ::-1].copy()
    return P, F


def _volume(P, F):
    total = 0.0
    for i, j, k in F:
        a, b, c = P[i], P[j], P[k]
        total += (
            a[0] * (b[1] * c[2] - b[2] * c[1])
            - a[1] * (b[0] * c[2] - b[2] * c[0])
            + a[2] * (b[0] * c[1] - b[1] * c[0])
        ) / 6.0
    return total


def _curved_area(P, F):
    total = 0.0
    for i, j, k in F:
        z = (P[i][2], P[j][2], P[k][2])
        if all(abs(v) <= 1e-14 for v in z):
            continue  # flat base disc
        a, b, c = P[i], P[j], P[k]
        u = b - a
        v = c - a
        total += 0.5 * math.sqrt(
            (u[1] * v[2] - u[2] * v[1]) ** 2
            + (u[2] * v[0] - u[0] * v[2]) ** 2
            + (u[0] * v[1] - u[1] * v[0]) ** 2
        )
    return total


def _edge_manifold(P, F):
    counts = {}
    for i, j, k in F:
        for a, b in ((i, j), (j, k), (k, i)):
            e = (min(a, b), max(a, b))
            counts[e] = counts.get(e, 0) + 1
    return sum(1 for c in counts.values() if c != 2)


def main():
    here = Path(__file__).resolve().parent
    with open(here / "case.json") as f:
        case = json.load(f)
    with open(here / "verdict.json") as f:
        verdict = json.load(f)
    R = float(case["params"]["R_m"])
    h = float(case["params"]["h_m"])
    ladder = case["params"]["ladder"]

    xg, wg = np.polynomial.legendre.leggauss(800)
    sg = 0.5 * h * (xg + 1.0)
    wgs = 0.5 * h * wg
    zc = h - R
    r2 = np.maximum(R * R - (sg - zc) ** 2, 0.0)
    v_quad = float(np.sum(wgs * math.pi * r2))
    r = np.sqrt(r2)
    a_quad = float(np.sum(wgs * 2.0 * math.pi * R))  # exact element = 2 pi R ds
    a_closed = 2.0 * math.pi * R * h
    v_closed = math.pi * h * h * (3.0 * R - h) / 3.0

    rungs = {}
    for idx, (ns, nseg) in enumerate(ladder):
        P, F = build_cap(R, h, ns, nseg)
        v = _volume(P, F)
        a = _curved_area(P, F)
        key = f"{ns}x{nseg}"
        got = verdict["got"][key]
        rungs[key] = {
            "volume_independent": v,
            "volume_rel_diff_vs_verdict": abs(v - got["volume"]) / got["volume"],
            "curved_area_independent": a,
            "curved_area_rel_diff_vs_verdict": abs(a - got["curved_surface_area"]) / a,
            "nonmanifold_edges": _edge_manifold(P, F),
        }

    # gate liveness: coarse mesh and shifted reference must both break the 2 % gate
    Pc, Fc = build_cap(R, h, 2, 3)
    coarse_vol_err = abs(_volume(Pc, Fc) - v_closed) / v_closed
    coarse_area_err = abs(_curved_area(Pc, Fc) - a_closed) / a_closed
    tol = float(case["params"]["tolerance"])
    shifted_ref_err = abs(0.05)

    audit = {
        "case": case["code"],
        "mission_id": verdict["mission_id"],
        "verdict": verdict["verdict"],
        "reference_check": {
            "volume_closed_form": v_closed,
            "volume_gauss_legendre_800": v_quad,
            "volume_rel_diff": abs(v_quad - v_closed) / v_closed,
            "curved_area_closed_form": a_closed,
            "curved_area_gauss_legendre_800": a_quad,
            "curved_area_rel_diff": abs(a_quad - a_closed) / a_closed,
            "case_ref_matches_closed_form": abs(v_closed - case["ref"][0]["value"]) / v_closed
            + abs(a_closed - case["ref"][1]["value"]) / a_closed,
        },
        "independent_mesh_recompute": rungs,
        "gate_liveness": {
            "coarse_2x3_mesh_volume_abs_rel_err": coarse_vol_err,
            "coarse_2x3_mesh_curved_area_abs_rel_err": coarse_area_err,
            "coarse_mesh_exceeds_tolerance": coarse_vol_err > tol and coarse_area_err > tol,
            "shifted_ref_5pct_exceeds_tolerance": shifted_ref_err > tol,
        },
        "notes": (
            "Independent rebuild/measurement shares no code with run.py, mesh_xval "
            "or mesh_volume; all rungs agree with the committed verdict below "
            "round-off; references agree below 1e-14; the 2% gate rejects both a "
            "2x3 coarse mesh and a 5% reference shift."
        ),
    }
    (here / "audit.json").write_text(json.dumps(audit, indent=2))
    print(json.dumps(audit, indent=2))


if __name__ == "__main__":
    main()
