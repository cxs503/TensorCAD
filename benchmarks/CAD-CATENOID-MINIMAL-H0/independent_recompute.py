#!/usr/bin/env python3
"""Independent recomputation for the m35384 audit of CAD-CATENOID-MINIMAL-H0.

Written from scratch by the independent reviewer (mission 35384).  It does NOT
import anything from ``tensorcad`` and does NOT reuse any code from ``run.py``:

* the catenoid grid is rebuilt from the spec (a = 1.0 m, v in [-1.5, 1.5],
  vertex counts [n_axial, n_circumferential], periodic in u, quad split
  (a,b,c),(a,c,d) with winding chosen for outward area-weighted normals);
* the cotangent-Laplacian mean curvature is re-implemented in pure numpy
  (Meyer et al. 2003 convention: K_i = (1/2A_i) sum_j (cot a + cot b)(v_i - v_j),
  H_i = 0.5 K_i . n_i, barycentric vertex area, outward unit normals);
* the reference H = 0 is re-derived from the first/second fundamental forms
  with an independent numpy evaluation (plus a finite-difference cross-check);
* the anti-vacuity cylinder control is re-run through the same independent
  pipeline (exact H = +1/(2a) = 0.5 1/m for a = 1 m).

Output: independent_recompute.json next to this file.
"""
from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np

A = 1.0  # catenoid parameter, m
H_EXTENT = 1.5  # v extent, m
RUNGS = [(16, 32), (32, 64), (64, 128)]
OUT = Path(__file__).resolve().parent / "independent_recompute.json"


# ─────────────────────────── grid construction ───────────────────────────


def build_grid(profile, n_axial: int, n_circ: int):
    """Open surface of revolution; returns (V [N,3], F [M,3] int)."""
    v = np.linspace(-H_EXTENT, H_EXTENT, n_axial)
    u = np.linspace(0.0, 2.0 * np.pi, n_circ, endpoint=False)
    VV, UU = np.meshgrid(v, u, indexing="ij")
    r = profile(VV)
    V = np.stack([r * np.cos(UU), r * np.sin(UU), VV], axis=-1).reshape(-1, 3)
    idx = np.arange(n_axial * n_circ).reshape(n_axial, n_circ)
    faces = []
    for i in range(n_axial - 1):
        for j in range(n_circ):
            a = idx[i, j]
            b = idx[i + 1, j]
            c = idx[i + 1, (j + 1) % n_circ]
            d = idx[i, (j + 1) % n_circ]
            faces += [(a, b, c), (a, c, d)]
    F = np.array(faces, dtype=int)
    # flip winding so area-weighted normals point radially outward
    nrm = np.zeros_like(V)
    for tri in F:
        cr = np.cross(V[tri[1]] - V[tri[0]], V[tri[2]] - V[tri[0]])
        for k in tri:
            nrm[k] += cr
    outward = np.einsum("ij,ij->i", nrm[:, :2], V[:, :2])
    if (outward < 0).sum() > (outward >= 0).sum():
        F = F[:, ::-1]
    return V, F


def interior_mask(n_axial: int, n_circ: int) -> np.ndarray:
    m = np.zeros(n_axial * n_circ, dtype=bool)
    idx = [i * n_circ + j for i in range(1, n_axial - 1) for j in range(n_circ)]
    m[idx] = True
    return m


# ─────────────── independent cotangent-Laplacian H ───────────────


def cotangent_mean_curvature(V: np.ndarray, F: np.ndarray) -> np.ndarray:
    """H_i = 0.5 * (Laplacian_i / (2 A_i)) . n_i, pure numpy, no tensorcad."""
    n = len(V)
    # per-face angles and areas
    area = np.zeros(len(F))
    angles = np.zeros((len(F), 3))  # angle at vertex k of face k, opposite edge (i,j)
    for k in range(3):
        i, j = (k + 1) % 3, (k + 2) % 3
        u = V[F[:, i]] - V[F[:, k]]
        w = V[F[:, j]] - V[F[:, k]]
        cross = np.cross(u, w)
        sin = np.linalg.norm(cross, axis=1)
        cos = np.einsum("ij,ij->i", u, w)
        angles[:, k] = np.arctan2(sin, cos)
    u = V[F[:, 1]] - V[F[:, 0]]
    w = V[F[:, 2]] - V[F[:, 0]]
    area = 0.5 * np.linalg.norm(np.cross(u, w), axis=1)
    # barycentric vertex area: one third of each incident triangle
    A_v = np.zeros(n)
    # np.add.at: repeated indices must accumulate (plain += would drop them)
    np.add.at(A_v, F[:, 0], area / 3.0)
    np.add.at(A_v, F[:, 1], area / 3.0)
    np.add.at(A_v, F[:, 2], area / 3.0)
    # edge weights: sum of cotangents of the two angles opposite the edge
    cot = np.zeros((len(F), 3))
    for k in range(3):
        i, j = (k + 1) % 3, (k + 2) % 3
        s = np.sin(angles[:, k])
        c = np.cos(angles[:, k])
        cot[:, k] = np.where(s > 1e-12, c / np.where(s > 1e-12, s, 1.0), 0.0)
    W = np.zeros(n)
    for k in range(3):
        i, j = (k + 1) % 3, (k + 2) % 3
        W[F[:, i]] += cot[:, k]
        W[F[:, j]] += cot[:, k]
    # Laplacian L_i = sum_j w_ij (v_i - v_j)
    L = np.zeros_like(V)
    for k in range(3):
        i, j = (k + 1) % 3, (k + 2) % 3
        fi, fj = F[:, i], F[:, j]
        w = cot[:, k]
        d = V[fi] - V[fj]
        np.add.at(L, fi, w[:, None] * d)
        np.add.at(L, fj, -w[:, None] * d)
    # area-weighted unit vertex normals
    nrm = np.zeros_like(V)
    for tri in F:
        cr = np.cross(V[tri[1]] - V[tri[0]], V[tri[2]] - V[tri[0]])
        for k in tri:
            nrm[k] += cr
    nrm /= np.linalg.norm(nrm, axis=1, keepdims=True)
    # outward: radial component positive
    radial = np.einsum("ij,ij->i", nrm[:, :2], V[:, :2])
    nrm[radial < 0] *= -1.0
    H = 0.5 * np.einsum("ij,ij->i", L / (2.0 * A_v[:, None]), nrm)
    return H


# ─────────────── reference: fundamental forms, from scratch ───────────────


def fundamental_forms(v: np.ndarray, u: np.ndarray, a: float):
    """(H, K) of the catenoid from the first/second fundamental forms.

    X(u,v) = (a cosh(v/a) cos u, a cosh(v/a) sin u, v).  All derivatives
    evaluated numerically from the analytic expressions below (no reuse of
    run.py's fundamental_form_curvatures).
    """
    c = np.cosh(v / a)
    s = np.sinh(v / a)
    cu, su = np.cos(u), np.sin(u)
    xu = np.stack([-a * c * su, a * c * cu, np.zeros_like(c)], axis=-1)
    xv = np.stack([s * cu, s * su, np.ones_like(c)], axis=-1)
    xuu = np.stack([-a * c * cu, -a * c * su, np.zeros_like(c)], axis=-1)
    xuv = np.stack([-s * su, s * cu, np.zeros_like(c)], axis=-1)
    xvv = np.stack([c * cu / a, c * su / a, np.zeros_like(c)], axis=-1)
    N = np.cross(xu, xv)
    N /= np.linalg.norm(N, axis=-1, keepdims=True)
    E = np.einsum("ijk,ijk->ij", xu, xu)
    F = np.einsum("ijk,ijk->ij", xu, xv)
    G = np.einsum("ijk,ijk->ij", xv, xv)
    e = np.einsum("ijk,ijk->ij", xuu, N)
    f = np.einsum("ijk,ijk->ij", xuv, N)
    g = np.einsum("ijk,ijk->ij", xvv, N)
    den = E * G - F * F
    H = (e * G - 2.0 * f * F + g * E) / (2.0 * den)
    K = (e * g - f * f) / den
    return H, K


def fundamental_forms_fd(v: float, u: float, a: float, step: float = 1e-5):
    """Finite-difference cross-check of H at one point (central differences)."""

    def X(vv, uu):
        return np.array([a * math.cosh(vv / a) * math.cos(uu),
                         a * math.cosh(vv / a) * math.sin(uu), vv])

    def d2(f, vv, uu, dv, du):
        return (f(vv + dv, uu + du) - f(vv + dv, uu - du) - f(vv - dv, uu + du)
                + f(vv - dv, uu - du)) / (4.0 * dv * du)

    xu = (X(v, u + step) - X(v, u - step)) / (2 * step)
    xv = (X(v + step, u) - X(v - step, u)) / (2 * step)
    xuu = d2(lambda vv, uu: X(vv, uu), v, u, step, step)
    xuv = (X(v + step, u + step) - X(v + step, u - step)
           - X(v - step, u + step) + X(v - step, u - step)) / (4 * step * step)
    xvv = d2(lambda vv, uu: X(vv, uu), v, u, step, step)
    N = np.cross(xu, xv)
    N /= np.linalg.norm(N)
    E = xu @ xu
    F = xu @ xv
    G = xv @ xv
    e = xuu @ N
    f = xuv @ N
    g = xvv @ N
    den = E * G - F * F
    return (e * G - 2 * f * F + g * E) / (2 * den)


def main() -> None:
    # 1) reference: H = 0 identically?
    v = np.linspace(-H_EXTENT, H_EXTENT, 25)
    u = np.linspace(0.0, 2 * np.pi, 41, endpoint=False)
    VV, UU = np.meshgrid(v, u, indexing="ij")
    H_ref, K_ref = fundamental_forms(VV, UU, A)
    neck_k = np.sqrt(-K_ref[12, 0])  # v = 0 row
    fd_H = [fundamental_forms_fd(vv, uu, A) for vv in (-1.5, -0.75, 0.0, 0.75, 1.5)
            for uu in (0.0, 0.7, 2.1, 3.9, 5.5)]

    # 2) independent discrete H on the catenoid rungs
    rungs = []
    for n_axial, n_circ in RUNGS:
        V, F = build_grid(lambda vv: A * np.cosh(vv / A), n_axial, n_circ)
        H = cotangent_mean_curvature(V, F)
        m = interior_mask(n_axial, n_circ)
        hi = H[m]
        rungs.append({
            "grid": [n_axial, n_circ],
            "max_abs_H_interior_per_m": float(np.max(np.abs(hi))),
            "mean_abs_H_interior_per_m": float(np.mean(np.abs(hi))),
            "rms_H_interior_per_m": float(np.sqrt(np.mean(hi ** 2))),
            "max_abs_H_boundary_per_m": float(np.max(np.abs(H[~m]))),
        })

    # 3) anti-vacuity control: cylinder of radius a -> H = +1/(2a)
    V, F = build_grid(lambda vv: np.full_like(vv, A), RUNGS[-1][0], RUNGS[-1][1])
    Hc = cotangent_mean_curvature(V, F)
    mc = interior_mask(*RUNGS[-1])
    hc = Hc[mc]
    nrm = np.zeros_like(V)
    for tri in F:
        cr = np.cross(V[tri[1]] - V[tri[0]], V[tri[2]] - V[tri[0]])
        for k in tri:
            nrm[k] += cr
    nrm /= np.linalg.norm(nrm, axis=1, keepdims=True)
    outward_frac = float(np.mean(np.einsum("ij,ij->i", nrm[:, :2], V[:, :2]) > 0))

    bound = 0.02 * (1.0 / A)
    out = {
        "mission_id": 35384,
        "reference": {
            "claim": "catenoid is a minimal surface, H = 0 identically",
            "fundamental_forms_analytic_max_abs_H_per_m": float(np.max(np.abs(H_ref))),
            "fundamental_forms_analytic_max_abs_K_per_m": float(np.max(np.abs(K_ref))),
            "neck_principal_curvatures_per_m": [float(neck_k), -float(neck_k)],
            "finite_difference_max_abs_H_per_m": float(max(abs(x) for x in fd_H)),
            "finite_difference_samples": len(fd_H),
        },
        "rungs": rungs,
        "control_cylinder": {
            "grid": list(RUNGS[-1]),
            "max_abs_H_interior_per_m": float(np.max(np.abs(hc))),
            "signed_H_at_max_per_m": float(hc[np.argmax(np.abs(hc))]),
            "min_signed_H_interior_per_m": float(np.min(hc)),
            "exact_H_per_m": 1.0 / (2.0 * A),
            "outward_normal_fraction": outward_frac,
        },
        "acceptance": {
            "A1_finest_rung_absolute_bound": {
                "bound_per_m": bound,
                "value_per_m": rungs[-1]["max_abs_H_interior_per_m"],
                "passed": bool(rungs[-1]["max_abs_H_interior_per_m"] <= bound),
            },
            "A2_monotone_decrease": {
                "values": [r["max_abs_H_interior_per_m"] for r in rungs],
                "passed": bool(all(
                    rungs[i]["max_abs_H_interior_per_m"] > rungs[i + 1]["max_abs_H_interior_per_m"]
                    for i in range(len(rungs) - 1)
                )),
            },
            "A3_control_cylinder": {
                "passed": bool(abs(hc[np.argmax(np.abs(hc))] - 0.5) < 1e-6 and outward_frac == 1.0),
            },
        },
    }
    OUT.write_text(json.dumps(out, indent=2))
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
