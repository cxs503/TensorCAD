#!/usr/bin/env python3
"""Independent recomputation for audit of CAD-S60-MESH-CLOSEDFORM-LADDER (m28984).

Deliberately does NOT call analytic_series60_hydrostatics or hull.hydrostatics:
- closed-form refs re-derived from the documented Cp ladder (docs/series60.md)
- mesh volume via own numpy divergence theorem
- waterplane area via own waterline-ring shoelace
- max section area via own midship half-breadth trapezoid integral
"""
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from tensorcad.series60 import Series60Parameters, generate_series60

cb, L, B, T = 0.70, 10.0, 1.5, 0.6

# ---- 1. independent closed form (own derivation) ----
# Cp ladder (docs/series60.md): Cb=0.65 -> Cp=0.670 ; Cb=0.75 -> Cp=0.760 ; linear between
cp = 0.670 + (cb - 0.65) / (0.75 - 0.65) * (0.760 - 0.670)
n = cp / (1.0 - cp)            # deck taper exponent
m = cb / (cp - cb)             # section exponent
V_cf = L * B * T * (n / (n + 1.0)) * (m / (m + 1.0))
Aw_cf = L * B * (n / (n + 1.0))
Am_cf = B * T * (m / (m + 1.0))
print(f"[closed-form] Cp={cp!r} n={n!r} m={m!r}")
print(f"[closed-form] V={V_cf!r}  Aw={Aw_cf!r}  Am={Am_cf!r}")

# ---- 2. independent mesh integration ----
out = {}
for nx, nz in [(81, 21), (161, 41), (321, 81)]:
    p = Series60Parameters(length=L, beam=B, draft=T, cb=cb)
    hull = generate_series60(p, nx=nx, nz=nz)
    V = np.asarray(hull.mesh.vertices, dtype=float)
    F = np.asarray(hull.mesh.faces, dtype=int)

    # volume: divergence theorem, own numpy implementation
    v0, v1, v2 = V[F[:, 0]], V[F[:, 1]], V[F[:, 2]]
    signed_vol = np.einsum("ij,ij->i", v0, np.cross(v1, v2)).sum() / 6.0
    vol = abs(float(signed_vol))

    # waterplane area: triangles lying in the z=0 plane (own detection + shoelace-free sum)
    z = V[:, 2]
    tol = 1e-9 * max(1.0, abs(z).max())
    flat = np.all(np.abs(z[F]) < tol, axis=1)
    if flat.any():
        a, b_, c = V[F[flat, 0]], V[F[flat, 1]], V[F[flat, 2]]
        aw = 0.5 * float(np.linalg.norm(np.cross(b_ - a, c - a), axis=1).sum())
    else:
        aw = float("nan")

    # max section area: own half-breadth trapezoid at every station x, take max
    area_max = 0.0
    for x in np.unique(np.round(V[:, 0], 9)):
        sel = np.abs(V[:, 0] - x) < 1e-9
        pts = V[sel]
        if len(pts) < 3:
            continue
        # wetted half: z from keel (min) up to 0 (design waterline)
        wet = pts[pts[:, 2] <= 1e-9]
        if len(wet) < 2:
            continue
        zs = np.unique(wet[:, 2])
        half = np.array([wet[np.isclose(wet[:, 2], zz)][:, 1].max() for zz in zs])
        # trapezoid of half-breadth over z, doubled for both sides
        a_station = 2.0 * float(np.trapezoid(half, zs)) if hasattr(np, "trapezoid") else 2.0 * float(np.trapz(half, zs))
        area_max = max(area_max, a_station)

    out[f"{nx}x{nz}"] = {
        "volume": vol,
        "waterplane_area": aw,
        "max_section_area": area_max,
        "triangles": int(len(F)),
    }
    print(f"[mesh {nx}x{nz}] V={vol!r} Aw={aw!r} Am={area_max!r} tris={len(F)}")

# ---- 3. rel errors vs own closed form ----
print("\n[rel errors vs own closed form]")
for k, v in out.items():
    ev = v["volume"] / V_cf - 1.0
    ea = v["waterplane_area"] / Aw_cf - 1.0
    em = v["max_section_area"] / Am_cf - 1.0
    print(f"  {k}: vol={ev:+.6e} awp={ea:+.6e} amax={em:+.6e}")

Path(__file__).with_name("independent_recompute.json").write_text(
    json.dumps({"closed_form": {"V": V_cf, "Aw": Aw_cf, "Am": Am_cf, "cp": cp, "n": n, "m": m},
                "mesh": out}, indent=2)
)
print("saved independent_recompute.json")
