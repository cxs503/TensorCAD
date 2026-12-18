#!/usr/bin/env python3
"""Independent recompute for CAD-TORUS-ORDER-6RUNG (audit R1, mission m32886).

Does NOT use tensorcad's volume integrators (mesh.volume / volume_by_tet_centroid)
for route A/B: the torus mesh is rebuilt from scratch with an explicit
parametrisation and the volume is summed by my own divergence-theorem code.
Route C is a Monte Carlo point-inclusion check in the bounding box.
Reference is independently evaluated two ways:
  R1: 0.18 * pi^2 in 50-digit arithmetic (mpmath)
  R2: numerical double integral over the tube cross-section with
      shell-method weight 2*pi*(R+x): V = int int 2*pi*(R+x) dx dy  (dA)
and compared with case.json ref.
"""
import json
import math
from pathlib import Path

import numpy as np

ROOT = Path("/root/tp-agent/work/m32886")
CASE = json.loads((ROOT / "benchmarks/CAD-TORUS-ORDER-6RUNG/case.json").read_text())
VERDICT = json.loads((ROOT / "benchmarks/CAD-TORUS-ORDER-6RUNG/verdict.json").read_text())

R = float(CASE["params"]["major_m"])
r = float(CASE["params"]["minor_m"])
LEVELS = [int(x) for x in CASE["params"]["resolution_levels"]]
REF_CASE = float(CASE["ref"][0]["value"])

# ---- reference independent evaluation -------------------------------------
import mpmath as mp
mp.mp.dps = 50
ref_mp = 2 * mp.pi**2 * mp.mpf(R) * mp.mpf(r) ** 2
# Pappus second form: (area of generating circle) * (centroid path)
ref_pappus = (mp.pi * mp.mpf(r) ** 2) * (2 * mp.pi * mp.mpf(R))

# Numeric shell integral: V = int_{-r}^{r} int_{-sqrt(r^2-x^2)}^{sqrt(r^2-x^2)}
#                                  2*pi*(R+x) dy dx
xs = np.linspace(-r, r, 200001)
half = np.sqrt(np.clip(r * r - xs * xs, 0.0, None))
integrand = 2 * np.pi * (R + xs) * 2 * half
ref_quad = float(np.trapezoid(integrand, xs))


def my_torus_mesh(R, r, nu, nv):
    """From-scratch regular torus grid: u around major circle (nu), v around tube (nv)."""
    u = np.arange(nu) * (2 * np.pi / nu)
    v = np.arange(nv) * (2 * np.pi / nv)
    U, V = np.meshgrid(u, v, indexing="ij")
    P = np.stack(
        [
            (R + r * np.cos(V)) * np.cos(U),
            (R + r * np.cos(V)) * np.sin(U),
            r * np.sin(V),
        ],
        axis=-1,
    ).reshape(-1, 3)
    idx = np.arange(nu * nv).reshape(nu, nv)
    F = []
    for i in range(nu):
        for j in range(nv):
            a = idx[i, j]
            b = idx[(i + 1) % nu, j]
            c = idx[(i + 1) % nu, (j + 1) % nv]
            d = idx[i, (j + 1) % nv]
            F.append((a, b, c))
            F.append((a, c, d))
    return P, np.array(F, dtype=np.int64)


def volume_div(P, F):
    a, b, c = P[F[:, 0]], P[F[:, 1]], P[F[:, 2]]
    return float(np.einsum("ij,ij->i", a, np.cross(b, c)).sum() / 6.0)


out = {
    "ref_case_json": REF_CASE,
    "ref_mpmath_2pi2Rr2": str(ref_mp),
    "ref_mpmath_pappus_times": str(ref_pappus),
    "ref_mpmath_diff": str(abs(ref_mp - mp.mpf(REF_CASE))),
    "ref_numeric_shell_integral": ref_quad,
    "ref_numeric_rel_diff": (ref_quad - REF_CASE) / REF_CASE,
    "rungs": [],
}

for n in LEVELS:
    nu, nv = n, max(8, n // 2)
    P, F = my_torus_mesh(R, r, nu, nv)
    vol = volume_div(P, F)
    # mean unique edge length, own implementation
    E = np.vstack([F[:, [0, 1]], F[:, [1, 2]], F[:, [2, 0]]])
    E = np.unique(np.sort(E, axis=1), axis=0)
    h = float(np.linalg.norm(P[E[:, 1]] - P[E[:, 0]], axis=1).mean())
    rel = (vol - REF_CASE) / REF_CASE
    # compare with m32879's reported got for this rung
    rung = str(LEVELS.index(n) + 1)
    got_reported = VERDICT["got"][rung]["volume"]
    h_reported = VERDICT["abs_rel_error"][rung]["volume"]

    # Monte Carlo point-inclusion only for n=512 (finest) and n=64 (mid)
    mc = None
    if n in (64, 512):
        rng = np.random.default_rng(20261217 + n)
        N = 2_000_000
        box = [R + r, R + r, r]
        x = rng.uniform(-box[0], box[0], N)
        y = rng.uniform(-box[1], box[1], N)
        z = rng.uniform(-box[2], box[2], N)
        rho = np.sqrt(x * x + y * y)
        inside = ((rho - R) ** 2 + z * z) <= r * r
        box_vol = (2 * box[0]) * (2 * box[1]) * (2 * box[2])
        p = inside.mean()
        mc = {
            "volume": float(p * box_vol),
            "se": float(box_vol * math.sqrt(p * (1 - p) / N)),
            "rel_error": float((p * box_vol - REF_CASE) / REF_CASE),
        }

    out["rungs"].append(
        {
            "rung": LEVELS.index(n) + 1,
            "n": n,
            "grid": [nu, nv],
            "faces": int(F.shape[0]),
            "volume_my_divergence": vol,
            "rel_error_my": rel,
            "abs_rel_error_my": abs(rel),
            "mean_edge_length_my": h,
            "m32879_got": got_reported,
            "my_minus_m32879_got": vol - got_reported,
            "my_minus_m32879_abs_rel": abs(rel) - h_reported,
            "monte_carlo": mc,
        }
    )
    print(
        f"rung {rung} n={n}: vol={vol:.12f} rel={rel:+.6e} "
        f"(m32879 got={got_reported:.12f} diff={vol-got_reported:+.2e})"
    )

# ---- independent gates ----------------------------------------------------
errs = [x["abs_rel_error_my"] for x in out["rungs"]]
signed = [x["rel_error_my"] for x in out["rungs"]]
hs = np.log([x["mean_edge_length_my"] for x in out["rungs"]])
es = np.log(errs)
slope, intercept = np.polyfit(hs, es, 1)
out["gates"] = {
    "all_negative_deficit": all(e < 0 for e in signed),
    "monotonic_abs_decrease": all(errs[i] > errs[i + 1] for i in range(len(errs) - 1)),
    "finest_abs_rel_error": errs[-1],
    "tolerance_rel_tol_0.02": 0.02,
    "finest_within_tol": bool(errs[-1] <= 0.02),
    "pairwise_error_ratios": [errs[i] / errs[i + 1] for i in range(len(errs) - 1)],
    "expected_ratio_order2": 4.0,
    "ls_observed_order_my": float(slope),
    "order_band": CASE["params"]["order_band"],
    "order_in_band": bool(CASE["params"]["order_band"][0] <= slope <= CASE["params"]["order_band"][1]),
    "matches_m32879_observed_order": abs(float(slope) - float(VERDICT["observed_order"])) < 1e-9,
    "max_abs_volume_diff_vs_m32879": max(abs(x["my_minus_m32879_got"]) for x in out["rungs"]),
}
print("\ngates:", json.dumps(out["gates"], indent=2))
print("ref mpmath diff:", out["ref_mpmath_diff"])
print("ref numeric shell rel diff:", out["ref_numeric_rel_diff"])

(ROOT / "work_m32886/independent_recompute.json").write_text(json.dumps(out, indent=2))
print("\nwrote work_m32886/independent_recompute.json")
