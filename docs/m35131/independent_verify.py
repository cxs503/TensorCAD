#!/usr/bin/env python3
"""Independent re-verification for CAD-PC6-HYDRO-LADDER (audit mission m35131).

Independence statement
----------------------
This script shares NO integration code with either side of the benchmark:

* Reference side: the declared refs in case.json are "evaluated in code" via
  tensorcad.pc6.analytic_form (exact power integrals). Here the same physical
  quantities are recomputed by (a) a direct 2-D quadrature of the parametric
  half-breadth over the waterplane (a different mathematical formulation,
  no separation of variables, no power-integral identities) and (b) adaptive
  1-D quadrature (scipy.integrate.quad) of the separated factors.
* Mesh side: the benchmark measures via tensorcad.hydrostatics.compute_hydrostatics
  (per-face tetra volumes). Here the volume is recomputed with an independent
  vectorised signed-tetra sum and the waterplane area from the deck triangles,
  both written from scratch in numpy.

Decision rule (predeclared):
* |independent_ref - declared_ref| / declared_ref < 1e-6 for all three gated
  quantities, otherwise the reference is NOT independently supported.
* |independent_got - rerun_got| / rerun_got < 1e-9 for the finest rung (both
  are deterministic sums over the same triangles; disagreement means a bug in
  one of the two integrators).
* rel_error recomputed here must match the rerun's rel_error to < 1e-9 rel.
"""
from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import numpy as np
from scipy.integrate import quad

REPO_ROOT = Path(__file__).resolve().parent.parent.parent
sys.path.insert(0, str(REPO_ROOT))

import tensorcad.pc6 as pc6  # noqa: E402  (geometry only; no integration code reused)

REF_TOL = 1e-6
GOT_TOL = 1e-9
OUT = Path(__file__).resolve().parent / "independent_verify.json"

case = json.loads((REPO_ROOT / "benchmarks/CAD-PC6-HYDRO-LADDER/case.json").read_text())
p = case["params"]
L, B, T = p["L_m"], p["B_m"], p["T_m"]
params = pc6.PC6Parameters(
    length=L, beam=B, draft=T,
    stem_rake=p["stem_rake_m"], transom_ratio=p["transom_ratio"],
    bilge_ratio=p["bilge_ratio"], bilge_height=p["bilge_height"],
    flare=p["flare"], aft_exponent=p["aft_exponent"],
    fore_exponent=p["fore_exponent"], midship_fraction=p["midship_fraction"],
)
params.require_valid()

declared = {k: float(v["value"]) for k, v in case["ref"].items()}


def g(s: np.ndarray | float) -> np.ndarray | float:
    """longitudinal_ratio, vectorised (same definition as pc6.longitudinal_ratio)."""
    s = np.asarray(s, dtype=float)
    out = np.empty_like(s)
    mid = params.midship_fraction
    aft = params.aft_exponent
    fore = params.fore_exponent
    t0 = params.transom_ratio
    m = s <= 0.0
    out[m] = t0
    m = s >= 1.0
    out[m] = 0.0
    m = (s > 0.0) & (s < mid)
    out[m] = t0 + (1.0 - t0) * (s[m] / mid) ** aft
    m = (s >= mid) & (s < 1.0)
    out[m] = (1.0 - (s[m] - mid) / (1.0 - mid)) ** fore
    return out


def sec(u: np.ndarray | float) -> np.ndarray | float:
    """section_ratio, vectorised (same definition as pc6.section_ratio)."""
    u = np.asarray(u, dtype=float)
    ub = params.bilge_height
    flat = params.bilge_ratio
    flare = params.flare
    base = np.where(u <= 0.0, flat,
                    np.where(u >= ub, 1.0,
                             flat + (1.0 - flat) * np.sqrt(np.clip(u, 0.0, None) / ub)))
    return base * (1.0 + flare * u ** 3) / (1.0 + flare)


# ---------------------------------------------------------------------------
# Part A: independent reference values
# ---------------------------------------------------------------------------
# A1: direct 2-D quadrature.  V = ∫∫ 2 y(x,z) dx dz over the waterplane solid.
# With x = s' * x_stem(z), u = v^2 (removes the sqrt kink at the bilge):
#   V = B * ∫_0^1 ∫_0^1 g(s') sec(v^2) x_stem(z(v)) T 2v ds' dv
# x_stem(z) = L + stem_rake * z / T, z = -T(1-u)  =>  x_stem(v) = L - rake + rake v^2
rake = params.stem_rake
keel_x = L - rake

def V_direct_2d(N: int) -> float:
    """Chunked 2-D trapezoid of the direct (non-separated) volume integral."""
    s1 = np.linspace(0.0, 1.0, N)
    v1 = np.linspace(0.0, 1.0, N)
    vv = v1 ** 2
    sec_vv = sec(vv)
    xstem_vv = (keel_x + rake * vv) * (2.0 * v1)
    row_int = np.empty(N)
    for i in range(N):
        row_int[i] = np.trapezoid(g(s1[i]) * sec_vv * xstem_vv, v1)
    return B * T * np.trapezoid(row_int, s1)

# Convergence study: the integrand has a slope kink at s'=midship_fraction and an
# integrable infinite-slope endpoint at s'=1 (fore_exponent < 1), so the uniform
# trapezoid converges slowly; the ladder must approach the declared value.
V_direct_ladder = [V_direct_2d(N) for N in (2001, 4001, 8001, 16001, 32001, 64001)]
V_direct = V_direct_ladder[-1]

# Awp = ∫_0^L B g(x/L) dx  (waterplane at u=1, sec(1)=1)
M = 200001
x1 = np.linspace(0.0, L, M)
Awp_direct = np.trapezoid(B * g(x1 / L), x1)

Cb_direct = V_direct / (L * B * T)

# A2: adaptive 1-D quadrature of the separated factors (cross-check of A1).
ig, _ = quad(lambda s: float(g(s)), 0.0, 1.0, points=[params.midship_fraction],
            limit=200, epsabs=1e-12, epsrel=1e-12)
i1, _ = quad(lambda u: float(sec(u)) * (keel_x + rake * u), 0.0, 1.0,
             points=[params.bilge_height], limit=200, epsabs=1e-12, epsrel=1e-12)
V_quad = B * T * ig * i1
Awp_quad = B * L * ig
Cb_quad = V_quad / (L * B * T)

ref_independent = {
    "displacement_volume": {"direct_2d": V_direct, "adaptive_quad": V_quad},
    "waterplane_area": {"direct_1d": Awp_direct, "adaptive_quad": Awp_quad},
    "block_coefficient": {"direct_2d": Cb_direct, "adaptive_quad": Cb_quad},
}
direct_convergence = {
    "V_direct_2d_ladder": V_direct_ladder,
    "declared": declared["displacement_volume"],
    "rel_dev_ladder": [abs(v - declared["displacement_volume"]) / declared["displacement_volume"]
                       for v in V_direct_ladder],
    "Cb_direct_2d_ladder": [v / (L * B * T) for v in V_direct_ladder],
}

ref_check = {}
for key, declared_value in declared.items():
    cands = list(ref_independent[key].values())
    errs = [abs(c - declared_value) / abs(declared_value) for c in cands]
    ref_check[key] = {
        "declared": declared_value,
        "independent": cands,
        "max_abs_rel_dev": max(errs),
        "supported": bool(max(errs) < REF_TOL),
    }

# ---------------------------------------------------------------------------
# Part B: independent mesh-side "got" at the finest rung (193x37)
# ---------------------------------------------------------------------------
finest = p["ladders"][-1]
trial = pc6.PC6Parameters(
    length=L, beam=B, draft=T,
    stem_rake=params.stem_rake, transom_ratio=params.transom_ratio,
    bilge_ratio=params.bilge_ratio, bilge_height=params.bilge_height,
    flare=params.flare, aft_exponent=params.aft_exponent,
    fore_exponent=params.fore_exponent, midship_fraction=params.midship_fraction,
    longitudinal_stations=finest[0], vertical_levels=finest[1],
)
mesh = pc6.build_mesh(trial)
V = np.array([[v[0], v[1], v[2]] for v in mesh.vertices], dtype=float)
F = np.array([[f[0], f[1], f[2]] for f in mesh.faces], dtype=np.int64)

# independent signed tetra sum: V = (1/6) |Σ v0 · (v1 × v2)|
a, b, c = V[F[:, 0]], V[F[:, 1]], V[F[:, 2]]
V_mesh = abs(np.einsum("ij,ij->i", a, np.cross(b, c)).sum()) / 6.0

# independent waterplane area: deck triangles (all vertices at z = 0)
zmax = np.max(np.abs(V[F, 2]), axis=1)
deck = zmax < 1e-9
Awp_mesh = 0.5 * np.sum(np.linalg.norm(np.cross(b[deck] - a[deck], c[deck] - a[deck]), axis=1))

Cb_mesh = V_mesh / (L * B * T)

rerun = json.loads((REPO_ROOT / "runs/case_cad_pc6_hydro_ladder/results.json").read_text())
finest_rung = [r for r in rerun["rungs"] if r["grid"] == f"{finest[0]}x{finest[1]}"][0]
rerun_got = finest_rung["measured"]
rerun_err = finest_rung["relative_error"]

got_check = {}
for key, mine in (("displacement_volume", V_mesh),
                  ("waterplane_area", Awp_mesh),
                  ("block_coefficient", Cb_mesh)):
    theirs = rerun_got[key]
    dev = abs(mine - theirs) / abs(theirs)
    my_err = abs(mine - declared[key]) / abs(declared[key])
    got_check[key] = {
        "independent_got": mine,
        "rerun_got": theirs,
        "abs_rel_dev": dev,
        "independent_rel_error_vs_declared_ref": my_err,
        "rerun_rel_error": rerun_err[key],
        "rel_error_match": bool(abs(my_err - rerun_err[key]) / rerun_err[key] < GOT_TOL),
        "agrees": bool(dev < GOT_TOL),
    }

# ---------------------------------------------------------------------------
# verdict
# ---------------------------------------------------------------------------
ref_ok = all(v["supported"] for v in ref_check.values())
got_ok = all(v["agrees"] and v["rel_error_match"] for v in got_check.values())
verdict = "PASS" if (ref_ok and got_ok) else "FAIL"

out = {
    "mission_id": "m35131",
    "benchmark": "CAD-PC6-HYDRO-LADDER",
    "predeclared_thresholds": {"ref_rel_dev": REF_TOL, "got_rel_dev": GOT_TOL},
    "direct_2d_convergence": direct_convergence,
    "ref_check": ref_check,
    "got_check_finest_rung": got_check,
    "ref_ok": ref_ok,
    "got_ok": got_ok,
    "verdict": verdict,
}
OUT.write_text(json.dumps(out, indent=2))
print(json.dumps(out, indent=2))
print(f"\nINDEPENDENT VERDICT: {verdict}")
sys.exit(0 if verdict == "PASS" else 1)
