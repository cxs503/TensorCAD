#!/usr/bin/env python3
"""Independent re-verification for BENCH-CAD-TAYLOR-GREEN-DECAY (m30982, R1).

Deliberately independent of the module under test and of run.py's own
cross-checks:
  R1  high-precision (50-digit mpmath) evaluation of the closed-form decay
      factor exp(-2*nu*t) at the three sample times, compared with the
      case-spec reference value and with the module's TaylorGreenMode.decay;
  R2  fully symbolic Navier-Stokes verification (sympy) that the z-invariant
      mode u = A e^{-2 nu t} sin x cos y, v = -A e^{-2 nu t} cos x sin y,
      p = (A^2/4) e^{-4 nu t} (cos 2x + cos 2y) satisfies continuity and
      momentum EXACTLY (residual identically zero) -- i.e. the closed form
      really is an exact unsteady NS solution, independent of the module's
      numerical ns_residual;
  R3  hand-rolled least-squares fit of the amplitude decay rate from the
      module's amplitude time series (no numpy.polyfit, no module
      fit_decay_rate), compared with the analytic 2*nu;
  R4  tamper probes: the case-spec reference values must equal the
      high-precision closed form; run.py must not contain the reference
      numbers as hardcoded literals (got must be computed, not pasted).
"""
from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import mpmath
import sympy as sp

BENCH = Path(__file__).parent
REPO = BENCH.parents[1]
sys.path.insert(0, str(REPO))

from tensorcad.taylor_green import TaylorGreenMode  # noqa: E402

out: dict = {"mission_id": "m30982", "round": 1, "routes": {}}

# ---------------------------------------------------------------- R1
mpmath.mp.dps = 50
nu = mpmath.mpf("0.01")
times = [mpmath.mpf("0.1"), mpmath.mpf("0.5"), mpmath.mpf("1.0")]
hp_decay = [mpmath.exp(-2 * nu * t) for t in times]

case = json.loads((BENCH / "case.json").read_text())
ref_decay_t01 = mpmath.mpf(str(case["ref"][0]["value"]))
ref_rate = mpmath.mpf(str(case["ref"][1]["value"]))

mode = TaylorGreenMode(amplitude=1.0, viscosity=0.01)
mod_decay = [mpmath.mpf(repr(mode.decay(float(t)))) for t in times]

r1 = {
    "hp_decay_50digit": [str(h) for h in hp_decay],
    "case_ref_decay_t01": str(ref_decay_t01),
    "case_ref_vs_hp_rel_err": str(abs(ref_decay_t01 - hp_decay[0]) / hp_decay[0]),
    "module_decay": [str(m) for m in mod_decay],
    "module_vs_hp_rel_err": [str(abs(m - h) / h) for m, h in zip(mod_decay, hp_decay)],
    "hp_fitted_rate_2nu": str(2 * nu),
    "case_ref_rate": str(ref_rate),
    "case_ref_rate_vs_2nu_rel_err": str(abs(ref_rate - 2 * nu) / (2 * nu)),
}
out["routes"]["R1_high_precision"] = r1

# ---------------------------------------------------------------- R2
x, y, z, t, A, nu_s = sp.symbols("x y z t A nu", positive=True)
u = A * sp.exp(-2 * nu_s * t) * sp.sin(x) * sp.cos(y)
v = -A * sp.exp(-2 * nu_s * t) * sp.cos(x) * sp.sin(y)
w = sp.Integer(0)
p = (A ** 2 / 4) * sp.exp(-4 * nu_s * t) * (sp.cos(2 * x) + sp.cos(2 * y))

cont = sp.simplify(sp.diff(u, x) + sp.diff(v, y) + sp.diff(w, z))
conv_u = u * sp.diff(u, x) + v * sp.diff(u, y) + w * sp.diff(u, z)
conv_v = u * sp.diff(v, x) + v * sp.diff(v, y) + w * sp.diff(v, z)
res_u = sp.simplify(sp.diff(u, t) + conv_u + sp.diff(p, x) - nu_s * (sp.diff(u, x, 2) + sp.diff(u, y, 2) + sp.diff(u, z, 2)))
res_v = sp.simplify(sp.diff(v, t) + conv_v + sp.diff(p, y) - nu_s * (sp.diff(v, x, 2) + sp.diff(v, y, 2) + sp.diff(v, z, 2)))
res_w = sp.simplify(sp.diff(w, t) + conv_v * 0 + sp.diff(p, z) - nu_s * (sp.diff(w, x, 2) + sp.diff(w, y, 2) + sp.diff(w, z, 2)))

# amplitude decay rate read off the exact solution: u ~ e^{-2 nu t}
r2 = {
    "continuity_residual": str(cont),
    "momentum_residual_u": str(res_u),
    "momentum_residual_v": str(res_v),
    "momentum_residual_w": str(res_w),
    "exact_ns_solution": bool(cont == 0 and res_u == 0 and res_v == 0 and res_w == 0),
    "amplitude_decay_law": "exp(-2*nu*t)  ->  amplitude decay rate = 2*nu",
}
out["routes"]["R2_symbolic_ns"] = r2

# ---------------------------------------------------------------- R3
# hand-rolled LSQ on log(amplitude) vs t, using the MODULE's amplitude series
pts = [(float(t), mode.decay(float(t))) for t in times]
n = len(pts)
sx = sum(p[0] for p in pts)
sy = sum(math.log(p[1]) for p in pts)
sxx = sum(p[0] ** 2 for p in pts)
sxy = sum(p[0] * math.log(p[1]) for p in pts)
slope = (n * sxy - sx * sy) / (n * sxx - sx * sx)
my_rate = -slope
r3 = {
    "my_lsq_rate": my_rate,
    "analytic_2nu": 2 * 0.01,
    "rel_err": abs(my_rate - 0.02) / 0.02,
}
out["routes"]["R3_hand_lsq_fit"] = r3

# ---------------------------------------------------------------- R4
run_src = (BENCH / "run.py").read_text()
ref0_str = str(case["ref"][0]["value"])
r4 = {
    "ref0_literal_in_run_py": ref0_str in run_src,
    "ref1_literal_in_run_py": str(case["ref"][1]["value"]) in run_src,
    "note": ("if both False, run.py computes got from the module and reads "
             "ref from case.json -- no hardcoded got"),
}
out["routes"]["R4_tamper_probe"] = r4

# ---------------------------------------------------------------- gate
max_rel = max(abs(m - h) / h for m, h in zip(mod_decay, hp_decay))
tol = float(case["tolerance"]["rel_tol"])
out["gate"] = {
    "max_abs_rel_err_module_vs_hp": float(max_rel),
    "tolerance": tol,
    "pass": bool(max_rel <= tol and r2["exact_ns_solution"]
                 and r3["rel_err"] <= tol and not r4["ref0_literal_in_run_py"]),
}

(BENCH / "audit_independent.json").write_text(json.dumps(out, indent=2) + "\n")
print(json.dumps(out, indent=2))
