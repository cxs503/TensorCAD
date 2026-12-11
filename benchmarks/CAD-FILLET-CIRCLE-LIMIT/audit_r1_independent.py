#!/usr/bin/env python3
"""R1 independent re-audit for CAD-FILLET-CIRCLE-LIMIT (mission m31577).

Written by the independent reviewer; shares NO code with run.py or with
m31546's audit_independent_check.py.  Three independent routes:

* N1 quadrature: 1D Gauss-Legendre (numpy.polynomial.legendre.leggauss, n=200)
  of the circle's indicator and of u^2*indicator over the bounding square
  [-1,1]^2 -- a completely different discretisation from the kernel's
  Green's-theorem path integrals and from m31546's 2000x2000 midpoint grid.
* N2 polar:       analytic-in-r, numeric-in-theta: A = int_0^{2pi} (r^2/2) dtheta,
  P = int_0^{2pi} r dtheta, I_u = int_0^{2pi} int_0^r (rho^2 cos^2 theta) rho d rho d theta
  with the inner integral exact and the outer a 4096-point trapezoid (periodic,
  spectrally accurate for smooth integrands).
* N3 kernel:      call tensorcad.fillet.fillet_section directly (bypassing
  run.py) and recompute rel_error against the case.json ref values.

Writes audit_r1_results.json next to this file.
"""
from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import numpy as np

_REPO_ROOT = Path(__file__).resolve().parents[2]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))

from tensorcad.fillet import fillet_section, rectangle_section  # noqa: E402

R = 1.0
case = json.loads((Path(__file__).parent / "case.json").read_text())
ref = {q["quantity"]: q["value"] for q in case["ref"]}
tol = case["tolerance"]["rel_tol"]


def rel(got: float, want: float) -> float:
    return abs(got - want) / abs(want)


# ---- N1: Gauss-Legendre quadrature of the indicator over [-1,1]^2 ----------
n = 200
x, wx = np.polynomial.legendre.leggauss(n)
u = x                        # already in [-1,1]
w = wx
inside = (u[:, None] ** 2 + u[None, :] ** 2) <= R * R
area_n1 = float((w[:, None] * w[None, :] * inside).sum())
iu_n1 = float((w[:, None] * w[None, :] * (u[:, None] ** 2) * inside).sum())

# ---- N2: polar, exact inner integral, trapezoid in theta -------------------
m = 4096
th = np.linspace(0.0, 2.0 * np.pi, m, endpoint=False)
dth = 2.0 * np.pi / m
area_n2 = float(np.sum(np.full(m, R * R / 2.0)) * dth)  # periodic trapezoid
perim_n2 = float(np.sum(np.full(m, R)) * dth)
# I_u = int_0^{2pi} (R^4/4) cos^2(theta) dtheta
iu_n2 = float(np.sum((R ** 4 / 4.0) * np.cos(th) ** 2) * dth)

# ---- N3: kernel, direct call, bypassing run.py ------------------------------
square = rectangle_section(2.0 * R, 2.0 * R, centred=True)
shape = fillet_section(square, R, arc_points=64, allow_clamp=True)
mom = shape.moments
got = {
    "area": mom.area,
    "perimeter": mom.perimeter,
    "second_moment_u": mom.second_u,
    "second_moment_v": mom.second_v,
    "polar_second_moment": mom.polar_second_moment,
    "centroid": list(mom.centroid),
    "area_crosscheck_error": shape.area_crosscheck_error,
    "clamped": shape.clamped,
}
rel_err = {
    "area": rel(mom.area, ref["area"]),
    "perimeter": rel(mom.perimeter, ref["perimeter"]),
    "second_moment_u": rel(mom.second_u, ref["second_moment_u"]),
}
max_rel = max(rel_err.values())

# ---- cross-checks ------------------------------------------------------------
# (a) case.json ref values vs textbook closed forms (independent of run.py)
closed = {
    "area": math.pi * R * R,
    "perimeter": 2.0 * math.pi * R,
    "second_moment_u": math.pi * R ** 4 / 4.0,
}
ref_vs_closed = {k: rel(ref[k], closed[k]) for k in closed}
# (b) independent numerical routes vs case.json ref
n1_vs_ref = {"area": rel(area_n1, ref["area"]), "second_moment_u": rel(iu_n1, ref["second_moment_u"])}
n2_vs_ref = {
    "area": rel(area_n2, ref["area"]),
    "perimeter": rel(perim_n2, ref["perimeter"]),
    "second_moment_u": rel(iu_n2, ref["second_moment_u"]),
}

out = {
    "mission_id": "m31577",
    "role": "R1 independent re-audit",
    "n1_gauss_legendre_200": {"area": area_n1, "second_moment_u": iu_n1, "vs_ref": n1_vs_ref},
    "n2_polar_trapz_4096": {"area": area_n2, "perimeter": perim_n2, "second_moment_u": iu_n2, "vs_ref": n2_vs_ref},
    "n3_kernel_direct": {"got": got, "rel_error": rel_err, "max_rel_error": max_rel},
    "ref_vs_closed_form": ref_vs_closed,
    "tolerance": tol,
    "gate": max_rel <= tol,
}
out_path = Path(__file__).parent / "audit_r1_results.json"
out_path.write_text(json.dumps(out, indent=2))
print(json.dumps(out, indent=2))
sys.exit(0 if out["gate"] else 1)
