#!/usr/bin/env python3
"""Independent recompute for audit R1 (m30837) of CAD-CONE-VOLUME-LADDER.

Deliberately does NOT import tensorcad for the reference or the expected
mesh volumes:

* ref volume: closed form V = (1/3) pi r^2 h, cross-checked by an independent
  derivation -- direct integration of the circular cross-section
  V = int_0^h pi (r (1 - z/h))^2 dz -- and by mpmath high-precision 2*pi/3.
* expected mesh volume at rung n: the mesh is an inscribed regular n-gonal
  pyramid (verified in tensorcad/mesh_xval.cone: base ring at radius r,
  single apex, base triangulated from centre). Its volume is exact:
  V_n = (1/3) * h * A_n,  A_n = (n/2) r^2 sin(2 pi / n).
  This is a closed form for the *polyhedron the mesh represents*, derived
  here from polygon-area geometry, independent of the divergence-theorem
  summation the benchmark uses.

Compares against runs/case_cad_cone_volume_ladder/results.json (fresh rerun)
and re-evaluates the three gates.
"""
import json
import math

import numpy as np

R, H = 1.0, 2.0
RUNGS = [16, 32, 64]
TOL = 0.02

# --- reference, three independent routes ---------------------------------
ref_closed = (1.0 / 3.0) * math.pi * R**2 * H          # closed form
# direct integration of cross-section area A(z) = pi r^2 (1 - z/h)^2
z = np.linspace(0.0, H, 2_000_001)
ref_integral = float(np.trapezoid(np.pi * (R * (1.0 - z / H)) ** 2, z))
from mpmath import mp, mpf, pi
mp.dps = 50
ref_mpmath = float(mpf(2) * pi / 3)

assert abs(ref_closed - ref_mpmath) < 1e-15, (ref_closed, ref_mpmath)
assert abs(ref_integral - ref_closed) / ref_closed < 1e-9, ref_integral
print(f"ref closed form      = {ref_closed!r}")
print(f"ref cross-section int= {ref_integral!r}  (rel diff {abs(ref_integral-ref_closed)/ref_closed:.2e})")
print(f"ref mpmath 2*pi/3    = {ref_mpmath!r}")

# --- expected inscribed-pyramid volumes, closed form ----------------------
expected = {}
for n in RUNGS:
    A_n = (n / 2.0) * R**2 * math.sin(2.0 * math.pi / n)   # regular n-gon area
    expected[n] = (1.0 / 3.0) * H * A_n

with open("runs/case_cad_cone_volume_ladder/results.json") as f:
    res = json.load(f)

print("\nrung  got_vol            expected_pyramid   rel_err(got)      rel_err_expected  match")
ok = True
for n in RUNGS:
    got = res["got"][str(n)]["volume"]
    exp = expected[n]
    re_got = (got - ref_closed) / ref_closed
    re_exp = (exp - ref_closed) / ref_closed
    match = abs(got - exp) / exp < 1e-12
    ok &= match
    print(f"{n:<5} {got!r} {exp!r} {re_got!r} {re_exp!r} {match}")

# --- gates, re-evaluated from the rerun -----------------------------------
errs = [res["rel_error"][str(n)]["volume"] for n in RUNGS]
abs_errs = [abs(e) for e in errs]
all_negative = all(e < 0 for e in errs)
monotonic = all(abs_errs[i] > abs_errs[i + 1] for i in range(len(abs_errs) - 1))
finest_ok = abs_errs[-1] <= TOL
# error ratio per doubling of n (true order w.r.t. 1/n)
ratios = [abs_errs[i] / abs_errs[i + 1] for i in range(len(abs_errs) - 1)]
order_vs_n = [math.log2(r) for r in ratios]
print(f"\nall_negative={all_negative} monotonic={monotonic} finest<=tol({TOL})={finest_ok}")
print(f"error ratios per doubling of n: {ratios} -> order w.r.t. 1/n: {order_vs_n} (expect ~2)")

# topology sanity from the rerun
for n in RUNGS:
    topo = res["got"]  # topology lives in results.json ladder? check keys
print("results.json top-level keys:", sorted(res.keys()))

verdict = "PASS" if (ok and all_negative and monotonic and finest_ok) else "FAIL"
print(f"\nAUDIT RECOMPUTE VERDICT: {verdict}")
