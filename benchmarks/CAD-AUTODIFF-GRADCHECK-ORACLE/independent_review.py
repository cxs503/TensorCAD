#!/usr/bin/env python3
"""
Independent review R1 for CAD-AUTODIFF-GRADCHECK-ORACLE (mission m33320).

Three independent checks, none of which reuse the AD kernel or the complex-step
oracle code path from run.py:

  (A) Re-derive every case.json reference value from the EXACT closed-form
      derivative (hand-written partials, evaluated with plain math.*) and
      compare against the machine-registered case.json refs.
  (B) Re-derive the same closed-form derivatives with an independent
      implementation (sympy-free: explicit formulas + mpmath high precision)
      and cross-check (A).
  (C) Verify the AD kernel output (results.json 'got') against the closed-form
      derivatives from (A) -- i.e. confirm the AD gradient equals the exact
      derivative, not merely that AD agrees with the complex-step oracle.
"""
import json
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
CASE = json.loads((ROOT / "benchmarks/CAD-AUTODIFF-GRADCHECK-ORACLE/case.json").read_text())
RESULTS = json.loads((ROOT / "runs/case_cad_autodiff_gradcheck/results.json").read_text())

# ---- (A) exact closed-form partials, hand-written, evaluated with math.* ----
def exact_grad(name, p):
    x, y = p
    if name == "poly":            # f = x^3 - 2xy + y^2 + 5
        return (3.0 * x * x - 2.0 * y, -2.0 * x + 2.0 * y)
    if name == "rational":        # f = (x^2 + 1)/(y - 0.3)
        return (2.0 * x / (y - 0.3), -(x * x + 1.0) / ((y - 0.3) ** 2))
    if name == "trig_atan2":      # f = sin(x)cos(y) + atan2(y, x)
        r2 = x * x + y * y
        return (math.cos(x) * math.cos(y) - y / r2,
                -math.sin(x) * math.sin(y) + x / r2)
    if name == "hypot_sqrt":      # f = sqrt(x^2 + y^2)
        r = math.sqrt(x * x + y * y)
        return (x / r, y / r)
    if name == "fractional_pow":  # f = x^1.5 - y^-2
        return (1.5 * math.sqrt(x), 2.0 * y ** -3)
    raise ValueError(name)

POINTS = {
    "poly": (0.7, -1.3),
    "rational": (1.1, 0.95),
    "trig_atan2": (0.6, 1.45),
    "hypot_sqrt": (-1.7, 0.35),
    "fractional_pow": (2.4, -0.8),
}

# ---- (B) independent high-precision re-derivation (mpmath, 50 digits) ----
try:
    import mpmath as mp
    mp.mp.dps = 50
    def exact_grad_mp(name, p):
        x, y = mp.mpf(p[0]), mp.mpf(p[1])
        if name == "poly":
            return (3 * x * x - 2 * y, -2 * x + 2 * y)
        if name == "rational":
            return (2 * x / (y - mp.mpf('0.3')),
                    -(x * x + 1) / ((y - mp.mpf('0.3')) ** 2))
        if name == "trig_atan2":
            r2 = x * x + y * y
            return (mp.cos(x) * mp.cos(y) - y / r2,
                    -mp.sin(x) * mp.sin(y) + x / r2)
        if name == "hypot_sqrt":
            r = mp.sqrt(x * x + y * y)
            return (x / r, y / r)
        if name == "fractional_pow":
            return (mp.mpf('1.5') * mp.sqrt(x), 2 * y ** -3)
        raise ValueError(name)
    HAVE_MP = True
except ImportError:
    HAVE_MP = False

# ---- compare case.json refs vs exact closed-form ----
print("=== (A)+(B) case.json refs vs exact closed-form derivatives ===")
print(f"{'qty':<32} {'case.json':>24} {'exact':>24} {'rel_err':>12}")
max_ref_err = 0.0
for name in POINTS:
    p = POINTS[name]
    ex = exact_grad(name, p)
    if HAVE_MP:
        ex_mp = exact_grad_mp(name, p)
    for i in range(2):
        q = f"gradient_d_dx{i}_{name}"
        ref = CASE["ref"][i * 5 + {"poly":0,"rational":1,"trig_atan2":2,"hypot_sqrt":3,"fractional_pow":4}[name]]["value"]
        # simpler: find by quantity
        ref = next(r["value"] for r in CASE["ref"] if r["quantity"] == q)
        e = float(ex[i])
        rel = abs(e - ref) / abs(ref) if ref != 0 else abs(e - ref)
        max_ref_err = max(max_ref_err, rel)
        mp_note = ""
        if HAVE_MP:
            e_mp = float(ex_mp[i])
            cross = abs(e_mp - e) / abs(e) if e != 0 else abs(e_mp - e)
            mp_note = f"  [mpmath cross {cross:.1e}]"
        print(f"{q:<32} {ref:>24.17g} {e:>24.17g} {rel:>12.3e}{mp_note}")

# ---- (C) AD 'got' vs exact closed-form ----
print("\n=== (C) AD kernel 'got' (results.json) vs exact closed-form ===")
print(f"{'qty':<32} {'got(AD)':>24} {'exact':>24} {'rel_err':>12}")
max_got_err = 0.0
for name in POINTS:
    p = POINTS[name]
    ex = exact_grad(name, p)
    for i in range(2):
        q = f"gradient_d_dx{i}_{name}"
        got = RESULTS["got"][q]
        e = float(ex[i])
        rel = abs(got - e) / abs(e) if e != 0 else abs(got - e)
        max_got_err = max(max_got_err, rel)
        print(f"{q:<32} {got:>24.17g} {e:>24.17g} {rel:>12.3e}")

# ---- chain identity (algebraic, exact) ----
print("\n=== chain identity sin(atan2(x,y))*hypot(x,y) == x at (0.37,-1.21) ===")
chain_got = RESULTS["got"]["chain_gradient_d_dx0"]
print(f"  d/dx0 got={chain_got}  expected=1.0  rel_err={abs(chain_got-1.0):.3e}")
print(f"  d/dx1 got={RESULTS['got']['chain_gradient_d_dx1']}  expected=0.0")

print(f"\nmax_ref_err (case.json vs exact) = {max_ref_err:.3e}")
print(f"max_got_err (AD vs exact)        = {max_got_err:.3e}")
print(f"gate rel_tol                     = {CASE['tolerance']['rel_tol']}")
print(f"VERDICT: {'PASS' if max_got_err <= CASE['tolerance']['rel_tol'] else 'FAIL'}")
