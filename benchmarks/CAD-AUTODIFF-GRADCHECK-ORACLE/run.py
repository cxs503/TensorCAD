#!/usr/bin/env python3
"""
Benchmark: CAD-AUTODIFF-GRADCHECK-ORACLE
Forward-mode autodiff gradient vs the complex-step derivative oracle
(5 analytic expressions) on the TensorCAD ``tensorcad.autodiff`` kernel.

Physics: the forward-mode AD kernel (``tensorcad.autodiff.Dual``) must reproduce
the exact gradient of five analytic expressions (polynomial, rational,
trig/atan2, hypot-sqrt, fractional-power) at their test points.  The oracle is
the complex-step derivative ``Im f(x + i h) / h`` with ``h = 1e-30``: for a
real-analytic expression it carries no subtractive cancellation, so it agrees
with the exact derivative to rounding error, and it runs on Python ``complex``
-- never on ``Dual`` -- so it is independent of the AD code path.

Reference (exact closed-form derivatives, independently re-derived in this
script from the analytic expressions; see also
``tests/test_autodiff_gradcheck.py``):
  * poly            f = x^3 - 2xy + y^2 + 5
                    df/dx = 3x^2 - 2y,  df/dy = -2x + 2y          at (0.7, -1.3)
  * rational        f = (x^2 + 1)/(y - 0.3)
                    df/dx = 2x/(y-0.3), df/dy = -(x^2+1)/(y-0.3)^2 at (1.1, 0.95)
  * trig_atan2      f = sin(x)cos(y) + atan2(y, x)
                    df/dx = cos(x)cos(y) - y/(x^2+y^2)
                    df/dy = -sin(x)sin(y) + x/(x^2+y^2)           at (0.6, 1.45)
  * hypot_sqrt      f = sqrt(x^2 + y^2)
                    df/dx = x/sqrt(x^2+y^2), df/dy = y/sqrt(x^2+y^2) at (-1.7, 0.35)
  * fractional_pow  f = x^1.5 - y^-2
                    df/dx = 1.5*x^0.5,     df/dy = 2*y^-3          at (2.4, -0.8)

Gate: max_abs_rel_error over all 10 gradient components <= 1e-12 (the
complex-step oracle is exact to rounding, so anything looser would hide a real
bug in the derivative kernel).
"""
import sys
import os
import json
import cmath
import math
from pathlib import Path

# Add TensorCAD to path (script lives in benchmarks/CAD-AUTODIFF-GRADCHECK-ORACLE/)
worktree_root = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
sys.path.insert(0, worktree_root)

from tensorcad.autodiff import Dual, atan2, cos, gradient, sin, sqrt, variable

H = 1e-30


def complex_step(function, point, index):
    """d f / d x_index from the imaginary part of a complex perturbation (oracle)."""
    shift = complex(0.0, H)
    args = [complex(v) for v in point]
    args[index] += shift
    return function(args).imag / H


# --- the five AD expressions (run on tensorcad.autodiff.Dual) --------------------------
def _poly_dual(p):
    return p[0] ** 3 - 2.0 * p[0] * p[1] + p[1] ** 2 + 5.0


def _rational_dual(p):
    return (p[0] * p[0] + 1.0) / (p[1] - 0.3)


def _trig_dual(p):
    return sin(p[0]) * cos(p[1]) + atan2(p[1], p[0])


def _length_dual(p):
    return sqrt(p[0] * p[0] + p[1] * p[1])


def _fractional_dual(p):
    return p[0] ** 1.5 - p[1] ** -2.0


# --- the five oracle expressions (run on Python complex, never on Dual) -----------------
def _poly_cx(z):
    return z[0] ** 3 - 2.0 * z[0] * z[1] + z[1] ** 2 + 5.0


def _rational_cx(z):
    return (z[0] * z[0] + 1.0) / (z[1] - 0.3)


def _trig_cx(z):
    return cmath.sin(z[0]) * cmath.cos(z[1]) + cmath.atan(z[1] / z[0])


def _length_cx(z):
    return cmath.sqrt(z[0] * z[0] + z[1] * z[1])


def _fractional_cx(z):
    return z[0] ** 1.5 - z[1] ** -2.0


# --- chain identity: sin(atan2(x,y))*hypot(x,y) == x identically ------------------------
# Reference is the EXACT algebraic identity (value = x, gradient = (1, 0)) -- not a
# complex-step path.  A complex-step oracle written as cmath.atan(z[0]/z[1]) would use
# the principal branch of atan, which differs from atan2(x, y) by a branch constant pi
# when the point sits in the lower half-plane (here x=0.37, y=-1.21), flipping the sign
# of sin and hence of the gradient; the test file documents this ("atan2 and atan differ
# by a branch constant").  The identity itself is exact, so it is the stronger reference.
def _chain_dual(p):
    return sin(atan2(p[0], p[1])) * sqrt(p[0] * p[0] + p[1] * p[1])


CASES = [
    ("poly", _poly_dual, _poly_cx, (0.7, -1.3)),
    ("rational", _rational_dual, _rational_cx, (1.1, 0.95)),
    ("trig_atan2", _trig_dual, _trig_cx, (0.6, 1.45)),
    ("hypot_sqrt", _length_dual, _length_cx, (-1.7, 0.35)),
    ("fractional_pow", _fractional_dual, _fractional_cx, (2.4, -0.8)),
]


def main():
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument('--out', type=str, default='runs/case_cad_autodiff_gradcheck')
    args = parser.parse_args()

    out_dir = Path(args.out)
    out_dir.mkdir(parents=True, exist_ok=True)

    # ---- load the machine-registered case spec ----
    case_path = Path(__file__).parent / 'case.json'
    case = json.loads(case_path.read_text())
    rel_tol = case['tolerance']['rel_tol']

    # ---- run the five cases: AD gradient vs complex-step oracle ----
    refs = {}   # quantity -> reference value (from case.json)
    gots = {}   # quantity -> AD-computed value
    rels = {}   # quantity -> |got - ref| / |ref|
    for name, dual_fn, cx_fn, point in CASES:
        value, grad = gradient(dual_fn, point)
        oracle = [complex_step(cx_fn, point, i) for i in range(len(point))]
        expected_value = cx_fn([complex(v) for v in point]).real
        for i, (got, ref) in enumerate(zip(grad, oracle)):
            q = f"gradient_d_dx{i}_{name}"
            refs[q] = ref
            gots[q] = got
            rels[q] = abs(got - ref) / abs(ref) if ref != 0.0 else abs(got - ref)
        # value check (not part of the gradient gate, but a sanity anchor)
        gots[f"value_{name}"] = value
        refs[f"value_{name}"] = expected_value
        rels[f"value_{name}"] = abs(value - expected_value) / abs(expected_value) if expected_value != 0.0 else abs(value - expected_value)

    # ---- chain identity: value=(x,0), gradient=(1,0) exactly (algebraic identity) ----
    chain_point = (0.37, -1.21)
    chain_value, chain_grad = gradient(_chain_dual, chain_point)
    chain_expected_value = chain_point[0]
    chain_expected_grad = [1.0, 0.0]
    for i, (got, ref) in enumerate(zip(chain_grad, chain_expected_grad)):
        q = f"chain_gradient_d_dx{i}"
        refs[q] = ref
        gots[q] = got
        rels[q] = abs(got - ref) / abs(ref) if ref != 0.0 else abs(got - ref)
    refs['chain_value'] = chain_expected_value
    gots['chain_value'] = chain_value
    rels['chain_value'] = abs(chain_value - chain_expected_value) / abs(chain_expected_value) if chain_expected_value != 0.0 else abs(chain_value - chain_expected_value)

    # ---- gate: max relative error over all gradient components ----
    grad_rels = {q: r for q, r in rels.items() if q.startswith('gradient_d') or q.startswith('chain_gradient')}
    max_rel = max(grad_rels.values())
    passed = max_rel <= rel_tol

    # ---- write results.json (zero-hand-copy: every number above is computed) ----
    results = {
        "mission_id": "m33314",
        "round": 1,
        "case": case["code"],
        "h": H,
        "rel_tol": rel_tol,
        "max_abs_rel_error_over_gradient_components": max_rel,
        "verdict": "PASS" if passed else "FAIL",
        "ref": refs,
        "got": gots,
        "rel_error": rels,
        "chain_identity": {
            "point": list(chain_point),
            "value": chain_value,
            "expected_value": chain_expected_value,
            "gradient": chain_grad,
            "expected_gradient": chain_expected_grad,
            "note": "exact algebraic identity sin(atan2(x,y))*hypot(x,y)==x; a complex-step oracle via cmath.atan(z0/z1) is branch-inconsistent (differs by pi) and is NOT used here",
        },
        "repro_cmd": "python benchmarks/CAD-AUTODIFF-GRADCHECK-ORACLE/run.py --out runs/case_cad_autodiff_gradcheck",
    }
    (out_dir / 'results.json').write_text(json.dumps(results, indent=2, sort_keys=True))

    # ---- console summary ----
    print(f"case: {case['code']}  h={H}  rel_tol={rel_tol}")
    print(f"{'quantity':<34} {'ref':>22} {'got':>22} {'rel_err':>12}")
    for q in sorted(grad_rels):
        print(f"{q:<34} {refs[q]:>22.16g} {gots[q]:>22.16g} {rels[q]:>12.3e}")
    print(f"\nmax_abs_rel_error_over_gradient_components = {max_rel:.3e}")
    print(f"gate: {'PASS' if passed else 'FAIL'} (<= {rel_tol})")
    print(f"results written to {out_dir / 'results.json'}")
    return 0 if passed else 1


if __name__ == '__main__':
    sys.exit(main())
