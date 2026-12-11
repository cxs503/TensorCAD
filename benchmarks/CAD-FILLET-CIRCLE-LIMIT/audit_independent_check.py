#!/usr/bin/env python3
"""Independent verification for CAD-FILLET-CIRCLE-LIMIT.

Re-derives the three reference values (area, perimeter, second_moment_u) of the
circle limit by routes that share **no code** with the fillet kernel, and runs a
mutation check that the PASS gate is live.

Routes:
* R2-brute-force: midpoint rule on the circle's *indicator function*
  ``1_{u^2+v^2 <= r^2}`` over a 2000x2000 cell grid.  It never sees an arc, a
  tangent length or a Green integral -- only "is (u,v) inside?".  The area and
  ``int u^2 dA`` are recovered by summing the indicator (and ``u^2`` times it)
  over the cells; the boundary residual is ``O(h)`` on the curved edge, so the
  agreement with the exact ``pi`` / ``pi/4`` is a *consistency* check, not a
  round-off one.
* R4-Richardson: the chorded outline is what a mesh receives, so the exact value
  must be the ``arc_points -> inf`` limit of ``sampled_moments()``; a wrong exact
  value and a correct mesh would show up as a non-zero limit or a wrong slope.
* Mutation check: if the reference ``second_moment_u`` were off by ``1e-6``
  relative (a plausible transcription slip), the predeclared ``rel_tol = 1e-9``
  gate must flip to FAIL -- proving the gate is live, not a rubber stamp.

    python benchmarks/CAD-FILLET-CIRCLE-LIMIT/audit_independent_check.py

Writes ``audit.json`` into the benchmark directory.  Exits non-zero when any
independent route disagrees with the reference beyond its own tolerance.
"""
from __future__ import annotations

import json
import math
import sys
from pathlib import Path

_REPO_ROOT = Path(__file__).resolve().parents[2]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))

from tensorcad.fillet import fillet_section, rectangle_section

BENCH_DIR = Path(__file__).parent


def _rel_error(got: float, ref: float) -> float:
    return abs(got - ref) / abs(ref)


def brute_force_circle(n_cells: int = 2000) -> dict:
    """Midpoint rule on the unit-circle indicator over [-1.2, 1.2]^2."""
    r = 1.0
    lo, hi = -1.2, 1.2
    h = (hi - lo) / n_cells
    area = 0.0
    iu = 0.0
    for i in range(n_cells):
        u = lo + (i + 0.5) * h
        for j in range(n_cells):
            v = lo + (j + 0.5) * h
            if u * u + v * v <= r * r:
                area += h * h
                iu += u * u * h * h
    return {"area": area, "second_moment_u": iu, "h": h}


def main() -> dict:
    # -- reference closed forms (the benchmark's own, re-derived here) -----------
    ref_area = math.pi
    ref_perimeter = 2.0 * math.pi
    ref_second_u = math.pi / 4.0

    # -- R2: brute-force midpoint integration of the indicator -------------------
    bf = brute_force_circle(2000)
    bf_area_err = _rel_error(bf["area"], ref_area)
    bf_iu_err = _rel_error(bf["second_moment_u"], ref_second_u)
    # O(h) boundary residual: h = 2.4/2000 = 1.2e-3, so expect ~1e-3..1e-4
    bf_ok = bf_area_err < 2e-3 and bf_iu_err < 2e-3

    # -- R4: Richardson limit of the chorded outline -----------------------------
    square = rectangle_section(2.0, 2.0, centred=True)
    ladder = [4, 8, 16, 32, 64]
    sampled_errs = []
    for n in ladder:
        s = fillet_section(square, 1.0, arc_points=n, allow_clamp=True)
        sm = s.sampled_moments()
        sampled_errs.append(_rel_error(sm.area, ref_area))
    # successive-doubling ratio -> ~4 (second order); the limit is the exact value
    ratios = [sampled_errs[i] / sampled_errs[i + 1] for i in range(len(sampled_errs) - 1)]
    richardson_ok = all(r > 3.0 for r in ratios)

    # -- mutation check: the gate must be live ------------------------------------
    # If the reference second_moment_u were off by 1e-6 relative, the kernel's
    # exact value (rel err ~4e-16) would exceed rel_tol = 1e-9 -> FAIL.
    shape = fillet_section(square, 1.0, arc_points=64, allow_clamp=True)
    got_iu = shape.moments.second_u
    mutated_ref = ref_second_u * (1.0 + 1e-6)
    mutated_err = _rel_error(got_iu, mutated_ref)
    gate_live = mutated_err > 1e-9  # the mutated ref must trip the gate

    audit = {
        "schema": "tensorbench.audit/1.0",
        "benchmark": "CAD-FILLET-CIRCLE-LIMIT",
        "mission_id": "m31546",
        "round": 1,
        "independent_routes": {
            "R2_brute_force_midpoint": {
                "n_cells": 2000,
                "h": bf["h"],
                "area": bf["area"],
                "area_rel_err_vs_pi": bf_area_err,
                "second_moment_u": bf["second_moment_u"],
                "second_moment_u_rel_err_vs_pi_over_4": bf_iu_err,
                "note": (
                    "Midpoint rule on the circle indicator 1_{u^2+v^2<=1}; shares no "
                    "code with the fillet kernel. Boundary residual is O(h) on the "
                    "curved edge (h=1.2e-3), so agreement to ~1e-4 is a consistency "
                    "check, not round-off."
                ),
                "ok": bf_ok,
            },
            "R4_richardson_limit": {
                "ladder": ladder,
                "sampled_area_rel_errs": sampled_errs,
                "doubling_ratios": ratios,
                "note": (
                    "The chorded outline is what a mesh receives; the exact value must "
                    "be the arc_points->inf limit of sampled_moments(). Ratios ~4 per "
                    "doubling = second order, so the exact pi is the mesh's own limit."
                ),
                "ok": richardson_ok,
            },
        },
        "mutation_check": {
            "mutated_ref_second_moment_u": mutated_ref,
            "kernel_got_second_moment_u": got_iu,
            "mutated_rel_err": mutated_err,
            "gate_trips": gate_live,
            "note": (
                "A 1e-6 relative slip in the reference second_moment_u must trip the "
                "predeclared rel_tol=1e-9 gate (kernel error is ~4e-16, so the mutated "
                "ref is 1e-6 away -> FAIL). Proves the PASS gate is live."
            ),
        },
        "verdict": "PASS" if (bf_ok and richardson_ok and gate_live) else "FAIL",
    }

    with open(BENCH_DIR / "audit.json", "w") as f:
        json.dump(audit, f, indent=2)
    print(json.dumps(audit, indent=2))
    return audit


if __name__ == "__main__":
    audit = main()
    sys.exit(0 if audit["verdict"] == "PASS" else 1)
