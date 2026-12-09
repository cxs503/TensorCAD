#!/usr/bin/env python3
"""Independent re-computation for audit m30983 (R1 re-verification of m30945).

This script deliberately does NOT import tensorcad.kovasznay.  It re-derives the
Kovasznay (1948) exact solution from the published closed form and evaluates the
steady incompressible NS residual from scratch, so a bug in the module under
test cannot hide behind its own formula.  It then compares:

  * spec ref  (from case.json / task spec)
  * this independent closed form
  * the module under test (tensorcad.kovasznay.KovasznayFlow)

All numbers are written to audit_independent.json (zero hand-copy).
"""
from __future__ import annotations

import json
import math
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT))

RE = 40.0
PROBES = ((0.0, 0.25), (0.0, 0.5), (0.5, 0.25))
SPEC_REF = {"u_at_0_0.25": 1.0, "v_at_0_0.25": -0.15338407146682986}
REL_TOL = 0.02
RESID_BAR = 1e-12


def lam_quad(re: float) -> float:
    # negative root of lam^2 - Re*lam - 4*pi^2 = 0
    return 0.5 * (re - math.sqrt(re * re + 16.0 * math.pi * math.pi))


def uv_closed(x: float, y: float, lam: float) -> tuple[float, float]:
    e = math.exp(lam * x)
    u = 1.0 - e * math.cos(2.0 * math.pi * y)
    v = lam / (2.0 * math.pi) * e * math.sin(2.0 * math.pi * y)
    return u, v


def ns_residual_scratch(x: float, y: float, lam: float, re: float) -> tuple[float, float, float]:
    """Steady 2-D incompressible NS residual, all derivatives by hand.

    R_u = u u_x + v u_y + p_x - nu (u_xx + u_yy)
    R_v = u v_x + v v_y + p_y - nu (v_xx + v_yy)
    div = u_x + v_y
    with p = p0 - exp(2 lam x)/2  ->  p_x = -lam exp(2 lam x), p_y = 0.
    """
    e = math.exp(lam * x)
    e2 = math.exp(2.0 * lam * x)
    c = math.cos(2.0 * math.pi * y)
    s = math.sin(2.0 * math.pi * y)
    nu = 1.0 / re
    u = 1.0 - e * c
    v = lam / (2.0 * math.pi) * e * s
    u_x = -lam * e * c
    u_y = 2.0 * math.pi * e * s
    v_x = lam * lam / (2.0 * math.pi) * e * s
    v_y = lam * e * c
    u_xx = -lam * lam * e * c
    u_yy = 4.0 * math.pi * math.pi * e * c
    v_xx = lam ** 3 / (2.0 * math.pi) * e * s
    v_yy = -2.0 * math.pi * lam * e * s
    p_x = -lam * e2
    p_y = 0.0
    r_u = u * u_x + v * u_y + p_x - nu * (u_xx + u_yy)
    r_v = u * v_x + v * v_y + p_y - nu * (v_xx + v_yy)
    div = u_x + v_y
    return r_u, r_v, div


def rel(got: float, ref: float) -> float:
    return abs(got - ref) / abs(ref)


def main() -> int:
    lam = lam_quad(RE)
    quad_res = abs(lam * lam - RE * lam - 4.0 * math.pi ** 2)

    # module under test
    from tensorcad.kovasznay import KovasznayFlow
    flow = KovasznayFlow(reynolds_number=RE)

    rows = []
    for (x, y) in PROBES:
        iu, iv = uv_closed(x, y, lam)
        mu, mv = flow.velocity(x, y)
        ru, rv, dv = ns_residual_scratch(x, y, lam, RE)
        rows.append({
            "point": [x, y],
            "indep": {"u": iu, "v": iv},
            "module": {"u": mu, "v": mv},
            "rel_err_module_vs_indep": {"u": rel(mu, iu), "v": rel(mv, iv)},
            "ns_residual_scratch": {"R_u": ru, "R_v": rv, "div": dv},
        })

    # headline spec comparison
    spec = {
        "u_at_0_0.25": {
            "spec_ref": SPEC_REF["u_at_0_0.25"],
            "indep": rows[0]["indep"]["u"],
            "module": rows[0]["module"]["u"],
            "rel_err_module_vs_spec": rel(rows[0]["module"]["u"], SPEC_REF["u_at_0_0.25"]),
            "rel_err_indep_vs_spec": rel(rows[0]["indep"]["u"], SPEC_REF["u_at_0_0.25"]),
        },
        "v_at_0_0.25": {
            "spec_ref": SPEC_REF["v_at_0_0.25"],
            "indep": rows[0]["indep"]["v"],
            "module": rows[0]["module"]["v"],
            "rel_err_module_vs_spec": rel(rows[0]["module"]["v"], SPEC_REF["v_at_0_0.25"]),
            "rel_err_indep_vs_spec": rel(rows[0]["indep"]["v"], SPEC_REF["v_at_0_0.25"]),
        },
    }

    worst_vel = max(r["rel_err_module_vs_indep"][k] for r in rows for k in ("u", "v"))
    worst_res = max(abs(v) for r in rows for v in r["ns_residual_scratch"].values())

    out = {
        "reynolds": RE,
        "lam": lam,
        "lam_quadratic_residual": quad_res,
        "rows": rows,
        "spec": spec,
        "worst": {"velocity_rel_error_module_vs_indep": worst_vel,
                  "ns_residual_scratch": worst_res},
        "gates": {
            "velocity_within_2pct": worst_vel <= REL_TOL,
            "residual_roundoff": worst_res <= RESID_BAR,
        },
    }
    (HERE / "audit_independent.json").write_text(json.dumps(out, indent=2) + "\n")
    print(json.dumps({
        "lam": lam,
        "quad_res": quad_res,
        "worst_vel_rel": worst_vel,
        "worst_res": worst_res,
        "spec_u": spec["u_at_0_0.25"],
        "spec_v": spec["v_at_0_0.25"],
        "gates": out["gates"],
    }, indent=2))
    return 0 if out["gates"]["velocity_within_2pct"] and out["gates"]["residual_roundoff"] else 1


if __name__ == "__main__":
    sys.exit(main())
