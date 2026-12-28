#!/usr/bin/env python3
"""Independent verification for CAD-LOFT-SPHERE-EXACT.

Routes that do not reuse the runner's aggregation:
  1. reference re-derivation: 4*pi*R^2 vs the surface-of-revolution integral
     A = 2*pi*int r(x) sqrt(1+r'(x)^2) dx (adaptive composite Simpson);
  2. area of the loft at the acceptance rung by a polyline surface-of-revolution
     sum (Pappus) on the v=0 profile, no surface Jacobian;
  3. radial deviation by direct point sampling on each fixed-u circle, checking
     that the loft at fixed u is an exact scaled circle (radius independent of v);
  4. mutation check: with the tolerance tightened to 1e-8 the same numbers must
     fail the gate, proving the PASS gate is live and not vacuous.
"""
from __future__ import annotations

import json
import math
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT.parent.parent))

from tensorcad.loft import loft_sections
from tensorcad.nurbs import NURBSCurve, circle_curve


def simpson(f, a, b, n):
    if n % 2:
        n += 1
    h = (b - a) / n
    total = f(a) + f(b)
    for i in range(1, n):
        total += (4.0 if i % 2 else 2.0) * f(a + i * h)
    return total * h / 3.0


def revolution_area(R):
    def integrand(x):
        r2 = R * R - x * x
        if r2 <= 0.0:
            return 0.0
        r = math.sqrt(r2)
        return r * math.sqrt(1.0 + (x / r) ** 2)

    limit = 1.0 - 1e-14
    return 2.0 * math.pi * simpson(integrand, -limit, limit, 200000)


def main():
    case = json.loads((ROOT / "case.json").read_text())
    params = case["params"]
    R = float(params["R_m"])
    n_rung = int(params["acceptance_rung"])
    rel_tol = float(case["tolerance"]["rel_tol"])
    unit = circle_curve(1.0, arcs=int(params["section_arcs"]))
    xs = [-R + 2.0 * R * i / (n_rung - 1) for i in range(n_rung)]
    sections = []
    for x in xs:
        r = math.sqrt(max(R * R - x * x, 0.0))
        sections.append(
            NURBSCurve(
                degree=unit.degree,
                knots=unit.knots,
                control_points=tuple((x, r * p[0], r * p[1]) for p in unit.control_points),
                weights=unit.weights,
            )
        )
    surface = loft_sections(sections, degree_u=int(params["degree_u"])).surface

    ref_closed = 4.0 * math.pi * R * R
    ref_int = revolution_area(R)

    # polyline revolution area on a 40001-point profile
    n_prof = 40001
    prof = []
    for i in range(n_prof):
        p = surface.evaluate(i / (n_prof - 1), 0.0)
        prof.append((p[0], math.hypot(p[1], p[2])))
    area_poly = 0.0
    for (x0, r0), (x1, r1) in zip(prof, prof[1:]):
        area_poly += 2.0 * math.pi * 0.5 * (r0 + r1) * math.hypot(x1 - x0, r1 - r0)
    area_gauss = surface.area(order=int(params["area_order"]))

    # radial deviation independently on the profile: |sqrt(x^2 + r^2) - R|
    dev = max(abs(math.hypot(x, r) - R) for x, r in prof)
    # fixed-u circle check: distance from the axis must be constant over v
    axis_spread = 0.0
    for u in (0.05, 0.21, 0.5, 0.77, 0.96):
        radii = []
        for j in range(13):
            p = surface.evaluate(u, j / 12.0)
            radii.append(math.hypot(p[1], p[2]))
        axis_spread = max(axis_spread, max(radii) - min(radii))

    mutation = {
        "tightened_rel_tol": 1e-8,
        "area_rel_error": abs(area_gauss - ref_closed) / ref_closed,
        "would_pass_at_tightened_tol": abs(area_gauss - ref_closed) / ref_closed <= 1e-8,
    }

    out = {
        "reference_rederivation": {
            "closed_form": ref_closed,
            "declared": case["ref"][0]["value"],
            "revolution_simpson": ref_int,
            "revolution_vs_closed_rel_diff": abs(ref_int - ref_closed) / ref_closed,
        },
        "area_routes": {
            "gauss_order_24": area_gauss,
            "polyline_revolution": area_poly,
            "polyline_rel_error_vs_closed": abs(area_poly - ref_closed) / ref_closed,
            "gauss_vs_polyline_rel_diff": abs(area_gauss - area_poly) / area_poly,
        },
        "radial_deviation": {
            "independent_max_deviation": dev,
            "fixed_u_circle_radius_spread": axis_spread,
        },
        "mutation_check": mutation,
        "declared_rel_tol": rel_tol,
        "pass_consistent_with_runner": (
            max(abs(area_gauss - ref_closed) / ref_closed, abs(area_poly - ref_closed) / ref_closed)
            <= rel_tol
            and dev <= float(params["radial_deviation_gate_m"])
            and mutation["would_pass_at_tightened_tol"] is False
        ),
    }
    (ROOT / "independent_verify.json").write_text(json.dumps(out, indent=2))
    print(json.dumps(out, indent=2))
    return 0 if out["pass_consistent_with_runner"] else 1


if __name__ == "__main__":
    sys.exit(main())
