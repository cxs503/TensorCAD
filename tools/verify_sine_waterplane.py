"""Check full-breadth waterplane moments against integrated sine and sine-squared strips."""
import argparse
import json
import math
from pathlib import Path

from tensorcad import HullParameters, generate_hull
from tensorcad.hull import analytic_hydrostatics
from tensorcad.hydrostatics_analytic import analytic_hydrostatics as surface_reference
from tensorcad.hydrostatics_analytic import waterplane_inertia_longitudinal, waterplane_inertia_transverse


def measure():
    rows = []
    for scale in (1., 2.):
        length, beam, draft = 10*scale, 2*scale, .8*scale
        for exponent, transverse, longitudinal in [
            (0, 1., 1/12), (1, 4/(3*math.pi), 1/(2*math.pi)-4/math.pi**3),
            (2, 5/16, 1/24-1/(4*math.pi**2)),
        ]:
            exact = [length*beam**3*transverse/12, beam*length**3*longitudinal]
            direct = [waterplane_inertia_transverse(length, beam, taper=exponent),
                      waterplane_inertia_longitudinal(length, beam, taper=exponent)]
            r = dict(scale=scale, length_m=length, beam_m=beam, draft_m=draft, exponent=exponent,
                     exact_m4=exact, strip_integrals_m4=direct, mesh=[])
            if exponent == 2:
                mixed = surface_reference(length, beam, draft, fore_exponent=2., aft_exponent=1.)
                area_factor = 1/math.pi + .25
                moment_factor = 3/16 + 3/(4*math.pi**2)
                r["mixed_taper"] = dict(reference_lcf_m=length*moment_factor/area_factor,
                                         measured_lcf_m=mixed.longitudinal_centre_flotation,
                                         exact_volume_m3=2*length*beam*draft*area_factor/3,
                                         measured_volume_m3=mixed.displacement_volume,
                                         wetted_area_m2=mixed.wetted_surface_area)
            if exponent:
                result = analytic_hydrostatics(length, beam, draft, fore_exponent=exponent, aft_exponent=exponent)
                r["public_hull_m4"] = [result.transverse_waterplane_inertia, result.longitudinal_waterplane_inertia]
                for n in (21, 41, 81):
                    p = HullParameters(length, beam, draft, n, 9, fore_exponent=exponent, aft_exponent=exponent)
                    mesh = generate_hull(p).hydrostatics
                    values = [mesh.transverse_waterplane_inertia, mesh.longitudinal_waterplane_inertia]
                    r["mesh"].append(dict(stations=n, moments_m4=values, relative_errors=[v/e-1 for v,e in zip(values,exact)]))
            rows.append(r)
    return rows


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check-against", type=Path)
    args = parser.parse_args()
    result = measure()
    if args.check_against and result != json.loads(args.check_against.read_bytes()):
        parser.exit(1, "waterplane moments differ from the archived results\n")
    print(json.dumps(result, indent=2, allow_nan=False))
