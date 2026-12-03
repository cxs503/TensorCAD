"""Check split sine hulls against trigonometric primitives and station-strip quadrature."""
import argparse
import json
import math
from pathlib import Path

from tensorcad import HullParameters, generate_hull
from tensorcad.hull import analytic_hydrostatics


def strip_reference(mesh):
    stations = {}
    for x, y, z in mesh.vertices:
        if abs(z) < 1e-13:
            stations.setdefault(x, []).append(y)
    widths = [(x, max(ys)-min(ys)) for x, ys in sorted(stations.items())]
    origin = (widths[0][0]+widths[-1][0])/2
    area = first = second = transverse = 0.
    for (left, w0), (right, w1) in zip(widths, widths[1:]):
        for a in ((1-1/math.sqrt(3))/2, (1+1/math.sqrt(3))/2):
            x = left + a*(right-left) - origin
            width = w0 + a*(w1-w0)
            weight = (right-left)/2
            area += width*weight
            first += x*width*weight
            second += x*x*width*weight
            transverse += width**3*weight/12
    return [origin+first/area, transverse, second-first**2/area]


def measure():
    rows = []
    for length, beam, draft in [(10., 2., .8), (20., 4., 1.6)]:
        area = beam*length*(1/math.pi+.25)
        first = 3/16+3/(4*math.pi**2)
        centre = length*first/(1/math.pi+.25)
        t = length*beam**3*(4/(3*math.pi)+5/16)/24
        mid = beam*length**3*(1/(2*math.pi)-4/math.pi**3+1/24-1/(4*math.pi**2))/2
        longitudinal = mid-area*(centre-length/2)**2
        for aft, fore in ((1., 2.), (2., 1.)):
            truth = [centre if aft == 1. else length-centre, t, longitudinal]
            ref = analytic_hydrostatics(length,beam,draft,fore_exponent=fore,aft_exponent=aft)
            measured = [ref.longitudinal_centre_flotation, ref.transverse_waterplane_inertia, ref.longitudinal_waterplane_inertia]
            meshes = []
            for n in (21, 41, 81):
                model = generate_hull(HullParameters(length,beam,draft,n,9,fore_exponent=fore,aft_exponent=aft))
                hydro = model.hydrostatics
                actual = [hydro.longitudinal_centre_flotation, hydro.transverse_waterplane_inertia, hydro.longitudinal_waterplane_inertia]
                strips = strip_reference(model.mesh)
                meshes.append(dict(stations=n, mesh=actual, strips=strips, relative_error=[x/y-1 for x,y in zip(actual,truth)]))
            rows.append(dict(length_m=length, beam_m=beam, draft_m=draft, aft=aft, fore=fore,
                             quantities=["flotation_centre_m","transverse_m4","longitudinal_m4"],
                             reference=truth, analytic=measured, midship_longitudinal_m4=mid, meshes=meshes))
    return rows


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check-against", type=Path)
    args = parser.parse_args()
    rows = measure()
    if args.check_against and rows != json.loads(args.check_against.read_bytes()):
        parser.exit(1, "split-taper observations differ from the archive\n")
    print(json.dumps(rows, indent=2, allow_nan=False))
