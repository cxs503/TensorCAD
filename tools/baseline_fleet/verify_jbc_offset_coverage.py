"""Measure the JBC design-draft volume interval supported by published offsets."""
import argparse
import hashlib
import json
import math
from pathlib import Path

import numpy as np

from tensorcad.offset_loft import offset_volume_bounds, simpson_integrate

DIRECTORY = Path(__file__).resolve().parents[2] / "docs/benchmarks/jbc-design-scale"
SOURCE = "https://github.com/5777-wq/OpenHull/blob/b1daa4d621cad63c6f254c960ec1c9231a239b04/examples/data/jbc_dense_offsets.npz"
DIGEST = "0b2e9d75111a9851305f4b560aa23cf212412ccf4145a497931f1e74894a599f"


def cell_integral(x, z, values):
    # Each bilinear cell integrates to its corner mean times area, on both sides.
    corners = values[1:, 1:] + values[:-1, 1:] + values[1:, :-1] + values[:-1, :-1]
    return float(np.sum(.5 * np.diff(x)[:, None] * np.diff(z) * corners))


def measure(path):
    if hashlib.sha256(path.read_bytes()).hexdigest() != DIGEST:
        raise ValueError("offset archive differs from the pinned public source")
    reference = json.loads((DIRECTORY / "reference.json").read_bytes())
    particulars = {r["quantity"]: r["full"] for r in reference["quantities"]}
    half_beam = particulars["beam"]/2
    with np.load(path, allow_pickle=False) as data:
        x, levels, widths = (data[k] for k in ("stations", "heights", "half_breadths"))
    submerged = levels <= particulars["draft"]
    z = np.r_[0., levels[submerged]]
    y = np.column_stack((np.full(len(x), np.nan), widths[:, submerged]))
    if z[-1] != particulars["draft"] or (x[0], x[-1]) != (0., 280.):
        raise ValueError("expected full-scale perpendicular stations and exact design waterline")
    lo, hi = offset_volume_bounds(x, z, y, maximum_half_beam=half_beam)
    for estimate, fill in ((lo, 0.), (hi, half_beam)):
        independent = cell_integral(x, z, np.where(np.isnan(y), fill, y))
        if not math.isclose(estimate, independent, rel_tol=1.e-14):
            raise ArithmeticError("independent cell integration failed")
    missing = np.isnan(y)
    span = {}
    for name, mask in (("keel", missing & (z==0.)), ("above_keel", missing & (z>0.))):
        span[name] = cell_integral(x, z, np.where(mask, half_beam, 0.))
    if not math.isclose(sum(span.values()), hi-lo, rel_tol=1.e-14):
        raise ArithmeticError("missing-volume partition does not close")
    waterline = 2*y[:, -1]
    displacement = particulars["displacement"]
    return dict(source=SOURCE, sha256=DIGEST, station_extent_m=[float(x[0]),float(x[-1])],
                waterline_extent_m=[0.,float(z[-1])], stations=len(x), submerged_levels_including_keel=len(z),
                missing_keel=int(missing[:,0].sum()), missing_above_keel=int(missing[:,1:].sum()),
                volume_interval_m3=[lo, hi], interval_width_by_source_m3=span,
                published_full_hull_displacement_m3=displacement,
                interval_endpoints_vs_full_hull_percent=[100*(v/displacement-1.) for v in (lo,hi)],
                design_waterplane_between_perpendiculars_m2=dict(
                    trapezoid=float(np.sum(np.diff(x)*(waterline[1:]+waterline[:-1])/2)),
                    simpson=simpson_integrate(waterline,x)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source_npz", type=Path)
    parser.add_argument("--check-against", type=Path)
    args = parser.parse_args()
    result = measure(args.source_npz)
    if args.check_against:
        expected = json.loads(args.check_against.read_bytes())
        for key in result:
            if key in ("volume_interval_m3","interval_endpoints_vs_full_hull_percent"):
                np.testing.assert_allclose(result[key], expected[key], rtol=1.e-12, atol=1.e-12)
            elif isinstance(result[key], dict):
                if result[key].keys() != expected[key].keys():
                    raise ValueError(f"archive keys differ at {key}")
                for name, value in result[key].items():
                    np.testing.assert_allclose(value,expected[key][name],rtol=1.e-12,atol=1.e-12)
            elif result[key] != expected[key]:
                raise ValueError(f"archive differs at {key}")
    print(json.dumps(result, indent=2, allow_nan=False))
