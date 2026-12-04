"""Compare clipped dense JBC bow waterlines to two longitudinal station spacings."""
import argparse
import hashlib
import json
import math
from pathlib import Path

import numpy as np

from tools.baseline_fleet.verify_jbc_keel_support import trace_samples
from tools.baseline_fleet.verify_jbc_offset_coverage import DIGEST, SOURCE


def clipped_waterplane_area(x, y, start, stop):
    """Integrate both sides of an ordered half-breadth polyline over a covered strip."""
    if (len(x) < 2 or x.shape != y.shape or not np.all(np.isfinite([x, y]))
            or np.any(y < 0) or np.any(np.diff(x) < 0) or not x[0] <= start < stop <= x[-1]):
        raise ValueError("expected a finite monotone waterline covering the strip")
    lo = np.maximum(x[:-1], start)
    hi = np.minimum(x[1:], stop)
    mask = hi > lo
    lo, hi = lo[mask], hi[mask]
    origin = x[:-1][mask]
    value = y[:-1][mask]
    slope = np.diff(y)[mask] / np.diff(x)[mask]
    left = value + slope*(lo-origin)
    right = value + slope*(hi-origin)
    area = float(np.dot(hi-lo, left+right))
    # Close the clipped half-hull against the centreline. Include jumps at
    # coincident x without replacing them by an average ordinate.
    px = np.r_[start, np.column_stack((lo, hi)).ravel(), stop] - start
    py = np.r_[0., np.column_stack((left, right)).ravel(), 0.]
    polygon = float(np.dot(py, np.roll(px, -1)) - np.dot(px, np.roll(py, -1)))
    if not math.isclose(area, polygon, rel_tol=1e-12, abs_tol=1e-9):
        raise ArithmeticError("strip and mirrored polygon areas disagree")
    return area


def measure(path):
    if hashlib.sha256(path.read_bytes()).hexdigest() != DIGEST:
        raise ValueError("offset archive differs from pinned public source")
    with np.load(path, allow_pickle=False) as data:
        x, z, widths = (data[k] for k in ("stations", "heights", "half_breadths"))
    left, right = 252., 279.
    rows = []
    for i, (tx, ty) in enumerate(trace_samples(path, "wl_polylines.npy", len(z))):
        if z[i] > 16.5:
            break
        dense = clipped_waterplane_area(tx, ty, left, right)
        # Both table spacings use the same 280 m station to interpolate at 279 m.
        fore = x >= left
        xs, ys = x[fore], widths[fore, i]
        a7 = clipped_waterplane_area(xs, ys, left, right)
        a28 = clipped_waterplane_area(xs[::4], ys[::4], left, right)
        # Sample the detailed trace on the same clipped knots. This splits the
        # discrepancy into chord interpolation and differing knot ordinates.
        knots = np.r_[xs[(xs >= left) & (xs < right)], right]
        chord7 = clipped_waterplane_area(knots, np.interp(knots, tx, ty), left, right)
        ends = knots[[0, -1]]
        chord28 = clipped_waterplane_area(ends, np.interp(ends, tx, ty), left, right)
        rows.append(dict(height_m=float(z[i]), dense_m2=dense, station7_m2=a7, station28_m2=a28,
                         trace_chord7_m2=chord7, trace_chord28_m2=chord28))
    heights = np.array([row["height_m"] for row in rows])
    volumes = {}
    for column in ("dense", "station7", "station28", "trace_chord7", "trace_chord28"):
        areas = np.array([row[column+"_m2"] for row in rows])
        volumes[column] = float(np.dot(np.diff(heights), (areas[1:]+areas[:-1])/2))
    return dict(source=SOURCE, source_sha256=DIGEST, x_strip_m=[left, right],
                z_strip_m=[heights[0], heights[-1]], waterlines=rows, strip_volumes_m3=volumes,
                station7_minus_dense_m3=volumes["station7"]-volumes["dense"],
                station28_minus_dense_m3=volumes["station28"]-volumes["dense"])


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("input", type=Path)
    args = p.parse_args()
    print(json.dumps(measure(args.input), indent=2, allow_nan=False))
