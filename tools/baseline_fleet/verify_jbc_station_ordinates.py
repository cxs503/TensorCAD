"""Compare JBC table ordinates with point and local envelope waterline readings."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from tools.baseline_fleet.verify_jbc_keel_support import trace_samples
from tools.baseline_fleet.verify_jbc_offset_coverage import DIGEST, SOURCE


def readings(x, y, centre, radius):
    """Point on the outer branch and maximum over a closed, fully supported bin."""
    lo, hi = centre - radius, centre + radius
    if not x[0] <= lo < centre < hi <= x[-1]:
        raise ValueError("incomplete station window")
    exact = y[x == centre]
    point = exact.max() if exact.size else np.interp(centre, x, y)
    inside = y[(x >= lo) & (x <= hi)]
    endpoints = np.interp([lo, hi], x, y)
    envelope = max(endpoints.max(), inside.max(initial=0.))
    return float(point), float(envelope)


def summarize(rows):
    result = {"count": len(rows)}
    for column in ("point", "envelope"):
        errors = np.array([r[column+"_m"]-r["table_m"] for r in rows])
        result[column] = dict(bias_m=float(errors.mean()), rms_m=float(np.sqrt(errors @ errors / len(rows))),
                              max_abs_m=float(abs(errors).max()))
    return result


def measure(path):
    if hashlib.sha256(path.read_bytes()).hexdigest() != DIGEST:
        raise ValueError("expected pinned JBC archive")
    with np.load(path, allow_pickle=False) as data:
        s, z, widths = (data[k] for k in ("stations", "heights", "half_breadths"))
    if not np.all(np.diff(s) == 7.):
        raise ValueError("expected a uniform 7 m station interval")
    rows = []
    for j, (x, y) in enumerate(trace_samples(path, "wl_polylines.npy", len(z))):
        if z[j] > 16.5:
            continue
        if not np.all(np.isfinite([x, y])) or np.any(np.diff(x) < 0) or np.any(y < 0):
            raise ValueError("invalid waterline trace")
        for station, table in zip(s, widths[:, j]):
            if np.isfinite(table) and x[0] <= station-3.5 and station+3.5 <= x[-1]:
                point, envelope = readings(x, y, station, 3.5)
                rows.append(dict(x_m=float(station), z_m=float(z[j]), table_m=float(table),
                                 point_m=point, envelope_m=envelope))
    return dict(source=SOURCE, sha256=DIGEST, radius_m=3.5, all=summarize(rows),
                bow=summarize([r for r in rows if r["x_m"] >= 252]), readings=rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    print(json.dumps(measure(parser.parse_args().input), indent=2, allow_nan=False))
