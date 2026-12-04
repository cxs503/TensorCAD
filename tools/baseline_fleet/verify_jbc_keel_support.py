"""Bound JBC bilinear displacement using keel samples from the pinned section traces."""
import argparse
import hashlib
import json
import math
import pickletools
from pathlib import Path
from zipfile import ZipFile

import numpy as np

from tensorcad.offset_loft import offset_volume_bounds
from tools.baseline_fleet.verify_jbc_offset_coverage import DIRECTORY, DIGEST, SOURCE, cell_integral


def trace_samples(path, member_name, count):
    # The pinned object array stores pairs of little-endian float64 byte buffers
    # (coordinate, half-breadth). Read literal payloads without executing the pickle.
    with ZipFile(path) as archive, archive.open(member_name) as member:
        if np.lib.format.read_magic(member) != (1, 0):
            raise ValueError("unexpected section header version")
        shape, fortran, dtype = np.lib.format.read_array_header_1_0(member)
        if shape != (count, 2) or fortran or not dtype.hasobject:
            raise ValueError("unexpected section trace layout")
        buffers = [np.frombuffer(arg, dtype="<f8") for op, arg, _ in pickletools.genops(member.read())
                   if op.name == "BINBYTES"]
    if len(buffers) != 2 * count:
        raise ValueError("expected two coordinate buffers per station")
    return zip(buffers[::2], buffers[1::2])


def section_samples(path, stations):
    return trace_samples(path, "sec_polylines.npy", len(stations))


def measure(path):
    if hashlib.sha256(path.read_bytes()).hexdigest() != DIGEST:
        raise ValueError("expected the pinned JBC offset and section archive")
    baseline = json.loads((DIRECTORY / "offset-coverage.json").read_bytes())
    with np.load(path, allow_pickle=False) as data:
        x, z, widths = (data[k] for k in ("stations", "heights", "half_breadths"))
    submerged = z <= 16.5
    y = np.column_stack((np.full(len(x), np.nan), widths[:, submerged]))
    z = np.r_[0., z[submerged]]
    minima = np.zeros_like(y)
    rows = []
    for i, (height, breadth) in enumerate(section_samples(path, x)):
        if height.shape != breadth.shape or not np.all(np.isfinite([height, breadth])):
            raise ValueError("invalid section samples")
        keel = breadth[height == 0.]
        if keel.size:
            minima[i, 0] = np.max(keel)
        rows.append(dict(station_m=float(x[i]), exact_keel_samples=len(keel),
                         observed_minimum_outer_half_breadth_m=float(minima[i, 0]) if keel.size else None))
    interval = offset_volume_bounds(x, z, y, maximum_half_beam=22.5, minimum_half_breadths=minima)
    for volume, fill in zip(interval, (minima, 22.5)):
        check = cell_integral(x, z, np.where(np.isnan(y), fill, y))
        if not math.isclose(volume, check, rel_tol=1e-14):
            raise ArithmeticError("cellwise and nodal volume integration disagree")
    original = baseline["volume_interval_m3"]
    ref = baseline["published_full_hull_displacement_m3"]
    return dict(source=SOURCE, sha256=DIGEST, stations=rows, supported_stations=sum(
                r["exact_keel_samples"] > 0 for r in rows), volume_interval_m3=interval,
                original_interval_m3=original, excluded_volume_m3=interval[0]-original[0],
                published_full_hull_displacement_m3=ref,
                interval_endpoints_vs_full_hull_percent=[100*(v/ref-1) for v in interval])


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("input", type=Path)
    args = p.parse_args()
    print(json.dumps(measure(args.input), indent=2, allow_nan=False))
