"""Isolate station-spacing effects in the JBC design-draft displacement bounds."""
import argparse
import json
import math
from pathlib import Path

import numpy as np

from tools.baseline_fleet.verify_jbc_keel_support import measure as keel_support
from tools.baseline_fleet.verify_jbc_offset_coverage import cell_integral


def panel_errors(stations, areas, kept):
    """Integrate the signed area error of the coarse chord over each retained panel."""
    result = []
    for left, right in zip(kept, kept[1:]):
        x = stations[left:right+1]
        a = areas[left:right+1]
        chord = np.interp(x, [x[0], x[-1]], [a[0], a[-1]])
        error = chord - a
        volume = np.dot(np.diff(x), (error[1:] + error[:-1]) / 2.)
        result.append(dict(start_m=float(x[0]), stop_m=float(x[-1]), coarse_minus_native_m3=float(volume)))
    return result


def measure(path):
    original = keel_support(path)
    with np.load(path, allow_pickle=False) as data:
        x, z, widths = (data[k] for k in ("stations", "heights", "half_breadths"))
    submerged = z <= 16.5
    widths = np.column_stack((np.full(len(x), np.nan), widths[:, submerged]))
    z = np.r_[0., z[submerged]]
    minima = np.zeros_like(widths)
    minima[:, 0] = [row["observed_minimum_outer_half_breadth_m"] or 0. for row in original["stations"]]
    rows = []
    for bound, fill, native in zip(("lower", "upper"), (minima, 22.5), original["volume_interval_m3"]):
        y = np.where(np.isnan(widths), fill, widths)
        areas = (y[:, 1:] + y[:, :-1]) @ np.diff(z)
        for stride in (2, 4):
            for offset in range(stride):
                kept = np.unique(np.r_[0, np.arange(offset, len(x), stride), len(x)-1])
                coarse = cell_integral(x[kept], z, y[kept])
                panels = panel_errors(x, areas, kept)
                difference = math.fsum(p["coarse_minus_native_m3"] for p in panels)
                if not math.isclose(difference, coarse-native, rel_tol=1e-12, abs_tol=1e-9):
                    raise ArithmeticError("section chord errors do not recover the volume change")
                rows.append(dict(bound=bound, stride=stride, station_offset=offset, station_count=len(kept),
                                 coarse_volume_m3=coarse, coarse_minus_native_m3=difference,
                                 sum_absolute_panel_changes_m3=sum(abs(p["coarse_minus_native_m3"]) for p in panels),
                                 panels=panels))
    return dict(source=original["source"], sha256=original["sha256"], design_draft_m=16.5,
                native_station_spacing_m=7., native_interval_m3=original["volume_interval_m3"],
                reference_full_volume_m3=original["published_full_hull_displacement_m3"], runs=rows)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("input", type=Path)
    args = p.parse_args()
    print(json.dumps(measure(args.input), indent=2, allow_nan=False))
