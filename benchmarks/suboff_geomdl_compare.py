"""Run actual geomdl fits against the canonical SUBOFF profile."""
from __future__ import annotations

import json
import math
import time

from tensorcad.adapters.geomdl_profile import fit_profile
from tensorcad.suboff import SUBOFF_LENGTH_M, SUBOFF_RADIUS_M, suboff_radius_fraction


def run() -> list[dict]:
    samples = [
        [SUBOFF_LENGTH_M*i/512, SUBOFF_RADIUS_M*suboff_radius_fraction(i/512)]
        for i in range(513)
    ]
    results = []
    for count in (8, 16, 32, 64, 128):
        start = time.perf_counter()
        curve = fit_profile(samples, count)
        fit_seconds = time.perf_counter()-start
        start = time.perf_counter()
        points = curve.evaluate_list([(i+.5)/2048 for i in range(2048)])
        evaluation_seconds = time.perf_counter()-start
        # Compare radius at actual fitted axial coordinate, not spline parameter.
        errors = []
        previous_x = -math.inf
        for x, radius in points:
            if not 0 <= x <= SUBOFF_LENGTH_M or x <= previous_x or radius < 0:
                raise ValueError(f"nonphysical profile for {count} control points")
            previous_x = x
            errors.append(abs(radius-SUBOFF_RADIUS_M*suboff_radius_fraction(x/SUBOFF_LENGTH_M)))
        results.append({
            "control_points": count,
            "max_radial_error_m": max(errors),
            "rms_radial_error_m": math.sqrt(sum(e*e for e in errors)/len(errors)),
            "fit_seconds": fit_seconds,
            "evaluation_seconds": evaluation_seconds,
            "validation_samples": len(errors),
        })
    return results


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
