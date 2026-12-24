"""Run actual geomdl fits against the canonical SUBOFF profile."""
from __future__ import annotations

import json
import math
import time

from tensorcad.adapters.geomdl_profile import fit_profile
from tensorcad.suboff import SUBOFF_LENGTH_M, SUBOFF_RADIUS_M, suboff_radius_fraction


def run() -> list[dict[str, object]]:
    samples = [
        [SUBOFF_LENGTH_M*i/512, SUBOFF_RADIUS_M*suboff_radius_fraction(i/512)]
        for i in range(513)
    ]
    results = []
    for count in (8, 16, 32, 64, 128):
        start = time.perf_counter()
        try:
            curve = fit_profile(samples, count)
        except Exception as exc:
            results.append({"control_points": count, "status": "fit_failed", "reason": str(exc)})
            continue
        fit_seconds = time.perf_counter()-start
        start = time.perf_counter()
        try:
            points = curve.evaluate_list([(i+.5)/2048 for i in range(2048)])
        except Exception as exc:
            results.append({"control_points": count, "status": "evaluation_failed", "reason": str(exc)})
            continue
        evaluation_seconds = time.perf_counter()-start
        # Compare radius at actual fitted axial coordinate, not spline parameter.
        errors = []
        previous_x = -math.inf
        for x, radius in points:
            if not math.isfinite(x) or not math.isfinite(radius) or not 0 <= x <= SUBOFF_LENGTH_M or x <= previous_x or radius < 0:
                break
            previous_x = x
            errors.append(abs(radius-SUBOFF_RADIUS_M*suboff_radius_fraction(x/SUBOFF_LENGTH_M)))
        if len(errors) != 2048:
            results.append({"control_points": count, "status": "invalid_profile", "validation_samples": len(errors)})
            continue
        # Integrate the piecewise-linear meridian as conical frusta.
        # Include both endpoints; report lateral area, not artificial end caps.
        meridian = [curve.evaluate_single(0.), *points, curve.evaluate_single(1.)]
        volume = area = 0.
        for (x0, r0), (x1, r1) in zip(meridian, meridian[1:]):
            dx = x1-x0
            if dx <= 0 or min(r0, r1) < 0:
                break
            volume += math.pi*dx*(r0*r0+r0*r1+r1*r1)/3
            area += math.pi*(r0+r1)*math.hypot(dx, r1-r0)
        else:
            results.append({
                "status": "evaluated",
                "control_points": count,
                "max_radial_error_m": max(errors),
                "rms_radial_error_m": math.sqrt(sum(e*e for e in errors)/len(errors)),
                "volume_m3": volume,
                "lateral_area_m2": area,
                "volume_relative_error_published": abs(volume/.699211-1),
                "area_relative_error_published": abs(area/5.998-1),
                "fit_seconds": fit_seconds,
                "evaluation_seconds": evaluation_seconds,
                "validation_samples": len(errors),
            })
            continue
        results.append({"control_points": count, "status": "invalid_meridian"})
        continue
    return results


if __name__ == "__main__":
    results = run()
    print(json.dumps(results, indent=2, allow_nan=False))
    if any(row["status"] != "evaluated" for row in results):
        raise SystemExit(1)
