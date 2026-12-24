"""Geometric properties of a piecewise-linear axisymmetric meridian."""
from __future__ import annotations

import math
from collections.abc import Sequence


def meridian_properties(points: Sequence[Sequence[float]]) -> tuple[float, float]:
    """Return enclosed volume (with planar caps) and lateral area (without caps)."""
    if len(points) < 2:
        raise ValueError("at least two meridian points required")
    for x, r in points:
        if not math.isfinite(x) or not math.isfinite(r) or r < 0:
            raise ValueError("finite coordinates and nonnegative radii required")
    volumes, areas = [], []
    for (x0, r0), (x1, r1) in zip(points, points[1:]):
        dx = x1 - x0
        if dx <= 0:
            raise ValueError("strictly increasing axial coordinates required")
        volumes.append(math.pi * dx * (r0*r0 + r0*r1 + r1*r1) / 3)
        areas.append(math.pi * (r0+r1) * math.hypot(dx, r1-r0))
    return math.fsum(volumes), math.fsum(areas)
