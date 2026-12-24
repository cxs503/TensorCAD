"""Classify face bounding boxes for an x-aligned exterior flow domain."""
from __future__ import annotations

import math
from collections.abc import Mapping, Sequence


def classify_faces(
    faces: Mapping[int, Sequence[float]],
    lower: Sequence[float],
    upper: Sequence[float],
    *,
    tolerance: float,
) -> dict[str, list[int]]:
    """Classify planar box boundaries and strictly interior obstacle faces."""
    if len(lower) != 3 or len(upper) != 3 or not math.isfinite(tolerance) or tolerance <= 0:
        raise ValueError("invalid bounds or tolerance")
    if any(not math.isfinite(a) or not math.isfinite(b) or b-a <= 2*tolerance
           for a, b in zip(lower, upper)):
        raise ValueError("invalid box extent")
    groups: dict[str, list[int]] = {k: [] for k in ("inlet", "outlet", "farfield", "wall")}
    for tag, bounds in faces.items():
        if len(bounds) != 6 or not all(math.isfinite(x) for x in bounds):
            raise ValueError("invalid face bounds")
        lo, hi = bounds[:3], bounds[3:]
        if any(a > b or a < c-tolerance or b > d+tolerance
               for a, b, c, d in zip(lo, hi, lower, upper)):
            raise ValueError("face outside box")
        planes = [(axis, side) for axis in range(3) for side, edge in
                  enumerate((lower[axis], upper[axis]))
                  if max(abs(lo[axis]-edge), abs(hi[axis]-edge)) <= tolerance]
        if len(planes) == 1:
            axis, side = planes[0]
            key = ("inlet" if side == 0 else "outlet") if axis == 0 else "farfield"
        elif not planes and all(a > c+tolerance and b < d-tolerance
                                for a, b, c, d in zip(lo, hi, lower, upper)):
            key = "wall"
        else:
            raise ValueError(f"ambiguous boundary face {tag}")
        groups[key].append(tag)
    if not all(groups.values()):
        raise ValueError("missing required boundary group")
    return groups
