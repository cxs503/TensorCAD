"""Optional geomdl profile approximation, independent of any hull type."""
from __future__ import annotations

from collections.abc import Sequence


def fit_profile(points: Sequence[Sequence[float]], control_count: int, degree: int = 3):
    """Fit a non-rational B-spline (unit NURBS weights) using upstream geomdl."""
    from geomdl import fitting

    if not degree + 1 <= control_count < len(points):
        raise ValueError("require degree+1 <= control_count < sample count")
    return fitting.approximate_curve(
        [list(map(float, p)) for p in points], degree, ctrlpts_size=control_count
    )
