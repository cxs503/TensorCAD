"""Optional CPU reference for rational B-spline curves; no AD claim."""
from __future__ import annotations

from collections.abc import Sequence


def evaluate_curve(
    degree: int,
    control_points: Sequence[Sequence[float]],
    weights: Sequence[float],
    knots: Sequence[float],
    parameters: Sequence[float],
) -> list[list[float]]:
    """Evaluate a rational curve through upstream geomdl, without reimplementing it."""
    import math

    from geomdl import NURBS

    if degree < 1 or len(control_points) <= degree or len(weights) != len(control_points):
        raise ValueError("invalid curve degree or control point count")
    if len(knots) != len(control_points) + degree + 1:
        raise ValueError("invalid knot count")
    if any(not math.isfinite(w) or w <= 0 for w in weights):
        raise ValueError("weights must be finite and positive")
    if any(not math.isfinite(u) or not 0 <= u <= 1 for u in parameters):
        raise ValueError("parameters must lie in [0,1]")
    if any(not math.isfinite(k) for k in knots) or any(a > b for a, b in zip(knots, knots[1:])):
        raise ValueError("knots must be finite and nondecreasing")
    if knots[0] != 0 or knots[-1] != 1:
        raise ValueError("normalized knots required")
    if not control_points or len(control_points[0]) not in (2, 3):
        raise ValueError("expected 2D or 3D control points")
    if any(len(p) != len(control_points[0]) or not all(map(math.isfinite, p)) for p in control_points):
        raise ValueError("invalid control points")
    curve = NURBS.Curve()
    curve.degree = degree
    curve.ctrlptsw = [[float(x*w) for x in p] + [float(w)] for p, w in zip(control_points, weights)]
    curve.knotvector = list(knots)
    return [list(curve.evaluate_single(float(u))) for u in parameters]
