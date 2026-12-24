"""Shared reference samples for comparing geometry representations.

The analytic profile is reused, not transcribed. Samples are reference
coordinates, not a certified independent measurement or a watertight mesh.
"""
from __future__ import annotations

import math

from tensorcad.suboff import SUBOFF_LENGTH_M, SUBOFF_RADIUS_M, suboff_radius_fraction


def reference_points(axial_count: int, angular_count: int) -> list[tuple[float, float, float]]:
    """Sample AFF-1 in metres, x bow-to-stern; omit duplicate angular seam."""
    if axial_count < 3 or angular_count < 3:
        raise ValueError("at least three samples per direction required")
    points = []
    for i in range(axial_count):
        xi = i / (axial_count - 1)
        x = xi * SUBOFF_LENGTH_M
        radius = SUBOFF_RADIUS_M * suboff_radius_fraction(xi)
        for j in range(angular_count):
            theta = 2 * math.pi * j / angular_count
            points.append((x, radius * math.cos(theta), radius * math.sin(theta)))
    return points
