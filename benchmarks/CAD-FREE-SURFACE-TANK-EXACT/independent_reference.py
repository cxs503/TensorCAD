"""Independent references for the slack-tank free-surface benchmark.

Nothing in this file imports :mod:`tensorcad.free_surface`; the benchmark uses it to
check the case references and to cross-check the module.  Three routes are provided:

1. ``trapezoid_state`` -- closed form for the wall-sided regime (free surface running
   wall to wall): width ``b/cos(phi)``, inertia ``l (b/cos phi)^3 / 12`` and the
   trapezoid centroid
   ``y_bar = b^2 tan(phi) / (12 h0)``,
   ``z_bar = (h0^2 + (b tan(phi))^2 / 12) / (2 h0)``, with ``h0 = V_fill / (l b)`` the
   upright level.
2. ``triangle_state`` -- closed form for the bottom-emergence regime, derived from
   first principles here: with the free surface cutting the bottom at ``y_b`` and the
   down-side wall at ``z_w`` the wetted section is a triangle of area
   ``(b/2 - y_b) z_w / 2 = V_fill / l``.  Writing ``q = sqrt(2 (V/l) sin(phi) cos(phi))``
   gives ``z_w = q / cos(phi)``, ``y_b = b/2 - q / sin(phi)``, chord width
   ``q / (sin(phi) cos(phi))`` and centroid ``((y_b + b)/3, z_w/3)``.
3. ``numeric_state`` -- a route that shares no algebra with either closed form: the
   wetted section's area and first moments are integrated over vertical strips
   (8-point Gauss-Legendre on each sub-interval between the breakpoints where the strip
   height hits the tank floor or roof, so the quadrature is exact to round-off), the
   level is bisected from the volume constraint, and the chord is found by intersecting
   the horizontal free-surface line with the four tank walls.

GZ shift convention (same as the module under test): with ``phi > 0`` heeling the +y
side down, the shift added to the righting arm is
``-(rho_l * V_fill / nabla) * [(y_bar - y_bar_0) cos(phi) + (z_bar - z_bar_0) sin(phi)]``
-- the world-transverse walk of the liquid centroid relative to the frozen (upright)
position, scaled by the liquid's weight fraction.  It is negative at positive heel.
"""
from __future__ import annotations

import math

import numpy as np

_GL_X, _GL_W = np.polynomial.legendre.leggauss(8)


def wall_sided_window_deg(length: float, breadth: float, height: float, fill: float) -> float:
    """Heel at which the free surface stops running wall to wall (bottom emergence)."""
    level = fill / (length * breadth)
    return min(
        math.degrees(math.atan(2.0 * level / breadth)),
        math.degrees(math.atan(2.0 * (height - level) / breadth)),
    )


def _shift_from_centroids(y_s: float, z_s: float, y_u: float, z_u: float, phi_deg: float,
                          rho_ratio: float, fill: float, nabla: float) -> float:
    phi = math.radians(phi_deg)
    walk = (y_s - y_u) * math.cos(phi) + (z_s - z_u) * math.sin(phi)
    return -(rho_ratio * fill / nabla) * walk


def upright_centroid(length: float, breadth: float, fill: float) -> tuple[float, float]:
    """Centroid of the level-section in the tank frame: (0, h0/2)."""
    level = fill / (length * breadth)
    return 0.0, 0.5 * level


def trapezoid_state(length: float, breadth: float, fill: float, density_ratio: float,
                    nabla: float, phi_deg: float) -> dict[str, float]:
    """Closed form for the wall-sided window (0 <= phi < wall_sided_window_deg)."""
    level = fill / (length * breadth)
    phi = math.radians(phi_deg)
    tangent = math.tan(phi)
    cos_phi = math.cos(phi)
    y_bar = breadth**2 * tangent / (12.0 * level)
    z_bar = (level**2 + (breadth * tangent) ** 2 / 12.0) / (2.0 * level)
    width = breadth / cos_phi
    inertia = length * width**3 / 12.0
    y_u, z_u = upright_centroid(length, breadth, fill)
    shift = _shift_from_centroids(y_bar, z_bar, y_u, z_u, phi_deg, density_ratio, fill, nabla)
    return {
        "free_surface_width": width,
        "free_surface_area": length * width,
        "inertia": inertia,
        "centroid_y": y_bar,
        "centroid_z": z_bar,
        "gz_shift": shift,
    }


def triangle_state(length: float, breadth: float, fill: float, density_ratio: float,
                   nabla: float, phi_deg: float) -> dict[str, float]:
    """Closed form for the bottom-emergence (triangular wetted section) regime."""
    phi = math.radians(phi_deg)
    sin_phi, cos_phi = math.sin(phi), math.cos(phi)
    section_area = fill / length
    q = math.sqrt(2.0 * section_area * sin_phi * cos_phi)
    z_wall = q / cos_phi
    y_bottom = 0.5 * breadth - q / sin_phi
    width = q / (sin_phi * cos_phi)
    inertia = length * width**3 / 12.0
    y_bar = (y_bottom + breadth) / 3.0
    z_bar = z_wall / 3.0
    y_u, z_u = upright_centroid(length, breadth, fill)
    shift = _shift_from_centroids(y_bar, z_bar, y_u, z_u, phi_deg, density_ratio, fill, nabla)
    return {
        "free_surface_width": width,
        "free_surface_area": length * width,
        "inertia": inertia,
        "centroid_y": y_bar,
        "centroid_z": z_bar,
        "gz_shift": shift,
        "triangle_corner_z": z_wall,
        "triangle_corner_y": y_bottom,
    }


def _section_props(length: float, breadth: float, height: float, fill: float,
                   phi_deg: float) -> dict[str, float]:
    """Volume, centroid and chord of the wetted section by strip quadrature."""
    phi = math.radians(phi_deg)
    sin_phi, cos_phi = math.sin(phi), math.cos(phi)
    half = 0.5 * breadth
    target = fill / length

    def props(level: float) -> tuple[float, float, float]:
        breaks = [-half, half]
        if abs(sin_phi) > 1e-15:
            for z_edge in (0.0, height):
                y_bp = (z_edge * cos_phi - level) / sin_phi
                if -half < y_bp < half:
                    breaks.append(y_bp)
        breaks.sort()
        area = y_moment = z_moment = 0.0
        for a, b in zip(breaks[:-1], breaks[1:]):
            mid = 0.5 * (a + b)
            half_len = 0.5 * (b - a)
            for x, w in zip(_GL_X, _GL_W):
                y = mid + half_len * x
                z_max = (level + y * sin_phi) / cos_phi
                z_max = min(height, max(0.0, z_max))
                jac = w * half_len
                area += jac * z_max
                y_moment += jac * y * z_max
                z_moment += jac * 0.5 * z_max * z_max
        return area, y_moment, z_moment

    # world-vertical extent of the tank: -y sin(phi) + z cos(phi) over the 4 corners
    corners = [(-half, 0.0), (half, 0.0), (half, height), (-half, height)]
    heights = [-y * sin_phi + z * cos_phi for y, z in corners]
    low, high = min(heights), max(heights)
    span = high - low
    for _ in range(200):
        middle = 0.5 * (low + high)
        area, _, _ = props(middle)
        if area < target:
            low = middle
        else:
            high = middle
        if high - low <= 1e-15 * span:
            break
    level = 0.5 * (low + high)
    area, y_moment, z_moment = props(level)
    y_bar = y_moment / area
    z_bar = z_moment / area

    # free-surface chord: intersect the line -y sin(phi) + z cos(phi) = level with the
    # four straight walls of the tank
    points: list[tuple[float, float]] = []
    if abs(sin_phi) < 1e-15:
        points = [(-half, level), (half, level)]
    else:
        for z_edge in (0.0, height):
            y_hit = (z_edge * cos_phi - level) / sin_phi
            if -half - 1e-14 <= y_hit <= half + 1e-14:
                points.append((min(half, max(-half, y_hit)), z_edge))
        for y_edge in (-half, half):
            z_hit = (level + y_edge * sin_phi) / cos_phi
            if -1e-14 <= z_hit <= height + 1e-14:
                points.append((y_edge, min(height, max(0.0, z_hit))))
    transverse = [y * cos_phi + z * sin_phi for y, z in points]
    width = max(transverse) - min(transverse)

    return {
        "volume": area * length,
        "level": level,
        "centroid_y": y_bar,
        "centroid_z": z_bar,
        "free_surface_width": width,
        "free_surface_area": length * width,
        "inertia": length * width**3 / 12.0,
    }


def numeric_state(length: float, breadth: float, height: float, fill: float,
                  density_ratio: float, nabla: float, phi_deg: float) -> dict[str, float]:
    """The independent numerical route, including the GZ shift."""
    state = _section_props(length, breadth, height, fill, phi_deg)
    upright = _section_props(length, breadth, height, fill, 0.0)
    state["gz_shift"] = _shift_from_centroids(
        state["centroid_y"], state["centroid_z"], upright["centroid_y"], upright["centroid_z"],
        phi_deg, density_ratio, fill, nabla,
    )
    return state


def cosine_law_blind(length: float, breadth: float, upright_inertia: float,
                     phi_deg: float) -> dict[str, float]:
    """The wall-sided 1/cos law extrapolated into the triangular regime (negative control)."""
    cos_phi = math.cos(math.radians(phi_deg))
    width = breadth / cos_phi
    return {
        "free_surface_width": width,
        "free_surface_area": length * width,
        "inertia": upright_inertia / cos_phi**3,
    }
