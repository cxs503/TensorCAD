"""Independent 80-digit oracle for the inclined half-volume box benchmark.

This module deliberately does not import TensorCAD.  It clips the six box faces
with Decimal arithmetic, orders the cut polygon with a 2-D convex hull, and
integrates the closed polyhedron by signed tetrahedra.  The waterplane
centroid is reconstructed in the world body frame as ``c*n + cu*u + cv*v``;
the ``c*n`` term is essential whenever the waterplane does not pass through the
coordinate origin.
"""

from __future__ import annotations

from collections.abc import Iterable
from decimal import Decimal, localcontext

D = Decimal
Vec3 = tuple[Decimal, Decimal, Decimal]
Vec2 = tuple[Decimal, Decimal]

# 100-digit mathematical constant; the calculation itself uses 90 digits.
PI = D(
    "3.141592653589793238462643383279502884197169399375105820974944592307816406286208998628034825342117068"
)


def _add(a: Vec3, b: Vec3) -> Vec3:
    return (a[0] + b[0], a[1] + b[1], a[2] + b[2])


def _sub(a: Vec3, b: Vec3) -> Vec3:
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def _mul(scalar: Decimal, a: Vec3) -> Vec3:
    return (scalar * a[0], scalar * a[1], scalar * a[2])


def _dot(a: Vec3, b: Vec3) -> Decimal:
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def _cross(a: Vec3, b: Vec3) -> Vec3:
    return (
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    )


def _norm(a: Vec3) -> Decimal:
    return _dot(a, a).sqrt()


def _unit(a: Vec3) -> Vec3:
    return _mul(D(1) / _norm(a), a)


def _sin(value: Decimal) -> Decimal:
    """Taylor sine, adequate here because |value| <= pi/6."""
    term = value
    total = value
    index = 1
    threshold = D(10) ** -95
    while abs(term) > threshold:
        term = -term * value * value / D((2 * index) * (2 * index + 1))
        total += term
        index += 1
    return total


def _cos(value: Decimal) -> Decimal:
    """Taylor cosine, adequate here because |value| <= pi/6."""
    term = D(1)
    total = D(1)
    index = 1
    threshold = D(10) ** -95
    while abs(term) > threshold:
        term = -term * value * value / D((2 * index - 1) * (2 * index))
        total += term
        index += 1
    return total


def _dedupe(points: Iterable[Vec3], tolerance: Decimal) -> list[Vec3]:
    unique: list[Vec3] = []
    for point in points:
        if not any(_norm(_sub(point, other)) <= tolerance for other in unique):
            unique.append(point)
    return unique


def _cross2(o: Vec2, a: Vec2, b: Vec2) -> Decimal:
    return (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0])


def _convex_hull(points: list[tuple[Vec2, Vec3]]) -> list[Vec3]:
    """Monotonic-chain hull, returned counter-clockwise in the (u, v) plane."""
    ordered = sorted(points, key=lambda item: (item[0][0], item[0][1]))
    if len(ordered) <= 1:
        return [point for _, point in ordered]

    lower: list[tuple[Vec2, Vec3]] = []
    for item in ordered:
        while len(lower) >= 2 and _cross2(lower[-2][0], lower[-1][0], item[0]) <= 0:
            lower.pop()
        lower.append(item)

    upper: list[tuple[Vec2, Vec3]] = []
    for item in reversed(ordered):
        while len(upper) >= 2 and _cross2(upper[-2][0], upper[-1][0], item[0]) <= 0:
            upper.pop()
        upper.append(item)

    hull = lower[:-1] + upper[:-1]
    return [point for _, point in hull]


def _box_faces(length: Decimal, beam: Decimal, depth: Decimal) -> list[list[Vec3]]:
    x0, x1 = -length / 2, length / 2
    y0, y1 = -beam / 2, beam / 2
    z0, z1 = D(0), depth
    return [
        [(x0, y0, z0), (x0, y1, z0), (x1, y1, z0), (x1, y0, z0)],
        [(x0, y0, z1), (x1, y0, z1), (x1, y1, z1), (x0, y1, z1)],
        [(x0, y0, z0), (x1, y0, z0), (x1, y0, z1), (x0, y0, z1)],
        [(x1, y1, z0), (x0, y1, z0), (x0, y1, z1), (x1, y1, z1)],
        [(x0, y1, z0), (x0, y0, z0), (x0, y0, z1), (x0, y1, z1)],
        [(x1, y0, z0), (x1, y1, z0), (x1, y1, z1), (x1, y0, z1)],
    ]


def _clip_face(poly: list[Vec3], normal: Vec3, offset: Decimal) -> tuple[list[Vec3], list[Vec3]]:
    kept: list[Vec3] = []
    cut: list[Vec3] = []
    for index, a in enumerate(poly):
        b = poly[(index + 1) % len(poly)]
        da = _dot(normal, a) - offset
        db = _dot(normal, b) - offset
        inside_a = da <= 0
        inside_b = db <= 0
        if inside_a:
            kept.append(a)
        if inside_a != inside_b:
            parameter = da / (da - db)
            point = _add(a, _mul(parameter, _sub(b, a)))
            kept.append(point)
            cut.append(point)
        elif da == 0:
            cut.append(a)
    return kept, cut


def _polyhedron_moments(
    faces: list[list[Vec3]], origin: Vec3
) -> tuple[Decimal, tuple[Decimal, Decimal, Decimal]]:
    volume = D(0)
    moment = [D(0), D(0), D(0)]
    for poly in faces:
        anchor = poly[0]
        for index in range(1, len(poly) - 1):
            b, c = poly[index], poly[index + 1]
            a0, b0, c0 = _sub(anchor, origin), _sub(b, origin), _sub(c, origin)
            tetra_volume = _dot(a0, _cross(b0, c0)) / 6
            volume += tetra_volume
            for axis in range(3):
                vertex_sum = a0[axis] + b0[axis] + c0[axis] + 4 * origin[axis]
                moment[axis] += tetra_volume * vertex_sum / 4
    return volume, (moment[0], moment[1], moment[2])


def _polygon_properties(points: list[Vec2]) -> tuple[Decimal, Decimal, Decimal, Decimal, Decimal]:
    area = cx = cy = ixx_origin = iyy_origin = D(0)
    for index, (x0, y0) in enumerate(points):
        x1, y1 = points[(index + 1) % len(points)]
        cross = x0 * y1 - x1 * y0
        area += cross
        cx += (x0 + x1) * cross
        cy += (y0 + y1) * cross
        ixx_origin += (y0 * y0 + y0 * y1 + y1 * y1) * cross
        iyy_origin += (x0 * x0 + x0 * x1 + x1 * x1) * cross
    area /= 2
    if area < 0:
        area, cx, cy = -area, -cx, -cy
        ixx_origin, iyy_origin = -ixx_origin, -iyy_origin
    cx /= 6 * area
    cy /= 6 * area
    ixx_origin /= 12
    iyy_origin /= 12
    return area, cx, cy, ixx_origin - area * cy * cy, iyy_origin - area * cx * cx


def oracle_hydrostatics(
    *,
    length_m: float,
    beam_m: float,
    depth_m: float,
    displacement_m3: float,
    heel_deg: float,
    trim_deg: float,
    kg_m: float,
    precision_digits: int = 80,
) -> dict[str, object]:
    """Compute all gate quantities independently with high-precision Decimal arithmetic."""
    if precision_digits < 80:
        raise ValueError("this oracle requires at least 80 decimal digits")
    with localcontext() as context:
        context.prec = precision_digits + 10
        length, beam, depth = D(str(length_m)), D(str(beam_m)), D(str(depth_m))
        displacement = D(str(displacement_m3))
        kg = D(str(kg_m))
        phi = D(str(heel_deg)) * PI / 180
        tau = D(str(trim_deg)) * PI / 180
        normal = (-_sin(tau), -_sin(phi) * _cos(tau), _cos(phi) * _cos(tau))
        normal = _unit(normal)
        centre: Vec3 = (D(0), D(0), depth / 2)
        offset = _dot(normal, centre)

        if displacement != length * beam * depth / 2:
            raise ValueError("this half-volume oracle requires displacement = L*B*D/2")

        clipped: list[list[Vec3]] = []
        cut_points: list[Vec3] = []
        for face in _box_faces(length, beam, depth):
            kept, cut = _clip_face(face, normal, offset)
            clipped.append(kept)
            cut_points.extend(cut)

        tolerance = D(10) ** (-(precision_digits - 10))
        cut_points = _dedupe(cut_points, tolerance)
        seed: Vec3 = (D(1), D(0), D(0)) if abs(normal[0]) < D("0.9") else (D(0), D(1), D(0))
        u = _unit(_sub(seed, _mul(_dot(seed, normal), normal)))
        v = _cross(normal, u)
        projected = [((_dot(point, u), _dot(point, v)), point) for point in cut_points]
        cap = _convex_hull(projected)
        if len(cap) < 3:
            raise RuntimeError("oracle produced a degenerate waterplane polygon")
        if _dot(_cross(_sub(cap[1], cap[0]), _sub(cap[2], cap[0])), normal) < 0:
            cap.reverse()
        clipped.append(cap)

        volume, moment = _polyhedron_moments(clipped, centre)
        if volume <= 0:
            raise RuntimeError("oracle produced non-positive volume")
        buoyancy = tuple(moment[axis] / volume for axis in range(3))

        coordinates = [(_dot(point, u), _dot(point, v)) for point in cap]
        area, cu, cv, i_transverse, i_longitudinal = _polygon_properties(coordinates)
        waterplane_centroid = tuple(offset * normal[axis] + cu * u[axis] + cv * v[axis] for axis in range(3))

        forward: Vec3 = (D(1), D(0), D(0))
        transverse = _unit(_cross(normal, _unit(_sub(forward, _mul(_dot(forward, normal), normal)))))
        lever = (buoyancy[0], buoyancy[1], buoyancy[2] - kg)
        gz = _dot(transverse, lever)

        quantities: dict[str, Decimal] = {
            "displacement_volume": volume,
            "centre_of_buoyancy_x": buoyancy[0],
            "centre_of_buoyancy_y": buoyancy[1],
            "centre_of_buoyancy_z": buoyancy[2],
            "waterplane_area": area,
            "waterplane_centroid_x": waterplane_centroid[0],
            "waterplane_centroid_y": waterplane_centroid[1],
            "waterplane_centroid_z": waterplane_centroid[2],
            "waterplane_transverse_inertia": i_transverse,
            "waterplane_longitudinal_inertia": i_longitudinal,
            "righting_arm_at_kg_1.2": gz,
        }
        return {
            "precision_digits": context.prec,
            "quantities": quantities,
            "quantities_decimal": {key: format(value, ".80E") for key, value in quantities.items()},
            "waterline_normal": normal,
            "waterline_offset": offset,
            "waterplane_polygon": cap,
            "waterplane_vertices": len(cap),
            "polyhedron_faces": len(clipped),
        }
