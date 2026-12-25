"""Regression test for CAD-ICECHANNEL-VOLUME-CONSERVATION (mission 35133).

The mitered ice-channel corridor solid must conserve its volume across two
independent integration paths:

* 3-D route: divergence theorem over the closed triangle mesh
  (:func:`tensorcad.mesh.total_signed_volume`).
* 2-D route: planar quadrature -- the shoelace formula over the corridor
  polygon (left wall + reversed right wall) times the depth.

Their agreement is a conservation invariant of the corridor builder.  The
mitered plan formula ``plan_length x width x depth`` is a second, closed-form
2-D reference: for a mitered offset the polygon area equals
``plan_length x width`` to machine precision, so the two 2-D routes must agree
as well.

These tests are regression guards: they fail if the mesh builder stops
producing a watertight prism, if the divergence-theorem volume stops
conserving with the plan, or if the mitered area-preservation property is
broken.
"""

from __future__ import annotations

import math

import pytest

from tensorcad import icechannel as ice
from tensorcad import mesh as meshlib


def shoelace_area(points: list[tuple[float, float]]) -> float:
    """2-D planar quadrature: polygon area by the shoelace formula."""
    s = 0.0
    for i in range(len(points)):
        x1, y1 = points[i]
        x2, y2 = points[(i + 1) % len(points)]
        s += x1 * y2 - x2 * y1
    return abs(s) / 2.0


def _corridor_polygon(channel: ice.IceChannel) -> list[tuple[float, float]]:
    """The plan polygon: left wall forward, right wall reversed."""
    return list(channel.left) + list(reversed(channel.right))


def _plan_length(channel: ice.IceChannel) -> float:
    return sum(
        math.hypot(channel.centre[i + 1][0] - channel.centre[i][0],
                   channel.centre[i + 1][1] - channel.centre[i][1])
        for i in range(len(channel.centre) - 1)
    )


def test_mesh_volume_conserves_with_shoelace_plan_volume() -> None:
    """3-D divergence-theorem volume == 2-D shoelace polygon-area x depth."""
    channel = ice.ice_channel()
    mesh = ice.build_channel_mesh(channel)
    mesh_vol = meshlib.total_signed_volume(mesh)
    plan_vol = shoelace_area(_corridor_polygon(channel)) * channel.depth
    rel = abs(meshlib.total_signed_volume(mesh) - plan_vol) / abs(plan_vol)
    assert rel < 1e-9
    # the mesh volume is positive (outward orientation) and of the right scale
    assert mesh_vol > 0.0
    assert mesh_vol == pytest.approx(2.920607332310435e9, rel=1e-9)


def test_plan_formula_agrees_with_shoelace_quadrature() -> None:
    """Mitered plan formula (length x width x depth) == shoelace area x depth."""
    channel = ice.ice_channel()
    formula_vol = _plan_length(channel) * channel.width * channel.depth
    quadrature_vol = shoelace_area(_corridor_polygon(channel)) * channel.depth
    rel = abs(formula_vol - quadrature_vol) / abs(quadrature_vol)
    assert rel < 1e-9


def test_mesh_is_watertight_and_manifold() -> None:
    """The corridor solid is a closed, edge-manifold, genus-0 surface."""
    channel = ice.ice_channel()
    mesh = ice.build_channel_mesh(channel)
    assert meshlib.is_watertight(mesh) is True
    assert meshlib.is_edge_manifold(mesh) is True
    edges = meshlib.edge_face_counts(mesh)
    euler = len(mesh.vertices) - len(edges) + len(mesh.faces)
    assert euler == 2


def test_volume_is_invariant_under_rigid_motion() -> None:
    """The divergence-theorem volume is invariant under translation/rotation."""
    channel = ice.ice_channel()
    mesh = ice.build_channel_mesh(channel)
    v0 = meshlib.total_signed_volume(mesh)

    from tensorcad.geometry import Mesh

    def translate(m, dx, dy, dz):
        return Mesh(
            vertices=tuple((x + dx, y + dy, z + dz) for x, y, z in m.vertices),
            faces=m.faces,
            units=m.units,
            coordinate_frame=m.coordinate_frame,
        )

    def rotate_z(m, deg):
        theta = math.radians(deg)
        c, s = math.cos(theta), math.sin(theta)
        return Mesh(
            vertices=tuple((c * x - s * y, s * x + c * y, z) for x, y, z in m.vertices),
            faces=m.faces,
            units=m.units,
            coordinate_frame=m.coordinate_frame,
        )

    assert abs(meshlib.total_signed_volume(translate(mesh, 100.0, 200.0, 300.0)) - v0) / abs(v0) < 1e-9
    assert abs(meshlib.total_signed_volume(rotate_z(mesh, 17.0)) - v0) / abs(v0) < 1e-9


def test_perturbed_vertex_breaks_conservation() -> None:
    """A broken mesh must not pass: moving one vertex changes the volume."""
    channel = ice.ice_channel()
    mesh = ice.build_channel_mesh(channel)
    v0 = meshlib.total_signed_volume(mesh)

    from tensorcad.geometry import Mesh

    vertices = list(mesh.vertices)
    x, y, z = vertices[0]
    vertices[0] = (x + channel.width * 0.01, y, z)
    broken = Mesh(
        vertices=tuple(vertices),
        faces=mesh.faces,
        units=mesh.units,
        coordinate_frame=mesh.coordinate_frame,
    )
    v1 = meshlib.total_signed_volume(broken)
    # the perturbation moves the volume by far more than the 1e-6 tolerance
    assert abs(v1 - v0) / abs(v0) > 1e-6


# ---------------------------------------------------------------------- #
# Round-3 guards (mission 35147): independent integration paths and
# structural invariants added by the R3 verification.
# ---------------------------------------------------------------------- #
def _cellwise_divergence_volume(channel: ice.IceChannel) -> float:
    """Re-integrate the prism cell-by-cell (12 triangles per cell, outward
    orientation) -- an independent 3-D path that never touches the mesh's
    global face list ordering."""
    left, right, depth = channel.left, channel.right, channel.depth

    def tet(a, b, c):
        ax, ay, az = a; bx, by, bz = b; cx, cy, cz = c
        return ax * (by * cz - bz * cy) + ay * (bz * cx - bx * cz) + az * (bx * cy - by * cx)

    total = 0.0
    for i in range(len(left) - 1):
        lt = (left[i][0], left[i][1], 0.0)
        rt = (right[i][0], right[i][1], 0.0)
        lb = (left[i][0], left[i][1], -depth)
        rb = (right[i][0], right[i][1], -depth)
        nt = (left[i + 1][0], left[i + 1][1], 0.0)
        nrt = (right[i + 1][0], right[i + 1][1], 0.0)
        nb = (left[i + 1][0], left[i + 1][1], -depth)
        nrb = (right[i + 1][0], right[i + 1][1], -depth)
        tris = (
            (rt, nrt, nt), (rt, nt, lt),          # top
            (lb, nb, nrb), (lb, nrb, rb),         # bottom
            (lt, nt, nb), (lt, nb, lb),           # left wall
            (rt, rb, nrb), (rt, nrb, nrt),        # right wall
            (lt, lb, rb), (lt, rb, rt),           # start cap
            (nt, nrt, nrb), (nt, nrb, nb),        # end cap
        )
        total += sum(tet(*t) for t in tris) / 6.0
    return total


def test_cellwise_divergence_matches_global_integration() -> None:
    """Per-cell divergence re-integration agrees with the global mesh integral."""
    channel = ice.ice_channel()
    mesh = ice.build_channel_mesh(channel)
    global_vol = meshlib.total_signed_volume(mesh)
    cellwise = _cellwise_divergence_volume(channel)
    assert abs(cellwise - global_vol) / abs(global_vol) < 1e-9


def test_mesh_winding_is_consistently_outward() -> None:
    """Every undirected edge is used exactly twice, in opposite directions
    (no directed-edge conflicts): the divergence-theorem sign is meaningful."""
    channel = ice.ice_channel()
    mesh = ice.build_channel_mesh(channel)
    directed: dict[tuple[int, int], int] = {}
    for face in mesh.faces:
        for k in range(3):
            a, b = face[k], face[(k + 1) % 3]
            directed[(a, b)] = directed.get((a, b), 0) + 1
    assert all(c == 1 for c in directed.values())          # no repeated direction
    undirected: dict[tuple[int, int], int] = {}
    for (a, b) in directed:
        key = (min(a, b), max(a, b))
        undirected[key] = undirected.get(key, 0) + 1
    assert all(c == 2 for c in undirected.values())        # each edge shared by 2 faces


def test_conservation_survives_route_densification() -> None:
    """The conservation invariant holds at every polyline resolution (exact
    invariant, not a convergent one)."""
    base = list(ice.DE_LONG_PEVEK_ROUTE)
    for k in (2, 8):
        route = []
        for i in range(len(base) - 1):
            n1, la1, lo1 = base[i]
            n2, la2, lo2 = base[i + 1]
            for j in range(k):
                t = j / k
                route.append((f"{n1}+{j}", la1 + (la2 - la1) * t, lo1 + (lo2 - lo1) * t))
        route.append(base[-1])
        channel = ice.ice_channel(tuple(route))
        mesh = ice.build_channel_mesh(channel)
        vol = meshlib.total_signed_volume(mesh)
        plan = shoelace_area(_corridor_polygon(channel)) * channel.depth
        assert abs(vol - plan) / abs(plan) < 1e-9
