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
