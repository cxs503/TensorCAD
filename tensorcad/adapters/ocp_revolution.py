"""Optional OCCT solid revolution of a polygonal meridian.

Exact B-Rep of the supplied piecewise-linear profile, not an exact smooth hull.
"""
from __future__ import annotations

import math
from collections.abc import Sequence


def revolve_profile(points: Sequence[tuple[float, float]]):
    """Revolve an axial/radial profile about x; endpoints must lie on axis."""
    from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeFace, BRepBuilderAPI_MakePolygon
    from OCP.BRepCheck import BRepCheck_Analyzer
    from OCP.BRepPrimAPI import BRepPrimAPI_MakeRevol
    from OCP.gp import gp_Ax1, gp_Dir, gp_Pnt

    if len(points) < 3 or points[0][1] != 0 or points[-1][1] != 0:
        raise ValueError("profile must start and end on axis")
    if any(not math.isfinite(x) or not math.isfinite(r) or r < 0 for x, r in points):
        raise ValueError("invalid profile coordinates")
    if any(b[0] <= a[0] for a, b in zip(points, points[1:])):
        raise ValueError("axial coordinates must strictly increase")
    polygon = BRepBuilderAPI_MakePolygon()
    for x, r in points:
        polygon.Add(gp_Pnt(x, r, 0))
    polygon.Close()
    if not polygon.IsDone():
        raise ValueError("OCCT polygon construction failed")
    face = BRepBuilderAPI_MakeFace(polygon.Wire())
    if not face.IsDone():
        raise ValueError("OCCT face construction failed")
    builder = BRepPrimAPI_MakeRevol(face.Face(), gp_Ax1(gp_Pnt(0, 0, 0), gp_Dir(1, 0, 0)), True)
    if not builder.IsDone():
        raise ValueError("OCCT revolution failed")
    shape = builder.Shape()
    if not BRepCheck_Analyzer(shape).IsValid():
        raise ValueError("invalid OCCT result")
    return shape
