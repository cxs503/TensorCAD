"""Construct a piecewise-linear axisymmetric solid using native OCCT primitives."""
from __future__ import annotations

import math
from collections.abc import Sequence
from typing import Any


def fuse_meridian(points: Sequence[tuple[float, float]]) -> Any:
    """Fuse adjacent cones/cylinders along x; require one valid solid."""
    from OCP.BRepAlgoAPI import BRepAlgoAPI_Fuse
    from OCP.BRepCheck import BRepCheck_Analyzer
    from OCP.BRepPrimAPI import BRepPrimAPI_MakeCone, BRepPrimAPI_MakeCylinder
    from OCP.gp import gp_Ax2, gp_Dir, gp_Pnt
    from OCP.TopAbs import TopAbs_SOLID
    from OCP.TopExp import TopExp_Explorer

    if len(points) < 2 or any(not math.isfinite(x) or not math.isfinite(r) or r < 0 for x, r in points):
        raise ValueError("finite meridian with nonnegative radii required")
    result = None
    for (x0, r0), (x1, r1) in zip(points, points[1:]):
        if x1 <= x0 or max(r0, r1) <= 0:
            raise ValueError("positive segment length and nonzero cross section required")
        axis = gp_Ax2(gp_Pnt(x0, 0, 0), gp_Dir(1, 0, 0))
        if abs(r0-r1) <= 1e-7:
            builder = BRepPrimAPI_MakeCylinder(axis, (r0+r1)/2, x1-x0)
        else:
            builder = BRepPrimAPI_MakeCone(axis, r0, r1, x1-x0)
        shape = builder.Shape()
        if result is None:
            result = shape
        else:
            operation = BRepAlgoAPI_Fuse(result, shape)
            if not operation.IsDone():
                raise RuntimeError("OCCT fusion failed")
            result = operation.Shape()
    if result is None or not BRepCheck_Analyzer(result).IsValid():
        raise RuntimeError("invalid fused shape")
    explorer = TopExp_Explorer(result, TopAbs_SOLID)
    if not explorer.More():
        raise RuntimeError("no solid")
    solid = explorer.Current()
    explorer.Next()
    if explorer.More():
        raise RuntimeError("fusion did not produce a single solid")
    return solid
