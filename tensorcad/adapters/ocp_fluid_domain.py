"""Native OCCT exterior fluid domain construction."""
from __future__ import annotations

import math
from typing import Any


def exterior_box(solid: Any, lower: tuple[float, float, float], upper: tuple[float, float, float]) -> Any:
    """Subtract a strictly enclosed solid from a box, checking volume conservation."""
    from OCP.BRepAlgoAPI import BRepAlgoAPI_Cut
    from OCP.BRepBndLib import BRepBndLib
    from OCP.Bnd import Bnd_Box
    from OCP.BRepCheck import BRepCheck_Analyzer
    from OCP.BRepGProp import BRepGProp
    from OCP.BRepPrimAPI import BRepPrimAPI_MakeBox
    from OCP.GProp import GProp_GProps
    from OCP.gp import gp_Pnt
    from OCP.TopAbs import TopAbs_SOLID
    from OCP.TopExp import TopExp_Explorer

    if any(not math.isfinite(a) or not math.isfinite(b) or b <= a for a, b in zip(lower, upper)):
        raise ValueError("invalid domain bounds")
    if solid.ShapeType() != TopAbs_SOLID or not BRepCheck_Analyzer(solid).IsValid():
        raise ValueError("valid solid required")
    bounds = Bnd_Box()
    BRepBndLib.Add_s(solid, bounds)
    limits = bounds.Get()
    if any(not a < c or not d < b for a, b, c, d in zip(lower, upper, limits[:3], limits[3:])):
        raise ValueError("solid must be strictly inside domain")
    box = BRepPrimAPI_MakeBox(gp_Pnt(*lower), gp_Pnt(*upper)).Shape()
    cut = BRepAlgoAPI_Cut(box, solid)
    if not cut.IsDone() or not BRepCheck_Analyzer(cut.Shape()).IsValid():
        raise RuntimeError("invalid fluid domain")
    explorer = TopExp_Explorer(cut.Shape(), TopAbs_SOLID)
    if not explorer.More():
        raise RuntimeError("no fluid solid")
    fluid = explorer.Current()
    explorer.Next()
    if explorer.More():
        raise RuntimeError("multiple fluid solids")

    def volume(shape: Any) -> float:
        props = GProp_GProps()
        BRepGProp.VolumeProperties_s(shape, props)
        return float(props.Mass())

    expected = volume(box) - volume(solid)
    if expected <= 0 or not math.isclose(volume(fluid), expected, rel_tol=1e-8):
        raise RuntimeError("fluid volume conservation failed")
    return fluid
