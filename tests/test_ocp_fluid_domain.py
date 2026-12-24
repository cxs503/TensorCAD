import math

import pytest

pytest.importorskip("OCP")

from OCP.BRepGProp import BRepGProp  # noqa: E402
from OCP.BRepPrimAPI import BRepPrimAPI_MakeSphere  # noqa: E402
from OCP.GProp import GProp_GProps  # noqa: E402

from tensorcad.adapters.ocp_fluid_domain import exterior_box  # noqa: E402


def test_exterior_sphere():
    sphere = BRepPrimAPI_MakeSphere(1.).Shape()
    fluid = exterior_box(sphere, (-2., -2., -2.), (2., 2., 2.))
    props = GProp_GProps()
    BRepGProp.VolumeProperties_s(fluid, props)
    assert props.Mass() == pytest.approx(64 - 4*math.pi/3, rel=1e-8)
    with pytest.raises(ValueError):
        exterior_box(sphere, (-.5, -2., -2.), (2., 2., 2.))
