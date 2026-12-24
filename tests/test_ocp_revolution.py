import math

import pytest

pytest.importorskip("OCP")

from OCP.BRepGProp import BRepGProp  # noqa: E402
from OCP.GProp import GProp_GProps  # noqa: E402

from tensorcad.adapters.ocp_revolution import revolve_profile  # noqa: E402


def test_double_cone_volume_and_area():
    shape = revolve_profile([(0., 0.), (2., 1.), (4., 0.)])
    volume = GProp_GProps()
    area = GProp_GProps()
    BRepGProp.VolumeProperties_s(shape, volume)
    BRepGProp.SurfaceProperties_s(shape, area)
    assert volume.Mass() == pytest.approx(4*math.pi/3, rel=1e-9)
    assert area.Mass() == pytest.approx(2*math.pi*math.sqrt(5), rel=1e-9)
