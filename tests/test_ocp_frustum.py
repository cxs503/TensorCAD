import math

import pytest

pytest.importorskip("OCP")

from OCP.BRepGProp import BRepGProp  # noqa: E402
from OCP.GProp import GProp_GProps  # noqa: E402

from tensorcad.adapters.ocp_frustum import fuse_meridian  # noqa: E402


def test_cones_and_cylinder():
    shape = fuse_meridian([(0., 0.), (2., 1.), (3., 1.), (5., 0.)])
    props = GProp_GProps()
    BRepGProp.VolumeProperties_s(shape, props)
    assert props.Mass() == pytest.approx(7*math.pi/3, rel=1e-9)
