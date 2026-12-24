import math

import pytest

pytest.importorskip("OCP")

from tensorcad.adapters.ocp import write_brep_step  # noqa: E402
from tensorcad.adapters.ocp_fluid_domain import exterior_box  # noqa: E402
from tensorcad.adapters.ocp_frustum import fuse_meridian  # noqa: E402
from tensorcad.suboff import SUBOFF_LENGTH_M, SUBOFF_RADIUS_M, suboff_radius_fraction  # noqa: E402


def test_suboff_exterior_step(tmp_path):
    length = SUBOFF_LENGTH_M
    points = [(length*i/32, SUBOFF_RADIUS_M*suboff_radius_fraction(i/32)) for i in range(33)]
    hull_volume = math.fsum(
        math.pi*(b-a)*(r*r+r*s+s*s)/3
        for (a, r), (b, s) in zip(points, points[1:])
    )
    lower = (-length, -length, -length)
    upper = (2*length, length, length)
    fluid = exterior_box(fuse_meridian(points), lower, upper)
    record = write_brep_step(fluid, tmp_path / "suboff-fluid.step")
    assert record.valid and record.solids == 1
    assert record.volume_m3 == pytest.approx(12*length**3-hull_volume, rel=1e-8)
