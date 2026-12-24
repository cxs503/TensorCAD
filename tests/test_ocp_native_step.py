import math

import pytest

pytest.importorskip("OCP")

from tensorcad.adapters.ocp import write_brep_step  # noqa: E402
from tensorcad.adapters.ocp_frustum import fuse_meridian  # noqa: E402
from tensorcad.suboff import SUBOFF_LENGTH_M, SUBOFF_RADIUS_M, suboff_radius_fraction  # noqa: E402


@pytest.mark.parametrize("segments", [16, 32, 64])
def test_suboff_native_step(tmp_path, segments):
    points = [(SUBOFF_LENGTH_M*i/segments,
               SUBOFF_RADIUS_M*suboff_radius_fraction(i/segments))
              for i in range(segments+1)]
    expected = math.fsum(
        math.pi*(b-a)*(r*r+r*s+s*s)/3
        for (a, r), (b, s) in zip(points, points[1:])
    )
    target = tmp_path / "suboff.step"
    record = write_brep_step(fuse_meridian(points), target)
    assert target.stat().st_size > 0
    assert record.valid and record.solids == 1
    assert record.volume_m3 == pytest.approx(expected, rel=1e-8)
