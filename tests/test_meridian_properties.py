import math

import pytest

from tensorcad.meridian_properties import meridian_properties


@pytest.mark.parametrize("points,expected", [
    ([(0., 1.), (2., 1.)], (2*math.pi, 4*math.pi)),
    ([(0., 0.), (2., 1.), (4., 0.)], (4*math.pi/3, 2*math.pi*math.sqrt(5))),
])
def test_properties(points, expected):
    assert meridian_properties(points) == pytest.approx(expected, rel=1e-12)


def test_invalid():
    with pytest.raises(ValueError):
        meridian_properties([(0., 1.), (0., 2.)])
