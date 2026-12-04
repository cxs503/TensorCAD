import numpy as np
import pytest

from tools.baseline_fleet.verify_jbc_station_ordinates import readings


def test_outer_branch_and_closed_bin():
    x = np.array([0., 1., 1., 2., 3.])
    y = np.array([0., 5., 2., 1., 1.])
    assert readings(x, y, 1., .5) == (5., 5.)
    assert readings(x, y, 1.5, .5) == (1.5, 5.)


def test_boundary_interpolation_without_interior_vertex():
    x, y = np.array([0., 2.]), np.array([1., 5.])
    assert readings(x, y, 1., .5) == (3., 4.)
    with pytest.raises(ValueError, match="incomplete"):
        readings(x, y, 0., .5)
