import numpy as np
import pytest

pytest.importorskip("igl")

from tensorcad.adapters.libigl_distance import closest_surface  # noqa: E402


def test_triangle_distance():
    d, index, closest = closest_surface(
        [[.25, .25, 2.], [.25, .25, -1.]],
        [[0., 0., 0.], [1., 0., 0.], [0., 1., 0.]], [[0, 1, 2]],
    )
    np.testing.assert_allclose(d, [2., 1.], atol=1e-12)
    np.testing.assert_array_equal(index, [0, 0])
    np.testing.assert_allclose(closest, [[.25, .25, 0.], [.25, .25, 0.]], atol=1e-12)
