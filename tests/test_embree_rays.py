import numpy as np
import pytest

pytest.importorskip("embreex")
pytest.importorskip("trimesh.ray.ray_pyembree")

from tensorcad.adapters.embree_rays import first_hits  # noqa: E402


def test_first_hit_and_miss():
    locations, rays, faces = first_hits(
        [[0., 0., 0.], [1., 0., 0.], [0., 1., 0.]], [[0, 1, 2]],
        [[.25, .25, 1.], [2., 2., 1.]], [[0., 0., -1.], [0., 0., -1.]],
    )
    np.testing.assert_array_equal(rays, [0])
    np.testing.assert_array_equal(faces, [0])
    np.testing.assert_allclose(locations, [[.25, .25, 0.]], atol=1e-6)
