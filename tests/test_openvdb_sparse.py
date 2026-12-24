import pytest

pytest.importorskip("openvdb")

from tensorcad.adapters.openvdb_sparse import sparse_samples  # noqa: E402


def test_sparse_values():
    grid = sparse_samples([((0, 0, 0), -.25), ((100, 0, 0), .125)],
                          background=1., voxel_size=.01)
    accessor = grid.getAccessor()
    assert grid.activeVoxelCount() == 2
    assert accessor.getValue((0, 0, 0)) == pytest.approx(-.25)
    assert accessor.getValue((100, 0, 0)) == pytest.approx(.125)
    assert accessor.getValue((50, 0, 0)) == pytest.approx(1.)
    assert grid.transform.indexToWorld((100, 0, 0)) == pytest.approx((1., 0., 0.))
