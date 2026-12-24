import numpy as np
import pytest

m = pytest.importorskip("manifold3d")

from tensorcad.adapters.manifold_mesh import union_meshes  # noqa: E402


def test_overlapping_cube_union():
    cube = m.Manifold.cube((1., 1., 1.))
    shifted = cube.translate((.5, 0., 0.))
    meshes = [s.to_mesh() for s in (cube, shifted)]
    vertices, faces = union_meshes([(s.vert_properties[:, :3], s.tri_verts) for s in meshes])
    result = m.Manifold(m.Mesh(vert_properties=vertices, tri_verts=faces))
    assert result.status() == m.Error.NoError
    assert result.volume() == pytest.approx(1.5, abs=1e-6)
    assert result.surface_area() == pytest.approx(8., abs=1e-6)
    assert np.isfinite(vertices).all()


def test_invalid_indices():
    with pytest.raises(ValueError, match="indices"):
        union_meshes([([[0., 0., 0.]], [[0, 1, 2]])])
