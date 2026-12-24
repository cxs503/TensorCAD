"""Real Warp kernel checks against an analytic triangle."""
import pytest

wp = pytest.importorskip("warp")

from tensorcad.adapters.warp_queries import unsigned_distance  # noqa: E402


@pytest.mark.parametrize("device", ["cpu", "cuda:0"])
def test_triangle_distance(device):
    wp.init()
    if device.startswith("cuda") and not wp.is_cuda_available():
        pytest.skip("CUDA unavailable; GPU verification not performed")
    vertices = wp.array([(0., 0., 0.), (2., 0., 0.), (0., 2., 0.)], dtype=wp.vec3, device=device)
    indices = wp.array([0, 1, 2], dtype=wp.int32, device=device)
    mesh = wp.Mesh(points=vertices, indices=indices)
    points = wp.array([(.5, .5, .25), (.5, .5, -1.), (.5, .5, 4.)], dtype=wp.vec3, device=device)
    distances, valid = unsigned_distance(mesh, points, 2.)
    assert valid.numpy().tolist() == [1, 1, 0]
    result = distances.numpy()
    assert result[:2].tolist() == pytest.approx([.25, 1.], abs=1e-6)
    assert result[2] != result[2]
    with pytest.raises(ValueError):
        unsigned_distance(mesh, points, 0.)
