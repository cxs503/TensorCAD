import pytest

torch = pytest.importorskip("torch")

from tensorcad.neural.sphere_boundary import fluid_to_solid_links  # noqa: E402


def test_fluid_to_solid_link_geometry():
    start = torch.tensor([[2., 0., 0.], [0., 0., 0.], [2., 0., 0.]], dtype=torch.float64)
    end = torch.tensor([[0., 0., 0.], [2., 0., 0.], [-2., 0., 0.]], dtype=start.dtype)
    center = torch.zeros(3, dtype=start.dtype)
    radius = torch.tensor(1., dtype=start.dtype, requires_grad=True)
    q, normal, valid = fluid_to_solid_links(start, end, center, radius)
    assert valid.tolist() == [True, False, False]
    torch.testing.assert_close(q[0], torch.tensor(.5, dtype=start.dtype))
    torch.testing.assert_close(normal[0], torch.tensor([1., 0., 0.], dtype=start.dtype))
    assert torch.isnan(q[1:]).all()
    assert torch.isnan(normal[1:]).all()
    (gradient,) = torch.autograd.grad(q[0], radius)
    torch.testing.assert_close(gradient, torch.tensor(-.5, dtype=start.dtype))
