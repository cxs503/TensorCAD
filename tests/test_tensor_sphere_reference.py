"""Analytic and autograd checks for the optional tensor sphere reference."""
import pytest

torch = pytest.importorskip("torch")

from tensorcad.neural.tensor_sphere_reference import sphere_field, sphere_segment


@pytest.mark.parametrize("device", ["cpu", "cuda"])
def test_transverse_roots_and_radius_gradient(device):
    if device == "cuda" and not torch.cuda.is_available():
        pytest.skip("CUDA unavailable; GPU verification not performed")
    def tensor(value):
        return torch.tensor(value, dtype=torch.float64, device=device)
    center = tensor([0., 0., 0.])
    radius = tensor(1.).requires_grad_()
    start = tensor([[-2., 0., 0.], [0., 0., 0.]])
    end = tensor([[2., 0., 0.], [2., 0., 0.]])
    q, valid, count = sphere_segment(start, end, center, radius)
    assert valid.all()
    assert count.tolist() == [2, 1]
    torch.testing.assert_close(q, tensor([.25, .5]))
    gradient, = torch.autograd.grad(q[0], radius)
    torch.testing.assert_close(gradient, tensor(-.25))
    gradient, = torch.autograd.grad(sphere_field(start[:1], center, radius).sum(), radius)
    torch.testing.assert_close(gradient, tensor(-1.))


def test_invalid_segments():
    start = torch.tensor([[-2., 1., 0.], [-2., 2., 0.], [2., 0., 0.]])
    end = torch.tensor([[2., 1., 0.], [2., 2., 0.], [2., 0., 0.]])
    q, valid, count = sphere_segment(start, end, torch.zeros(3), torch.tensor(1.))
    assert not valid.any()
    assert torch.isnan(q).all()
    assert not count.any()
