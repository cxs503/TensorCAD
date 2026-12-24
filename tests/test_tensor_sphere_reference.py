"""Analytic and autograd checks for the optional tensor sphere reference."""
import pytest

torch = pytest.importorskip("torch")

from tensorcad.neural.tensor_sphere_reference import sphere_field, sphere_segment  # noqa: E402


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
    (gradient,) = torch.autograd.grad(q[0], radius)
    torch.testing.assert_close(gradient, tensor(-.25))
    (gradient,) = torch.autograd.grad(sphere_field(start[:1], center, radius).sum(), radius)
    torch.testing.assert_close(gradient, tensor(-1.))


def test_invalid_segments():
    start = torch.tensor([[-2., 1., 0.], [-2., 2., 0.], [2., 0., 0.]])
    end = torch.tensor([[2., 1., 0.], [2., 2., 0.], [2., 0., 0.]])
    q, valid, count = sphere_segment(start, end, torch.zeros(3), torch.tensor(1.))
    assert not valid.any()
    assert torch.isnan(q).all()
    assert not count.any()


@pytest.mark.parametrize("offset", [0.0, 0.8, 0.999])
def test_radius_gradient_against_finite_difference(offset):
    start = torch.tensor([-2., offset, 0.], dtype=torch.float64)
    end = torch.tensor([2., offset, 0.], dtype=torch.float64)
    center = torch.zeros(3, dtype=torch.float64)
    radius = torch.tensor(1., dtype=torch.float64, requires_grad=True)
    q, valid, count = sphere_segment(start, end, center, radius)
    assert valid and count == 2
    (derivative,) = torch.autograd.grad(q, radius)
    h = 1e-7
    with torch.no_grad():
        plus, vp, _ = sphere_segment(start, end, center, radius + h)
        minus, vm, _ = sphere_segment(start, end, center, radius - h)
    assert vp and vm
    torch.testing.assert_close(derivative, (plus - minus) / (2 * h), rtol=1e-5, atol=1e-8)
    expected = -radius.detach() / (4 * torch.sqrt(radius.detach().square() - offset**2))
    torch.testing.assert_close(derivative, expected)


def test_center_gradient_and_surface_residual():
    start = torch.tensor([-2., .3, 0.], dtype=torch.float64)
    end = torch.tensor([2., .3, 0.], dtype=torch.float64)
    center = torch.zeros(3, dtype=torch.float64, requires_grad=True)
    radius = torch.tensor(1., dtype=torch.float64)
    q, valid, _ = sphere_segment(start, end, center, radius)
    assert valid
    point = start + q * (end - start)
    torch.testing.assert_close(sphere_field(point, center, radius), torch.zeros_like(q), atol=1e-12, rtol=0)
    (gradient,) = torch.autograd.grad(q, center)
    expected = torch.tensor([.25, -.3 / (4 * (1 - .3**2)**.5), 0.], dtype=torch.float64)
    torch.testing.assert_close(gradient, expected)
