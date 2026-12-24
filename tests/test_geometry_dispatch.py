import pytest

from tensorcad.geometry_capabilities import Operation
from tensorcad.geometry_dispatch import resolve


def test_default_dispatch_refuses_experimental_backend():
    with pytest.raises(NotImplementedError):
        resolve("torch_sphere", Operation.SIGNED_DISTANCE, "cpu", "float64")


def test_dispatch_never_substitutes_backend():
    with pytest.raises(NotImplementedError):
        resolve("warp_mesh", Operation.SIGNED_DISTANCE, "cpu", "float32", allow_unverified=True)


def test_real_sphere_dispatch():
    torch = pytest.importorskip("torch")
    field = resolve("torch_sphere", Operation.SIGNED_DISTANCE, "cpu", "float64", allow_unverified=True)
    points = torch.tensor([[2., 0., 0.]], dtype=torch.float64)
    center = torch.zeros(3, dtype=torch.float64)
    radius = torch.tensor(1., dtype=torch.float64, requires_grad=True)
    value = field(points, center, radius)
    torch.testing.assert_close(value, torch.ones_like(value))
    (gradient,) = torch.autograd.grad(value.sum(), radius)
    torch.testing.assert_close(gradient, -torch.ones_like(radius))
