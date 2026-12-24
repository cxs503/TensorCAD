import pytest
import torch
from tensorcad.neural.revolution_curvature import principal_curvatures, principal_curvature_kernel


def test_sphere():
    t = torch.linspace(.1, 3., 31, dtype=torch.float64)
    def k(R):
        first = R*torch.stack((t.sin(), t.cos()), -1)
        second = R*torch.stack((t.cos(), -t.sin()), -1)
        return principal_curvature_kernel(R*t.sin(), first, second)
    R = torch.tensor(2., dtype=t.dtype)
    torch.testing.assert_close(k(R), torch.full((31, 2), -.5, dtype=t.dtype))
    torch.testing.assert_close(torch.func.jacfwd(k)(R), torch.full((31, 2), .25, dtype=t.dtype))


def test_cylinder_and_pole():
    r = torch.tensor([2.], dtype=torch.float64)
    first = torch.tensor([[1., 0.]], dtype=r.dtype)
    second = torch.zeros_like(first)
    torch.testing.assert_close(principal_curvatures(r, first, second),
                               torch.tensor([[0., -.5]], dtype=r.dtype))
    with pytest.raises(ValueError):
        principal_curvatures(r*0, first, second)
