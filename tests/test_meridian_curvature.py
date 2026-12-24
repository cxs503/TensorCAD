import pytest
import torch
from tensorcad.neural.meridian_curvature import curvature_kernel, meridian_curvature


def test_circle_curvature():
    t = torch.linspace(0, 2*torch.pi, 33, dtype=torch.float64)
    r = torch.tensor(2., dtype=t.dtype)
    def derivatives(r):
        return r*torch.stack((-t.sin(), t.cos()), -1), -r*torch.stack((t.cos(), t.sin()), -1)
    def k(r):
        return curvature_kernel(*derivatives(r))
    torch.testing.assert_close(meridian_curvature(*derivatives(r)), torch.full_like(t, .5))
    torch.testing.assert_close(torch.func.jacfwd(k)(r), torch.full_like(t, -.25))
    torch.testing.assert_close(torch.func.jacrev(k)(r), torch.full_like(t, -.25))
    with pytest.raises(ValueError):
        meridian_curvature(torch.zeros(2), torch.zeros(2))
