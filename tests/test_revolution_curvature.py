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


def test_smooth_poles_and_invariants():
    from tensorcad.neural.revolution_curvature import smooth_pole_curvature, curvature_invariants
    first = torch.tensor([[0., 2.], [0., -2.]], dtype=torch.float64)
    second = torch.tensor([[2., 0.], [-2., 0.]], dtype=first.dtype)
    k = smooth_pole_curvature(first, second)
    torch.testing.assert_close(k, torch.full_like(first, -.5))
    H, K = curvature_invariants(k)
    torch.testing.assert_close(H, torch.full_like(H, -.5))
    torch.testing.assert_close(K, torch.full_like(K, .25))
    with pytest.raises(ValueError):
        smooth_pole_curvature(first + 1., second)
