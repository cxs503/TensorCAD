import torch
from tensorcad.neural.meridian_derivatives import deformed_radius_derivatives


def test_derivatives():
    x = torch.linspace(.1, 2.9, 17, dtype=torch.float64)
    q = torch.tensor([.1, -.2, .05], dtype=x.dtype)
    def profile(t):
        k = torch.arange(1, 4, dtype=t.dtype)
        return 1.2*(1+t.square())*torch.exp(torch.sin(torch.pi*t*k/3)@q)
    r, dr, ddr = deformed_radius_derivatives(x, 1+x.square(), 2*x,
        torch.full_like(x, 2), q, 3., 1.2)
    for actual, fn in zip((r, dr, ddr), (profile, torch.func.grad(profile), torch.func.grad(torch.func.grad(profile)))):
        torch.testing.assert_close(actual, torch.vmap(fn)(x))
