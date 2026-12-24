import torch
from tensorcad.neural.meridian_properties import meridian_measures, meridian_measures_kernel


def test_meridian_forward_ad():
    x = torch.linspace(0., 3., 9, dtype=torch.float64)
    q = torch.tensor([2.], dtype=x.dtype)

    def measures(p):
        r = p[0].expand_as(x)
        return torch.stack(meridian_measures_kernel(x, r))

    expected = torch.pi * torch.tensor([[12.], [14.]], dtype=x.dtype)
    torch.testing.assert_close(torch.func.jacfwd(measures)(q), expected)
    torch.testing.assert_close(torch.func.jacrev(measures)(q), expected)
    torch.testing.assert_close(measures(q), torch.stack(meridian_measures(x, q[0].expand_as(x))))
    torch.testing.assert_close(torch.vmap(measures)(torch.stack((q, q))), measures(q).expand(2, 2))
