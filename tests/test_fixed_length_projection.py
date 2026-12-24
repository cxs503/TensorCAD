import pytest

torch = pytest.importorskip("torch")
from tensorcad.neural.meridian_properties import meridian_measures
from tensorcad.neural.volume_constraint import project_volume_fixed_length


def test_fixed_length_projection():
    x = torch.linspace(0., 4., 5, dtype=torch.float64)
    r = torch.tensor([0., .2, .4, .2, 0.], dtype=torch.float64)
    p = torch.zeros(3, dtype=torch.float64, requires_grad=True)

    def shape(p):
        radius = torch.cat((r[:1], r[1:-1]*p.exp(), r[-1:]))
        return project_volume_fixed_length(x, radius, .7)

    xx, rr = shape(p)
    assert torch.equal(xx, x)
    assert rr[0] == rr[-1] == 0
    v, _ = meridian_measures(xx, rr)
    assert v.item() == pytest.approx(.7, rel=1e-12)
    assert torch.autograd.gradcheck(lambda q: meridian_measures(*shape(q))[1], (p,))
    assert torch.autograd.grad(v, p)[0].abs().max().item() < 1e-12
