import math
import pytest

torch = pytest.importorskip("torch")
from tensorcad.neural.meridian_properties import meridian_measures


def test_cylinder():
    x = torch.tensor([0., 3.], dtype=torch.float64)
    radius = torch.tensor(2., dtype=torch.float64, requires_grad=True)
    v, a = meridian_measures(x, radius.expand(2))
    assert v.item() == pytest.approx(12*math.pi)
    assert a.item() == pytest.approx(20*math.pi)
    assert torch.autograd.grad(v, radius, retain_graph=True)[0].item() == pytest.approx(12*math.pi)
    assert torch.autograd.grad(a, radius)[0].item() == pytest.approx(14*math.pi)


def test_shape_gradcheck():
    x = torch.tensor([0., .7, 2.], dtype=torch.float64, requires_grad=True)
    r = torch.tensor([.2, .5, .3], dtype=torch.float64, requires_grad=True)
    assert torch.autograd.gradcheck(meridian_measures, (x, r))
