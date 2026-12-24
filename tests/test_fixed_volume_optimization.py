import math
import pytest

torch = pytest.importorskip("torch")
from tensorcad.neural.meridian_properties import meridian_measures
from tensorcad.neural.volume_constraint import project_volume


def test_fixed_volume_ellipsoid():
    t = torch.linspace(0, math.pi, 129, dtype=torch.float64)
    q = torch.tensor(math.log(2.), dtype=torch.float64, requires_grad=True)
    target = 4*math.pi/3

    def measure():
        x, r = project_volume(-torch.cos(t)*q.exp(),
                              torch.sin(t)*(-q/2).exp(), target)
        return meridian_measures(x, r)

    _, initial = measure()
    opt = torch.optim.LBFGS([q], line_search_fn="strong_wolfe",
                            tolerance_grad=1e-12, tolerance_change=1e-14)

    def closure():
        opt.zero_grad()
        _, area = measure()
        area.backward()
        return area

    opt.step(closure)
    volume, area = measure()
    assert volume.item() == pytest.approx(target, rel=1e-12)
    assert area.item() < .9*initial.item()
    assert 1 <= area.item()/(4*math.pi) <= 1.0001
    assert abs(math.exp(1.5*q.item())-1) <= 1e-3
