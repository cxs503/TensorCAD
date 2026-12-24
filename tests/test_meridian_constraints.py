import pytest

torch = pytest.importorskip("torch")
from tensorcad.neural.shape_constraints import meridian_constraints


def test_constraints():
    x = torch.tensor([0., 1., 2., 3.], dtype=torch.float64)
    r = torch.tensor([.1, .2, .3, .1], dtype=torch.float64, requires_grad=True)
    def evaluate(q):
        return meridian_constraints(x, q, max_radius=.4, max_turn=.5)
    assert torch.all(evaluate(r) <= 0)
    assert torch.autograd.gradcheck(evaluate, (r,))
    assert torch.any(evaluate(r*3) > 0)
