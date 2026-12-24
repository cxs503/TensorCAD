import pytest
torch = pytest.importorskip("torch")
pytest.importorskip("scipy")
from tensorcad.neural.constrained_optimizer import minimize_constrained


def test_bounded_search():
    objective = lambda q: (q[0]-2).square()
    inequalities = lambda q: -q-1
    result = minimize_constrained(objective, inequalities, [0.], bounds=[(-.5,.5)])
    assert result.x[0] == pytest.approx(.5)
    with pytest.raises(ValueError):
        minimize_constrained(objective, inequalities, [1.], bounds=[(-.5,.5)])
