import numpy as np
import pytest

torch = pytest.importorskip("torch")
pytest.importorskip("scipy")
from tensorcad.neural.constrained_optimizer import minimize_constrained


def test_active_constraint():
    result = minimize_constrained(lambda q: (q[0]-2)**2 + (q[1]-1)**2,
                                  lambda q: (q.sum()-1).reshape(1),
                                  [0., 0.])
    np.testing.assert_allclose(result.x, [1., 0.], atol=1e-7)
    assert result.fun == pytest.approx(2.)
