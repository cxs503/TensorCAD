import numpy as np
import pytest

torch = pytest.importorskip("torch")
pytest.importorskip("scipy")
from tensorcad.neural.constrained_optimizer import minimize_constrained


def test_forward_reverse():
    def objective(q):
        return (q[0]-2)**2 + (q[1]-1)**2

    def constraints(q):
        return torch.stack((q.sum()-1, -q[0]-2, -q[1]-2))

    results = [minimize_constrained(objective, constraints, [0., 0.],
                                    jacobian_mode=mode)
               for mode in ("forward", "reverse")]
    for result in results:
        np.testing.assert_allclose(result.x, [1., 0.], atol=1e-7)
        assert result.fun == pytest.approx(2.)
