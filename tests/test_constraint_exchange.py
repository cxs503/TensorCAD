import pytest
torch = pytest.importorskip("torch")
pytest.importorskip("scipy")
from tensorcad.neural.constraint_exchange import optimize_exchange


def test_exchange():
    result, history = optimize_exchange(lambda q: (q[0]-2).square(),
        lambda q: torch.stack((q[0]-3, q[0]-1)), [0.], [0])
    assert result.x[0] == pytest.approx(1.)
    assert [h["active_count"] for h in history] == [1, 2]
    assert history[-1]["maximum_residual"] <= 1e-8
