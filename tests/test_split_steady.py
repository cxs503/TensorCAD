"""Cross-repository checks for the refined planar split example."""

import importlib
from pathlib import Path

import pytest

torch = pytest.importorskip("torch")
pytest.importorskip("tensorlbm.external_geometry")


@pytest.fixture
def replay(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "examples" / "geometry_core"))
    return importlib.import_module("replay_split_steady")


def test_stencil_guard(replay):
    # At the 8x held-out minimum the left top is within 0.00018 cells of q=1/2.
    phase = (381 + 0.5) / 509
    replay.guard_stencil(8, 0.06879, phase, 1e-5)
    with pytest.raises(RuntimeError, match="BFL switch"):
        replay.guard_stencil(8, 0.06879, phase, 1e-4)
    with pytest.raises(RuntimeError, match="topology"):
        replay.guard_stencil(8, 0.06879, 0.249679, 1e-5)


@pytest.mark.parametrize("phase,lower_linear", [(0.03125, True), (0.41, False)])
def test_mixed_stencils_and_periodic_halos(replay, phase, lower_linear):
    shift = torch.tensor(0.06879, dtype=torch.float64, requires_grad=True)
    mask, q = replay.links(8, shift, phase)
    assert bool(q[4, 1, 1] < 0.5) == lower_linear
    assert bool(q[2, -2, 1] < 0.5) != lower_linear
    assert not mask[:, :, [0, -1]].any()
    # Every physical column, including those by the periodic seam, has
    # three outgoing links at each wall. Test the actual BFL update.
    assert (mask[:, :, 1:-1].sum((0, 1)) == 6).all()
    g = replay.G / 8**3
    f = replay.warm_start(q, g)
    for _ in range(replay.SETTLE):
        f = replay.advance(f, mask, q, g)
    torch.testing.assert_close(f, replay.advance(f, mask, q, g), atol=1e-13, rtol=0)
    torch.testing.assert_close(f[:, :, 0], f[:, :, -1], atol=1e-13, rtol=0)
    (slope,) = torch.autograd.grad(replay.flux(f, q, g), shift)
    assert torch.isfinite(slope) and slope > 0


def test_reject_ambiguous_and_unconverged_cases(replay):
    phase = 0.74968
    with pytest.raises(RuntimeError, match="ambiguous wall branch"):
        replay.links(8, torch.tensor(0.06879, dtype=torch.float64), phase)
    cold = importlib.import_module("replay_split_from_rest")
    with pytest.raises(RuntimeError, match="convergence"):
        cold.replay(0.06879, phase - 1e-5, max_windows=0)
    with pytest.raises(ValueError, match="translation"):
        cold.replay(0.06879, 1.0)
