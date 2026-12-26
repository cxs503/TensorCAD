"""Short CPU checks of the TensorCAD to TensorLBM periodic ellipse example."""

import importlib
from pathlib import Path

import pytest

torch = pytest.importorskip("torch")
pytest.importorskip("tensorlbm.section_links")
pytest.importorskip("tensorlbm.momentum_exchange")
pytest.importorskip("tensorlbm.external_geometry")


@pytest.fixture
def example(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "examples" / "geometry_core"))
    previous = torch.get_num_threads()
    torch.set_num_threads(1)
    try:
        yield importlib.import_module("ellipse_cell"), importlib.import_module("run_ellipse_cell")
    finally:
        torch.set_num_threads(previous)


def test_continuous_area_and_hidden_crossing(example):
    cell, driver = example
    t = torch.tensor(0.16, dtype=torch.float64, requires_grad=True)
    shape = cell.geometry(20, t, (0.0, 0.0))
    product = shape.axes.prod()
    torch.testing.assert_close(product, t.new_tensor((20 * cell.RADIUS) ** 2), rtol=1e-14, atol=0)
    (derivative,) = torch.autograd.grad(product, t)
    torch.testing.assert_close(derivative, torch.zeros_like(t), rtol=0, atol=1e-13)
    with pytest.raises(driver.UnresolvedEllipse, match="two ellipse crossings"):
        cell.geometry(20, t.new_tensor(0.28), (0.0, 0.0))
    with pytest.raises(driver.UnresolvedEllipse, match="two ellipse crossings"):
        cell.geometry(20, t.new_tensor(0.32), (0.25, 0.22))


def test_shape_difference_stays_on_same_branch(example):
    _, driver = example
    driver.verify_branch(20, 0.16, 2e-4)
    with pytest.raises(RuntimeError, match="BFL branch"):
        driver.verify_branch(20, 0.16, 2e-3)
    with pytest.raises(RuntimeError, match="lattice membership"):
        driver.verify_branch(20, 0.16, 1e-2)


def test_comparison_rejects_unmatched_inputs_before_reading_loads(example):
    cell, driver = example
    spec = {
        "n": 20,
        "phase": [0.0, 0.0],
        "target": cell.SPEED,
        "steps": 2400,
        "t": 0.0,
        "rest_repair": False,
        "failed_flux_checks": [],
    }
    for key, invalid in (("n", 40), ("phase", [0.5, 0.5]), ("target", cell.SPEED / 2), ("steps", 2401)):
        with pytest.raises(RuntimeError, match=f"unmatched {key}"):
            driver.comparison(spec, {**spec, "t": 0.16, key: invalid})
    edit = {**spec, "t": 0.16}
    with pytest.raises(RuntimeError, match="unmatched boundary method"):
        driver.comparison(spec, {**edit, "rest_repair": True})
    failure = {"failed_flux_checks": ["mass_flux_spread"]}
    with pytest.raises(RuntimeError, match="failed flux checks"):
        driver.comparison({**spec, **failure}, edit)
    with pytest.raises(RuntimeError, match="failed flux checks"):
        driver.comparison(spec, {**edit, **failure})
    with pytest.raises(RuntimeError, match="invalid baseline"):
        driver.comparison(spec, spec)


def test_one_step_dense_bounce_and_momentum_budget(example):
    cell, _ = example
    t = torch.tensor(0.16, dtype=torch.float64, requires_grad=True)
    shape = cell.geometry(20, t, (0.0, 0.0))
    assert bool((shape.links.q < 0.5).any() & (shape.links.q > 0.5).any())
    fluid = ~shape.links.solid
    rho = fluid.to(t.dtype)
    # Start with a nonuniform tangential velocity to exercise upstream donors.
    ux = cell.SPEED * torch.linspace(0, 0.5, len(rho), dtype=t.dtype)[:, None] * rho
    before = cell.equilibrium(rho, ux, torch.zeros_like(rho))
    after, g, force, post, streamed = cell.step(before, t.new_zeros(()), shape, cell.SPEED)
    raw = torch.stack(
        [torch.roll(fi, (dy, dx), (0, 1)) for fi, (dx, dy) in zip(post, cell.C.tolist(), strict=True)]
    )
    dense = cell.apply_external_bfl(raw, post, shape.mask, shape.q)
    torch.testing.assert_close(streamed, dense, atol=1e-14, rtol=0)
    torch.testing.assert_close(after, dense * fluid, atol=1e-14, rtol=0)
    # Consult the paired estimator while outgoing populations still occupy solid slots.
    pair = t.new_tensor(cell.momentum_exchange_pair_2d(dense.detach(), shape.links.solid))
    torch.testing.assert_close(force, pair, atol=1e-13, rtol=0)
    impulse = (after - before).sum((1, 2)) @ cell.C.to(t.dtype)
    body_force = torch.stack((before.sum() * g, torch.zeros_like(g)))
    torch.testing.assert_close(force + impulse, body_force, atol=1e-13, rtol=0)
    (slope,) = torch.autograd.grad(force[0], t)
    assert torch.isfinite(slope) and slope.abs() > 1e-12


def test_optional_rest_repair_preserves_mass_without_changing_force(example):
    cell, _ = example
    shape = cell.geometry(20, torch.tensor(0.16, dtype=torch.float64), (0.25, 0.22))
    fluid = ~shape.links.solid
    rho = fluid.double()
    zero = torch.zeros_like(rho)
    before = cell.equilibrium(rho, zero, zero)
    normal, g, load, _, _ = cell.step(before, zero.new_zeros(()), shape, cell.SPEED)
    repaired, g2, load2, _, _ = cell.step(before, zero.new_zeros(()), shape, cell.SPEED, conservative=True)
    assert (normal[0] - repaired[0]).abs().max() > 1e-10
    assert (repaired[:, fluid] > 0).all()
    torch.testing.assert_close(normal[1:], repaired[1:], atol=0, rtol=0)
    torch.testing.assert_close(repaired.sum(), before.sum(), atol=2e-13, rtol=0)
    torch.testing.assert_close(g, g2, atol=0, rtol=0)
    torch.testing.assert_close(load, load2, atol=0, rtol=0)
