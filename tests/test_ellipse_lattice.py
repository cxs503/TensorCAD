"""Independent analytic checks for the strict lattice ellipse handoff."""

import pytest

torch = pytest.importorskip("torch")
from tensorcad.neural.ellipse_lattice import UnresolvedEllipse, ellipse_links  # noqa: E402

D = torch.tensor([[0, 0], [1, 0], [0, 1], [-1, 0], [0, -1], [1, 1], [-1, 1], [-1, -1], [1, -1]])


@pytest.fixture(scope="module", autouse=True)
def single_thread():
    prior = torch.get_num_threads()
    torch.set_num_threads(1)
    try:
        yield
    finally:
        torch.set_num_threads(prior)


def parameters(n, t, offset):
    center = torch.tensor([(n - 1) / 2 + v for v in offset], dtype=torch.float64, requires_grad=True)
    axes = 0.21 * n * torch.tensor([t, -t], dtype=center.dtype).exp()
    return center, axes.requires_grad_()


@pytest.mark.parametrize("n", [20, 40, 60, 80, 100, 120, 240])
@pytest.mark.parametrize("t", [0.0, 0.32])
@pytest.mark.parametrize("offset", [(0, 0), (0.5, 0.5), (0.25, 0.22)])
def test_ellipse_against_quadratic_roots_and_gradients(n, t, offset):
    center, axes = parameters(n, t, offset)
    if (n, t, offset) == (100, 0.0, (0.5, 0.5)):
        with pytest.raises(UnresolvedEllipse, match="lattice node"):
            ellipse_links(n, n, D, center, axes)
        return
    if (n, t, offset) == (20, 0.32, (0.25, 0.22)):
        with pytest.raises(UnresolvedEllipse, match="two ellipse crossings"):
            ellipse_links(n, n, D, center, axes)
        return
    solid, mask, q = ellipse_links(n, n, D, center, axes)
    y, x = torch.meshgrid(torch.arange(n), torch.arange(n), indexing="ij")
    points = torch.stack((x, y), dim=-1)
    expected = ((points - center) / axes).square().sum(-1) < 1
    assert torch.equal(solid, expected)
    # No body in this matrix touches the outer ring.
    for i, (dx, dy) in enumerate(D.tolist()):
        assert torch.equal(mask[i], ~expected & torch.roll(expected, (-dy, -dx), (0, 1)))
    assert torch.isnan(q[~mask]).all()
    direction, row, col = torch.where(mask)
    p = (points[row, col] - center) / axes
    d = D[direction] / axes
    a, b, c = d.square().sum(-1), (p * d).sum(-1), p.square().sum(-1) - 1
    analytic = c / (-b + (b.square() - a * c).sqrt())
    torch.testing.assert_close(q[mask], analytic, rtol=1e-11, atol=1e-12)
    weights = torch.linspace(-0.7, 1.3, len(analytic), dtype=center.dtype)
    grad = torch.autograd.grad(q[mask] @ weights, (center, axes))
    reference = torch.autograd.grad(analytic @ weights, (center, axes))
    torch.testing.assert_close(grad, reference, atol=1e-9, rtol=1e-10)


def test_refining_resolves_hidden_crossing():
    with pytest.raises(UnresolvedEllipse, match="two ellipse crossings"):
        ellipse_links(20, 20, D, *parameters(20, 0.28, (0, 0)))
    _, mask, q = ellipse_links(40, 40, D, *parameters(40, 0.28, (0, 0)))
    assert int(mask.sum()) == 168
    assert bool(((q[mask] > 0) & (q[mask] < 1)).all())


def test_reject_node_and_tangent():
    axes = torch.tensor([2.0, 2.0], dtype=torch.float64)
    with pytest.raises(UnresolvedEllipse, match="lattice node"):
        ellipse_links(12, 12, D, axes.new_tensor([5, 5]), axes)
    with pytest.raises(UnresolvedEllipse, match="tangent"):
        ellipse_links(12, 12, D, axes.new_tensor([5.5, 5]), axes)


@pytest.mark.parametrize("bad", ["axes", "center", "dtype", "grid", "directions", "clipped", "empty"])
def test_invalid_inputs_are_distinct_from_resolution_failure(bad):
    center = torch.tensor([5.5, 5.5], dtype=torch.float64)
    axes = center.new_tensor([2, 2])
    directions, nx = D, 12
    if bad == "axes":
        axes[1] = 0
    elif bad == "center":
        center[0] = float("nan")
    elif bad == "dtype":
        axes = axes.float()
    elif bad == "grid":
        nx = 0
    elif bad == "directions":
        directions = torch.tensor([[0.5, 1.0]])
    elif bad == "clipped":
        axes[0] = 6
    elif bad == "empty":
        axes[:] = 0.1
        directions = D[:5]
    with pytest.raises(ValueError) as error:
        ellipse_links(nx, 12, directions, center, axes)
    assert not isinstance(error.value, UnresolvedEllipse)
