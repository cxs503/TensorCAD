import pytest

torch = pytest.importorskip("torch")
from tensorcad.neural.circle_lattice import circle_links  # noqa: E402
from tensorcad.neural.implicit_links import bracketed_links, implicit_links_2d  # noqa: E402

D = torch.tensor([[0, 0], [1, 0], [0, 1], [-1, 0], [0, -1], [1, 1], [-1, 1], [-1, -1], [1, -1]])


@pytest.mark.parametrize("dtype", [torch.float32, torch.float64])
@pytest.mark.parametrize("scale", [1e-8, 1.0, 1e8])
def test_circle_matches_independent_analytic_and_gradient(dtype, scale):
    center = torch.tensor([8.13, 7.27], dtype=dtype)
    r = torch.tensor(3.41, dtype=dtype, requires_grad=True)
    origin = torch.zeros(2, dtype=dtype)
    solid, mask, q = implicit_links_2d(
        19, 17, D, origin, lambda p: scale * ((p - center).square().sum(-1) - r.square())
    )
    expected_mask, expected_q = circle_links(19, 17, D, center, r)
    assert torch.equal(mask, expected_mask)
    assert solid.any() and not mask[0].any()
    assert torch.isnan(q[~mask]).all()
    torch.testing.assert_close(q[mask], expected_q[mask], atol=4e-6, rtol=4e-6)
    weights = torch.linspace(0.1, 1.0, int(mask.sum()), dtype=dtype)
    grad, = torch.autograd.grad((q[mask] * weights).sum(), r)
    expected_grad, = torch.autograd.grad((expected_q[mask] * weights).sum(), r)
    torch.testing.assert_close(grad, expected_grad, atol=1e-4, rtol=1e-5)


def test_ellipse_parameter_finite_difference():
    origin = torch.zeros(2, dtype=torch.float64)
    theta = torch.tensor(0.14, dtype=origin.dtype, requires_grad=True)
    center = origin + torch.tensor([9.21, 8.32], dtype=origin.dtype)

    def solve(t):
        axes = torch.stack((3.5 * t.exp(), 3.5 * (-t).exp()))
        return implicit_links_2d(21, 19, D, origin, lambda p: ((p - center) / axes).square().sum(-1) - 1)

    _, mask, q = solve(theta)
    weight = torch.linspace(0.3, 1.4, int(mask.sum()), dtype=origin.dtype)
    grad, = torch.autograd.grad((q[mask] * weight).sum(), theta)
    h = 1e-6
    with torch.no_grad():
        _, mp, qp = solve(theta + h)
        _, mm, qm = solve(theta - h)
    assert torch.equal(mask, mp) and torch.equal(mask, mm)
    fd = ((qp[mask] - qm[mask]) * weight).sum() / (2 * h)
    torch.testing.assert_close(grad, fd, atol=2e-7, rtol=2e-7)


def test_no_wrap_empty_and_endpoint_rejection():
    origin = torch.zeros(2, dtype=torch.float64)
    solid, mask, q = implicit_links_2d(4, 3, D, origin, lambda p: p[..., 0] - 0.2)
    assert solid[:, 0].all() and mask[3, :, 1].all() and not mask[:, :, 3].any()
    assert torch.isnan(q[~mask]).all()
    _, empty, inactive = implicit_links_2d(4, 3, D, origin, lambda p: p[..., 0] + 5)
    assert not empty.any() and torch.isnan(inactive).all()
    with pytest.raises(ValueError, match="lattice node"):
        implicit_links_2d(4, 3, D, origin, lambda p: p[..., 0] - 1)


def test_reject_nonfinite_and_singular():
    a = torch.tensor([[0., 0.]], dtype=torch.float64)
    b = torch.tensor([[1., 0.]], dtype=a.dtype)
    with pytest.raises(ValueError, match="nonregular"):
        bracketed_links(a, b, lambda p: (p[:, 0] - 0.5).pow(3))
    with pytest.raises(ValueError, match="nonfinite"):
        bracketed_links(a, b, lambda p: (p[:, 0] - 0.5) / (p[:, 0] - 0.5).abs())
    with pytest.raises(ValueError, match="bracket"):
        bracketed_links(a, b, lambda p: p[:, 0] + 1)
