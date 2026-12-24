import pytest

torch = pytest.importorskip("torch")

from tensorcad.neural.circle_lattice import circle_links  # noqa: E402


def test_circle_lattice_geometry():
    directions = torch.tensor([[0, 0], [1, 0], [-1, 0], [0, 1], [0, -1],
                               [1, 1], [-1, 1], [-1, -1], [1, -1]])
    center = torch.tensor([4.2, 4.1], dtype=torch.float64)
    radius = torch.tensor(2.35, dtype=torch.float64, requires_grad=True)
    mask, q = circle_links(10, 10, directions, center, radius)
    assert mask.any()
    assert not mask[0].any()
    assert q.dtype == torch.float64
    assert torch.isnan(q[~mask]).all()
    d, y, x = mask.nonzero(as_tuple=True)
    start = torch.stack((x, y), dim=-1).to(q.dtype)
    point = start + q[mask][:, None] * directions[d]
    torch.testing.assert_close(
        torch.linalg.vector_norm(point - center, dim=-1), radius.expand(len(d)), atol=1e-12, rtol=0
    )
    (gradient,) = torch.autograd.grad(q[mask].sum(), radius)
    h = 1e-6
    mp, qp = circle_links(10, 10, directions, center, radius.detach() + h)
    mm, qm = circle_links(10, 10, directions, center, radius.detach() - h)
    assert torch.equal(mask, mp) and torch.equal(mask, mm)
    torch.testing.assert_close(gradient, (qp[mp].sum() - qm[mm].sum()) / (2*h), rtol=1e-5, atol=1e-8)
