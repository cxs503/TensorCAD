"""Independent analytic reference for the optional upstream NURBS adapter."""
import pytest

torch = pytest.importorskip("torch")
pytest.importorskip("diff_nurbs")

from tensorcad.adapters.diff_nurbs import evaluate_surface  # noqa: E402


@pytest.mark.parametrize("device", ["cpu", "cuda"])
def test_planar_patch(device):
    if device == "cuda" and not torch.cuda.is_available():
        pytest.skip("CUDA unavailable; GPU not verified")
    uv = torch.tensor([[.2, .3], [.6, .7]], dtype=torch.float64, device=device)
    cp = torch.tensor(
        [[[0., 0., 0.], [0., 1., 0.]], [[1., 0., 0.], [1., 1., 0.]]],
        dtype=uv.dtype, device=device, requires_grad=True,
    )
    weights = torch.ones((2, 2), dtype=uv.dtype, device=device)
    knots = torch.tensor([0., 0., 1., 1.], dtype=uv.dtype, device=device)
    points, normals = evaluate_surface(uv, (1, 1), cp, weights, knots, knots)
    expected = torch.cat((uv, torch.zeros_like(uv[:, :1])), dim=1)
    torch.testing.assert_close(points, expected, atol=1e-8, rtol=1e-8)
    torch.testing.assert_close(normals[:, :2], torch.zeros_like(uv), atol=1e-8, rtol=0)
    torch.testing.assert_close(normals[:, 2].abs(), torch.ones_like(uv[:, 0]))
    (grad,) = torch.autograd.grad(points[0, 2], cp)
    expected_grad = torch.zeros_like(cp)
    expected_grad[:, :, 2] = torch.tensor(
        [[.56, .24], [.14, .06]], dtype=uv.dtype, device=device
    )
    torch.testing.assert_close(grad, expected_grad, atol=1e-8, rtol=1e-8)
