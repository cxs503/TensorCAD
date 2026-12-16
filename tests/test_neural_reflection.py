"""Contract tests for the optional smooth even extension."""
from __future__ import annotations

import unittest
from importlib.util import find_spec

try:
    import torch
except ImportError:
    torch = None

AVAILABLE = torch is not None and find_spec("safetensors") is not None

if AVAILABLE:
    from tensorcad.neural.field import even_extension


@unittest.skipUnless(AVAILABLE, "optional neural runtime unavailable")
class ReflectionTest(unittest.TestCase):
    def test_even_sphere_and_parameter(self):
        def sphere(p, state):
            return p.square().sum(1) - state.square()

        x = torch.tensor([[0.3, -0.4, 0.0], [0.1, 0.002, -0.1]], dtype=torch.float64, requires_grad=True)
        r = torch.full((2,), 0.5, dtype=x.dtype, requires_grad=True)
        out = even_extension(sphere, x, r, axes=(1, 2), width=0.05)
        torch.testing.assert_close(out, sphere(x, r))
        dx, dr = torch.autograd.grad(out.sum(), (x, r))
        torch.testing.assert_close(dx, 2 * x)
        torch.testing.assert_close(dr, -2 * r)

    def test_axis_join_and_band_edge(self):
        def signed(p, state):
            return p[:, 0] + state * p[:, 1]

        def query(x):
            return even_extension(signed, x, 2.0, axes=(1,), width=0.25)

        y = torch.tensor([0.0, 0.1, -0.1, 0.25, -0.25, 0.5, -0.5], dtype=torch.float64)
        x = torch.stack((torch.zeros_like(y), y), dim=1).requires_grad_()
        result = query(x)
        slope = torch.autograd.grad(result.sum(), x)[0][:, 1]
        self.assertEqual(slope[0].item(), 0.0)
        self.assertEqual(result[1].item(), result[2].item())
        self.assertEqual(slope[1].item(), -slope[2].item())
        torch.testing.assert_close(result[3:], 2 * y[3:].abs())
        torch.testing.assert_close(slope[3:], 2 * y[3:].sign())
        e = torch.tensor([[0.0, 1.0e-7]], dtype=x.dtype)
        torch.testing.assert_close((query(x + e) - query(x - e)) / 2.e-7, slope, rtol=2e-6, atol=1.e-8)

    def test_intersection_and_weight_gradients(self):
        a = torch.tensor(0.7, dtype=torch.float64, requires_grad=True)
        x = torch.tensor([[0.0, 0.0], [-0.03, 0.01]], dtype=a.dtype, requires_grad=True)

        def net(p, _):
            return a * torch.exp(p[:, 0] + p[:, 1])

        result = even_extension(net, x, None, axes=(0, 1), width=0.1)
        dx, da = torch.autograd.grad(result.sum(), (x, a))
        torch.testing.assert_close(dx[0], torch.zeros_like(dx[0]))
        torch.testing.assert_close(da, result.sum() / a)
        other = even_extension(net, -x, None, axes=(1, 0), width=0.1)
        torch.testing.assert_close(result, other)

    def test_reject_invalid_contract(self):
        x = torch.ones((3, 2))
        for w, axes in [(0, (1,)), (float("inf"), (1,)), (1, (1, 1)), (1, ()), (1, (-1,)), (1, (2,))]:
            with self.assertRaises(ValueError):
                even_extension(lambda p, _: p[:, 0], x, None, axes=axes, width=w)
        for bad in [x.long(), x[0], x * float("nan")]:
            with self.assertRaises(ValueError):
                even_extension(lambda p, _: p[:, 0], bad, None, axes=(1,), width=0.2)
        with self.assertRaises(ValueError):
            even_extension(lambda p, _: p, x, None, axes=(1,), width=0.2)
        with self.assertRaises(ValueError):
            even_extension(lambda p, _: p[:, 0] * float("nan"), x, None, axes=(1,), width=0.2)


if __name__ == "__main__":
    unittest.main()
