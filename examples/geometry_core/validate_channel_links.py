"""Independent low-Mach planar channel check using real TensorLBM D2Q9/BFL.

Run with both packages importable (e.g. PYTHONPATH=TensorCAD:TensorLBM/src).
This is an integration benchmark, not a TensorLBM production flow driver.
"""
from __future__ import annotations

import json

import torch
from tensorcad.neural.implicit_links import implicit_links_2d
from tensorlbm.d2q9 import C, equilibrium, macroscopic
from tensorlbm.external_geometry import apply_external_bfl

DIRECTIONS = [tuple(d) for d in C.tolist()]
DTYPE = torch.float64
NX, NY = 4, 12
LOW = 0.35
TAU = 0.85
G = 2e-5
NU = (TAU - 0.5) / 3


def solve(high: torch.Tensor, steps: int) -> tuple[torch.Tensor, torch.Tensor, torch.Tensor]:
    origin = torch.tensor([-1., 0.], dtype=DTYPE)
    # One x-halo cell at each periodic seam; crop back into D2Q9 layout.
    solid, mask, q = implicit_links_2d(
        NX + 2, NY, C, origin,
        lambda p: torch.minimum(p[..., 1] - LOW, high - p[..., 1]),
    )
    fluid = ~solid[:, 1:-1]
    mask, q = mask[:, :, 1:-1], q[:, :, 1:-1]
    # This benchmark chooses q >= 0.5 to avoid periodic upstream wrapping in
    # the nonperiodic BFL adapter; fail rather than silently change stencil.
    if not bool((q[mask] >= 0.5).all()):
        raise ValueError("channel setup requires q >= 0.5")
    rho = torch.ones((NY, NX), dtype=DTYPE)
    zero = torch.zeros_like(rho)
    f = equilibrium(rho, zero, zero) * fluid
    for _ in range(steps):
        rho, ux, uy = macroscopic(f)
        eq = equilibrium(rho, ux, uy)
        # Exact-difference body forcing at low Mach, BGK collision.
        post = f + (eq - f) / TAU + equilibrium(rho, ux + G, uy) - eq
        streamed = torch.stack([torch.roll(post[i], (dy, dx), (0, 1))
                                for i, (dx, dy) in enumerate(DIRECTIONS)])
        f = apply_external_bfl(streamed, post, mask, q) * fluid
    rho, ux, _ = macroscopic(f)
    return (ux + G / 2) * fluid, rho * fluid, fluid


def main() -> None:
    torch.set_num_threads(1)
    high = torch.tensor(10.65, dtype=DTYPE, requires_grad=True)
    with torch.no_grad():
        velocity, density, fluid = solve(high, 1800)
        y = torch.arange(NY, dtype=DTYPE)[:, None].expand(NY, NX)
        exact = G / (2 * NU) * (y - LOW) * (high - y)
        rel_l2 = torch.linalg.vector_norm((velocity - exact)[fluid]) / torch.linalg.vector_norm(exact[fluid])
        mass_error = (density.sum() - fluid.sum()).abs() / fluid.sum()
        _, _, fluid_hi = solve(high + 1e-5, 1)
        _, _, fluid_lo = solve(high - 1e-5, 1)
        assert torch.equal(fluid, fluid_hi) and torch.equal(fluid, fluid_lo)
    steps = 120
    u, _, _ = solve(high, steps)
    objective = u[5].mean()
    grad, = torch.autograd.grad(objective, high)
    h = 1e-5
    with torch.no_grad():
        plus = solve(high + h, steps)[0][5].mean()
        minus = solve(high - h, steps)[0][5].mean()
        fd = (plus - minus) / (2 * h)
    rel_grad = (grad - fd).abs() / fd.abs()
    result = {
        "torch": torch.__version__, "steps_steady": 1800, "steps_gradient": steps,
        "grid": [NX, NY], "tau": TAU, "force": G, "viscosity": NU,
        "profile_relative_l2": rel_l2.item(), "relative_mass_error": mass_error.item(),
        "peak_velocity": velocity.max().item(), "ad": grad.item(), "fd": fd.item(),
        "gradient_relative_error": rel_grad.item(),
    }
    print(json.dumps(result, indent=2))
    assert rel_l2 < 0.02, result
    assert mass_error < 1e-8, result
    assert rel_grad < 1e-5, result


if __name__ == "__main__":
    main()
