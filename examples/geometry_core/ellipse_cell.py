"""Transfer an area-preserving ellipse to pinned TensorLBM at equal inlet-plane flux.

CPU FP64, two periodic axes. The body is a single member of an infinite array.
All velocities, densities and force estimates are from the evolved populations.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

import torch
from tensorcad.neural.ellipse_lattice import ellipse_links
from tensorlbm.d2q9 import C, equilibrium, macroscopic
from tensorlbm.external_geometry import apply_external_bfl
from tensorlbm.momentum_exchange import momentum_exchange_pair_2d
from tensorlbm.section_links import SectionLinks

DTYPE = torch.float64
TAU = 0.9
RADIUS = 0.21
SPEED = 0.0002
DIRECTIONS = C.tolist()


def require(ok: bool, message: str) -> None:
    if not ok:
        raise RuntimeError(message)


@dataclass(frozen=True)
class Cell:
    links: SectionLinks
    mask: torch.Tensor
    q: torch.Tensor
    axes: torch.Tensor


def geometry(n: int, t: torch.Tensor, phase: tuple[float, float]) -> Cell:
    """The continuous area is invariant, the count of solid nodes can change."""
    if n < 20 or t.ndim or t.dtype != DTYPE or t.device.type != "cpu" or not bool(t.isfinite()):
        raise ValueError("require at least 20 cells and a finite CPU binary64 scalar")
    if len(phase) != 2 or any(not 0 <= p < 1 for p in phase):
        raise ValueError("translation must lie in a single cell")
    center = t.new_tensor(phase) + (n - 1) / 2
    axes = RADIUS * n * torch.stack((t.exp(), (-t).exp()))
    if not bool(((center - axes > 2) & (center + axes < n - 3)).all()):
        raise ValueError("insufficient clearance from periodic seam")
    solid, mask, q = ellipse_links(n, n, C, center, axes)
    i, y, x = mask.nonzero(as_tuple=True)
    xx, yy = x - C[i, 0], y - C[i, 1]
    require(bool(((xx >= 0) & (xx < n) & (yy >= 0) & (yy < n)).all()), "rear outside cell")
    require(not bool((solid[yy, xx] & (q[mask] < 0.5)).any()), "missing fluid donor")
    links = SectionLinks(solid, i, y * n + x, yy * n + xx, q[mask])
    return Cell(links, mask, q, axes)


def step(f: torch.Tensor, g_prev: torch.Tensor, cell: Cell, target: float, *, conservative=False):
    """Feedback enforces mean physical velocity at a fully open periodic cut.

    The controller uses the previous half-force correction. At convergence
    mean(ux[:, 0]) + g/2 = target. One x and one y period are simulated.
    """
    rho, ux, uy = macroscopic(f)
    g = target - ux[:, 0].mean() + g_prev / 2
    eq = equilibrium(rho, ux, uy)
    post = f + (eq - f) / TAU + (equilibrium(rho, ux + g, uy) - eq)
    j, p, reflected, force = cell.links.bounce(post)
    streamed = torch.stack([torch.roll(post[d], (vy, vx), (0, 1)) for d, (vx, vy) in enumerate(DIRECTIONS)])
    streamed.flatten(1)[j, p] = reflected
    result = streamed * (~cell.links.solid)
    if conservative:
        result[0] = result[0] + cell.links.rest_correction(post, reflected)
    return result, g, force, post, streamed


@torch.no_grad()
def audit(f, before, after, g, force, post, streamed, cell, target):
    """Check the completed step before the outgoing populations in solids vanish."""
    solid = cell.links.solid
    fluid = ~solid
    pair = force.new_tensor(momentum_exchange_pair_2d(streamed, solid))
    raw = torch.stack([torch.roll(post[d], (vy, vx), (0, 1)) for d, (vx, vy) in enumerate(DIRECTIONS)])
    dense = apply_external_bfl(raw, post, cell.mask, cell.q)
    require(float((dense - streamed).abs().max()) < 1e-13, "dense/sparse population mismatch")
    rho, ux, uy = macroscopic(after)
    _, u0, v0 = macroscopic(before)
    change = max(float((ux - u0).abs().max()), float((uy - v0).abs().max())) / target
    _, u1, v1 = macroscopic(f)
    last = max(float((ux - u1).abs().max()), float((uy - v1).abs().max())) / target
    du = (after - f).sum((1, 2)) @ C.to(DTYPE)
    budget = force + du - torch.stack((f.sum() * g, g.new_zeros(())))
    fx = float(force[0])
    require(fx > 0 and float(g) > 0 and bool((after[:, fluid] > 0).all()), "invalid state")
    flow = ux.mean(0) + g * fluid.double().mean(0) / 2
    cuts = flow[~solid.any(0)]
    # In compressible D2Q9 the conservative flux is carried by populations
    # crossing an open face, not by the sum of unweighted node velocities.
    clear = ~solid.any(0)
    interior = flow[clear & clear.roll(-1) & clear.roll(1)]
    face = post[C[:, 0] == 1].sum(0).mean(0) - post[C[:, 0] == -1].sum(0).mean(0).roll(-1)
    net = face[clear & clear.roll(-1)]
    mass = float(rho.sum() / fluid.sum() - 1)
    metrics = {
        "raw_force": fx,
        "acceleration": float(g),
        "relative_mass_drift": mass,
        "relative_profile_change": change,
        "relative_flux_error": abs(float(flow[0]) / target - 1),
        "relative_last_change": last,
        "interior_cut_spread": float((interior.max() - interior.min()) / target),
        "mass_flux_spread": float((net.max() - net.min()) / target),
        "net_flux_error": abs(float(net.mean()) / ((1 + mass) * target) - 1),
        "clear_cut_spread": float((cuts.max() - cuts.min()) / target),
        "relative_pair_error": float((pair - force).abs().max()) / fx,
        "relative_budget_error": float(budget.abs().max()) / fx,
        "relative_unsteady_momentum": float(du.abs().max()) / fx,
        "relative_transverse_force": abs(float(force[1]) / fx),
        "peak_speed": float(torch.hypot(ux + g * fluid / 2, uy).max()),
    }
    require(all(map(math.isfinite, metrics.values())), "nonfinite observable")
    require(abs(mass) < 1e-3, "excess cumulative mass drift")
    require(
        max(change, last) < 2e-6 and metrics["relative_flux_error"] < 1e-6,
        f"not converged at the cut: {metrics}",
    )
    require(
        metrics["relative_pair_error"] < 1e-9 and metrics["relative_budget_error"] < 1e-9,
        "independent force or momentum balance failed",
    )
    require(metrics["relative_unsteady_momentum"] < 2e-4, "residual momentum too large")
    return metrics


def evaluate(
    n: int,
    value: float,
    phase=(0.0, 0.0),
    *,
    reverse=False,
    speed=SPEED,
    duration=1,
    conservative=False,
    diagnostic=False,
):
    """Cold solve, with diffusive scaling of time, speed and force per unit depth."""
    scale = n / 20
    target = speed / scale
    steps = round(2400 * scale**2 * duration)
    window = round(200 * scale**2)
    if not 0 < target < 0.01 or steps <= window:
        raise ValueError("invalid inlet target or insufficient steps")
    with torch.set_grad_enabled(reverse):
        t = torch.tensor(value, dtype=DTYPE, requires_grad=reverse)
        cell = geometry(n, t, phase)
        links = cell.links
        area_error = abs(float(cell.axes.detach().prod()) / (RADIUS * n) ** 2 - 1)
        require(area_error < 1e-14, "nonconstant area")
        fluid = (~links.solid).to(DTYPE)
        zero = torch.zeros_like(fluid)
        f = equilibrium(fluid, zero, zero)
        g = zero.new_zeros(())
        for k in range(steps):
            if k == steps - window:
                before = f.detach()
            old = f
            f, g, force, post, streamed = step(f, g, cell, target, conservative=conservative)
        metrics = audit(old, before, f, g, force, post, streamed, cell, target)
        failed = [
            key for key in ("clear_cut_spread", "mass_flux_spread", "net_flux_error") if metrics[key] >= 1e-4
        ]
        if not diagnostic:
            require(not failed, f"clear sections disagree: {metrics}")
        if conservative:
            require(abs(metrics["relative_mass_drift"]) < 1e-10, "mass repair failed")
        # Normalize by measured mass then restore the continuous void area,
        # so a change in solid node count cannot lower the applied load by itself.
        drag = scale * force[0] * (n**2 * (1 - math.pi * RADIUS**2)) / f.sum()
        row = {
            "n": n,
            "phase": list(phase),
            "t": value,
            "axes_over_period": (cell.axes.detach() / n).tolist(),
            "rest_repair": conservative,
            "failed_flux_checks": failed,
            "area_relative_error": area_error,
            "fluid_nodes": int(fluid.sum()),
            "links": len(links.i),
            "near_links": int((links.q < 0.5).sum()),
            "steps": steps,
            "target": target,
            "drag": float(drag.detach()),
            "scaled_drive": float(g.detach()) * scale**3,
            **metrics,
        }
        if reverse:
            (slope,) = torch.autograd.grad(drag, t)
            row["ad"] = float(slope)
        return row
