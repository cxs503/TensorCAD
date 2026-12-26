"""NGO-01: train and validate an existing conditional TSDF on NACA 00xx sections.

Unit chord, closed trailing edge. Polygon distance is a training oracle only.
The learned field is evaluated without analytic geometry during root finding.
No flow or drag claim.
"""
from __future__ import annotations

import argparse
import json
import math
import time
from pathlib import Path

import torch
from safetensors.torch import save_file

from tensorcad.neural.field import ConditionalTSDF, FieldConfig


def thickness(x: torch.Tensor, t: torch.Tensor) -> torch.Tensor:
    return 5 * t * (
        0.2969 * x.sqrt() - 0.1260 * x - 0.3516 * x**2 + 0.2843 * x**3 - 0.1036 * x**4
    )


def labels(xy: torch.Tensor, t: torch.Tensor) -> torch.Tensor:
    """Signed distance to the closed cosine-spaced reference polygon."""
    u = (1 - torch.cos(torch.linspace(0, math.pi, 129, dtype=xy.dtype))) / 2
    y = thickness(u[None], t[:, None])
    x = u.expand_as(y)
    p = torch.stack((x, y), -1)
    q = torch.stack((x.flip(1), -y.flip(1)), -1)
    poly = torch.cat((p, q[:, 1:]), dim=1)
    a, d = poly[:, :-1], poly[:, 1:] - poly[:, :-1]
    v = xy[:, None] - a
    alpha = ((v * d).sum(-1) / d.square().sum(-1).clamp_min(1e-20)).clamp(0, 1)
    distance = (v - alpha[..., None] * d).square().sum(-1).amin(1).sqrt()
    # Point-in-polygon ray crossings, independent from smooth analytic profile.
    yy = xy[:, 1:2]
    crossing = (a[..., 1] > yy) != ((a + d)[..., 1] > yy)
    denom = torch.where(d[..., 1] == 0, torch.ones_like(d[..., 1]), d[..., 1])
    hit = a[..., 0] + (yy - a[..., 1]) * d[..., 0] / denom
    inside = ((crossing & (xy[:, 0:1] < hit)).sum(1) % 2).bool()
    return torch.where(inside, -distance, distance).clamp(-0.15, 0.15)


def field(model: ConditionalTSDF, xy: torch.Tensor, t: torch.Tensor) -> torch.Tensor:
    points = torch.cat((xy[:, :1] - 0.5, xy[:, 1:], torch.zeros_like(xy[:, :1])), 1)
    return model(points, (t.reshape(-1, 1) - 0.12) / 0.04)


def samples(n: int, states: torch.Tensor, generator: torch.Generator):
    t = states[torch.randint(len(states), (n,), generator=generator)]
    x = torch.rand(n, generator=generator) * 1.2 - 0.1
    y = torch.rand(n, generator=generator) * 0.4 - 0.2
    return torch.stack((x, y), dim=1), t


def roots(model, x, t, side):
    """Bracket the learned zero crossing along a vertical ray."""
    lo, hi = torch.zeros_like(x), torch.full_like(x, 0.15)
    with torch.no_grad():
        if not (field(model, torch.stack((x, side * lo), 1), t) < 0).all():
            raise ValueError("centerline must lie inside the learned section")
        if not (field(model, torch.stack((x, side * hi), 1), t) > 0).all():
            raise ValueError("outer bracket must lie outside the learned section")
        for _ in range(32):
            mid = (lo + hi) / 2
            outside = field(model, torch.stack((x, side * mid), 1), t) > 0
            lo, hi = torch.where(outside, lo, mid), torch.where(outside, mid, hi)
    return side * (lo + hi) / 2


def link_roots(model, start, delta, t):
    """Fixed-topology, fluid-to-solid segment intersections and dq/dt.

    The implicit correction preserves the numerical bisection root and supplies
    its first derivative. Tangent or ambiguous crossings must not be used.
    """
    with torch.no_grad():
        lo, hi = torch.zeros_like(t), torch.ones_like(t)
        if not (field(model, start, t) > 0).all() or not (field(model, start + delta, t) < 0).all():
            raise ValueError("invalid fluid-to-solid bracket")
        for _ in range(40):
            mid = (lo + hi) / 2
            fluid = field(model, start + mid[:, None] * delta, t) > 0
            lo, hi = torch.where(fluid, mid, lo), torch.where(fluid, hi, mid)
        q0 = (lo + hi) / 2
    q = q0.requires_grad_()
    value = field(model, start + q[:, None] * delta, t)
    slope = torch.autograd.grad(value.sum(), q, retain_graph=True)[0]
    if not torch.isfinite(slope).all() or (slope >= -1e-5).any():
        raise ValueError("unresolved or grazing cut link")
    return q0.detach() - value / slope.detach()


def cut_link_check(model):
    """D2Q9 geometry-side check; no populations or CFD are simulated."""
    x = torch.arange(-8, 73) / 64 + 0.003
    y = torch.arange(-13, 14) / 64 + 0.004
    points = torch.cartesian_prod(x, y)
    directions = torch.tensor([(a, b) for a in (-1., 0., 1.) for b in (-1., 0., 1.)
                               if a or b]) / 64
    start = points.repeat_interleave(8, dim=0)
    delta = directions.repeat(len(points), 1)
    t = torch.full((len(start),), 0.11)
    eps = 1e-5
    with torch.no_grad():
        mask = (field(model, start, t) > 0) & (field(model, start + delta, t) < 0)
        plus = (field(model, start, t + eps) > 0) & (field(model, start + delta, t + eps) < 0)
        minus = (field(model, start, t - eps) > 0) & (field(model, start + delta, t - eps) < 0)
    changed = int((mask != plus).sum() + (mask != minus).sum())
    start, delta, t = start[mask], delta[mask], t[mask].requires_grad_()
    if not len(t) or changed:
        raise ValueError("empty or changing cut-link topology")
    q = link_roots(model, start, delta, t)
    derivative = torch.autograd.grad(q.sum(), t)[0]
    qp = link_roots(model, start, delta, (t + eps).detach())
    qm = link_roots(model, start, delta, (t - eps).detach())
    error = float((derivative - (qp - qm) / (2 * eps)).detach().abs().max())
    residual = float(field(model, start + q[:, None] * delta, t).detach().abs().max())
    return {
        "cut_links": len(t), "topology_changes": changed, "q_min": float(q.detach().min()),
        "q_max": float(q.detach().max()), "q_residual_max": residual,
        "q_gradient_max_abs_error": error,
        "q_passed": bool(error <= 0.005 and residual <= 1e-9 and (q > 0).all() and (q < 1).all()),
    }


def run(output: Path, steps: int = 2000, seed: int = 42):
    torch.set_num_threads(1)
    torch.manual_seed(seed)
    torch.set_default_dtype(torch.float64)
    gen = torch.Generator().manual_seed(seed + 1)
    train = torch.tensor([0.08, 0.10, 0.12, 0.14, 0.16])
    held = torch.tensor([0.09, 0.11, 0.13, 0.15])
    cfg = FieldConfig(width=64, layers=3, bands=4, state_dim=1)
    model = ConditionalTSDF(cfg)
    opt = torch.optim.Adam(model.parameters(), lr=0.002)
    started = time.perf_counter()
    data, states = samples(32768, train, gen)
    targets = torch.cat([labels(a, b) for a, b in zip(data.split(256), states.split(256), strict=True)])
    for _ in range(steps):
        idx = torch.randint(len(data), (512,), generator=gen)
        xy, t, truth = data[idx], states[idx], targets[idx]
        pred = field(model, xy, t)
        loss = ((pred - truth).square() * (1 + 4 * (truth.abs() < 0.03))).mean()
        opt.zero_grad(set_to_none=True)
        loss.backward()
        opt.step()
    model.eval()
    for p in model.parameters():
        p.requires_grad_(False)
    xy, t = samples(8192, held, torch.Generator().manual_seed(seed + 2))
    with torch.no_grad():
        ref = torch.cat([labels(a, b) for a, b in zip(xy.split(256), t.split(256), strict=True)])
        pred = field(model, xy, t)
        mae = (pred - ref).abs().mean().item()
        sign = ((pred < 0) == (ref < 0)).double().mean().item()
    x = torch.linspace(0.1, 0.9, 81).repeat(len(held))
    t = held.repeat_interleave(81)
    errors, grad_errors, min_slope = [], [], []
    for side in (1, -1):
        y = roots(model, x, t, side)
        errors.append((y - side * thickness(x, t)).abs())
        y = y.requires_grad_()
        s = t.clone().requires_grad_()
        f = field(model, torch.stack((x, y), 1), s)
        dy, ds = torch.autograd.grad(f.sum(), (y, s))
        implicit = -ds / dy
        eps = 1e-5
        fd = (roots(model, x, t + eps, side) - roots(model, x, t - eps, side)) / (2 * eps)
        grad_errors.append((implicit - fd).abs())
        min_slope.append(float(dy.abs().min()))
    result = {
        "seed": seed, "steps": steps, "torch": torch.__version__, "dtype": "float64",
        "architecture": cfg.to_dict(), "train_thickness": train.tolist(), "heldout_thickness": held.tolist(),
        "tsdf_mae_chord": mae, "sign_accuracy": sign,
        "surface_max_error_chord": float(torch.cat(errors).max()),
        "implicit_gradient_max_abs_error": float(torch.cat(grad_errors).max()),
        "min_abs_crossing_slope": min(min_slope), "seconds": time.perf_counter() - started,
    }
    result["passed"] = bool(
        mae <= 0.005 and sign >= 0.97 and result["surface_max_error_chord"] <= 0.006
        and result["implicit_gradient_max_abs_error"] <= 0.002 and result["min_abs_crossing_slope"] >= 0.2
    )
    result.update(cut_link_check(model))
    result["passed"] = result["passed"] and result["q_passed"]
    output.mkdir(parents=True, exist_ok=True)
    save_file(model.state_dict(), str(output / "weights.safetensors"))
    (output / "result.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    print(json.dumps(result, indent=2))
    return result["passed"]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--steps", type=int, default=2000)
    args = parser.parse_args()
    raise SystemExit(0 if run(args.output, args.steps) else 1)
