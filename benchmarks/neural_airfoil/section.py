"""Symmetric, area-projected sections derived from trained NGO-01 weights."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
from pathlib import Path

import torch
from safetensors.torch import load_file

from tensorcad.neural.field import ConditionalTSDF, FieldConfig

if __package__:
    from .run import field, roots, thickness
else:
    from run import field, roots, thickness


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load_weights(path):
    model = ConditionalTSDF(FieldConfig(width=64, layers=3, bands=4, state_dim=1)).double()
    model.load_state_dict(load_file(str(path)))
    return model.eval().requires_grad_(False)


def crossing(model, x, t, side):
    """First implicit derivative, valid at a simple vertical crossing."""
    s = t.expand_as(x)
    # Detect extra sign changes at sampled vertical offsets before bisection.
    with torch.no_grad():
        levels = torch.linspace(0, 0.15, 33, dtype=x.dtype, device=x.device)
        for part in x.split(128):
            points = torch.cartesian_prod(part, side * levels)
            values = field(model, points, t.expand(len(points))).reshape(len(part), -1)
            inside = values < 0
            flips = (inside[:, 1:] != inside[:, :-1]).sum(1)
            if not torch.isfinite(values).all() or (flips != 1).any():
                raise ValueError("missing or multiple sampled intersections")
    y = roots(model, x, s, side).requires_grad_()
    value = field(model, torch.stack((x, y), 1), s)
    slope = torch.autograd.grad(value.sum(), y, retain_graph=True)[0]
    if not torch.isfinite(slope).all() or (side * slope < 0.2).any():
        raise ValueError("unresolved vertical crossing")
    return y.detach() - value / slope.detach()


def raw_section(model, x, t):
    """Use learned half-width on the interior and blend its residual near the tips."""
    if not 0.08 <= float(t.detach()) <= 0.16:
        raise ValueError("t outside the training envelope")
    ref = thickness(x, t)
    use = (x > 0.10) & (x < 0.90)
    u = x[use]
    half = (crossing(model, u, t, 1) - crossing(model, u, t, -1)) / 2
    r = ((torch.minimum(u, 1 - u) - 0.1) / 0.10).clamp(0, 1)
    blend = r**3 * (10 - 15 * r + 6 * r**2)
    y = ref.clone()
    y[use] = ref[use] + blend * (half - ref[use])
    y[0] = y[-1] = 0
    if not torch.isfinite(y).all() or (y[1:-1] <= 0).any():
        raise ValueError("invalid or nonpositive half-width")
    return y


def section(model, x, t, z, area):
    if not -0.65 <= float(z.detach()) <= 0.65:
        raise ValueError("z outside design interval")
    raw = raw_section(model, x, t) * torch.exp(z * (2 * x - 1))
    return raw * (area / (2 * torch.trapezoid(raw, x)))


def table(model, t_value=0.12, z_value=0.0, n=1025):
    """Return columns x, upper half-width, dy/dz and dy/dt after area projection."""
    if isinstance(n, bool) or not isinstance(n, int) or n < 17:
        raise ValueError("at least 17 cosine samples required")
    x = (1 - torch.linspace(0, math.pi, n, dtype=torch.float64).cos()) / 2
    area = 2 * torch.trapezoid(raw_section(model, x, x.new_tensor(0.12)).detach(), x)
    t, z = x.new_tensor(t_value), x.new_tensor(z_value)

    def evaluate(t, z):
        return section(model, x, t, z, area)

    y, dt = torch.autograd.functional.jvp(evaluate, (t, z), (t.new_tensor(1.0), t.new_tensor(0.0)))
    _, dz = torch.autograd.functional.jvp(evaluate, (t, z), (t.new_tensor(0.0), t.new_tensor(1.0)))
    data = torch.stack((x, y, dz, dt), 1)
    if not torch.isfinite(data).all() or (y[1:-1] <= 0).any():
        raise ValueError("invalid section or tangent")
    if (data[[0, -1], 1:] != 0).any() or (x.diff() <= 0).any():
        raise ValueError("open tips or unordered abscissae")
    integrals = 2 * torch.trapezoid(data[:, 1:], x, dim=0)
    if abs(float(integrals[0] - area)) > 1e-13 or float(integrals[1:].abs().max()) > 1e-12:
        raise ValueError("area projection or tangent drift")
    return data


def write_csv(path, data):
    with path.open("w", newline="") as out:
        writer = csv.writer(out, lineterminator="\n")
        writer.writerow(("x", "y", "dydz", "dydt"))
        writer.writerows(data.tolist())


def export(weights, output, t_value=0.12, z_value=0.0):
    """Export the geometry and provenance for two independent solvers."""
    model = load_weights(weights)
    data = table(model, t_value, z_value)
    output.parent.mkdir(parents=True, exist_ok=True)
    write_csv(output, data)
    info = {
        "schema": "tensorcad.symmetric_section.v1",
        "weights_sha256": digest(weights),
        "csv_sha256": digest(output),
        "t": t_value,
        "z": z_value,
        "n": len(data),
        "torch": str(torch.__version__),
        "dtype": "float64",
        "area": float(2 * torch.trapezoid(data[:, 1], data[:, 0])),
        "max_full_thickness": float(2 * data[:, 1].max()),
    }
    output.with_suffix(output.suffix + ".json").write_text(json.dumps(info, indent=2, allow_nan=False) + "\n")
    return info


if __name__ == "__main__":
    torch.set_num_threads(1)
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--weights", type=Path, required=True)
    p.add_argument("--output", type=Path, required=True)
    p.add_argument("--t", type=float, default=0.12)
    p.add_argument("--z", type=float, default=0.0)
    args = p.parse_args()
    print(json.dumps(export(args.weights, args.output, args.t, args.z)))
