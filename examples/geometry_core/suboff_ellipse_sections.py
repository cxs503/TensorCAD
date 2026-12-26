"""Check real AFF-1 stations in metres against the axisymmetric 3-D field.

A positive edit stretches the transverse y axis and compresses z. This is
a geometry transfer test. The separate flow case has its long axis along x.
"""

from __future__ import annotations

import json

import torch

from tensorcad.neural.axisymmetric_field import fixed_bracket_intersection, radial_implicit
from tensorcad.neural.ellipse_lattice import UnresolvedEllipse, ellipse_links
from tensorcad.suboff import SuboffHullField
from tensorlbm.d2q9 import C

STATIONS = (0.08, 0.5, 0.9, 0.985)


def station(hull: SuboffHullField, n: int, xi: float, value: float) -> dict:
    x = xi * hull.length
    radius = hull.radius_at(x)
    dx = hull.max_radius / (0.21 * n)
    t = torch.tensor(value, dtype=torch.float64, requires_grad=True)
    center = t.new_full((2,), (n - 1) / 2)
    stretch = torch.stack((t.exp(), (-t).exp()))
    axes = (radius / dx) * stretch
    solid, mask, q = ellipse_links(n, n, C, center, axes)
    i, row, col = mask.nonzero(as_tuple=True)
    start = (torch.stack((col, row), dim=-1) - center) * dx
    end = start + dx * C[i].to(t.dtype)

    # Return each 2-D endpoint to the unedited physical section and embed
    # it at the correct axial location. Solve the 3-D bracket independently.
    def embed(yz):
        return torch.cat((t.new_full((len(yz), 1), x), yz / stretch), dim=1)

    def profile(axial):
        return torch.full_like(axial, radius)

    a, b = embed(start), embed(end)
    reference = fixed_bracket_intersection(a, b, profile)
    link = q[mask]
    torch.testing.assert_close(link, reference, atol=2e-12, rtol=0)
    residual = radial_implicit(a + link[:, None] * (b - a), profile) / radius**2
    torch.testing.assert_close(residual, torch.zeros_like(residual), atol=1e-12, rtol=0)
    weights = torch.linspace(-0.7, 1.3, len(link), dtype=t.dtype)
    (slope,) = torch.autograd.grad(link @ weights, t, retain_graph=True)
    (expected,) = torch.autograd.grad(reference @ weights, t)
    torch.testing.assert_close(slope, expected, rtol=1e-10, atol=1e-9)
    area_ratio = (axes.detach() * dx).prod().item() / radius**2
    if abs(area_ratio - 1) >= 1e-14:
        raise RuntimeError("section area changed")
    return {
        "n": n,
        "xi": xi,
        "x_m": x,
        "radius_m": radius,
        "spacing_m": dx,
        "t": value,
        "axes_m": (axes.detach() * dx).tolist(),
        "area_ratio": area_ratio,
        "solid_nodes": int(solid.sum()),
        "links": len(link),
        "max_q_error": float((link - reference).detach().abs().max()),
        "max_relative_field_residual": float(residual.detach().abs().max()),
        "weighted_slope": float(slope),
        "slope_difference": float((slope - expected).abs()),
    }


def run() -> dict:
    hull = SuboffHullField()
    rows, exclusions = [], []
    for n in (80, 120, 240):
        for xi in STATIONS:
            for t in (0.0, 0.32):
                try:
                    rows.append(station(hull, n, xi, t))
                except UnresolvedEllipse as exc:
                    if (n, xi, t) != (80, 0.985, 0.32):
                        raise
                    exclusions.append({"n": n, "xi": xi, "t": t, "reason": str(exc)})
    if len(exclusions) != 1:
        raise RuntimeError("expected the unresolved edited stern cap at 80 cells")
    return {
        "schema": "suboff-ellipse-sections-v1",
        "torch": torch.__version__,
        "stations": rows,
        "excluded": exclusions,
    }


if __name__ == "__main__":
    torch.set_num_threads(1)
    print(json.dumps(run(), allow_nan=False, indent=2))
