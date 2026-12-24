"""Circle boundary export for external lattice solvers, in lattice units."""
from __future__ import annotations

import torch

from .tensor_sphere_reference import sphere_segment


def circle_links(
    nx: int, ny: int, directions: torch.Tensor, center: torch.Tensor, radius: torch.Tensor
) -> tuple[torch.Tensor, torch.Tensor]:
    """Return (mask, q) shaped (directions, ny, nx).

    Directions are supplied by the solver in (x,y) order. Nonboundary q is
    NaN. Surface endpoints are included on the solid side; gradients are
    meaningful only away from membership changes. No periodic wrapping.
    """
    if nx <= 0 or ny <= 0 or center.shape != (2,) or radius.ndim != 0:
        raise ValueError("invalid grid or circle parameters")
    if directions.ndim != 2 or directions.shape[1] != 2:
        raise ValueError("directions must have shape (D,2)")
    if not center.is_floating_point() or radius.dtype != center.dtype:
        raise ValueError("floating center and radius of matching dtype required")
    if radius.device != center.device or directions.device != center.device:
        raise ValueError("device mismatch")
    if not bool(torch.isfinite(center).all() & torch.isfinite(radius) & (radius > 0)):
        raise ValueError("invalid circle")
    if not bool(torch.isfinite(directions).all() & (directions == directions.round()).all()):
        raise ValueError("integer lattice directions required")
    y, x = torch.meshgrid(
        torch.arange(ny, device=center.device, dtype=center.dtype),
        torch.arange(nx, device=center.device, dtype=center.dtype), indexing="ij",
    )
    start = torch.stack((x, y), dim=-1).unsqueeze(0).expand(len(directions), -1, -1, -1)
    end = start + directions.to(center.dtype)[:, None, None, :]
    in_domain = (
        (end[..., 0] >= 0) & (end[..., 0] < nx)
        & (end[..., 1] >= 0) & (end[..., 1] < ny)
    )
    mask = (
        ((start - center).square().sum(-1) > radius.square())
        & ((end - center).square().sum(-1) <= radius.square()) & in_domain
    )
    # Solve only active links, avoiding undefined gradients on inactive roots.
    a, b = start[mask], end[mask]
    a3 = torch.cat((a, torch.zeros_like(a[:, :1])), dim=-1)
    b3 = torch.cat((b, torch.zeros_like(b[:, :1])), dim=-1)
    c3 = torch.cat((center, center.new_zeros(1)))
    q, valid, count = sphere_segment(a3, b3, c3, radius)
    if not bool((valid & (count == 1) & (q > 0) & (q <= 1)).all()):
        raise ValueError("invalid active boundary intersection")
    field = torch.full(mask.shape, float("nan"), dtype=center.dtype, device=center.device)
    return mask, field.masked_scatter(mask, q)
