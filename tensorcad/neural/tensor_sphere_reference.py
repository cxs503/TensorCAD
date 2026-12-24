"""Optional torch-native sphere reference for differentiable geometry queries.

Coordinates and radius must use the same physical units. Segment intersections
return the first forward root in [0,1]. Tangencies and degenerate segments
are explicitly invalid for differentiation. No CPU fallback is performed.
"""
from __future__ import annotations

import torch


def sphere_field(points: torch.Tensor, center: torch.Tensor, radius: torch.Tensor) -> torch.Tensor:
    """Exact signed distance, negative inside; undefined gradient at center."""
    return torch.linalg.vector_norm(points - center, dim=-1) - radius


def sphere_segment(
    start: torch.Tensor, end: torch.Tensor, center: torch.Tensor, radius: torch.Tensor
) -> tuple[torch.Tensor, torch.Tensor, torch.Tensor]:
    """Return (q, valid, root_count); invalid q is NaN.

    Two distinct in-segment roots are counted explicitly; the first is returned.
    Gradients apply only on a fixed, transverse root branch away from endpoints.
    """
    d = end - start
    m = start - center
    a = (d * d).sum(dim=-1)
    b = (m * d).sum(dim=-1)
    c = (m * m).sum(dim=-1) - radius.square()
    disc = b.square() - a * c
    transverse = (a > 0) & (disc > 0)
    safe_a = torch.where(transverse, a, torch.ones_like(a))
    s = torch.sqrt(torch.where(transverse, disc, torch.ones_like(disc)))
    # Stable quadratic roots using the product of roots.
    t = -b - torch.where(b >= 0, s, -s)
    safe_t = torch.where(transverse & (t != 0), t, torch.ones_like(t))
    r1 = t / safe_a
    r2 = c / safe_t
    lo, hi = torch.minimum(r1, r2), torch.maximum(r1, r2)
    low_ok = transverse & (lo >= 0) & (lo <= 1)
    high_ok = transverse & (hi >= 0) & (hi <= 1)
    count = low_ok.to(torch.int64) + high_ok.to(torch.int64)
    valid = count > 0
    q = torch.where(low_ok, lo, hi)
    return torch.where(valid, q, torch.full_like(q, float("nan"))), valid, count
