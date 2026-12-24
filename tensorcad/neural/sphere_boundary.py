"""Experimental sphere boundary link geometry; no flow solver dependency."""
from __future__ import annotations

import torch

from .tensor_sphere_reference import sphere_field, sphere_segment


def fluid_to_solid_links(
    start: torch.Tensor, end: torch.Tensor, center: torch.Tensor, radius: torch.Tensor
) -> tuple[torch.Tensor, torch.Tensor, torch.Tensor]:
    """Return (q, outward normal, valid) for strict fluid-to-solid links.

    Invalid links return NaN geometry. Only fixed link membership is
    differentiable; node classification and topology changes are discrete.
    Inputs must share floating dtype/device and have positive scalar radius.
    """
    if start.shape != end.shape or start.ndim != 2 or start.shape[-1] != 3:
        raise ValueError("start and end must have matching (N, 3) shapes")
    if center.shape != (3,) or radius.ndim != 0:
        raise ValueError("expected center (3,) and scalar radius")
    if not start.is_floating_point():
        raise ValueError("floating point coordinates required")
    for value in (start, end, center, radius):
        if value.device != start.device or value.dtype != start.dtype:
            raise ValueError("device and dtype must match")
        if not bool(torch.isfinite(value).all()):
            raise ValueError("nonfinite geometry")
    if not bool(radius > 0):
        raise ValueError("positive radius required")
    q, hit, count = sphere_segment(start, end, center, radius)
    valid = (
        hit & (count == 1) & (q > 0) & (q < 1)
        & (sphere_field(start, center, radius) > 0)
        & (sphere_field(end, center, radius) < 0)
    )
    safe_q = torch.where(valid, q, torch.zeros_like(q))
    point = start + safe_q[:, None] * (end - start)
    normal = (point - center) / radius
    return (
        torch.where(valid, q, torch.full_like(q, float("nan"))),
        torch.where(valid[:, None], normal, torch.full_like(normal, float("nan"))),
        valid,
    )
