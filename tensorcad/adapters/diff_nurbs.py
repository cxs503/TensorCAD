"""Adapter for the upstream Diff-NURBS functional surface API.

Install the audited upstream revision separately. No fallback or conversion
to Python scalars is performed; gradients remain in the upstream graph.
"""
from __future__ import annotations

import torch


def evaluate_surface(
    uv: torch.Tensor,
    degrees: tuple[int, int],
    control_points: torch.Tensor,
    weights: torch.Tensor,
    knots_u: torch.Tensor,
    knots_v: torch.Tensor,
) -> tuple[torch.Tensor, torch.Tensor]:
    """Return surface points and normals for paired parameter samples."""
    from diff_nurbs import calc_normals_and_surface_slow

    if uv.ndim != 2 or uv.shape[1] != 2:
        raise ValueError("uv must have shape (N, 2)")
    if control_points.ndim != 3 or control_points.shape[-1] != 3:
        raise ValueError("control_points must have shape (M, K, 3)")
    for tensor in (control_points, weights, knots_u, knots_v):
        if tensor.device != uv.device or tensor.dtype != uv.dtype:
            raise ValueError("all tensors must share device and dtype")
    points, normals = calc_normals_and_surface_slow(
        uv[:, 0], uv[:, 1], degrees[0], degrees[1],
        control_points, weights, knots_u, knots_v,
    )
    return points, normals
