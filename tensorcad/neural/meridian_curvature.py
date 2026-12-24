"""Curvature of regular smooth planar parametric curves in SI units."""
import torch


def curvature_kernel(first, second):
    """Signed curvature from (..., 2) first and second parameter derivatives.

    Requires nonzero speed; no clipping of singularities.
    """
    cross = first[..., 0]*second[..., 1] - first[..., 1]*second[..., 0]
    return cross / first.square().sum(dim=-1).pow(1.5)


def meridian_curvature(first, second):
    if first.shape != second.shape or first.ndim < 1 or first.shape[-1] != 2:
        raise ValueError("matching planar derivative arrays required")
    if not first.is_floating_point() or first.dtype != second.dtype or first.device != second.device:
        raise ValueError("matching floating dtype and device required")
    if not bool(torch.isfinite(first).all() & torch.isfinite(second).all()):
        raise ValueError("nonfinite derivatives")
    if not bool((first.square().sum(dim=-1) > 0).all()):
        raise ValueError("singular parameterization")
    result = curvature_kernel(first, second)
    if not bool(torch.isfinite(result).all()):
        raise ValueError("nonfinite curvature")
    return result
