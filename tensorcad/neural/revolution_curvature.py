"""Principal curvatures of a surface of revolution away from its axis."""
import torch
from .meridian_curvature import curvature_kernel


def principal_curvature_kernel(radius, first, second):
    """Return signed meridional and azimuthal curvatures with consistent normal.

    first and second contain (x, r) derivatives; radius and speed must be positive.
    Axis poles require separate analytic limits.
    """
    speed = first.square().sum(dim=-1).sqrt()
    return torch.stack((curvature_kernel(first, second),
                        -first[..., 0]/(radius*speed)), dim=-1)


def principal_curvatures(radius, first, second):
    if first.shape != second.shape or first.ndim < 1 or first.shape[-1] != 2 or radius.shape != first.shape[:-1]:
        raise ValueError("incompatible meridian derivatives and radii")
    if not first.is_floating_point() or any(t.dtype != first.dtype or t.device != first.device for t in (radius, second)):
        raise ValueError("matching floating dtype and device required")
    if not all(bool(torch.isfinite(t).all()) for t in (radius, first, second)):
        raise ValueError("nonfinite geometry")
    if not bool((radius > 0).all() & (first.square().sum(-1) > 0).all()):
        raise ValueError("axis poles or singular parameterization require separate treatment")
    result = principal_curvature_kernel(radius, first, second)
    if not bool(torch.isfinite(result).all()):
        raise ValueError("nonfinite principal curvature")
    return result
