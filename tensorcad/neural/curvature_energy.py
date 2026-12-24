"""Quadrature of curvature energies on axisymmetric surfaces."""
import torch
from .revolution_curvature import principal_curvature_kernel


def revolution_energy_kernel(radius, first, second, weights):
    """Return integral H^2 dA and integral K dA.

    Interior quadrature nodes only, positive radius and regular tangent.
    Weights integrate the meridian parameter, not arc length.
    """
    k = principal_curvature_kernel(radius, first, second)
    area_weight = 2*torch.pi*radius*first.square().sum(-1).sqrt()*weights
    return (k.mean(-1).square()*area_weight).sum(-1), (k.prod(-1)*area_weight).sum(-1)


def revolution_energy(radius, first, second, weights):
    if radius.shape != weights.shape or first.shape != second.shape or first.shape != radius.shape+(2,) or radius.ndim < 1:
        raise ValueError("incompatible quadrature arrays")
    if not radius.is_floating_point() or any(t.dtype != radius.dtype or t.device != radius.device for t in (first, second, weights)):
        raise ValueError("matching floating dtype and device required")
    if not all(bool(torch.isfinite(t).all()) for t in (radius, first, second, weights)):
        raise ValueError("nonfinite quadrature data")
    if not bool(((radius > 0) & (weights > 0) & (first.square().sum(-1) > 0)).all()):
        raise ValueError("regular interior nodes and positive weights required")
    result = revolution_energy_kernel(radius, first, second, weights)
    if not all(bool(torch.isfinite(t).all()) for t in result):
        raise ValueError("nonfinite curvature energy")
    return result
