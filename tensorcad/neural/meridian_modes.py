"""Smooth fixed-topology radial deformation for axisymmetric meridians."""
import torch
from .volume_constraint import project_volume_fixed_length


def deform_meridian(x, radius, coefficients, target_volume):
    """Sine modes preserve endpoint radii before radial volume projection."""
    if coefficients.ndim != 1 or coefficients.numel() == 0:
        raise ValueError("nonempty coefficient vector required")
    if coefficients.dtype != x.dtype or coefficients.device != x.device:
        raise ValueError("matching dtype and device required")
    t = (x-x[0])/(x[-1]-x[0])
    k = torch.arange(1, coefficients.numel()+1, dtype=x.dtype, device=x.device)
    basis = torch.sin(torch.pi*t[:, None]*k)
    deformed = radius * torch.exp(basis @ coefficients)
    return project_volume_fixed_length(x, deformed, target_volume)
