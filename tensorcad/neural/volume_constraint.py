"""Differentiable isotropic volume projection for axisymmetric shapes."""
import math
import torch
from .meridian_properties import meridian_measures


def project_volume(x: torch.Tensor, r: torch.Tensor, target: float):
    """Scale both coordinates uniformly; preserve shape ratios, not fixed length."""
    if not math.isfinite(target) or target <= 0:
        raise ValueError("positive finite target volume required")
    volume, _ = meridian_measures(x, r)
    if not bool(torch.isfinite(volume) & (volume > 0)):
        raise ValueError("positive finite source volume required")
    scale = (target / volume).pow(1/3)
    return x * scale, r * scale


def project_volume_fixed_length(x: torch.Tensor, r: torch.Tensor, target: float):
    """Preserve axial coordinates exactly and enforce volume by radial scaling."""
    if not math.isfinite(target) or target <= 0:
        raise ValueError("positive finite target volume required")
    volume, _ = meridian_measures(x, r)
    if not bool(torch.isfinite(volume) & (volume > 0)):
        raise ValueError("positive finite source volume required")
    return x, r * (target / volume).sqrt()
