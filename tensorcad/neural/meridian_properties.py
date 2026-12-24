"""Torch measures for a fixed-topology piecewise-linear axisymmetric meridian."""
import torch


def meridian_measures(x: torch.Tensor, r: torch.Tensor) -> tuple[torch.Tensor, torch.Tensor]:
    """Return volume and total surface area including planar end caps."""
    if x.ndim != 1 or x.shape != r.shape or x.numel() < 2:
        raise ValueError("matching one-dimensional meridian arrays required")
    if not x.is_floating_point() or x.dtype != r.dtype or x.device != r.device:
        raise ValueError("matching floating dtype and device required")
    dx, dr = x.diff(), r.diff()
    if not bool(torch.isfinite(x).all() & torch.isfinite(r).all()):
        raise ValueError("finite coordinates required")
    if not bool((dx > 0).all() & (r >= 0).all()):
        raise ValueError("increasing x and nonnegative radii required")
    return meridian_measures_kernel(x, r)


def meridian_measures_kernel(x: torch.Tensor, r: torch.Tensor) -> tuple[torch.Tensor, torch.Tensor]:
    """Pure tensor kernel for prevalidated inputs and torch.func transforms."""
    dx, dr = x.diff(), r.diff()
    a, b = r[:-1], r[1:]
    volume = torch.pi / 3 * (dx * (a.square() + a*b + b.square())).sum()
    area = torch.pi * ((a+b)*torch.hypot(dx, dr)).sum()
    area = area + torch.pi * (r[0].square() + r[-1].square())
    return volume, area
