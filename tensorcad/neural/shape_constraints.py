"""Discrete geometric inequality residuals (feasible when <= 0)."""
import math
import torch
from .meridian_properties import meridian_measures


def meridian_constraints(x, r, *, max_radius: float, max_turn: float):
    """Return dimensionless per-node radius and per-junction angle residuals.

    Turning angle is a discrete smoothness constraint, not continuous curvature.
    """
    if not math.isfinite(max_radius) or max_radius <= 0:
        raise ValueError("positive finite maximum radius required")
    if not math.isfinite(max_turn) or not 0 < max_turn < math.pi:
        raise ValueError("maximum turning angle must lie in (0, pi)")
    meridian_measures(x, r)
    angles = torch.atan2(r.diff(), x.diff())
    turn = angles.diff()
    return torch.cat((r/max_radius-1, turn/max_turn-1, -turn/max_turn-1))
