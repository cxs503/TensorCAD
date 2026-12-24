"""Axisymmetric implicit geometry; not a signed distance."""
import torch


def radial_implicit(points, radius_at_x):
    """Return rho^2-r(x)^2 in square metres, negative inside.

    points (...,3) must be within the axial profile domain.
    radius_at_x is a differentiable tensor callable.
    """
    x = points[..., 0]
    return points[..., 1:].square().sum(-1)-radius_at_x(x).square()


def fixed_bracket_intersection(start, end, radius_at_x, *, iterations=48):
    """Bisection root with implicit gradient, for a fixed regular crossing.

    Caller must provide a unique crossing and preserve topology.
    """
    if start.shape != end.shape or start.shape[-1] != 3:
        raise ValueError("matching 3D endpoints required")
    delta = end-start
    def field(q):
        return radial_implicit(start+q[...,None]*delta, radius_at_x)
    with torch.no_grad():
        lo = torch.zeros_like(start[...,0])
        hi = torch.ones_like(lo)
        fl, fh = field(lo), field(hi)
        if not bool((torch.isfinite(fl)&torch.isfinite(fh)&((fl<0)!=(fh<0))&(fl!=0)&(fh!=0)).all()):
            raise ValueError("strict sign-changing bracket required")
        for _ in range(iterations):
            mid = (lo+hi)/2
            same = (field(mid)<0)==(fl<0)
            lo, hi = torch.where(same,mid,lo), torch.where(same,hi,mid)
        root = (lo+hi)/2
    with torch.enable_grad():
        q = root.detach().requires_grad_(True)
        value = field(q)
        slope, = torch.autograd.grad(value.sum(),q,retain_graph=True)
        if not bool((torch.isfinite(slope)&(slope.abs()>1e-12)).all()):
            raise ValueError("nonregular crossing")
        if not bool((torch.isfinite(value)&(value.abs()<=1e-10)).all()):
            raise ValueError("root residual too large")
        return root-(value-value.detach())/slope.detach()
