"""Fixed-topology 2-D implicit geometry to lattice links (optional torch)."""
from __future__ import annotations

import math
from collections.abc import Callable

import torch

Field = Callable[[torch.Tensor], torch.Tensor]


def _evaluate(field: Field, points: torch.Tensor) -> torch.Tensor:
    value = field(points)
    if value.shape != points.shape[:-1] or value.dtype != points.dtype or value.device != points.device:
        raise ValueError("field must return one value per point on the same dtype/device")
    if not bool(torch.isfinite(value).all()):
        raise ValueError("nonfinite implicit field")
    return value


def bracketed_links(start: torch.Tensor, end: torch.Tensor, field: Field) -> torch.Tensor:
    """First-order differentiable link fractions for strict regular crossings.

    The field must be pointwise and smooth near a unique root per segment.
    Negative denotes solid. Root topology is a caller precondition, not a
    guarantee of bisection. This is not an SDF requirement. Endpoints must
    be strictly on opposite sides. FP32 and FP64 supported; double backward
    is not supported. Relative conditioning is checked against endpoint scale.
    """
    if start.shape != end.shape or start.ndim != 2 or start.shape[1] != 2:
        raise ValueError("expected matching (N,2) endpoints")
    if start.dtype not in (torch.float32, torch.float64) or end.dtype != start.dtype:
        raise ValueError("matching float32 or float64 endpoints required")
    if start.device != end.device or not bool(torch.isfinite(start).all() & torch.isfinite(end).all()):
        raise ValueError("invalid endpoints")
    if not len(start):
        return start[:, 0].clone()
    eps = torch.finfo(start.dtype).eps
    delta = end - start
    outer_grad = torch.is_grad_enabled()

    def along(q: torch.Tensor) -> torch.Tensor:
        return _evaluate(field, start + q[:, None] * delta)

    with torch.no_grad():
        lo = torch.zeros_like(start[:, 0])
        hi = torch.ones_like(lo)
        fl, fh = along(lo), along(hi)
        if not bool(((fl != 0) & (fh != 0) & ((fl < 0) != (fh < 0))).all()):
            raise ValueError("strict sign-changing bracket required")
        scale = torch.maximum(fl.abs(), fh.abs())
        for _ in range(55 if start.dtype == torch.float64 else 26):
            mid = (lo + hi) * 0.5
            fm = along(mid)
            same = (fm < 0) == (fl < 0)
            hit = fm == 0
            lo = torch.where(same | hit, mid, lo)
            hi = torch.where(~same | hit, mid, hi)
        root = (lo + hi) * 0.5
    with torch.enable_grad():
        q = root.detach().requires_grad_(True)
        value = along(q)
        if not value.requires_grad:
            raise ValueError("implicit field must be differentiable along the link")
        slope, = torch.autograd.grad(value.sum(), q, retain_graph=outer_grad, allow_unused=True)
        if slope is None or not bool((torch.isfinite(slope) & (slope.abs() > 64 * eps * scale)).all()):
            raise ValueError("nonregular or ill-conditioned crossing")
        if not bool(((root > 0) & (root < 1) & (value.abs() <= 64 * eps * slope.abs())).all()):
            raise ValueError("root outside strict bracket or residual too large")
        if not outer_grad:
            return root
        # Attach the implicit derivative without differentiating bisection.
        return root - (value - value.detach()) / slope.detach()


def implicit_links_2d(
    nx: int,
    ny: int,
    directions: torch.Tensor,
    origin: torch.Tensor,
    field: Field,
    *,
    spacing: float = 1.0,
) -> tuple[torch.Tensor, torch.Tensor, torch.Tensor]:
    """Return (solid[ny,nx], mask[D,ny,nx], q[D,ny,nx]).

    Coordinates = origin + spacing * (x,y). The supplied directions are
    nearest-neighbour integer lattice offsets in (x,y) order. No wrap, no
    crossings on lattice nodes; inactive q is NaN. Only endpoint sign changes
    are classified; unresolved thin features and multiple roots are outside
    this contract. Membership changes are nondifferentiable. A solver must
    independently check valid upstream fluid nodes for its boundary stencil.
    """
    solid, mask, start, end = lattice_brackets_2d(nx, ny, directions, origin, field, spacing=spacing)
    q = bracketed_links(start, end, field)
    return solid, mask, origin.new_full(mask.shape, float("nan")).masked_scatter(mask, q)


def lattice_brackets_2d(
    nx: int,
    ny: int,
    directions: torch.Tensor,
    origin: torch.Tensor,
    field: Field,
    *,
    spacing: float = 1.0,
) -> tuple[torch.Tensor, torch.Tensor, torch.Tensor, torch.Tensor]:
    """Return solid, link mask and active fluid/solid endpoints in mask order.

    Shares the sign-change and no-wrap contract of implicit_links_2d.
    A specialized field can solve for its roots in link-local coordinates.
    """
    if nx <= 0 or ny <= 0 or not math.isfinite(spacing) or spacing <= 0:
        raise ValueError("invalid grid or spacing")
    if origin.shape != (2,) or origin.dtype not in (torch.float32, torch.float64):
        raise ValueError("expected a float32 or float64 origin")
    if not bool(torch.isfinite(origin).all()):
        raise ValueError("nonfinite origin")
    if directions.ndim != 2 or directions.shape[1] != 2 or not len(directions):
        raise ValueError("expected nonempty (D,2) directions")
    if directions.device != origin.device or not bool(
        (torch.isfinite(directions) & (directions == directions.round()) & (directions.abs() <= 1)).all()
    ):
        raise ValueError("nearest-neighbour integer directions on the origin device required")
    d = directions.to(torch.long)
    y, x = torch.meshgrid(
        torch.arange(ny, device=origin.device), torch.arange(nx, device=origin.device), indexing="ij"
    )
    points = origin + spacing * torch.stack((x, y), dim=-1).to(origin.dtype)
    with torch.no_grad():
        values = _evaluate(field, points)
        if bool((values == 0).any()):
            raise ValueError("surface intersects lattice node; topology not strict")
        solid = values < 0
        xx, yy = x + d[:, 0, None, None], y + d[:, 1, None, None]
        valid = (xx >= 0) & (xx < nx) & (yy >= 0) & (yy < ny)
        mask = (~solid) & solid[yy.clamp(0, ny - 1), xx.clamp(0, nx - 1)] & valid
    direction, row, col = torch.where(mask)
    start = points[row, col]
    end = points[yy[direction, row, col], xx[direction, row, col]]
    return solid, mask, start, end
