"""Fixed-topology handoff of an axis-aligned ellipse to a 2-D lattice."""

from __future__ import annotations

import torch

from .implicit_links import bracketed_links, lattice_brackets_2d


class UnresolvedEllipse(ValueError):
    """A link crosses twice, touches the ellipse, or has a node on the wall."""


@torch.no_grad()
def _check_segments(
    nx: int, ny: int, directions: torch.Tensor, center: torch.Tensor, axes: torch.Tensor
) -> None:
    """Inspect in-domain segments independently of the sign-change root finder."""
    y, x = torch.meshgrid(
        torch.arange(ny, device=center.device),
        torch.arange(nx, device=center.device),
        indexing="ij",
    )
    # Scale to the unit circle. A convex ellipse admits at most one crossing
    # on a link with opposite signs. Two exterior endpoints need an extra
    # check at the analytic minimum along the open segment.
    p = (torch.stack((x, y), dim=-1).to(center.dtype) - center) / axes
    radius2 = p.square().sum(-1)
    if not bool(torch.isfinite(radius2).all()):
        raise ValueError("nonfinite normalized coordinates")
    tol = 16 * torch.finfo(center.dtype).eps
    if bool(((radius2 - 1).abs() <= tol).any()):
        raise UnresolvedEllipse("ellipse on or indistinguishable from a lattice node")
    exterior = radius2 > 1
    for dx, dy in directions.to(torch.long).tolist():
        if dx == dy == 0:
            continue
        # Slicing both ends excludes wraparound, including diagonal corners.
        src = (slice(max(0, -dy), ny - max(0, dy)), slice(max(0, -dx), nx - max(0, dx)))
        dst = (slice(max(0, dy), ny - max(0, -dy)), slice(max(0, dx), nx - max(0, -dx)))
        start = p[src][exterior[src] & exterior[dst]]
        delta = axes.new_tensor((dx, dy)) / axes
        t = -(start * delta).sum(-1) / delta.square().sum()
        interior = (t > 0) & (t < 1)
        closest = start[interior] + t[interior, None] * delta
        gap = closest.square().sum(-1) - 1
        if bool((gap < -tol).any()):
            raise UnresolvedEllipse("two ellipse crossings on a fluid-fluid link")
        if bool((gap.abs() <= tol).any()):
            raise UnresolvedEllipse("tangent or numerically ambiguous fluid-fluid link")
    if bool(exterior.all()):
        raise ValueError("ellipse contains no solid lattice node")


def ellipse_links(
    nx: int, ny: int, directions: torch.Tensor, center: torch.Tensor, axes: torch.Tensor
) -> tuple[torch.Tensor, torch.Tensor, torch.Tensor]:
    """Export solid, mask and q as in implicit_links_2d, in lattice units.

    Center and positive semiaxes are (x, y). Require a complete ellipse
    inside the grid and inspect only supplied nearest-neighbour directions.
    No periodic wrap. Endpoint and tangent ties include a roundoff guard
    of 16 machine epsilons on squared unit-circle radius. First derivatives
    assume fixed membership and simple roots. The consumer remains
    responsible for its donor stencil and interpolation-branch checks.
    """
    if type(nx) is not int or type(ny) is not int or nx < 2 or ny < 2:
        raise ValueError("grid dimensions must be integers >= 2")
    if center.shape != (2,) or axes.shape != (2,):
        raise ValueError("center and semiaxes must have shape (2,)")
    if center.dtype not in (torch.float32, torch.float64) or axes.dtype != center.dtype:
        raise ValueError("matching float32 or float64 ellipse parameters required")
    if axes.device != center.device or directions.device != center.device:
        raise ValueError("device mismatch")
    if not bool((torch.isfinite(center) & torch.isfinite(axes) & (axes > 0)).all()):
        raise ValueError("finite center and positive finite semiaxes required")
    if (
        directions.ndim != 2
        or directions.shape[1] != 2
        or directions.is_complex()
        or directions.dtype == torch.bool
    ):
        raise ValueError("expected real (D,2) lattice directions")
    valid = (directions == -1) | (directions == 0) | (directions == 1)
    if not bool(valid.all() & (directions != 0).any()):
        raise ValueError("nearest-neighbour directions with at least one nonzero offset required")
    if not bool(((center - axes >= 0) & (center + axes <= center.new_tensor((nx - 1, ny - 1)))).all()):
        raise ValueError("ellipse extends outside grid")
    _check_segments(nx, ny, directions, center, axes)

    def field(points: torch.Tensor) -> torch.Tensor:
        return ((points - center) / axes).square().sum(-1) - 1

    solid, mask, start, end = lattice_brackets_2d(nx, ny, directions, torch.zeros_like(center), field)
    # Bisect in the link coordinate. Forming start + s*d in global coordinates
    # loses bits of s on fine grids and can fail the strict root residual test.
    p, d = (start - center) / axes, (end - start) / axes
    a = d.square().sum(-1)
    b = 2 * (p * d).sum(-1)
    c = p.square().sum(-1) - 1

    def polynomial(points: torch.Tensor) -> torch.Tensor:
        s = points[:, 0]
        return (a * s + b) * s + c

    zero = torch.zeros_like(start)
    unit = torch.zeros_like(start)
    unit[:, 0] = 1
    q = bracketed_links(zero, unit, polynomial)
    return solid, mask, center.new_full(mask.shape, float("nan")).masked_scatter(mask, q)
