"""Replay the least favorable sampled wall placements through TensorLBM.

The warm start solves the fully developed odd moments at unit density. It
uses only TensorCAD link geometry and forcing, never reference velocities.
The reported flux and residual use all nine populations. This is a local
fixed-point check, distinct from an integration from rest.
"""

from __future__ import annotations

import json
import math
import sys
from fractions import Fraction
from pathlib import Path

import torch
import torch.nn.functional as F
from tensorcad.neural.implicit_links import implicit_links_2d
from tensorlbm.d2q9 import C, equilibrium, macroscopic
from tensorlbm.external_geometry import apply_external_bfl

import certify_channel_split as cert
from optimize_channel_split import BASE, BOUNDS, TARGET, require
from validate_channel_links import DIRECTIONS, DTYPE, G, LOW, NX, TAU

SETTLE = 24
REPLAY = 128
FD_STEP = 1e-5


def links(scale: int, shift: torch.Tensor, phase: float) -> tuple[torch.Tensor, torch.Tensor]:
    """Padded link export, with one inactive x halo for each upstream stencil."""
    bottom = LOW * scale + phase
    top = (BASE + shift) * scale + phase
    first, last = math.ceil(bottom), math.floor(float(top.detach()))
    n = last - first + 1
    origin = torch.tensor([-1, first - 1], dtype=DTYPE)
    solid, active, q = implicit_links_2d(
        NX + 2, n + 2, C, origin, lambda p: torch.minimum(p[..., 1] - bottom, top - p[..., 1])
    )
    require(n >= 2 and bool(solid[[0, -1]].all()) and not bool(solid[1:-1].any()), "bad row set")
    # masked_scatter saves active for the geometry backward pass.
    mask = active.clone()
    mask[:, :, [0, -1]] = False
    expected = torch.zeros_like(mask)
    expected[C[:, 1] == -1, 1, 1:-1] = True
    expected[C[:, 1] == 1, -2, 1:-1] = True
    require(torch.equal(mask, expected), "wrong link mask or upstream halo")
    for row, distance in ((1, first - bottom), (-2, float(top.detach()) - last)):
        observed = q[:, row].detach()[mask[:, row]]
        require(float((observed - distance).abs().max()) < 1e-12, "wrong wall intersection")
        require(0 < distance < 1 and abs(distance - 0.5) > 1e-12, "ambiguous wall branch")
        require(bool(((observed < 0.5) == (distance < 0.5)).all()), "wrong BFL branch")
    return mask, q


def warm_start(q: torch.Tensor, g: float) -> torch.Tensor:
    """Solve the three odd moments on the column, then lift them into D2Q9."""
    n = q.shape[1] - 2
    a, b = q[4, 1, 1], q[2, -2, 1]

    def reflect(wall, outgoing, upstream, reverse):
        return torch.where(
            wall < 0.5,
            -2 * wall * outgoing - (1 - 2 * wall) * upstream,
            reverse - (outgoing + reverse) / (2 * wall),
        )

    def transition(z: torch.Tensor, force: float) -> torch.Tensor:
        h, p, m = z.reshape(-1, 3, n).unbind(1)
        transfer = ((h + p + m) / TAU + force) / 6
        keep = 1 - 1 / TAU
        up, down = keep * p + transfer, keep * m + transfer
        lower = reflect(a, down[:, :1], down[:, 1:2], up[:, :1])
        upper = reflect(b, up[:, -1:], up[:, -2:-1], down[:, -1:])
        return torch.cat((keep * h + 4 * transfer, lower, up[:, :-1], down[:, 1:], upper), 1)

    # Each row of the identity is one basis vector. Evaluate the forcing
    # separately to avoid subtracting a small source from each basis image.
    eye = torch.eye(3 * n, dtype=DTYPE)
    rhs = transition(torch.zeros_like(eye[:1]), g)[0]
    odd = torch.linalg.solve(eye - transition(eye, 0.0).T, rhs).reshape(3, n)
    u = odd.sum(0)[:, None].expand(-1, NX)
    eq = equilibrium(torch.ones_like(u), u, torch.zeros_like(u))
    populations = list(eq.unbind())
    for (i, j), difference in zip(((1, 3), (5, 6), (8, 7)), odd, strict=True):
        pair_sum = eq[i] + eq[j]
        populations[i] = (pair_sum + difference[:, None]) / 2
        populations[j] = (pair_sum - difference[:, None]) / 2
    return torch.stack(populations)


def advance(f: torch.Tensor, mask: torch.Tensor, q: torch.Tensor, g: float) -> torch.Tensor:
    """Use TensorLBM moments and BFL with a periodic x halo and solid y halo."""
    rho, ux, uy = macroscopic(f)
    eq = equilibrium(rho, ux, uy)
    post = f + (eq - f) / TAU + equilibrium(rho, ux + g, uy) - eq
    halo = F.pad(F.pad(post, (1, 1, 0, 0), mode="circular"), (0, 0, 1, 1))
    stream = torch.stack([torch.roll(halo[i], (dy, dx), (0, 1)) for i, (dx, dy) in enumerate(DIRECTIONS)])
    return apply_external_bfl(stream, halo, mask, q)[:, 1:-1, 1:-1]


def flux(f: torch.Tensor, q: torch.Tensor, g: float) -> torch.Tensor:
    """Wall-to-wall trapezoids with both end strips retained on the AD graph."""
    u = macroscopic(f)[1].mean(1) + g / 2
    return torch.trapezoid(u) + (q[4, 1, 1] * u[0] + q[2, -2, 1] * u[-1]) / 2


def channel(scale: int, shift: torch.Tensor, phase: float) -> tuple[torch.Tensor, dict]:
    mask, q = links(scale, shift, phase)
    g = G / scale**3
    f = warm_start(q, g)
    # The even populations still need to relax. In this invariant flow
    # their nonconserved errors contract by at most |1 - 1/tau| per step.
    for _ in range(SETTLE):
        f = advance(f, mask, q, g)
    flow = flux(f, q, g)
    with torch.no_grad():
        after = advance(f, mask, q, g)
        residual = float((after - f).abs().max())
        for _ in range(REPLAY - 1):
            after = advance(after, mask, q, g)
        drift = float((after - f).abs().max())
        rho, _, uy = macroscopic(after)
        density = float((rho - 1).abs().max())
        transverse = float(uy.abs().max())
        require(residual < 1e-13 and drift < 1e-12, "full population replay failed")
        require(density < 1e-12 and transverse < 1e-12, "invariant channel assumption failed")
        require(bool((after > 0).all()) and bool(torch.isfinite(flow) & (flow > 0)), "invalid state")
        return flow, {
            "rows": f.shape[1], "q_bottom": float(q[4, 1, 1]), "q_top": float(q[2, -2, 1]),
            "flux": float(flow.detach()), "residual_max": residual, "drift_max": drift,
            "density_error_max": density, "transverse_speed_max": transverse,
        }


def split(scale: int, shift: torch.Tensor, phase: float) -> tuple[torch.Tensor, dict]:
    left, first = channel(scale, shift, phase)
    right, second = channel(scale, -shift, phase)
    share = left / (left + right)
    return share, {"left": first, "right": second, "share": float(share.detach())}


def guard_stencil(scale: int, shift: float, phase: float, step: float) -> None:
    """A perturbation must stay within the same row and half-cell branch."""
    for sign in (-1, 1):
        top = (BASE + sign * shift) * scale + phase
        clearance = abs(top - round(2 * top) / 2)
        require(0 < step * scale < clearance - 1e-12, "FD crosses a topology or BFL switch")


def check_switch(scale: int, x: float) -> dict:
    """Replay both sides of the exact lower limit without differentiating the switch."""
    require(Fraction(str(x)) == cert.SHIFT, "unexpected design for exact bounds")
    limit = cert.extrema(scale, cert.SHIFT)["infimum"]
    switch = Fraction(limit["phase"])
    lower, left, right = cert.walls(scale, cert.SHIFT)
    probes = []
    for side in (-1, 1):
        phase = switch + Fraction(side, 10**6)
        ql, qr = (cert.flux(lower, top, phase, phase) for top in (left, right))
        exact_share = float(ql / (ql + qr))
        shift = torch.tensor(x, dtype=DTYPE, requires_grad=True)
        share, state = split(scale, shift, float(phase))
        (grad,) = torch.autograd.grad(share, shift)
        error = abs(state["share"] - exact_share)
        require(error < 1e-9 and TARGET <= state["share"] < TARGET + 2e-4, "limit probe failed")
        require(math.isfinite(float(grad)) and float(grad) > 0, "invalid branch derivative")
        probes.append({"phase": float(phase), "q_top": state["left"]["q_top"], "share": state["share"],
                       "slope": float(grad), "share_error": error})
    require(probes[0]["q_top"] < 0.5 < probes[1]["q_top"], "probes missed the switch")
    return {"switch": float(switch), "limit": limit["decimal"], "probes": probes}


def replay(reference: dict) -> dict:
    require(reference["schema"] == "channel-split-v1" and reference["target"] == TARGET, "bad reference")
    design = reference["robust"]
    x = design["shift"]
    require(BOUNDS[0] <= x <= BOUNDS[1], "invalid transfer")
    require([(r["scale"], r["count"]) for r in design["holdout"]] == [(8, 509), (16, 509), (32, 509)],
            "incomplete phase study")
    cases = []
    for row in design["holdout"]:
        scale, worst = row["scale"], row["worst"]
        phase = worst["offset"]
        require(0 < phase < 1 and abs((phase * row["count"]) % 1 - 0.5) < 1e-10, "bad offset")
        shift = torch.tensor(x, dtype=DTYPE, requires_grad=True)
        share, result = split(scale, shift, phase)
        (grad,) = torch.autograd.grad(share, shift)
        slope = float(grad)
        share_error = abs(result["share"] - worst["share"])
        slope_error = abs(slope / worst["slope"] - 1)
        require(TARGET <= result["share"] < TARGET + 2e-4 and share_error < 1e-9, "share mismatch")
        require(slope > 0 and slope_error < 1e-6, "split derivative mismatch")
        result.update(scale=scale, offset=phase, slope=slope, share_error=share_error,
                      slope_relative_error=slope_error)
        if scale == 8:
            guard_stencil(scale, x, phase, FD_STEP)
            with torch.no_grad():
                minus = split(scale, shift - FD_STEP, phase)[0]
                plus = split(scale, shift + FD_STEP, phase)[0]
                fd = float((plus - minus) / (2 * FD_STEP))
            error = abs(slope / fd - 1)
            require(error < 1e-5 and float(minus) < TARGET <= float(plus), "8x FD or feasibility mismatch")
            result.update(fd_step=FD_STEP, fd=fd, fd_relative_error=error, minus=float(minus), plus=float(plus))
        result["limit_check"] = check_switch(scale, x)
        cases.append(result)
    return {
        "schema": "channel-split-steady-replay-v1", "torch": torch.__version__, "shift": x,
        "initialization": "odd-moment linear solve", "settle_steps": SETTLE, "replay_steps": REPLAY,
        "cases": cases,
    }


if __name__ == "__main__":
    torch.set_num_threads(1)
    data = json.loads(Path(sys.argv[1]).read_text(encoding="utf-8"))
    print(json.dumps(replay(data), indent=2, allow_nan=False))
