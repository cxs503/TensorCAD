"""Long independent CPU rollout at the worst sampled 8x grid translation.

The two x-periodic strips are separated by solid rows. Only the design and
test location enter the simulation. The reference share is used after the run.
"""

from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import torch
from tensorcad.neural.implicit_links import implicit_links_2d
from tensorlbm.d2q9 import C, equilibrium, macroscopic
from tensorlbm.external_geometry import apply_external_bfl

from validate_channel_links import DIRECTIONS, DTYPE, G, LOW, NX, TAU

SCALE = 8
WINDOW = 4096


@torch.no_grad()
def replay(shift: float, phase: float, max_windows: int = 44) -> dict:
    if not (0 <= phase < 1 and 0.055 <= shift <= 0.085):
        raise ValueError("invalid translation or opening transfer")
    force = G / SCALE**3
    stride = SCALE * 11 + 2
    intervals = [
        (LOW * SCALE + phase + i * stride, (10.65 + sign * shift) * SCALE + phase + i * stride)
        for i, sign in enumerate((1, -1))
    ]

    def field(p: torch.Tensor) -> torch.Tensor:
        y = p[..., 1]
        first, second = [torch.minimum(y - a, b - y) for a, b in intervals]
        return torch.maximum(first, second)

    origin = torch.tensor([-1.0, 0.0], dtype=DTYPE)
    solid, mask, q = implicit_links_2d(NX + 2, 2 * stride, C, origin, field)
    fluid = ~solid[:, 1:-1]
    # Incoming populations are reconstructed only at physical fluid nodes.
    # An actual periodic halo supplies the upstream diagonal samples for q < 1/2.
    active = mask.clone()
    active[:, :, [0, -1]] = False
    if int(active.sum()) != 12 * NX or bool(fluid[[0, -1]].any()):
        raise RuntimeError("unexpected wall topology")
    direction, row, col = torch.where(active & (q < 0.5))
    dx, dy = C[direction].T
    if bool(solid[row - dy, col - dx].any()):
        raise RuntimeError("nonfluid upstream sample")
    density = fluid.to(DTYPE)
    zero = torch.zeros_like(density)
    f = equilibrium(density, zero, zero)
    halo_index = torch.arange(-1, NX + 1).remainder(NX)
    previous = zero
    history = []
    for window in range(1, max_windows + 1):
        for _ in range(WINDOW):
            rho, ux, uy = macroscopic(f)
            eq = equilibrium(rho, ux, uy)
            post = f + (eq - f) / TAU + equilibrium(rho, ux + force, uy) - eq
            halo = post.index_select(2, halo_index)
            streamed = torch.stack([torch.roll(halo[k], (vy, vx), (0, 1))
                                    for k, (vx, vy) in enumerate(DIRECTIONS)])
            f = apply_external_bfl(streamed, halo, active, q)[:, :, 1:-1] * fluid
        rho, ux, uy = macroscopic(f)
        velocity = (ux + force / 2) * fluid
        fluxes, errors, mass = [], [], []
        for a, b in intervals:
            lo, hi = math.ceil(a), math.floor(b)
            rows = slice(lo, hi + 1)
            u = velocity[rows].mean(1)
            flux = torch.trapezoid(u) + ((lo - a) * u[0] + (b - hi) * u[-1]) / 2
            fluxes.append(float(flux))
            mass.append(float((rho[rows].mean() - 1).abs()))
            errors.append(float((velocity[rows] - previous[rows]).abs().max() / u.abs().max()))
        if not all(math.isfinite(t) and t > 0 for t in fluxes) or not bool(torch.isfinite(f).all()):
            raise RuntimeError("invalid rollout")
        share = fluxes[0] / sum(fluxes)
        history.append({"steps": window * WINDOW, "share": share, "max_profile_change": max(errors)})
        previous = velocity
        if len(history) >= 2 and max(r["max_profile_change"] for r in history[-2:]) < 1e-9:
            break
    else:
        raise RuntimeError("profile convergence was not reached")
    transverse = float(uy.abs().max())
    if max(mass) > 1e-8 or transverse > 1e-10:
        raise RuntimeError("excess density drift or transverse velocity")
    return {
        "schema": "split-from-rest-v1", "torch": torch.__version__, "scale": SCALE,
        "phase": phase, "shift": shift, "force": force, "tau": TAU, "nx": NX,
        "rows": [math.floor(b) - math.ceil(a) + 1 for a, b in intervals],
        "linear_links": int(direction.numel()), "active_links": int(active.sum()),
        "steps": window * WINDOW, "window": WINDOW, "last_windows": history[-3:],
        "relative_mass_errors": mass, "max_abs_uy": transverse, "fluxes": fluxes, "share": share,
    }


def main(path: Path) -> None:
    torch.set_num_threads(1)
    reference = json.loads(path.read_text(encoding="utf-8"))
    design = reference["robust"]
    worst = next(r for r in design["holdout"] if r["scale"] == SCALE)["worst"]
    result = replay(design["shift"], worst["offset"])
    result["share_error"] = abs(result["share"] - worst["share"])
    expected = [design["replay"][key]["flux"] for key in ("left", "right")]
    result["flux_errors"] = [abs(a / b - 1) for a, b in zip(result["fluxes"], expected, strict=True)]
    if not (0.51 <= result["share"] < 0.5102 and result["share_error"] < 1e-9
            and max(result["flux_errors"]) < 1e-7):
        raise RuntimeError(f"worst-phase replay failed: {result}")
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main(Path(sys.argv[1]))
