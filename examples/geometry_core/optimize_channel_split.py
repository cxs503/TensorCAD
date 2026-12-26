"""Steady two-channel design on the original TensorCAD + TensorLBM handoff.

Run from the repository root with TensorLBM/src on PYTHONPATH. The independent
reference is a validation input only, never a source of solver evaluations.
"""

from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import torch
from tensorcad.neural.implicit_links import implicit_links_2d

from validate_channel_links import DTYPE, LOW, NX, NY, solve

BASE = 10.65
TARGET = 0.51
BOUNDS = (0.055, 0.085)
STEPS = 2304
WINDOW = 256


def require(ok: bool, message: str) -> None:
    if not ok:
        raise RuntimeError(message)


def channel(high: float, *, reverse: bool, steps: int = STEPS) -> dict[str, float]:
    """Converge a single channel from rest. Differentiate one tape at a time."""
    if not 10.5 < high < 11.0:
        raise ValueError("require a fixed upper q > 0.5 and ten fluid rows")
    if steps <= WINDOW:
        raise ValueError("insufficient steps to test convergence")
    top = torch.tensor(high, dtype=DTYPE, requires_grad=reverse)
    with torch.no_grad():
        before, _, _ = solve(top, steps - WINDOW)
    with torch.set_grad_enabled(reverse):
        velocity, rho, fluid = solve(top, steps)
        expected = torch.zeros((NY, NX), dtype=torch.bool)
        expected[1:11] = True
        require(torch.equal(fluid, expected), "fluid membership changed")
        speed = velocity.detach()
        drift = float((speed - before).abs().max() / speed.abs().max())
        mass = float((rho.detach().sum() / fluid.sum() - 1).abs())
        require(drift < 1e-8 and mass < 1e-8, "unconverged profile or mass drift")
        u = velocity[1:11].mean(dim=1)
        # Stationary zero-speed walls. Include derivatives of the final strip width.
        flux = torch.trapezoid(u) + ((1 - LOW) * u[0] + (top - 10) * u[-1]) / 2
        require(bool(torch.isfinite(flux) & (flux > 0)), "invalid flux")
        result = {"flux": float(flux.detach()), "profile_drift": drift, "mass_error": mass}
        if reverse:
            (derivative,) = torch.autograd.grad(flux, top)
            result["slope"] = float(derivative)
    return result


def evaluate(x: float, *, reverse: bool = False, steps: int = STEPS) -> dict:
    if not BOUNDS[0] <= x <= BOUNDS[1]:
        raise ValueError("shift outside fixed topology interval")
    left = channel(BASE + x, reverse=reverse, steps=steps)
    right = channel(BASE - x, reverse=reverse, steps=steps)
    total = left["flux"] + right["flux"]
    sample = {"shift": x, "left": left, "right": right, "share": left["flux"] / total}
    if reverse:
        slope = (left["slope"] * right["flux"] + right["slope"] * left["flux"]) / total**2
        require(math.isfinite(slope) and slope > 0, "invalid steady split derivative")
        sample["slope"] = slope
    return sample


def optimize() -> list[dict]:
    """Minimize transfer on a monotone interval subject to share >= TARGET."""
    lo, hi = BOUNDS
    require(evaluate(lo)["share"] < TARGET < evaluate(hi)["share"], "no active interior target")
    history = []
    x = (lo + hi) / 2
    for _ in range(6):
        sample = evaluate(x, reverse=True)
        history.append(sample)
        error = sample["share"] - TARGET
        if abs(error) < 1e-10:
            return history
        if error > 0:
            hi = x
        else:
            lo = x
        trial = x - error / sample["slope"]
        x = trial if lo < trial < hi else (lo + hi) / 2
    raise RuntimeError("geometry update failed to converge")


def audit_offsets(reference: dict) -> list[dict]:
    """Check the robust geometry at every held-out phase using vertical links.

    Columns are independent translated grids, so no diagonal or horizontal
    population may travel between them. This is a geometry-only batch.
    """
    design = reference["robust"]
    require([(r["scale"], r["count"]) for r in design["holdout"]] == [(8, 509), (16, 509), (32, 509)],
            "incomplete offset audit")
    shift = torch.tensor(design["shift"], dtype=DTYPE, requires_grad=True)
    vertical = torch.tensor([[0, 1], [0, -1]])
    audits = []
    for row in design["holdout"]:
        scale, count = row["scale"], row["count"]
        phases = (torch.arange(count, dtype=DTYPE) + 0.5) / count
        bottom = LOW * scale + phases
        first = bottom.ceil().long()
        cols = torch.arange(count)
        for sign in (1, -1):
            top = (BASE + sign * shift) * scale + phases

            def field(points: torch.Tensor, bottom=bottom, top=top) -> torch.Tensor:
                col, y = points[..., 0].long(), points[..., 1]
                return torch.minimum(y - bottom[col], top[col] - y)

            solid, mask, q = implicit_links_2d(
                count, 11 * scale + 2, vertical, torch.zeros(2, dtype=DTYPE), field
            )
            last = top.detach().floor().long()
            require(torch.equal((~solid).sum(0), last - first + 1), "incorrect open height in nodes")
            require(int(mask.sum()) == 2 * count, "unexpected link count")
            require(bool(mask[0, last, cols].all() & mask[1, first, cols].all()), "wall mask mismatch")
            q_top, q_bottom = q[0, last, cols], q[1, first, cols]
            err = max(float((q_top.detach() - (top.detach() - last)).abs().max()),
                      float((q_bottom.detach() - (first - bottom)).abs().max()))
            require(err < 1e-12, "offset intersection error")
            (derivative,) = torch.autograd.grad((q_top + q_bottom).mean(), shift)
            require(abs(float(derivative) - sign * scale) < 1e-10, "wrong wall sensitivity")
            audits.append({"scale": scale, "sign": sign, "count": count, "max_q_error": err,
                           "mean_q_derivative": float(derivative)})
    return audits


def main(path: Path) -> None:
    torch.set_num_threads(1)
    history = optimize()
    best = history[-1]
    x, delta = best["shift"], 1e-4
    # A longer, fresh solve at the final point and both FD offsets.
    minus, replay, plus = [evaluate(t, steps=STEPS + WINDOW) for t in (x - delta, x, x + delta)]
    fd = (plus["share"] - minus["share"]) / (2 * delta)
    require(minus["share"] < TARGET < plus["share"], "failed neighboring feasibility check")
    require(abs(replay["share"] - TARGET) < 1e-9, "longer rollout misses target")
    require(abs(best["slope"] / fd - 1) < 1e-5, "AD disagrees with independent central differences")
    reference = json.loads(path.read_text(encoding="utf-8"))
    require(reference["schema"] == "channel-split-v1" and reference["target"] == TARGET, "bad reference")
    coarse = reference["rows"][0]
    require(coarse["scale"] == 1 and abs(coarse["shift"] - x) < 1e-7, "reference design mismatch")
    for name in ("left", "right"):
        for key in ("flux", "slope"):
            observed = best[name][key]
            expected = coarse["measured"][name][key]
            require(abs(observed / expected - 1) < 1e-6, f"{name} {key} mismatch")
    print(json.dumps({
        "schema": "channel-split-torch-v1", "torch": torch.__version__,
        "grid": [NX, NY], "steps": STEPS, "window": WINDOW, "target": TARGET,
        "heights": [BASE - LOW + x, BASE - LOW - x], "history": history,
        "vertical_link_audit": audit_offsets(reference),
        "replay": replay, "minus": minus, "plus": plus, "fd_step": delta,
        "fd": fd, "gradient_relative_error": abs(best["slope"] / fd - 1),
    }, indent=2, allow_nan=False))


if __name__ == "__main__":
    main(Path(sys.argv[1]))
