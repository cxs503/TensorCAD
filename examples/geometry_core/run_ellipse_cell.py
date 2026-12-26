"""Select on one mesh, freeze the edit, then test mesh, position and speed."""

from __future__ import annotations

import json
import math
import sys
from concurrent.futures import ProcessPoolExecutor
from functools import partial

import torch
from tensorcad.neural.ellipse_lattice import UnresolvedEllipse

from ellipse_cell import DTYPE, RADIUS, SPEED, TAU, evaluate, geometry, require

SHAPES = tuple(k / 25 for k in range(9))
PHASES = ((0.0, 0.0), (0.5, 0.5), (0.0, 0.22), (0.25, 0.22))


def verify_branch(n: int, value: float, delta: float) -> None:
    """An AD/FD comparison is meaningful only on a single smooth branch."""

    def get(t):
        with torch.no_grad():
            return geometry(n, torch.tensor(t, dtype=DTYPE), PHASES[0])

    base = get(value)
    for sign in (-1, 1):
        trial = get(value + sign * delta)
        require(
            torch.equal(base.links.solid, trial.links.solid) and torch.equal(base.mask, trial.mask),
            "change in lattice membership",
        )
        require(torch.equal(base.links.q < 0.5, trial.links.q < 0.5), "change in BFL branch")


def gradient(value: float) -> dict:
    n = 20
    steps = (2e-4, 1e-4)
    for h in steps:
        verify_branch(n, value, h)
    center = evaluate(n, value, reverse=True)
    checks = []
    for h in steps:
        lower, upper = [evaluate(n, value + sign * h) for sign in (-1, 1)]
        fd = (upper["drag"] - lower["drag"]) / (2 * h)
        error = abs(center["ad"] / fd - 1)
        require(math.isfinite(error) and error < 1e-4, "shape derivative mismatch")
        checks.append({"h": h, "lower": lower["drag"], "upper": upper["drag"], "fd": fd, "error": error})
    return {"center": center, "checks": checks}


def comparison(first: dict, last: dict) -> dict:
    for key in ("n", "phase", "target", "steps"):
        require(first[key] == last[key], f"unmatched {key}")
    require(first["rest_repair"] == last["rest_repair"], "unmatched boundary method")
    require(not first["failed_flux_checks"] and not last["failed_flux_checks"], "failed flux checks")
    require(first["t"] == 0.0 and last["t"] > 0, "invalid baseline or edit")
    return {
        "n": first["n"],
        "phase": first["phase"],
        "drag_reduction": 1 - last["drag"] / first["drag"],
        "drive_reduction": 1 - last["scaled_drive"] / first["scaled_drive"],
        "raw_force_reduction": 1 - last["raw_force"] / first["raw_force"],
    }


def holdout(task: tuple) -> dict:
    n, phase, t, speed = task
    try:
        for value in (0.0, t):
            geometry(n, torch.tensor(value, dtype=DTYPE), phase)
    except UnresolvedEllipse as exc:
        return {"n": n, "phase": list(phase), "t": value, "excluded": str(exc)}
    baseline, edited = [evaluate(n, value, phase, speed=speed, diagnostic=True) for value in (0.0, t)]
    if baseline["failed_flux_checks"] or edited["failed_flux_checks"]:
        return {
            "n": n,
            "phase": list(phase),
            "excluded": "failed flux checks",
            "baseline": baseline,
            "edited": edited,
        }
    return {**comparison(baseline, edited), "baseline": baseline, "edited": edited}


def study(jobs: int) -> dict:
    if not 1 <= jobs <= 4:
        raise ValueError("use one to four workers")
    with ProcessPoolExecutor(max_workers=jobs, initializer=torch.set_num_threads, initargs=(1,)) as pool:
        training = list(pool.map(partial(evaluate, 40), SHAPES))
        winner = min(training, key=lambda row: row["drag"])
        t = winner["t"]
        nominal = comparison(training[0], winner)
        print(f"selected t={t} on 40x40", file=sys.stderr, flush=True)
        tasks = [
            (n, phase, t, SPEED)
            for n in (80, 60, 40, 20)
            for phase in PHASES
            if (n, phase) != (40, PHASES[0])
        ]
        results = list(pool.map(holdout, [*tasks, (40, PHASES[0], t, SPEED / 2)]))
    half = results.pop()
    checked = [row for row in results if "excluded" not in row]
    excluded = [row for row in results if "excluded" in row]
    for n in (20, 40, 60, 80):
        require(sum(row["n"] == n for row in checked) >= 2, "insufficient independent offsets")
    require(
        all(row["phase"] == list(PHASES[-1]) and row["n"] in (20, 40) for row in excluded),
        "unexpected exclusion",
    )
    require("excluded" not in half, "invalid half-speed replay")
    for row in [*checked, nominal, half]:
        require(
            min(row[key] for key in ("drag_reduction", "drive_reduction", "raw_force_reduction")) > 0,
            "improvement did not survive replay",
        )
    fine = next(row for row in checked if row["n"] == 60 and row["phase"] == list(PHASES[0]))
    require(abs(fine["drag_reduction"] - nominal["drag_reduction"]) < 0.02, "mesh sensitivity")
    for phase in PHASES:
        a, b = (
            next(row for row in checked if row["n"] == n and row["phase"] == list(phase)) for n in (60, 80)
        )
        require(abs(a["drag_reduction"] - b["drag_reduction"]) < 0.01, "fine mesh sensitivity")
    require(abs(half["drag_reduction"] - nominal["drag_reduction"]) < 0.01, "speed sensitivity")
    return {
        "schema": "ellipse-cell-study-v1",
        "torch": torch.__version__,
        "tau": TAU,
        "radius": RADIUS,
        "speed": SPEED,
        "training": training,
        "selected_t": t,
        "nominal": nominal,
        "holdout": checked,
        "excluded": excluded,
        "half_speed": half,
    }


def control(task: tuple) -> dict:
    n, t, phase, speed = task
    raw, repaired = [
        evaluate(n, t, phase, speed=speed, conservative=flag, diagnostic=True) for flag in (False, True)
    ]
    require(repaired["mass_flux_spread"] < 1e-6, "inconsistent link mass flux after correction")
    return {"original": raw, "repaired": repaired}


def controls(jobs: int) -> dict:
    """Report failed cut checks in full. These runs cannot enter selection."""
    if not 1 <= jobs <= 4:
        raise ValueError("use one to four workers")
    tasks = [(n, t, phase, SPEED) for n in (60, 40) for phase in (PHASES[-1], PHASES[0]) for t in (0.0, 0.32)]
    tasks.extend([(20, 0.0, PHASES[-1], SPEED), (20, 0.0, PHASES[0], 0.001)])
    with ProcessPoolExecutor(max_workers=jobs, initializer=torch.set_num_threads, initargs=(1,)) as pool:
        rows = list(pool.map(control, tasks))
    return {"schema": "ellipse-cell-control-v1", "torch": torch.__version__, "controls": rows}


if __name__ == "__main__":
    torch.set_num_threads(1)
    if sys.argv[1:] == ["gradient"]:
        output = {
            "schema": "ellipse-cell-gradient-v1",
            "torch": torch.__version__,
            "gradients": [gradient(x) for x in (0.0, 0.16)],
        }
    elif sys.argv[1:2] == ["controls"]:
        output = controls(int(sys.argv[2]) if len(sys.argv) > 2 else 1)
    else:
        output = study(int(sys.argv[1]) if len(sys.argv) > 1 else 1)
    print(json.dumps(output, allow_nan=False, indent=2))
