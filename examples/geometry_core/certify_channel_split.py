"""Exact common-grid translation bounds for the planar split benchmark.

This TensorCAD example checks a wall edit against the discrete profile in
channel_split_reference.cjs. It changes no solver handoff or package API.
It covers a single common translation at each listed scale under that
profile and trapezoidal rule. It cannot certify a general flow solution.
"""

from __future__ import annotations

import json
import sys
from fractions import Fraction as F
from itertools import pairwise
from math import ceil, floor
from pathlib import Path

SHIFT = F(6879, 100000)
TICK = F(1, 100000)
LOWER, UPPER = F(51, 100), F(2551, 5000)
SCALES = (8, 16, 32)
HALF = F(1, 2)
NU = F(7, 60)


def walls(scale: int, shift: F) -> tuple[F, F, F]:
    """Bottom, left top and right top before translation, in grid cells."""
    return F(7, 20) * scale, (F(213, 20) + shift) * scale, (F(213, 20) - shift) * scale


def breaks(scale: int, shift: F) -> list[F]:
    """Topology and BFL branch crossings over one translation period."""
    events = {F(0), F(1)}
    for wall in walls(scale, shift):
        events.update({(-wall) % 1, (HALF - wall) % 1})
    return sorted(events)


def flux(bottom: F, top: F, phase: F, interior: F) -> F:
    """Q/g using the fixed row set at an interior point of this piece.

    The parabolic integral loses the sum of the cubed strip widths divided
    by 12 nu under trapezoids. The affine slip integral loses the outer
    triangles because the two physical wall velocities are set to zero.
    The limit at a topology change must use the row set of its own side.
    """
    first, last = ceil(bottom + interior), floor(top + interior)
    a, b = first - bottom - phase, top + phase - last
    if last <= first or not (0 <= a <= 1 and 0 <= b <= 1):
        raise ValueError("phase outside the selected row set")
    height = top - bottom

    def slip(q: F) -> F:
        return F(7, 10) + 3 * abs(q - HALF) - q**2 / (2 * NU)

    parabola = (height**3 - (last - first) - a**3 - b**3) / (12 * NU)
    return parabola + ((height - a) * slip(a) + (height - b) * slip(b)) / 2


def controls(bottom: F, top: F, start: F, end: F) -> tuple[F, F, F]:
    """Return the three degree-two Bernstein coefficients of Q/g.

    Within each piece a and b vary with slopes -1 and +1. The only cubic
    terms in the flux are a common multiple of a^3+b^3 and cancel at
    degree three. Values at 0, 1/2 and 1 thus determine the full polynomial.
    """
    mid = (start + end) / 2
    left, center, right = (flux(bottom, top, p, mid) for p in (start, mid, end))
    return left, 2 * center - (left + right) / 2, right


def extrema(scale: int, shift: F) -> dict:
    """Compute sharp one-sided bounds, rejecting inconclusive pieces.

    For Bernstein basis B_i, share is a convex combination of L_i/(L_i+R_i)
    with weights proportional to B_i*(L_i+R_i). Endpoint controls are
    one-sided limits. Here the middle ratio must lie between them, so the
    bounds are sharp even if a switching phase itself is inadmissible.
    """
    bottom, left, right = walls(scale, shift)
    events = breaks(scale, shift)
    limits = []
    for start, end in pairwise(events):
        lc = controls(bottom, left, start, end)
        rc = controls(bottom, right, start, end)
        if min(*lc, *rc) <= 0:
            raise RuntimeError("cannot certify positive flux")
        a, b, c = (l / (l + r) for l, r in zip(lc, rc, strict=True))
        if not min(a, c) <= b <= max(a, c):
            raise RuntimeError("control ratios do not certify sharp endpoint bounds")
        limits.extend([(a, start, "right"), (c, end, "left")])
    low, high = min(limits), max(limits)
    if not LOWER <= low[0] <= high[0] < UPPER:
        raise RuntimeError(f"split outside the specified band at scale {scale}")

    def record(limit: tuple[F, F, str]) -> dict:
        share, phase, side = limit
        return {"share": str(share), "decimal": float(share), "phase": str(phase), "from": side}

    return {
        "scale": scale,
        "pieces": len(events) - 1,
        "breaks": [str(p) for p in events],
        "infimum": record(low),
        "supremum": record(high),
        "lower_margin": str(low[0] - LOWER),
        "upper_margin": str(UPPER - high[0]),
    }


def exclude_smaller_edits() -> dict:
    """Find at least one admissible, violating phase for every smaller tick.

    The feasible interval need not be monotone across topology changes.
    A single failed grid at a single translation disproves feasibility.
    """
    first, stop = F(55, 1000) / TICK, SHIFT / TICK
    if first.denominator != 1 or stop.denominator != 1 or first >= stop:
        raise RuntimeError("invalid quantized design interval")
    phases = (F(3, 4), F(47, 64))
    counts = dict.fromkeys(phases, 0)
    for tick in range(int(first), int(stop)):
        edit = tick * TICK
        bottom, left, right = walls(8, edit)
        switches = breaks(8, edit)
        for phase in phases:
            if phase in switches:
                continue
            ql, qr = (flux(bottom, top, phase, phase) for top in (left, right))
            if min(ql, qr) > 0 and ql < LOWER * (ql + qr):
                counts[phase] += 1
                break
        else:
            raise RuntimeError(f"no exclusion witness for {edit}")
    return {
        "scale": 8,
        "start": str(first * TICK),
        "tick": str(TICK),
        "excluded": sum(counts.values()),
        "witness_counts": {str(p): n for p, n in counts.items()},
    }


def certificate() -> dict:
    rows = [extrema(scale, SHIFT) for scale in SCALES]
    previous, phase = SHIFT - TICK, F(3, 4)
    if phase in breaks(8, previous):
        raise RuntimeError("previous tick witness coincides with a switch")
    bottom, left, right = walls(8, previous)
    ql, qr = (flux(bottom, top, phase, phase) for top in (left, right))
    share = ql / (ql + qr)
    if not 0 < share < LOWER:
        raise RuntimeError("previous tick has no violation at the witness")
    return {
        "schema": "channel-split-phase-certificate-v1",
        "scope": "Common phases in [0,1), excluding node and half-link ties. Both one-sided limits included.",
        "shift": str(SHIFT),
        "lower_inclusive": str(LOWER),
        "upper_exclusive": str(UPPER),
        "grids": rows,
        "minimality": exclude_smaller_edits(),
        "previous_witness": {
            "scale": 8,
            "shift": str(previous),
            "phase": str(phase),
            "share": str(share),
            "decimal": float(share),
        },
    }


if __name__ == "__main__":
    if len(sys.argv) > 1:
        reference = json.loads(Path(sys.argv[1]).read_text(encoding="utf-8"), parse_float=F)
        design = reference["robust"]
        if (reference["schema"] != "channel-split-v1" or reference["target"] != LOWER
                or design["shift"] != SHIFT or design["tick"] != TICK):
            raise RuntimeError("wrong reference design or target")
    print(json.dumps(certificate(), indent=2, allow_nan=False))
