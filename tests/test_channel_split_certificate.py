"""Independent row-wise quadrature for the exact translation certificate."""

import json
import subprocess
import sys
from fractions import Fraction as F
from itertools import pairwise
from math import ceil, floor

import pytest

from examples.geometry_core import certify_channel_split as cert


def direct_flux(bottom: F, top: F, phase: F) -> F:
    """Straight sum over fluid rows, with zero velocity at physical walls."""
    start, stop = ceil(bottom + phase), floor(top + phase)
    a, b = start - bottom - phase, top + phase - stop
    height = top - bottom
    tau = F(17, 20)
    viscosity = (tau - F(1, 2)) / 3

    def offset(q: F) -> F:
        return 2 * tau - 1 + 3 * abs(q - F(1, 2)) - q**2 / (2 * viscosity)

    low, high = offset(a), offset(b)
    total = F(0)
    for i in range(start, stop + 1):
        y = i - bottom - phase
        speed = y * (height - y) / (2 * viscosity) + ((height - y) * low + y * high) / height
        weight = (1 + a) / 2 if i == start else (1 + b) / 2 if i == stop else 1
        total += weight * speed
    return total


@pytest.mark.parametrize("scale", [8, 16, 32])
def test_controls_reproduce_direct_quadrature_on_every_piece(scale):
    bottom, left, right = cert.walls(scale, cert.SHIFT)
    cuts = cert.breaks(scale, cert.SHIFT)
    assert len(cuts) == 8
    for start, end in pairwise(cuts):
        for top in (left, right):
            a, b, c = cert.controls(bottom, top, start, end)
            for t in (F(1, 1000), F(1, 3), F(999, 1000)):
                phase = start + t * (end - start)
                fitted = (1 - t) ** 2 * a + 2 * t * (1 - t) * b + t**2 * c
                assert fitted == direct_flux(bottom, top, phase)


def test_exact_bounds_and_previous_tick():
    report = cert.certificate()
    assert report["minimality"]["excluded"] == 1379
    assert report["minimality"]["witness_counts"] == {"3/4": 1377, "47/64": 2}
    assert [row["scale"] for row in report["grids"]] == [8, 16, 32]
    for row in report["grids"]:
        assert F(51, 100) < F(row["infimum"]["share"]) < F(row["supremum"]["share"]) < F(2551, 5000)
    worst = min(F(row["lower_margin"]) for row in report["grids"])
    assert worst == F(2400692247, 21854164505260300)
    old = report["previous_witness"]
    shift, phase = F(old["shift"]), F(old["phase"])
    assert shift == F(6878, 100000) and phase not in cert.breaks(8, shift)
    bottom, left, right = cert.walls(8, shift)
    ql, qr = (direct_flux(bottom, wall, phase) for wall in (left, right))
    assert F(old["share"]) == ql / (ql + qr) < F(51, 100)
    with pytest.raises(RuntimeError, match="outside the specified band"):
        cert.extrema(8, shift)


def test_unrecognized_design_is_not_certified(tmp_path):
    path = tmp_path / "wrong.json"
    path.write_text(json.dumps({
        "schema": "channel-split-v1", "target": 0.51, "robust": {"shift": 0.06878, "tick": 1e-5}
    }), encoding="utf-8")
    result = subprocess.run([sys.executable, "-O", cert.__file__, str(path)], capture_output=True, text=True)
    assert result.returncode != 0 and "wrong reference design" in result.stderr


def test_optimized_python_keeps_acceptance_checks():
    script = cert.__file__
    result = subprocess.run([sys.executable, "-O", script], check=True, capture_output=True, text=True)
    assert json.loads(result.stdout) == cert.certificate()
    command = (
        "import runpy, sys; from fractions import Fraction; "
        "runpy.run_path(sys.argv[1])['extrema'](8, Fraction(6878, 100000))"
    )
    failure = subprocess.run(
        [sys.executable, "-O", "-c", command, script], check=False, capture_output=True, text=True
    )
    assert failure.returncode != 0 and "outside the specified band" in failure.stderr
