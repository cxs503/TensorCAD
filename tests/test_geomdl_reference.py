import math

import pytest

pytest.importorskip("geomdl")

from tensorcad.adapters.geomdl_reference import evaluate_curve  # noqa: E402


def test_rational_quarter_circle():
    points = evaluate_curve(2, [(1, 0), (1, 1), (0, 1)],
                            [1, math.sqrt(.5), 1], [0, 0, 0, 1, 1, 1],
                            [0, .25, .5, .75, 1])
    assert points[0] == pytest.approx([1, 0])
    assert points[-1] == pytest.approx([0, 1])
    assert points[2] == pytest.approx([math.sqrt(.5)] * 2)
    for x, y in points:
        assert x*x + y*y == pytest.approx(1, abs=1e-12)
