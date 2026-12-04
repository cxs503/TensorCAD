import numpy as np
import pytest

from tools.baseline_fleet.verify_jbc_bow_waterlines import clipped_waterplane_area


def test_strip_clips_both_ends_and_preserves_vertical_jump():
    x = np.array([0., 1., 1., 2.])
    y = np.array([0., 1., 3., 4.])
    # Each clipped leg spans 0.5 m, with mean widths 0.75 and 3.25 m.
    assert clipped_waterplane_area(x, y, .5, 1.5) == pytest.approx(4.)
    assert clipped_waterplane_area(x, y, 1., 1.5) == pytest.approx(3.25)


def test_strip_refuses_extrapolation():
    with pytest.raises(ValueError, match="covering"):
        clipped_waterplane_area(np.array([0., 1.]), np.ones(2), 0., 1.01)
