import numpy as np
import pytest

from tools.baseline_fleet.verify_jbc_station_spacing import panel_errors


def test_station_chords_on_nonuniform_parabolic_sections():
    x = np.array([0., 1., 3., 4.])
    panels = panel_errors(x, x*x, [0, 2, 3])
    # At station 1, the chord from 0 to 3 is two square metres above
    # the native section. The resulting triangular volume error is 3 m³.
    assert [p["coarse_minus_native_m3"] for p in panels] == pytest.approx([3., 0.])
    assert panel_errors(x, 1+3*x, [0, 3])[0]["coarse_minus_native_m3"] == 0.
