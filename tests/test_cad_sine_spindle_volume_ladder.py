"""CAD-SINE-SPINDLE-VOLUME-LADDER: sine-spindle revolved-solid pole handling.

Regression test for the m33012 fix.  The m33005 build of
``tensorcad.volume_xval.solid_of_revolution`` could not run the case **as
specified**: ``r(x) = R*sin(pi*x/L)`` gives ``r(L) = sin(pi) = 1.22e-16`` in
floating point (not exactly ``0``), so the stern tip ring never collapsed to a
pole and the solid was left open -- ``VolumeXvalError: ... 28 / 54 / 102
boundary edges`` at the three rungs.  The fix snaps tip radii below a
scale-relative pole tolerance (``1e-12 * max(axis_height, 1.0)``, the same "a
station is a point" rule ``_breadth_tolerance`` applies to the half-breadth
loft) to exactly ``0``, so the transcendental tip closes as a deduplicated
apex and the integration machinery (already healthy, per the m33005
snapped-tip diagnostic) is reachable.

This test pins the three claims that must not silently regress:

* the raw sine-spindle solid is watertight at every rung (no boundary edges);
* the mesh volume converges to the closed form ``pi*R^2*L/2`` inside the 2 %
  criterion at the **finest** rung (the case-spec tolerance is
  ``abs_rel_error_volume_at_finest_rung``; the coarsest rung is a legitimate
  inscribed-polygon deficit and is allowed to sit just above it);
* the volume error is negative (inscribed: chords inside the smooth surface)
  and monotone decreasing rung-to-rung.
"""
from __future__ import annotations

import math
import sys
from pathlib import Path

import pytest

_REPO_ROOT = Path(__file__).resolve().parents[1]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))

from tensorcad import volume_xval as vx

#: The three rungs of the benchmark ladder (stations, segments).
GRIDS = ((16, 32), (32, 64), (64, 128))
R_M, L_M = 1.0, 2.0
#: Exact closed form V = pi * int_0^L R^2 sin^2(pi x/L) dx = pi*R^2*L/2 = pi.
REF_VOLUME = math.pi * R_M * R_M * L_M / 2.0


def _radius_raw(x: float) -> float:
    """The case-specified profile r(x) = R*sin(pi*x/L), no caller-side snapping."""
    return R_M * math.sin(math.pi * x / L_M)


def test_raw_sine_spindle_is_watertight_at_every_rung() -> None:
    """The m33005 failure: every rung raised VolumeXvalError (open stern ring)."""
    for stations, segments in GRIDS:
        mesh = vx.solid_of_revolution(
            _radius_raw, length=L_M, stations=stations, segments=segments
        )
        topo = vx.topology_report(mesh)
        assert topo["watertight"], f"grid={[stations, segments]}: not watertight"
        assert topo["closed_genus"] == 0, f"grid={[stations, segments]}: genus != 0"


def test_volume_converges_to_closed_form_inside_two_percent() -> None:
    """Finest rung inside 2 %; every rung negative (inscribed polyhedron)."""
    for stations, segments in GRIDS:
        mesh = vx.solid_of_revolution(
            _radius_raw, length=L_M, stations=stations, segments=segments
        )
        vol = vx.volume_divergence(mesh)
        rel_err = (vol - REF_VOLUME) / REF_VOLUME
        assert rel_err < 0.0, f"grid={[stations, segments]}: error not negative: {rel_err}"
    # The case-spec tolerance is at the finest rung only.
    stations, segments = GRIDS[-1]
    mesh = vx.solid_of_revolution(
        _radius_raw, length=L_M, stations=stations, segments=segments
    )
    vol = vx.volume_divergence(mesh)
    assert abs(vol - REF_VOLUME) / REF_VOLUME < 0.02, (
        f"finest rung {[stations, segments]}: abs rel err "
        f"{abs(vol - REF_VOLUME) / REF_VOLUME:.4%} >= 2%"
    )


def test_volume_error_is_monotone_decreasing() -> None:
    """abs(rel_err) must decrease rung-to-rung (inscribed revolution)."""
    errors = []
    for stations, segments in GRIDS:
        mesh = vx.solid_of_revolution(
            _radius_raw, length=L_M, stations=stations, segments=segments
        )
        vol = vx.volume_divergence(mesh)
        errors.append(abs(vol - REF_VOLUME) / REF_VOLUME)
    assert errors[0] > errors[1] > errors[2], f"errors not monotone: {errors}"
