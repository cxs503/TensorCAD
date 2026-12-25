"""Regression guard for CAD-SUBOFF-FULL-VOLUME.

Pins the coarse rung of the benchmark ladder: the min-union SUBOFF full
configuration (hull + sail + four stern fins) sampled by ``to_voxel_grid``
must conserve the closed-form union volume 0.70754064 m^3 within the case's
predeclared rel_tol = 0.02 (docs/suboff_appendages.md 'Volumes' table;
Groves, Huang & Chang 1989, DTRC/SHD-1298-01). The fine rung and the full
gate logic live in benchmarks/CAD-SUBOFF-FULL-VOLUME/run.py; this test keeps
the coarse rung (a few seconds) in CI so a union-sign or bounds regression
cannot silently drift past the gate.
"""
from __future__ import annotations

import sys
from pathlib import Path

import pytest

_REPO_ROOT = Path(__file__).resolve().parents[1]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))

from tensorcad import SuboffFullField, to_voxel_grid

REF_VOLUME_M3 = 0.70754064
REL_TOL = 0.02  # predeclared in benchmarks/CAD-SUBOFF-FULL-VOLUME/case.json


def test_full_config_voxel_volume_coarse_rung() -> None:
    grid = to_voxel_grid(SuboffFullField(), (218, 26, 38))
    volume = grid.volume()
    assert volume == pytest.approx(REF_VOLUME_M3, rel=REL_TOL)
    # the union must add volume, never lose it: the appendages stick out by ~1.2 %
    assert volume > 0.69921079  # bare-hull (AFF-1) closed-form volume


def test_full_config_union_sign_buried_parts_not_double_counted() -> None:
    """The min-union must not double-count the appendage parts inside the hull.

    Hull + full sail + full fins would give ~0.7163 m^3 (+1.24 %); the union
    must stay at the hull volume plus only the parts that stick out.
    """
    grid = to_voxel_grid(SuboffFullField(), (218, 26, 38))
    hull_only = 0.69921079
    double_counted = 0.69921079 + 0.00916043 + 0.00785718
    assert grid.volume() < double_counted - 0.004  # well below the naive sum
    assert grid.volume() > hull_only  # ... and above the bare hull
