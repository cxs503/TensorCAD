"""CAD-CAPSULE-VOLUME-LADDER: capsule mesh volume/area vs closed form.

Regression test for the m31544 -> m31643 fix.  The m31544 build of
``capsule_mesh`` produced a volume 82.6 % below the closed form because the
right hemisphere was built pole-to-seam (its pole was never emitted, so the
mesh was open) and the left hemisphere rings were reversed, inverting the
whole left cap (936 of 1440 faces carried a negative signed volume).

This test pins the three claims that must not silently regress:

* the mesh is closed -- the x-extent is ``[-h/2-r, +h/2+r]`` and every face
  carries a positive (outward) signed volume;
* the volume and area converge to the closed form inside the 2 % criterion at
  the finest rung;
* the volume error is monotone decreasing rung-to-rung.

The case is loaded from the benchmark directory (same pattern as
``test_case_cad_curvature_sphere``) so the test exercises the exact artifact
that the benchmark gate runs.
"""
from __future__ import annotations

import importlib.util
import math
import sys
from pathlib import Path

import numpy as np
import pytest

_REPO_ROOT = Path(__file__).resolve().parents[1]
_CASE = _REPO_ROOT / "benchmarks" / "CAD-CAPSULE-VOLUME-LADDER" / "run.py"


def _load_case():
    spec = importlib.util.spec_from_file_location("case_cad_capsule_volume_ladder", _CASE)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


@pytest.fixture(scope="module")
def case():
    return _load_case()


#: The three rungs of the benchmark ladder.
GRIDS = ((32, 8), (64, 16), (128, 32))
R_M, H_M = 1.0, 2.0


def _signed_volume(verts: np.ndarray, faces: np.ndarray) -> np.ndarray:
    """Per-face signed volume (divergence theorem, centroid origin)."""
    centroid = verts.mean(axis=0)
    a = verts[faces[:, 0]] - centroid
    b = verts[faces[:, 1]] - centroid
    c = verts[faces[:, 2]] - centroid
    return np.einsum("ij,ij->i", a, np.cross(b, c)) / 6.0


def test_analytic_references_match_the_case_spec(case) -> None:
    """The closed forms the case pins (pi r^2 h + 4/3 pi r^3, 2 pi r h + 4 pi r^2)."""
    assert case.analytic_capsule_volume(R_M, H_M) == pytest.approx(
        10.471975511965976, rel=1e-15
    )
    assert case.analytic_capsule_area(R_M, H_M) == pytest.approx(
        25.132741228718345, rel=1e-15
    )


def test_mesh_is_closed_and_consistently_oriented(case) -> None:
    """Every face outward: no negative signed volume, full x-extent."""
    for n_theta, n_axial in GRIDS:
        verts, faces = case.capsule_mesh(R_M, H_M, n_theta, n_axial)
        signed = _signed_volume(verts, faces)
        # The m31544 build had 936/1440 negative faces; the fixed mesh has none.
        assert (signed < 0).sum() == 0, (
            f"grid={[n_theta, n_axial]}: {(signed < 0).sum()} inward faces"
        )
        # Closed: the right pole must be present (m31544 stopped at x~1.98).
        assert verts[:, 0].max() == pytest.approx(H_M / 2 + R_M, abs=1e-12)
        assert verts[:, 0].min() == pytest.approx(-H_M / 2 - R_M, abs=1e-12)


def test_volume_and_area_converge_inside_two_percent(case) -> None:
    """Finest rung inside 2 %; coarser rungs also inside (area) or close (volume)."""
    ref_vol = case.analytic_capsule_volume(R_M, H_M)
    ref_area = case.analytic_capsule_area(R_M, H_M)
    for n_theta, n_axial in GRIDS:
        verts, faces = case.capsule_mesh(R_M, H_M, n_theta, n_axial)
        got_vol = case.mesh_volume(verts, faces)
        got_area = case.mesh_area(verts, faces)
        rel_vol = abs(got_vol - ref_vol) / ref_vol
        rel_area = abs(got_area - ref_area) / ref_area
        assert rel_vol < 0.02, f"grid={[n_theta, n_axial]}: volume rel_err={rel_vol:.4%}"
        assert rel_area < 0.02, f"grid={[n_theta, n_axial]}: area rel_err={rel_area:.4%}"


def test_volume_error_is_monotone_decreasing(case) -> None:
    """abs(rel_err) must decrease rung-to-rung for volume."""
    ref_vol = case.analytic_capsule_volume(R_M, H_M)
    errors = []
    for n_theta, n_axial in GRIDS:
        verts, faces = case.capsule_mesh(R_M, H_M, n_theta, n_axial)
        got_vol = case.mesh_volume(verts, faces)
        errors.append(abs(got_vol - ref_vol) / ref_vol)
    assert errors[0] > errors[1] > errors[2], f"volume errors not monotone: {errors}"
