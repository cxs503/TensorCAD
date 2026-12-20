"""Regression test for CAD-BOX-INCLINED-HALFVOLUME waterplane centroid fix.

This test verifies that the waterplane centroid is correctly computed in the
world body frame as c*n + cu*u + cv*v, where c is the waterline offset.

Bug fix: Previously, the centroid was computed as cu*u + cv*v (omitting the
c*n plane-offset term), which gave wrong results when the waterplane does not
pass through the origin.

Reference: independent 80-digit Decimal polyhedron calculation in
benchmarks/CAD-BOX-INCLINED-HALFVOLUME/independent_oracle.py
"""

import math
import sys
from pathlib import Path

import pytest

# Add repo root to path
REPO = Path(__file__).resolve().parents[1]
if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))

from tensorcad.box_inclined import (
    box_inclined_hydrostatics,
    waterline_normal,
    _project_into_plane,
    _unit,
    _cross,
    _dot,
    _sub,
)


# Reference values from independent 80-digit oracle
REF = {
    "displacement_volume": 30.0,
    "centre_of_buoyancy_x": 0.8021098131552493,
    "centre_of_buoyancy_y": 0.4199693181817913,
    "centre_of_buoyancy_z": 0.6568810417038327,
    "waterplane_area": 32.03590612218242,
    "waterplane_centroid_x": 0.0,
    "waterplane_centroid_y": 0.0,
    "waterplane_centroid_z": 1.0,
    "waterplane_transverse_inertia": 27.76141772321732,
    "waterplane_longitudinal_inertia": 250.61064318823347,
    "righting_arm_at_kg_1.2": 0.09214461920737754,
}

ZERO_FLOOR = 1e-15
REL_TOL = 1e-9


def _scaled_error(got, ref):
    """Scaled error with proper handling of near-zero quantities.
    
    For quantities where both |ref| and |got| are near zero (below 1e-9),
    the absolute error is used directly (since relative error is meaningless).
    """
    diff = abs(got - ref)
    ref_abs = abs(ref)
    got_abs = abs(got)
    if ref_abs < 1e-9 and got_abs < 1e-9:
        return diff  # absolute error for near-zero
    return diff / max(ref_abs, ZERO_FLOOR)


class TestBoxInclinedWaterplaneCentroid:
    """Test waterplane centroid computation for inclined box."""

    @pytest.fixture
    def hydro(self):
        """Compute hydrostatics for the benchmark case."""
        return box_inclined_hydrostatics(
            length=10.0,
            beam=3.0,
            depth=2.0,
            volume_m3=30.0,
            heel_deg=30.0,
            trim_deg=5.0,
            tolerance=1e-15,
        )

    def test_waterplane_centroid_x(self, hydro):
        """Waterplane centroid x should be ~0 (symmetry)."""
        got = hydro.waterplane_centroid[0]
        ref = REF["waterplane_centroid_x"]
        err = _scaled_error(got, ref)
        assert err < REL_TOL, f"waterplane_centroid_x: got={got}, ref={ref}, err={err}"

    def test_waterplane_centroid_y(self, hydro):
        """Waterplane centroid y should be ~0 (symmetry)."""
        got = hydro.waterplane_centroid[1]
        ref = REF["waterplane_centroid_y"]
        err = _scaled_error(got, ref)
        assert err < REL_TOL, f"waterplane_centroid_y: got={got}, ref={ref}, err={err}"

    def test_waterplane_centroid_z(self, hydro):
        """Waterplane centroid z should be ~D/2 = 1.0."""
        got = hydro.waterplane_centroid[2]
        ref = REF["waterplane_centroid_z"]
        err = _scaled_error(got, ref)
        assert err < REL_TOL, f"waterplane_centroid_z: got={got}, ref={ref}, err={err}"

    def test_waterplane_centroid_formula(self, hydro):
        """Verify centroid = c*n + cu*u + cv*v."""
        n = hydro.waterline_normal
        c = hydro.waterline_offset

        # Compute u, v basis
        seed = (1.0, 0.0, 0.0) if abs(n[0]) < 0.9 else (0.0, 1.0, 0.0)
        u = _unit(_project_into_plane(seed, n))
        v = _cross(n, u)

        # Compute centroid in plane coords
        cap = hydro.waterplane_polygon
        coords = [(_dot(p, u), _dot(p, v)) for p in cap]
        area = 0.0
        cu = cy = 0.0
        for i in range(len(coords)):
            x0, y0 = coords[i]
            x1, y1 = coords[(i + 1) % len(coords)]
            cross = x0 * y1 - x1 * y0
            area += cross
            cu += (x0 + x1) * cross
            cy += (y0 + y1) * cross
        area *= 0.5
        cu /= 6.0 * area
        cy /= 6.0 * area

        # Reconstruct centroid in world frame
        expected = tuple(c * n[k] + cu * u[k] + cy * v[k] for k in range(3))
        got = hydro.waterplane_centroid

        for axis in range(3):
            err = _scaled_error(got[axis], expected[axis])
            assert err < REL_TOL, (
                f"axis {axis}: got={got[axis]}, expected={expected[axis]}, err={err}"
            )

    def test_all_quantities(self, hydro):
        """All 11 quantities should meet the tolerance gate."""
        kg = 1.2
        got = {
            "displacement_volume": hydro.volume_m3,
            "centre_of_buoyancy_x": hydro.centre_of_buoyancy[0],
            "centre_of_buoyancy_y": hydro.centre_of_buoyancy[1],
            "centre_of_buoyancy_z": hydro.centre_of_buoyancy[2],
            "waterplane_area": hydro.waterplane_area_m2,
            "waterplane_centroid_x": hydro.waterplane_centroid[0],
            "waterplane_centroid_y": hydro.waterplane_centroid[1],
            "waterplane_centroid_z": hydro.waterplane_centroid[2],
            "waterplane_transverse_inertia": hydro.i_transverse_m4,
            "waterplane_longitudinal_inertia": hydro.i_longitudinal_m4,
            "righting_arm_at_kg_1.2": hydro.gz(kg),
        }

        failed = []
        for key, ref_val in REF.items():
            err = _scaled_error(got[key], ref_val)
            if err >= REL_TOL:
                failed.append(f"{key}: got={got[key]}, ref={ref_val}, err={err}")

        assert not failed, f"Failed quantities: {'; '.join(failed)}"

    def test_upright_limit(self):
        """Upright case (heel=0, trim=0) should give centroid at (0, 0, D/2)."""
        hydro = box_inclined_hydrostatics(
            length=10.0,
            beam=3.0,
            depth=2.0,
            volume_m3=30.0,  # L*B*D/2 = half volume
            heel_deg=0.0,
            trim_deg=0.0,
            tolerance=1e-15,
        )
        # Upright: waterplane is horizontal at z=1.0
        assert abs(hydro.waterplane_centroid[0]) < 1e-10
        assert abs(hydro.waterplane_centroid[1]) < 1e-10
        assert abs(hydro.waterplane_centroid[2] - 1.0) < 1e-10

    def test_heel_only_limit(self):
        """Heel-only case should give correct centroid."""
        hydro = box_inclined_hydrostatics(
            length=10.0,
            beam=3.0,
            depth=2.0,
            volume_m3=30.0,
            heel_deg=30.0,
            trim_deg=0.0,
            tolerance=1e-15,
        )
        # For heel-only, the waterplane centroid should have x=0 (symmetry)
        assert abs(hydro.waterplane_centroid[0]) < 1e-10


if __name__ == "__main__":
    pytest.main([__file__, "-v"])
