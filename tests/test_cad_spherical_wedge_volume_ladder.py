"""Closed-body verification of the spherical-wedge mesh (CAD-SPHERICAL-WEDGE-VOLUME-LADDER).

A spherical wedge is the "pizza slice" of a sphere of radius ``r`` bounded by
two half-planes at dihedral angle ``theta`` and the sphere surface.  The mesh
is an inscribed polyhedron of a convex body (curved lune + two half-disk cut
faces fanned from the sphere centre), so the volume and total-area deficits
are negative and must shrink monotonically at ``O(h^2)``.  The references are
closed forms evaluated in code, never transcribed:

    V = (2/3) theta r^3            (wedge = fraction theta/2pi of the sphere)
    A = 2 theta r^2 + pi r^2       (curved lune + two half-disk cut faces)
"""
from __future__ import annotations

import importlib.util
import json
import math
from pathlib import Path

import numpy as np
import pytest

from tensorcad import mesh_volume as mv

_REPO_ROOT = Path(__file__).resolve().parents[1]


# ---------------------------------------------------------------------------
# references
# ---------------------------------------------------------------------------
def test_spherical_wedge_reference_matches_closed_form():
    """Wedge volume/area references are the closed forms and close the sphere."""
    for r, th in ((1.0, math.pi / 2), (2.0, math.pi / 3), (1.5, 2.0)):
        v = mv.analytic_spherical_wedge_volume(r, th)
        # wedge is the fraction theta/2pi of the sphere
        assert v == pytest.approx((th / (2.0 * math.pi)) * mv.analytic_sphere_volume(r), rel=1e-15)
        assert v == pytest.approx(2.0 / 3.0 * th * r**3, rel=1e-15)
        # the complementary wedge (2pi - theta) closes the full sphere
        v_comp = mv.analytic_spherical_wedge_volume(r, 2.0 * math.pi - th)
        assert v + v_comp == pytest.approx(mv.analytic_sphere_volume(r), rel=1e-14)
        # curved lune area = fraction theta/2pi of the sphere area (hat-box)
        assert mv.analytic_spherical_wedge_curved_area(r, th) == pytest.approx(
            (th / (2.0 * math.pi)) * mv.analytic_sphere_area(r), rel=1e-15
        )
        assert mv.analytic_spherical_wedge_curved_area(r, th) == pytest.approx(
            2.0 * th * r**2, rel=1e-15
        )
        # each flat cut face is a half-disk of radius r
        assert mv.analytic_spherical_wedge_cut_face_area(r) == pytest.approx(
            math.pi * r * r / 2.0, rel=1e-15
        )


def test_spherical_wedge_vertices_geometry():
    """Every vertex lies on the sphere or at the centre; cut faces on their planes."""
    r, th = 1.0, math.pi / 2
    npol, ndih = 8, 6
    mesh = mv.spherical_wedge_mesh(r, th, npol, ndih)
    pts = mesh.points
    dist = np.linalg.norm(pts, axis=1)
    # exactly one centre vertex (the cut-face fan apex)
    centre = int(np.argmin(dist))
    assert np.allclose(pts[centre], (0.0, 0.0, 0.0), atol=1e-15)
    others = np.delete(dist, centre)
    assert np.max(np.abs(others - r)) <= 1e-13
    # the two poles are single vertices shared by every meridian
    # (the centre vertex also has x=y=0, so exclude it)
    poles = pts[
        (np.linalg.norm(pts[:, :2], axis=1) <= 1e-13)
        & (np.linalg.norm(pts, axis=1) > 1e-13)
    ]
    assert len(poles) == 2
    # each cut face shares its semicircle with the curved patch: npol+1
    # vertices (poles included) in the plane phi=0 (y=0) and in the plane
    # phi=theta, respectively
    plane_0 = pts[(np.abs(pts[:, 1]) <= 1e-13) & (np.linalg.norm(pts, axis=1) > 1e-13)]
    assert len(plane_0) == npol + 1
    n_b = np.array([-math.sin(th), math.cos(th), 0.0])
    plane_th = pts[
        (np.abs(pts @ n_b) <= 1e-13) & (np.linalg.norm(pts, axis=1) > 1e-13)
    ]
    assert len(plane_th) == npol + 1


# ---------------------------------------------------------------------------
# ladder
# ---------------------------------------------------------------------------
def test_spherical_wedge_volume_and_area_converge_monotonically():
    """Inscribed wedge mesh: volume and total-area deficits shrink at O(h^2)."""
    r, th = 1.0, math.pi / 2
    v_ref = mv.analytic_spherical_wedge_volume(r, th)
    a_ref = mv.analytic_spherical_wedge_curved_area(r, th) + 2.0 * mv.analytic_spherical_wedge_cut_face_area(r)
    checks = []
    prev = None
    for npol, ndih in ((12, 8), (24, 16), (48, 32)):
        mesh = mv.spherical_wedge_mesh(r, th, npol, ndih)
        chk = mv.check_closed_body(
            mesh,
            name=f"wedge_{npol}_{ndih}",
            family="spherical_wedge",
            reference_volume=v_ref,
            reference_area=a_ref,
            length=2.0 * r,
        )
        vol_err = chk.volume_error
        area_err = chk.area_error
        assert vol_err < 0.0, "an inscribed polyhedron is below the wedge volume"
        assert area_err < 0.0, "polyhedral area is below the true surface"
        if prev is not None:
            assert abs(vol_err) < abs(prev[0])
            assert abs(area_err) < abs(prev[1])
        prev = (vol_err, area_err)
        assert chk.watertight and chk.topologically_closed
        assert chk.euler_characteristic == 2, "a wedge is genus 0, chi=2"
        assert chk.route_difference <= mv.ROUTE_TOLERANCE
        checks.append(chk)
    # finest rung inside the 2 % benchmark tolerance for both quantities
    assert abs(prev[0]) <= 0.02 and abs(prev[1]) <= 0.02
    assert mv.observed_order(checks) == pytest.approx(2.0, abs=0.15)


def test_spherical_wedge_curved_area_split_is_geometric():
    """Curved/flat split uses vertex norms, not face indices."""
    r, th = 1.0, math.pi / 2
    mesh = mv.spherical_wedge_mesh(r, th, 12, 8)
    curved = mv.spherical_wedge_curved_area(mesh, r)
    total = 0.5 * np.linalg.norm(
        np.cross(
            mesh.points[mesh.faces[:, 1]] - mesh.points[mesh.faces[:, 0]],
            mesh.points[mesh.faces[:, 2]] - mesh.points[mesh.faces[:, 0]],
        ),
        axis=1,
    ).sum()
    assert curved < total
    assert curved == pytest.approx(
        mv.analytic_spherical_wedge_curved_area(r, th), rel=0.02
    )


# ---------------------------------------------------------------------------
# benchmark verdict provenance
# ---------------------------------------------------------------------------
def test_spherical_wedge_benchmark_verdict_is_independently_verified():
    """Regression guard for CAD-SPHERICAL-WEDGE-VOLUME-LADDER verdict provenance."""
    script = _REPO_ROOT / "benchmarks" / "CAD-SPHERICAL-WEDGE-VOLUME-LADDER" / "run.py"
    spec = importlib.util.spec_from_file_location("spherical_wedge_benchmark", script)
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)

    out = _REPO_ROOT / "runs" / "test_spherical_wedge_benchmark"
    result = module.run_benchmark(str(out))
    assert result["verdict"] == "PASS", result["notes"]

    verdict_path = _REPO_ROOT / "benchmarks" / "CAD-SPHERICAL-WEDGE-VOLUME-LADDER" / "verdict.json"
    with open(verdict_path) as f:
        verdict = json.load(f)
    assert verdict["mission_id"] == "m35376"
    assert verdict["verdict"] == "PASS"
    assert verdict["monotonicity"] is True
    assert verdict["watertight_all_rungs"] is True
    assert verdict["observed_order_volume"] == pytest.approx(2.0, abs=0.15)
    assert verdict["max_abs_rel_error_finest_rung"] <= verdict["tolerance"]["rel_tol"]
    routes = verdict["ref"]["provenance"]
    assert len(routes["routes_volume"]) >= 3
    assert len(routes["routes_curved_area"]) >= 2
    assert routes["max_pairwise_rel_diff"] <= 1e-12
    with open(_REPO_ROOT / "benchmarks" / "CAD-SPHERICAL-WEDGE-VOLUME-LADDER" / "case.json") as f:
        case = json.load(f)
    refs = {r["quantity"]: r["value"] for r in case["ref"]}
    assert refs["displacement_volume"] == pytest.approx(
        verdict["ref"]["displacement_volume"], rel=1e-15
    )
    assert refs["total_surface_area"] == pytest.approx(
        verdict["ref"]["total_surface_area"], rel=1e-15
    )
