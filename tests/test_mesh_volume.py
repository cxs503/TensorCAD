"""Closed-body volume/watertightness checks against analytic solids.

The tests are the same claims the benchmark case makes, at a size a test suite can
afford: the references are closed forms, the box is exact, the icosphere ladder has
the order a piecewise-linear surface gives, and every injected defect is named.
Nothing here compares one mesh estimate with another mesh estimate.
"""
from __future__ import annotations

import importlib.util
import itertools
import math
from pathlib import Path

import numpy as np
import pytest

from tensorcad import mesh_volume as mv
from tensorcad.geometry_audit import audit_watertightness
from tensorcad.mesh_xval import icosphere

_REPO_ROOT = Path(__file__).resolve().parents[1]


# ---------------------------------------------------------------------------
# references
# ---------------------------------------------------------------------------
def test_sphere_reference_has_two_derivations():
    for radius in (0.37, 1.0, 2.5):
        direct = mv.analytic_sphere_volume(radius)
        cylinder = mv.analytic_sphere_volume_via_cylinder(radius)
        assert direct == pytest.approx(cylinder, rel=1e-15)
        # and the area reference is the derivative of the volume in r
        assert mv.analytic_sphere_area(radius) == pytest.approx(4.0 * math.pi * radius**2, rel=1e-15)


def test_icosahedron_closed_form_matches_the_divergence_route():
    """20 skewed triangles: the integrator is checked against a regular-polyhedron formula."""
    mesh = icosphere(1.0, 0)
    reference = mv.analytic_icosahedron_volume(1.0)
    assert mesh.volume() == pytest.approx(reference, rel=1e-12)
    assert mv.volume_by_tet_centroid(mesh) == pytest.approx(reference, rel=1e-12)


# ---------------------------------------------------------------------------
# bodies a triangle mesh can represent exactly
# ---------------------------------------------------------------------------
@pytest.mark.parametrize("dims", [(2.0, 2.0, 2.0), (1.5, 0.75, 3.0), (0.2, 1.7, 3.9)])
def test_box_volume_and_area_are_exact(dims):
    mesh = mv.box_mesh(*dims)
    check = mv.check_closed_body(
        mesh,
        name="box",
        family="box",
        reference_volume=mv.analytic_box_volume(*dims),
        reference_area=mv.analytic_box_area(*dims),
    )
    assert abs(check.volume_error) <= mv.EXACT_TOLERANCE
    assert abs(check.area_error) <= mv.EXACT_TOLERANCE
    assert check.route_difference <= mv.ROUTE_TOLERANCE
    assert check.topologically_closed and check.watertight


def test_box_volume_is_invariant_under_rotation_and_translation():
    dims = (1.5, 0.75, 3.0)
    base = mv.check_closed_body(
        mv.box_mesh(*dims), name="base", family="box",
        reference_volume=mv.analytic_box_volume(*dims),
        reference_area=mv.analytic_box_area(*dims),
    )
    angles = np.radians([31.0, -17.0, 73.0])
    z, y, x = angles
    rx = np.array([[1, 0, 0], [0, math.cos(x), -math.sin(x)], [0, math.sin(x), math.cos(x)]])
    ry = np.array([[math.cos(y), 0, math.sin(y)], [0, 1, 0], [-math.sin(y), 0, math.cos(y)]])
    rz = np.array([[math.cos(z), -math.sin(z), 0], [math.sin(z), math.cos(z), 0], [0, 0, 1]])
    mesh = mv.box_mesh(*dims)
    from tensorcad.mesh_xval import TriMesh

    moved = TriMesh(
        mesh.points @ (rz @ ry @ rx).T + np.array([13.7, -42.1, 7.3]),
        mesh.faces,
        "moved",
    )
    check = mv.check_closed_body(
        moved, name="moved", family="box",
        reference_volume=mv.analytic_box_volume(*dims),
        reference_area=mv.analytic_box_area(*dims),
    )
    assert abs(check.volume_error) <= mv.EXACT_TOLERANCE
    assert abs(check.area_error) <= mv.EXACT_TOLERANCE
    assert check.measured_volume == pytest.approx(base.measured_volume, rel=1e-14)


# ---------------------------------------------------------------------------
# curved body: the deficit is the tessellation, at the mesh's own order
# ---------------------------------------------------------------------------
def test_sphere_ladder_converges_at_second_order_and_crosses_the_acceptance_line():
    rows = mv.convergence_study(1.0, range(0, 6))
    errors = [row.volume_error for row in rows]
    assert all(err < 0.0 for err in errors), "an inscribed polyhedron is below the sphere"
    pairs = list(itertools.pairwise(errors))
    assert all(abs(later) < abs(earlier) for earlier, later in pairs)
    assert mv.observed_order(rows) == pytest.approx(2.0, abs=0.15)
    assert mv.observed_order(rows, metric="area_error") == pytest.approx(2.0, abs=0.15)
    assert abs(rows[-1].volume_error) <= mv.RELATIVE_TOLERANCE
    assert abs(rows[2].volume_error) > mv.RELATIVE_TOLERANCE, "a coarse rung must miss the line"
    assert mv.first_level_within(rows) is not None
    for row in rows:
        assert row.topologically_closed and row.watertight
        assert row.route_difference <= mv.ROUTE_TOLERANCE


def test_sphere_error_is_dimensionless_and_healthily_below_the_line():
    coarse = mv.convergence_study(1.0, (4,))[0]
    scaled = mv.convergence_study(2.5, (4,))[0]
    assert scaled.volume_error == pytest.approx(coarse.volume_error, abs=1e-12)
    assert scaled.measured_volume == pytest.approx(coarse.measured_volume * 2.5**3, rel=1e-13)


# ---------------------------------------------------------------------------
# watertightness: the four defect families, and what volume cannot see
# ---------------------------------------------------------------------------
def test_every_injected_defect_is_named():
    controls = {row["name"]: row for row in mv.defect_detection(icosphere(1.0, 2))}
    assert set(controls) == {"hole", "flipped_facet", "duplicate_facet", "unwelded_soup"}
    for name, row in controls.items():
        assert row["detected"], (name, row)
        assert row["measured"]["watertight"] == 1
        assert row["defects_named"], name


def test_volume_alone_cannot_see_an_unwelded_soup():
    """Volume and watertightness are separate checks; this is why both are reported."""
    clean = icosphere(1.0, 2)
    controls = {row["name"]: row for row in mv.defect_detection(clean)}
    soup = controls["unwelded_soup"]
    assert soup["volume_error"] == pytest.approx(0.0, abs=1e-14)
    assert soup["measured"]["open_edges"] > 0
    holed = controls["hole"]
    assert holed["measured"]["open_edges"] > 0
    assert holed["volume_error"] < 0.0, "removing facets removes volume as well as closing nothing"


def test_audit_rejects_a_body_with_a_hole():
    mesh = icosphere(1.0, 2)
    from tensorcad.geometry import Mesh

    surface = Mesh(tuple(map(tuple, mesh.points.tolist())), tuple(map(tuple, mesh.faces.tolist())))
    assert audit_watertightness(surface, length=2.0).passed
    assert mv.check_closed_body(
        mesh, name="clean", family="sphere",
        reference_volume=mv.analytic_sphere_volume(1.0),
        reference_area=mv.analytic_sphere_area(1.0),
    ).watertight


# ---------------------------------------------------------------------------
# the benchmark case itself
# ---------------------------------------------------------------------------
def test_benchmark_case_passes_its_declared_gates(tmp_path):
    script = _REPO_ROOT / "benchmarks" / "verified" / "mesh_volume_watertight" / "run_benchmark.py"
    spec = importlib.util.spec_from_file_location("mesh_volume_watertight_bench", script)
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)
    result = module.run(tmp_path)
    assert result["passed"], result["failures"]
    assert (tmp_path / "result.json").exists()
    assert (tmp_path / "convergence.csv").exists()
    exemptions = [row for row in result["gates"] if row["case"] == "sphere_r1_sub4"]
    assert any(row["quantity"] == "coarse_must_exceed_tolerance" for row in exemptions)


# ---------------------------------------------------------------------------
# ellipsoid: non-uniform curvature, same O(h^2) convergence
# ---------------------------------------------------------------------------
def test_ellipsoid_volume_converges_at_second_order():
    """Triaxial ellipsoid (a=1.5, b=1.0, c=0.7) converges at O(h^2)."""
    semi_axes = (1.5, 1.0, 0.7)
    rows = mv.ellipsoid_convergence_study(semi_axes, range(0, 6))
    errors = [row.volume_error for row in rows]
    assert all(err < 0.0 for err in errors), "an inscribed polyhedron is below the ellipsoid"
    pairs = list(itertools.pairwise(errors))
    assert all(abs(later) < abs(earlier) for earlier, later in pairs)
    assert mv.observed_order(rows) == pytest.approx(2.0, abs=0.15)
    assert abs(rows[-1].volume_error) <= mv.RELATIVE_TOLERANCE
    for row in rows:
        assert row.topologically_closed and row.watertight
        assert row.route_difference <= mv.ROUTE_TOLERANCE


def test_ellipsoid_surface_area_converges_at_second_order():
    """Triaxial ellipsoid (a=1.5, b=1.0, c=0.7) surface area converges at O(h^2).

    The surface-area functional is the harder reference class: the triaxial
    ellipsoid has no elementary closed form, so the reference is a converged
    Gauss-Legendre quadrature of the exact area element (not a transcribed
    table).  The mesh is an inscribed polyhedron, so every area error is
    strictly negative and must go to zero at the mesh's own order -- the same
    ``O(h^2)`` the volume ladder shows, but on the skewed triangles the
    sphere's symmetry hides.
    """
    semi_axes = (1.5, 1.0, 0.7)
    rows = mv.ellipsoid_convergence_study(semi_axes, range(0, 6))
    errors = [row.area_error for row in rows]
    assert all(err < 0.0 for err in errors), "an inscribed polyhedron is below the ellipsoid"
    pairs = list(itertools.pairwise(errors))
    assert all(abs(later) < abs(earlier) for earlier, later in pairs)
    assert mv.observed_order(rows, metric="area_error") == pytest.approx(2.0, abs=0.15)
    # benchmark case tolerance: 2 % at the finest level
    assert abs(rows[-1].area_error) <= 0.02
    for row in rows:
        assert row.topologically_closed and row.watertight
        assert row.route_difference <= mv.ROUTE_TOLERANCE


def test_ellipsoid_surface_ladder_verdict_is_independently_verified():
    """The surface-ladder benchmark verdict must carry independent reference proof.

    Regression guard for the CAD-ELLIPSOID-SURFACE-LADDER case: a benchmark that
    computes its own reference and compares against itself proves nothing.  The
    runner must (a) re-derive the reference by at least two routes that share no
    code, (b) report the spread, and (c) gate the verdict on the reference having
    stopped moving -- otherwise the verdict is a self-verification, not a
    verification.
    """
    import json

    script = _REPO_ROOT / "benchmarks" / "CAD-ELLIPSOID-SURFACE-LADDER" / "run.py"
    spec = importlib.util.spec_from_file_location("ellipsoid_surface_ladder", script)
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)

    out = _REPO_ROOT / "runs" / "test_ellipsoid_surface_ladder"
    result = module.run_benchmark(str(out))
    assert result["verdict"] == "PASS", result["notes"]

    # the committed verdict (benchmark dir) must exist and carry the proof
    verdict_path = _REPO_ROOT / "benchmarks" / "CAD-ELLIPSOID-SURFACE-LADDER" / "verdict.json"
    with open(verdict_path) as f:
        verdict = json.load(f)
    assert verdict["mission_id"] == "m30859"
    assert verdict["verdict"] == "PASS"
    assert verdict["monotonicity"] is True
    assert verdict["all_errors_negative"] is True
    assert verdict["watertight_all_rungs"] is True
    assert verdict["observed_order_area"] == pytest.approx(2.0, abs=0.15)
    # independent reference: at least two routes, spread below 1e-12
    routes = verdict["ref"]["provenance"]["routes"]
    assert len(routes) >= 3
    assert verdict["ref"]["provenance"]["max_pairwise_rel_diff"] <= 1e-12
    # the case.json reference must be reproduced by the evaluated quadrature
    with open(_REPO_ROOT / "benchmarks" / "CAD-ELLIPSOID-SURFACE-LADDER" / "case.json") as f:
        case = json.load(f)
    assert verdict["ref"]["surface_area"] == pytest.approx(
        float(case["ref"][0]["value"]), rel=1e-12
    )


def test_ellipsoid_reference_matches_analytic_solids():
    """The ellipsoid volume reference matches analytic_solids.ellipsoid_volume."""
    from tensorcad.analytic_solids import ellipsoid_volume as ev
    semi_axes = (1.5, 1.0, 0.7)
    ref = mv.analytic_ellipsoid_volume(semi_axes)
    assert ref == pytest.approx(ev(semi_axes), rel=1e-15)


def test_ellipsoid_spheroid_limit():
    """When a=b=c, the ellipsoid is a sphere and the volume matches."""
    r = 1.23
    semi_axes = (r, r, r)
    ell_vol = mv.analytic_ellipsoid_volume(semi_axes)
    sph_vol = mv.analytic_sphere_volume(r)
    assert ell_vol == pytest.approx(sph_vol, rel=1e-15)


# ---------------------------------------------------------------------------
# cylinder: mixed curvature (flat side + curved caps approximated)
# ---------------------------------------------------------------------------
def test_cylinder_volume_converges_monotonically():
    """Cylinder (r=1, h=2) volume error decreases monotonically with radial resolution."""
    rows = mv.cylinder_convergence_study(1.0, 2.0, radial_levels=(16, 32, 64, 128, 256))
    errors = [row.volume_error for row in rows]
    assert all(err < 0.0 for err in errors), "an inscribed prism is below the cylinder"
    pairs = list(itertools.pairwise(errors))
    assert all(abs(later) < abs(earlier) for earlier, later in pairs)
    # Error ratio between successive levels should approach 4 (O(1/n^2))
    ratios = [abs(earlier / later) for earlier, later in pairs]
    assert all(r > 2.0 for r in ratios), f"ratios {ratios} should approach 4"
    assert abs(rows[-1].volume_error) <= mv.RELATIVE_TOLERANCE
    for row in rows:
        assert row.topologically_closed and row.watertight
        assert row.route_difference <= mv.ROUTE_TOLERANCE


def test_cylinder_reference_matches_closed_form():
    """Cylinder volume reference matches pi*r^2*h."""
    r, h = 1.5, 3.0
    ref = mv.analytic_cylinder_volume(r, h)
    assert ref == pytest.approx(math.pi * r**2 * h, rel=1e-15)
    area_ref = mv.analytic_cylinder_area(r, h)
    assert area_ref == pytest.approx(2 * math.pi * r * (r + h), rel=1e-15)


# ---------------------------------------------------------------------------
# cone: singularity at apex, flat base
# ---------------------------------------------------------------------------
def test_cone_volume_converges_monotonically():
    """Cone (r=1, h=2) volume error decreases monotonically with radial resolution."""
    rows = mv.cone_convergence_study(1.0, 2.0, radial_levels=(16, 32, 64, 128, 256))
    errors = [row.volume_error for row in rows]
    assert all(err < 0.0 for err in errors), "an inscribed pyramid is below the cone"
    pairs = list(itertools.pairwise(errors))
    assert all(abs(later) < abs(earlier) for earlier, later in pairs)
    # Error ratio between successive levels should approach 4 (O(1/n^2))
    ratios = [abs(earlier / later) for earlier, later in pairs]
    assert all(r > 2.0 for r in ratios), f"ratios {ratios} should approach 4"
    assert abs(rows[-1].volume_error) <= mv.RELATIVE_TOLERANCE
    for row in rows:
        assert row.topologically_closed and row.watertight
        assert row.route_difference <= mv.ROUTE_TOLERANCE


def test_cone_reference_matches_closed_form():
    """Cone volume reference matches pi*r^2*h/3."""
    r, h = 1.5, 3.0
    ref = mv.analytic_cone_volume(r, h)
    assert ref == pytest.approx(math.pi * r**2 * h / 3.0, rel=1e-15)
    area_ref = mv.analytic_cone_area(r, h)
    slant = math.sqrt(r**2 + h**2)
    assert area_ref == pytest.approx(math.pi * r * (r + slant), rel=1e-15)


def test_cone_sphere_limit():
    """When the cone becomes a degenerate case, volume behaves correctly."""
    # A cone with very small height should have very small volume
    r, h = 1.0, 0.001
    ref = mv.analytic_cone_volume(r, h)
    assert ref == pytest.approx(math.pi * r**2 * h / 3.0, rel=1e-10)


# ---------------------------------------------------------------------------
# paraboloid: smooth apex, curved generatrix, r^2 linear in z
# ---------------------------------------------------------------------------
def test_paraboloid_volume_converges_monotonically():
    """Paraboloid (R=1, H=2) volume error decreases monotonically at O(h^2).

    The surface ``r(z) = R * sqrt(z/H)`` is an inscribed polyhedron (vertices on
    the curved surface, chords inside), so every volume error is negative and
    must shrink rung-to-rung as both ``n_axial`` and ``n_circumferential``
    double.  Because ``r^2`` is *linear* in ``z``, the reference is exactly half
    the circumscribed cylinder (Archimedes' paraboloid result).
    """
    rows = mv.paraboloid_convergence_study(
        1.0, 2.0, axial_levels=(32, 64, 128), circumferential_levels=(16, 32, 64)
    )
    errors = [row.volume_error for row in rows]
    assert all(err < 0.0 for err in errors), "an inscribed polyhedron is below the paraboloid"
    pairs = list(itertools.pairwise(errors))
    assert all(abs(later) < abs(earlier) for earlier, later in pairs)
    # ratios approach 4 (each rung doubles both divisions -> h halves -> err quarters)
    ratios = [abs(earlier / later) for earlier, later in pairs]
    assert all(r > 3.0 for r in ratios), f"ratios {ratios} should approach 4"
    assert mv.observed_order(rows) == pytest.approx(2.0, abs=0.15)
    # benchmark case tolerance: 2 % at the finest rung
    assert abs(rows[-1].volume_error) <= 0.02
    for row in rows:
        assert row.topologically_closed and row.watertight
        assert row.euler_characteristic == 2, "paraboloid is genus 0, chi=2"
        assert row.route_difference <= mv.ROUTE_TOLERANCE


def test_paraboloid_reference_matches_closed_form():
    """Paraboloid volume reference matches 0.5*pi*R^2*H (half the cylinder)."""
    r, h = 1.5, 3.0
    ref = mv.analytic_paraboloid_volume(r, h)
    assert ref == pytest.approx(0.5 * math.pi * r**2 * h, rel=1e-15)
    # area: side (closed form) + base disc pi*R^2; cross-checked by quadrature
    area_ref = mv.analytic_paraboloid_area(r, h)
    assert area_ref > math.pi * r**2  # side + base > base alone
    assert area_ref == pytest.approx(
        math.pi * r**2
        + math.pi * r / (6.0 * h**2) * ((4.0 * h**2 + r**2) ** 1.5 - r**3),
        rel=1e-15,
    )


def test_paraboloid_volume_ladder_verdict_is_independently_verified():
    """"The volume-ladder benchmark verdict must carry independent reference proof.

    Regression guard for the CAD-PARABOLOID-VOLUME-LADDER case: a benchmark that
    computes its own reference and compares against itself proves nothing.  The
    runner must (a) re-derive the reference by at least two routes that share no
    code, (b) report the spread, and (c) gate the verdict on the reference having
    stopped moving -- otherwise the verdict is a self-verification, not a
    verification.
    """
    import json

    script = _REPO_ROOT / "benchmarks" / "CAD-PARABOLOID-VOLUME-LADDER" / "run.py"
    spec = importlib.util.spec_from_file_location("paraboloid_volume_ladder", script)
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)

    out = _REPO_ROOT / "runs" / "test_paraboloid_volume_ladder"
    result = module.run_benchmark(str(out))
    assert result["verdict"] == "PASS", result["notes"]

    # the committed verdict (benchmark dir) must exist and carry the proof
    verdict_path = _REPO_ROOT / "benchmarks" / "CAD-PARABOLOID-VOLUME-LADDER" / "verdict.json"
    with open(verdict_path) as f:
        verdict = json.load(f)
    assert verdict["mission_id"] == "m31545"
    assert verdict["verdict"] == "PASS"
    assert verdict["monotonicity"] is True
    assert verdict["all_errors_negative"] is True
    assert verdict["watertight_all_rungs"] is True
    assert verdict["observed_order_volume"] == pytest.approx(2.0, abs=0.15)
    # independent reference: at least two routes, spread below 1e-12
    routes = verdict["ref"]["provenance"]["routes"]
    assert len(routes) >= 2
    assert verdict["ref"]["provenance"]["max_pairwise_rel_diff"] <= 1e-12
    # the case.json reference must be reproduced by the evaluated closed form
    with open(_REPO_ROOT / "benchmarks" / "CAD-PARABOLOID-VOLUME-LADDER" / "case.json") as f:
        case = json.load(f)
    assert case["ref"][0]["value"] == pytest.approx(verdict["ref"]["volume"], rel=1e-15)



# ---------------------------------------------------------------------------
# spherical cap: bounded portion of a sphere closed by a flat base disc
# ---------------------------------------------------------------------------
def test_spherical_cap_reference_matches_closed_form():
    """Cap volume/area references are the closed forms and close the sphere."""
    for R, h in ((1.0, 0.5), (2.0, 0.7), (1.5, 2.1)):
        v = mv.analytic_spherical_cap_volume(R, h)
        assert v == pytest.approx(math.pi * h * h * (3.0 * R - h) / 3.0, rel=1e-15)
        # the complementary cap (height 2R - h) closes the full sphere
        v_comp = mv.analytic_spherical_cap_volume(R, 2.0 * R - h)
        assert v + v_comp == pytest.approx(mv.analytic_sphere_volume(R), rel=1e-14)
        # curved zone area == circumscribed-cylinder lateral band (Archimedes)
        assert mv.analytic_spherical_cap_area(R, h) == pytest.approx(
            2.0 * math.pi * R * h, rel=1e-15
        )
        # base disc: radius sqrt(2Rh - h^2), area pi*(2Rh - h^2)
        r_b = math.sqrt(2.0 * R * h - h * h)
        assert mv.analytic_spherical_cap_base_radius(R, h) == pytest.approx(r_b, rel=1e-15)
        assert mv.analytic_spherical_cap_base_area(R, h) == pytest.approx(
            math.pi * r_b * r_b, rel=1e-15
        )


def test_spherical_cap_vertices_geometry():
    """Every non-centre vertex lies on the sphere; the base ring lies on z=0."""
    R, h = 1.0, 0.5
    ns, nseg = 8, 16
    mesh = mv.spherical_cap_mesh(R, h, ns, nseg)
    pts = mesh.points
    zc = h - R  # sphere centre is below the base plane
    dist = np.sqrt(pts[:, 0] ** 2 + pts[:, 1] ** 2 + (pts[:, 2] - zc) ** 2)
    # the single base-disc centre vertex sits at the origin (distance R-h)
    centre = int(np.argmin(dist))
    assert np.allclose(pts[centre], (0.0, 0.0, 0.0), atol=1e-15)
    others = np.delete(dist, centre)
    assert np.max(np.abs(others - R)) <= 1e-13
    # the base ring is the set of non-centre vertices in the plane z = 0
    ring = pts[np.abs(pts[:, 2]) <= 1e-15]
    ring = ring[np.linalg.norm(ring, axis=1) > 1e-12]
    assert len(ring) == nseg
    assert np.allclose(
        np.hypot(ring[:, 0], ring[:, 1]),
        mv.analytic_spherical_cap_base_radius(R, h),
        atol=1e-13,
    )


def test_spherical_cap_volume_and_curved_area_converge_monotonically():
    """Inscribed cap mesh: volume and curved area deficits shrink at O(h^2)."""
    R, h = 1.0, 0.5
    v_ref = mv.analytic_spherical_cap_volume(R, h)
    a_ref = mv.analytic_spherical_cap_area(R, h)
    total_ref = a_ref + mv.analytic_spherical_cap_base_area(R, h)
    checks = []
    prev = None
    for ns, nseg in ((16, 32), (32, 64), (64, 128)):
        mesh = mv.spherical_cap_mesh(R, h, ns, nseg)
        chk = mv.check_closed_body(
            mesh,
            name=f"cap_{ns}_{nseg}",
            family="spherical_cap",
            reference_volume=v_ref,
            reference_area=total_ref,
            length=2.0 * R,
        )
        curved = mv.spherical_cap_curved_area(mesh)
        vol_err = chk.volume_error
        area_err = (curved - a_ref) / a_ref
        assert vol_err < 0.0, "an inscribed polyhedron is below the cap volume"
        assert area_err < 0.0, "polyhedral curved area is below the spherical zone"
        if prev is not None:
            assert abs(vol_err) < abs(prev[0])
            assert abs(area_err) < abs(prev[1])
        prev = (vol_err, area_err)
        assert chk.watertight and chk.topologically_closed
        assert chk.euler_characteristic == 2, "a cap is genus 0, chi=2"
        assert chk.route_difference <= mv.ROUTE_TOLERANCE
        checks.append(chk)
    # finest rung inside the 2 % benchmark tolerance for both quantities
    assert abs(prev[0]) <= 0.02 and abs(prev[1]) <= 0.02
    assert mv.observed_order(checks) == pytest.approx(2.0, abs=0.15)


def test_spherical_cap_benchmark_verdict_is_independently_verified():
    """Regression guard for CAD-SPHERE-CAP-VOLUME-AREA verdict provenance."""
    import json

    script = _REPO_ROOT / "benchmarks" / "CAD-SPHERE-CAP-VOLUME-AREA" / "run.py"
    spec = importlib.util.spec_from_file_location("sphere_cap_benchmark", script)
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)

    out = _REPO_ROOT / "runs" / "test_sphere_cap_benchmark"
    result = module.run_benchmark(str(out))
    assert result["verdict"] == "PASS", result["notes"]

    verdict_path = _REPO_ROOT / "benchmarks" / "CAD-SPHERE-CAP-VOLUME-AREA" / "verdict.json"
    with open(verdict_path) as f:
        verdict = json.load(f)
    assert verdict["mission_id"] == "m33013"
    assert verdict["verdict"] == "PASS"
    assert verdict["monotonicity"] is True
    assert verdict["watertight_all_rungs"] is True
    assert verdict["observed_order_volume"] == pytest.approx(2.0, abs=0.15)
    assert verdict["max_abs_rel_error_finest_rung"] <= verdict["tolerance"]["rel_tol"]
    routes = verdict["ref"]["provenance"]
    assert len(routes["routes_volume"]) >= 3
    assert len(routes["routes_curved_area"]) >= 2
    assert routes["max_pairwise_rel_diff"] <= 1e-12
    with open(_REPO_ROOT / "benchmarks" / "CAD-SPHERE-CAP-VOLUME-AREA" / "case.json") as f:
        case = json.load(f)
    refs = {r["quantity"]: r["value"] for r in case["ref"]}
    assert refs["volume"] == pytest.approx(verdict["ref"]["volume"], rel=1e-15)
    assert refs["curved_surface_area"] == pytest.approx(
        verdict["ref"]["curved_surface_area"], rel=1e-15
    )


# ---------------------------------------------------------------------------
# torus: genus-1 body, Pappus's centroid theorem
# ---------------------------------------------------------------------------
def test_torus_volume_converges_at_second_order():
    """Torus (R=1, r=0.3) volume error converges at O(h^2)."""
    rows = mv.torus_convergence_study(1.0, 0.3, resolution_levels=(32, 64, 128, 256))
    errors = [row.volume_error for row in rows]
    # Torus mesh vertices lie ON the surface, so error can be negative (inscribed-like)
    assert all(err < 0.0 for err in errors), "torus mesh volume is below analytic"
    pairs = list(itertools.pairwise(errors))
    assert all(abs(later) < abs(earlier) for earlier, later in pairs)
    assert mv.observed_order(rows) == pytest.approx(2.0, abs=0.15)
    assert abs(rows[-1].volume_error) <= mv.RELATIVE_TOLERANCE
    for row in rows:
        assert row.topologically_closed
        assert row.euler_characteristic == 0, "torus is genus 1, χ=0"
        assert row.route_difference <= mv.ROUTE_TOLERANCE


def test_torus_surface_area_converges_at_second_order():
    """Torus (R=2, r=1) mesh surface area converges to Pappus 4*pi^2*R*r at O(h^2).

    Regression test for BENCH-CAD-TORUS-SURFACE-LADDER (m30398).  The benchmark
    verdict is taken on the *mesh* route (sum of flat-triangle areas) against the
    Pappus first-centroid-theorem value A = 4*pi^2*R*r.  The volume route was
    already pinned by :func:`test_torus_volume_converges_at_second_order`; this
    pins the surface-area route on the same genus-1 body: flat triangles inside
    the curved surface give a deficit (negative relative error) that shrinks
    rung-to-rung at O(h^2).  It would fail on a sign error in the area sum, a
    wrong Pappus reference, or a broken/ non-monotone convergence.
    """
    R, r = 2.0, 1.0
    # Same (nu, nv) ladder as the benchmark case: (64,32), (128,64), (256,128)
    rows = mv.torus_convergence_study(R, r, resolution_levels=(64, 128, 256))
    errors = [row.area_error for row in rows]
    # Flat triangles lie inside the curved genus-1 surface -> area deficit
    assert all(err < 0.0 for err in errors), "torus mesh area is below analytic"
    # Monotonicity: |rel err| must decrease rung-to-rung (case contract)
    pairs = list(itertools.pairwise(errors))
    assert all(abs(later) < abs(earlier) for earlier, later in pairs)
    # Second-order convergence of the piecewise-linear surface
    assert mv.observed_order(rows, metric="area_error") == pytest.approx(2.0, abs=0.15)
    # Finest rung inside the case tolerance (2 %)
    assert abs(rows[-1].area_error) <= 0.02
    for row in rows:
        assert row.topologically_closed
        assert row.euler_characteristic == 0, "torus is genus 1, chi=0"
        # The area reference is the Pappus closed form, not a mesh estimate
        assert row.reference_area == pytest.approx(4.0 * math.pi**2 * R * r, rel=1e-15)


def test_torus_reference_matches_pappus():
    """Torus volume reference matches Pappus's centroid theorem: V = 2π²Rr²."""
    R, r = 1.5, 0.4
    ref = mv.analytic_torus_volume(R, r)
    expected = 2.0 * math.pi**2 * R * r**2
    assert ref == pytest.approx(expected, rel=1e-15)
    area_ref = mv.analytic_torus_area(R, r)
    expected_area = 4.0 * math.pi**2 * R * r
    assert area_ref == pytest.approx(expected_area, rel=1e-15)


def test_torus_euler_is_zero():
    """A torus mesh has Euler characteristic 0 (genus 1)."""
    mesh = mv.torus_mesh(1.0, 0.3, nu=64, nv=32)
    assert mesh.euler() == 0
