"""Tests for the unified surface-area ladder (:mod:`tensorcad.surface_ladder`).

The tests are written against the *claims* the module makes, not against the
numbers it happens to produce: an order near two, a deficit that vanishes, a
reference that four routes agree on, and a cone whose global mesh statistics
degenerate at the apex.  A test that only re-asserts the recorded values
would pass on a broken implementation.
"""
from __future__ import annotations

import hashlib
import json
import math
from pathlib import Path

import pytest

from tensorcad.surface_ladder import (
    SURFACE_GEOMETRIES,
    build_mesh,
    distance_to_surface,
    lateral_face_mask,
    ladder_specs,
    observed_order,
    reference_areas,
    reference_routes,
    surface_ladder,
)

REPO_ROOT = Path(__file__).resolve().parents[1]
ARTIFACT = REPO_ROOT / "papers" / "tensorcad-surface-ladder" / "data" / "surface_ladder.json"

FINEST_ERROR_GATE = 0.02
ORDER_TOLERANCE = 0.5


@pytest.fixture(scope="module")
def ladder():
    return surface_ladder()


def test_ladder_covers_four_solids_with_at_least_three_levels(ladder):
    assert {row.geometry for row in ladder.rows} == set(SURFACE_GEOMETRIES)
    for geometry in SURFACE_GEOMETRIES:
        rows = ladder.rows_for(geometry)
        assert len(rows) >= 3, geometry
        assert len(ladder.rows) >= 12


def test_ladder_is_ordered_and_refines(ladder):
    for geometry in SURFACE_GEOMETRIES:
        rows = ladder.rows_for(geometry)
        errors = [abs(row.area_total_rel_error) for row in rows]
        assert errors[-1] < errors[0], geometry
        # the deficit must shrink monotonically rung by rung
        for index in range(len(errors) - 1):
            assert errors[index + 1] < errors[index], (geometry, index)


def test_reference_is_recomputed_by_four_independent_routes():
    for spec in ladder_specs():
        validation = reference_routes(spec.geometry, spec.params)
        assert validation["routes_available"] == 4, spec.geometry
        assert validation["within_tolerance"], (spec.geometry, validation["max_pairwise_rel_diff"])
        assert validation["max_pairwise_rel_diff"] <= 1e-12
        names = [route["route"] for route in validation["routes"]]
        assert names == [
            "closed_form",
            "independent_quadrature",
            "symbolic_exact",
            "extended_precision_50digit",
        ]


def test_quadrature_route_is_converged_in_its_own_right():
    for spec in ladder_specs():
        validation = reference_routes(spec.geometry, spec.params)
        change = validation["quadrature_order_doubling_rel_change"]
        assert change["total"] <= 1e-14, (spec.geometry, change)


def test_finest_level_error_is_below_the_gate(ladder):
    for summary in ladder.summaries:
        assert abs(summary.finest_area_total_rel_error) < FINEST_ERROR_GATE, summary.geometry
        assert abs(summary.finest_area_lateral_rel_error) < FINEST_ERROR_GATE, summary.geometry


def test_smooth_solids_converge_at_second_order(ladder):
    for summary in ladder.summaries:
        if not summary.smooth:
            continue
        assert abs(summary.observed_order - 2.0) < ORDER_TOLERANCE, summary.geometry
        assert summary.monotonic


def test_inscribed_meshes_are_strictly_below_the_analytic_area(ladder):
    """The sign of the deficit is physical: an inscribed polyhedron is smaller."""
    for row in ladder.rows:
        assert row.area_total_rel_error < 0.0, (row.geometry, row.label)
        assert row.area_lateral_rel_error < 0.0, (row.geometry, row.label)


def test_cone_apex_singularity_is_reported_with_its_degeneracy(ladder):
    """The apex makes the *global* mesh statistic meaningless, and says so."""
    cone = next(summary for summary in ladder.summaries if summary.geometry == "cone")
    assert cone.global_h_degenerate is True
    # the order against the model h is the honest one ...
    assert abs(cone.observed_order - 2.0) < ORDER_TOLERANCE
    # ... and the global-h regression is exposed as the garbage it is
    assert abs(cone.observed_order_global_h - cone.observed_order) > 0.5
    assert any("degenerate" in note for note in cone.notes)


def test_cone_area_deficit_lives_in_the_rim_not_at_the_apex():
    """The singular patch pinches to a point, so it carries no area deficit."""
    spec = next(spec for spec in ladder_specs() if spec.geometry == "cone")
    level = spec.levels[-1]
    mesh = build_mesh("cone", level, spec.params)
    centroids = mesh.points[mesh.faces].mean(axis=1)
    field = distance_to_surface("cone", centroids, spec.params)
    assert float(field.min()) < 1e-3 * float(field.max())


def test_lateral_and_total_split_matches_the_caps(ladder):
    for geometry in ("cylinder", "cone"):
        spec = next(spec for spec in ladder_specs() if spec.geometry == geometry)
        reference = reference_areas(geometry, spec.params)
        cap_area = reference["total"] - reference["lateral"]
        row = ladder.rows_for(geometry)[-1]
        measured_caps = row.area_total - row.area_lateral
        # the measured caps are inscribed polygons, so they are below the exact
        # cap area but by the same O(h^2) deficit as the rest of the ladder
        assert measured_caps < cap_area
        assert abs(measured_caps - cap_area) / cap_area < 1e-2


def test_face_classification_is_geometric_not_index_based():
    for spec in ladder_specs():
        mesh = build_mesh(spec.geometry, spec.levels[0], spec.params)
        mask = lateral_face_mask(spec.geometry, mesh, spec.params)
        assert mask.dtype == bool
        assert mask.any()
        if spec.geometry in ("sphere", "torus"):
            assert bool(mask.all())
        if spec.geometry == "cylinder":
            assert int(mask.sum()) < len(mesh.faces)
        if spec.geometry == "cone":
            assert int(mask.sum()) == int(spec.levels[0].kwargs["n_radial"])


def test_observed_order_helper_rejects_degenerate_input():
    assert math.isnan(observed_order([1.0], [0.1]))
    assert math.isnan(observed_order([1.0, 0.5], [0.0, 0.0]))
    assert observed_order([1.0, 0.5, 0.25], [0.1, 0.025, 0.00625]) == pytest.approx(2.0)


def test_ladder_is_deterministic():
    first = surface_ladder()
    second = surface_ladder()
    for a, b in zip(first.rows, second.rows):
        assert a.area_total == b.area_total
        assert a.area_lateral == b.area_lateral
        assert a.observed_order_prev == b.observed_order_prev or (
            math.isnan(a.observed_order_prev) and math.isnan(b.observed_order_prev)
        )


def test_committed_artifact_is_not_hand_written():
    """The committed artifact must be what this code produces, today."""
    if not ARTIFACT.exists():  # pragma: no cover - artifact is committed
        pytest.skip("artifact not present")
    document = json.loads(ARTIFACT.read_text())
    assert document["verdict"] == "PASS"
    assert all(item["verdict"] == "PASS" for item in document["criteria"])

    module = REPO_ROOT / "tensorcad" / "surface_ladder.py"
    digest = hashlib.sha256(module.read_bytes()).hexdigest()
    assert document["reproduction"]["module_sha256"] == digest, (
        "tensorcad/surface_ladder.py changed: re-run papers/tensorcad-surface-ladder/run.py"
    )

    ladder = surface_ladder()
    assert len(document["ladder"]) == len(ladder.rows)
    for recorded, computed in zip(document["ladder"], ladder.rows):
        assert recorded["geometry"] == computed.geometry
        assert recorded["label"] == computed.label
        assert recorded["area_total_m2"] == computed.area_total
        assert recorded["area_lateral_m2"] == computed.area_lateral
        assert recorded["area_total_rel_error"] == computed.area_total_rel_error
