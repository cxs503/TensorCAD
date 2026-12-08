"""Extraction must respect a limited field domain, not invent outside geometry."""
from __future__ import annotations

import numpy as np
import pytest

from tensorcad.geometry import BoundingBox
from tensorcad.geometry_field import FieldError, GeometryField, SphereField, to_mesh
from tensorcad.neural.extract import ExtractionError, extract_surface, sample_grid


class LimitedSphere(GeometryField):
    kind = "bounded_test_oracle"

    def __init__(self, radius=0.4):
        self.radius = radius
        self.domain = BoundingBox((-0.73, -0.81, -0.69), (0.91, 0.79, 0.83))
        self.queries = []

    def bounds(self):
        return BoundingBox((-self.radius,) * 3, (self.radius,) * 3)

    def validity_bounds(self):
        return self.domain

    def numpy_callable(self):
        def evaluate(points):
            points = np.asarray(points)
            assert np.all(points >= self.domain.minimum), "out-of-domain query below minimum"
            assert np.all(points <= self.domain.maximum), "out-of-domain query above maximum"
            self.queries.append(points.copy())
            return np.linalg.norm(points, axis=1) - self.radius

        return evaluate


def test_to_mesh_never_queries_outside_validity_domain_even_with_large_margin():
    field = LimitedSphere()
    sampled = to_mesh(field, (17, 18, 19), margin=20)
    queried = np.concatenate(field.queries)
    assert len(queried) == 18 * 19 * 20
    np.testing.assert_array_equal(queried.min(axis=0), field.domain.minimum)
    np.testing.assert_array_equal(queried.max(axis=0), field.domain.maximum)
    assert sampled.report.watertight
    assert sampled.report.euler_characteristic == 2
    assert sampled.report.signed_volume > 0
    assert field.metadata()["validity_bounds"]["min"] == list(field.domain.minimum)


def test_surface_crossing_validity_boundary_is_rejected_without_capping():
    field = LimitedSphere(radius=0.85)
    with pytest.raises(FieldError, match="domain boundary"):
        to_mesh(field, (14, 16, 18))
    assert field.queries, "the actual grid must have been evaluated"


@pytest.mark.parametrize("side_value", [0.0, -0.01, float("nan")])
def test_every_actual_boundary_grid_point_is_checked(side_value):
    def field(points):
        values = np.linalg.norm(points, axis=1) - 0.4
        # One non-corner boundary point: a six-corners-only check would miss it.
        bad = np.all(points == [1.0, 0.25, -0.5], axis=1)
        assert np.count_nonzero(bad) == 1
        values[bad] = side_value
        return values

    with pytest.raises(ExtractionError, match=r"boundary|non-finite"):
        extract_surface(field, (-1.0,) * 3, (1.0,) * 3, 8,
                        margin=0, require_positive_boundary=True)


def test_small_positive_boundary_values_are_not_flipped_after_validation():
    def field(points):
        values = np.linalg.norm(points, axis=1) - 0.4
        boundary = np.any(np.abs(points) == 1.0, axis=1)
        values[boundary] = 1e-14
        return values

    points, values, counts = sample_grid(field, (-1.0,) * 3, (1.0,) * 3, 8,
                                        margin=0, require_positive_boundary=True)
    boundary = np.any(np.abs(points) == 1.0, axis=1)
    assert counts == (9, 9, 9)
    assert np.all(values[boundary] > 0)


def test_existing_analytic_field_keeps_padding_and_no_validity_limit():
    field = SphereField(radius=0.5)
    assert field.validity_bounds() is None
    assert "validity_bounds" not in field.metadata()
    sampled = to_mesh(field, 24)
    assert sampled.report.watertight
    assert abs(sampled.report.signed_volume / (4 * np.pi * 0.5**3 / 3) - 1) < 0.02
