"""Crease sampling is checked against an independent analytic box."""
from __future__ import annotations

import numpy as np
import pytest

torch = pytest.importorskip("torch")
pytest.importorskip("safetensors")

from tensorcad.geometry import Mesh  # noqa: E402
from tensorcad.mesh_field import MeshSDFField  # noqa: E402
from tensorcad.neural.field import FieldConfig  # noqa: E402
from tensorcad.neural.mesh_fit import (  # noqa: E402
    _adjacent_surface_samples,
    _sharp_edges,
    _sharp_features,
    _training_samples,
    fit_mesh,
)
from tensorcad.neural_geometry import ObjectStore  # noqa: E402


def box() -> Mesh:
    vertices = ((0, 0, 0), (4, 0, 0), (4, 2, 0), (0, 2, 0),
                (0, 0, 1), (4, 0, 1), (4, 2, 1), (0, 2, 1))
    faces = ((0, 2, 1), (0, 3, 2), (4, 5, 6), (4, 6, 7),
             (0, 1, 5), (0, 5, 4), (1, 2, 6), (1, 6, 5),
             (2, 3, 7), (2, 7, 6), (3, 0, 4), (3, 4, 7))
    return Mesh(vertices, faces, coordinate_frame="analytic-box")


def test_coplanar_triangulation_diagonals_are_not_reference_creases():
    edges, lengths = _sharp_edges(box(), 30)
    assert edges.shape == (12, 2, 3)
    assert float(lengths.sum()) == pytest.approx(4 * (4 + 2 + 1))
    _, _, adjacent = _sharp_features(box(), 30)
    assert set(adjacent) == set(range(12))


def test_adjacent_face_samples_have_analytic_outward_normals_and_area_weights():
    # Choose only the top (area 8) and +x side (area 2); the sampler must keep
    # both the selected-face restriction and physical area probabilities.
    points, normals = _adjacent_surface_samples(
        box(), np.asarray([2, 3, 6, 7]), 4096, np.random.default_rng(163),
    )
    top = normals[:, 2] == 1.0
    side = normals[:, 0] == 1.0
    assert np.all(top ^ side)
    np.testing.assert_array_equal(normals[top], np.tile([0.0, 0.0, 1.0], (top.sum(), 1)))
    np.testing.assert_array_equal(normals[side], np.tile([1.0, 0.0, 0.0], (side.sum(), 1)))
    np.testing.assert_allclose(points[top, 2], 1.0, atol=1e-12)
    np.testing.assert_allclose(points[side, 0], 4.0, atol=1e-12)
    assert np.all(points >= -1e-12)
    assert np.all(points <= np.asarray([4.0, 2.0, 1.0]) + 1e-12)
    assert float(top.mean()) == pytest.approx(0.8, abs=0.025)

    def analytic_distance(query):
        q = np.abs(query - [2, 1, 0.5]) - [2, 1, 0.5]
        return np.linalg.norm(np.maximum(q, 0), axis=1) + np.minimum(np.max(q, axis=1), 0)

    np.testing.assert_allclose(analytic_distance(points), 0.0, atol=1e-12)
    assert np.all(analytic_distance(points + 1e-6 * normals) > 0.0)
    assert np.all(analytic_distance(points - 1e-6 * normals) < 0.0)


def test_crease_points_and_nearby_labels_match_analytic_box_distance():
    mesh = box()
    oracle = MeshSDFField(mesh, band=0.3)
    points, labels, weights, metadata = _training_samples(
        mesh, oracle, 1024, np.random.default_rng(71),
        np.asarray([-0.6, -0.6, -0.6]), np.asarray([4.6, 2.6, 1.6]), 0.3, 0.25, 30,
    )
    assert len(points) == len(labels) == len(weights) == 1024
    assert metadata["feature_samples"] == 256
    assert metadata["feature_face_samples"] == 64
    assert metadata["feature_adjacent_faces"] == 12
    edge_points = points[-256:-128]
    on_plane = np.isclose(edge_points, [0, 0, 0]) | np.isclose(edge_points, [4, 2, 1])
    assert np.all(on_plane.sum(axis=1) >= 2)
    face_points = points[-128:-64]
    face_on_plane = np.isclose(face_points, [0, 0, 0]) | np.isclose(face_points, [4, 2, 1])
    assert np.all(face_on_plane.sum(axis=1) == 1)
    np.testing.assert_array_equal(weights[-256:-128], 16.0)
    np.testing.assert_array_equal(weights[-128:-64], 8.0)
    np.testing.assert_array_equal(weights[-64:], 1.0)
    # Exact signed distance of an axis-aligned box, independent of triangle indexing.
    q = np.abs(points - [2, 1, 0.5]) - [2, 1, 0.5]
    expected = np.linalg.norm(np.maximum(q, 0), axis=1) + np.minimum(np.max(q, axis=1), 0)
    np.testing.assert_allclose(labels, np.clip(expected, -0.3, 0.3), atol=1e-12)


@pytest.mark.parametrize("fraction", [-0.1, 0.51, True, float("nan")])
def test_invalid_feature_budget_fails_before_training(tmp_path, fraction):
    with pytest.raises(ValueError, match="feature_fraction"):
        fit_mesh(tmp_path / "unused.ngo", box(), steps=1, feature_fraction=fraction)
    assert not (tmp_path / "unused.ngo").exists()


@pytest.mark.parametrize("weight", [-0.01, 1.01, True, float("nan")])
def test_invalid_normal_weight_fails_before_training(tmp_path, weight):
    with pytest.raises(ValueError, match="normal_loss_weight"):
        fit_mesh(tmp_path / "unused.ngo", box(), steps=1, normal_loss_weight=weight)
    assert not (tmp_path / "unused.ngo").exists()


@pytest.mark.parametrize("weight", [-0.01, 16.01, True, float("nan")])
def test_invalid_anchor_weight_fails_before_training(tmp_path, weight):
    with pytest.raises(ValueError, match="surface_anchor_weight"):
        fit_mesh(tmp_path / "unused.ngo", box(), steps=1, surface_anchor_weight=weight)
    assert not (tmp_path / "unused.ngo").exists()


def test_joint_surface_training_preserves_physical_scale_invariance(tmp_path):
    source = box()
    factor = 8.0
    scaled = Mesh(
        tuple(tuple(factor * value for value in point) for point in source.vertices),
        source.faces, units="m", coordinate_frame=source.coordinate_frame,
    )
    common = {
        "steps": 3, "seed": 111, "training_samples": 96, "validation_samples": 32,
        "surface_samples": 16, "batch": 32, "normal_loss_weight": 0.25,
        "config": FieldConfig(width=8, layers=1, bands=2),
    }
    original = fit_mesh(tmp_path / "original.ngo", source, **common)
    enlarged = fit_mesh(
        tmp_path / "enlarged.ngo", scaled, truncation_m=0.3 * factor,
        search_distance_m=0.15 * factor, **common,
    )
    assert enlarged.normalization.scale_m == pytest.approx(factor * original.normalization.scale_m)
    for name, parameter in original.model.state_dict().items():
        torch.testing.assert_close(parameter, enlarged.model.state_dict()[name], atol=1e-7, rtol=1e-6)
    first = ObjectStore(original.bundle).manifest().raw["training"]
    second = ObjectStore(enlarged.bundle).manifest().raw["training"]
    assert first["normal_loss_coefficient_normalized"] > 0
    assert first["normal_loss_coefficient_normalized"] == pytest.approx(
        second["normal_loss_coefficient_normalized"]
    )
    assert first["final_training_normal_mse"] == pytest.approx(second["final_training_normal_mse"])
    assert first["surface_anchor_weight"] == second["surface_anchor_weight"] == 4.0
    assert first["normal_feature_face_samples"] == second["normal_feature_face_samples"] == 24
    assert first["final_training_surface_anchor_mse_normalized"] > 0.0
    assert first["final_training_surface_anchor_mse_normalized"] == pytest.approx(
        second["final_training_surface_anchor_mse_normalized"]
    )
    assert original.metrics["final_objective_normalized"] == pytest.approx(
        original.metrics["final_weighted_mse_normalized"]
        + first["normal_loss_coefficient_normalized"] * first["final_training_normal_mse"]
        + first["surface_anchor_weight"] * first["final_training_surface_anchor_mse_normalized"]
    )


@pytest.mark.parametrize("supervision", ["normal", "anchor"])
def test_surface_loss_changes_optimizer_gradient_and_preserves_distance_metric(
    tmp_path, monkeypatch, supervision,
):
    captured = []
    original_step = torch.optim.Adam.step

    def capture_step(optimizer, *args, **kwargs):
        captured.append(torch.cat([
            parameter.grad.detach().flatten().clone()
            for group in optimizer.param_groups for parameter in group["params"]
            if parameter.grad is not None
        ]))
        return original_step(optimizer, *args, **kwargs)

    monkeypatch.setattr(torch.optim.Adam, "step", capture_step)
    common = {
        "steps": 1, "seed": 111, "training_samples": 96, "validation_samples": 32,
        "surface_samples": 16, "batch": 32, "config": FieldConfig(width=8, layers=1, bands=2),
    }
    distance_only = fit_mesh(
        tmp_path / "distance.ngo", box(), normal_loss_weight=0.0, surface_anchor_weight=0.0, **common
    )
    supervised = fit_mesh(
        tmp_path / "surface.ngo", box(), normal_loss_weight=0.25 if supervision == "normal" else 0.0,
        surface_anchor_weight=4.0 if supervision == "anchor" else 0.0, **common,
    )
    # The first update has the same initial weights and distance minibatch. Its
    # gradient must differ when either added surface objective backpropagates.
    assert len(captured) == 2
    assert float(torch.linalg.vector_norm(captured[1] - captured[0])) > 1e-7
    assert distance_only.metrics["final_weighted_mse_normalized"] == pytest.approx(
        supervised.metrics["final_weighted_mse_normalized"]
    )
    disabled = ObjectStore(distance_only.bundle).manifest().raw["training"]
    enabled = ObjectStore(supervised.bundle).manifest().raw["training"]
    assert disabled["normal_loss_coefficient_normalized"] == 0.0
    assert disabled["final_training_normal_mse"] is None
    assert disabled["surface_anchor_weight"] == 0.0
    assert disabled["final_training_surface_anchor_mse_normalized"] is None
    assert distance_only.metrics["final_objective_normalized"] == pytest.approx(
        distance_only.metrics["final_weighted_mse_normalized"]
    )
    if supervision == "normal":
        assert enabled["final_training_normal_mse"] > 0.0
        assert enabled["surface_anchor_weight"] == 0.0
        assert enabled["final_training_surface_anchor_mse_normalized"] is None
        extra_loss = enabled["normal_loss_coefficient_normalized"] * enabled["final_training_normal_mse"]
    else:
        assert enabled["normal_loss_coefficient_normalized"] == 0.0
        assert enabled["final_training_normal_mse"] is None
        assert enabled["final_training_surface_anchor_mse_normalized"] > 0.0
        extra_loss = (
            enabled["surface_anchor_weight"] * enabled["final_training_surface_anchor_mse_normalized"]
        )
    assert supervised.metrics["final_objective_normalized"] == pytest.approx(
        supervised.metrics["final_weighted_mse_normalized"] + extra_loss
    )
