"""Real tiny training plus independent coordinate, extraction and rejection tests."""
from __future__ import annotations

import numpy as np
import pytest

torch = pytest.importorskip("torch")
pytest.importorskip("safetensors")

from tensorcad.geometry import Mesh  # noqa: E402
from tensorcad.geometry_field import to_mesh  # noqa: E402
from tensorcad.neural.field import (  # noqa: E402
    ConditionalTSDF,
    FieldConfig,
    field_callable,
    gradient_callable,
    save_weights,
)
from tensorcad.neural.mesh_fit import (  # noqa: E402
    MeshFitTolerances,
    fit_mesh,
    measure_normal_roots,
)
from tensorcad.neural.objects import (  # noqa: E402
    NeuralObjectError,
    apply_dent_edit,
    build_field,
    extract_object,
    field_from_object,
)
from tensorcad.neural_geometry import (  # noqa: E402
    COMMITTED,
    ISOTROPIC_ARCHITECTURE_ID,
    IsotropicNormalization,
    Lineage,
    ObjectStore,
    PayloadRef,
    TransactionRecord,
    build_manifest,
    dumps_canonical,
)


def box(frame="test_xyz"):
    vertices = [
        (8, -2, 3), (12, -2, 3), (12, 2, 3), (8, 2, 3),
        (8, -2, 7), (12, -2, 7), (12, 2, 7), (8, 2, 7),
    ]
    faces = [
        (0, 2, 1), (0, 3, 2), (4, 5, 6), (4, 6, 7),
        (0, 1, 5), (0, 5, 4), (1, 2, 6), (1, 6, 5),
        (2, 3, 7), (2, 7, 6), (3, 0, 4), (3, 4, 7),
    ]
    return Mesh(tuple(vertices), tuple(faces), coordinate_frame=frame)


@pytest.fixture(scope="module")
def fitted(tmp_path_factory):
    return fit_mesh(
        tmp_path_factory.mktemp("mesh-fit") / "candidate.ngo", box(), steps=2,
        training_samples=96, validation_samples=48, surface_samples=32, batch=32, seed=18,
        config=FieldConfig(width=8, layers=1, bands=2),
        tolerance=MeshFitTolerances(
            field_mae_m=1e-12, normal_error_p95_m=1e-12,
            normal_error_max_m=1e-12, normal_coverage=1.0,
        ),
    )


def test_failed_fit_retains_real_weights_and_explicit_evidence(fitted):
    assert not fitted.passed
    manifest = ObjectStore(fitted.bundle).manifest()
    assert manifest.validation_status == "failed"
    assert manifest.raw["validation"]["solver_ready"] is False
    assert manifest.raw["validation"]["scope"] == "sampled_field_fit_only"
    assert manifest.raw["validation"]["failed_checks"]
    assert manifest.weights.sha256 == fitted.weights_sha256
    assert manifest.raw["training"]["source_sha256"] == fitted.source_sha256
    assert manifest.raw["training"]["steps_completed"] == 2


def test_reload_si_values_gradients_and_scalar_zero(fitted):
    field = field_from_object(fitted.bundle)
    points = np.asarray([[10.1, 0.2, 5.3], [8.5, -1.2, 3.8]])
    center = np.asarray(fitted.normalization.center_m)
    scale = fitted.normalization.scale_m
    local = (points - center) / scale
    expected = scale * field_callable(fitted.model, 0.0)(local)
    gradients = gradient_callable(fitted.model, 0.0)(local)
    assert field.signed_distance(points) == pytest.approx(expected, abs=1e-7)
    assert np.asarray(field.gradient(points)) == pytest.approx(gradients, abs=1e-7)
    manifest = ObjectStore(fitted.bundle).manifest()
    loaded_callable = build_field(manifest, fitted.bundle / manifest.weights.path)
    assert loaded_callable(points) == pytest.approx(expected, abs=1e-7)
    assert field.coordinate_frame == "test_xyz"
    assert field.units == "m"
    assert field.state() == {}
    assert field.parameters()["conditioning_value"] == 0.0
    with pytest.raises(ValueError, match="no conditioned"):
        field.with_state(radius=0.5)
    with pytest.raises(NeuralObjectError, match="radius-conditioned"):
        apply_dent_edit(fitted.bundle, depth=0.01, sigma=0.2, steps=1)


def test_fit_does_not_replace_existing_candidate(fitted):
    before = (fitted.bundle / "manifest.json").read_bytes()
    with pytest.raises(NeuralObjectError, match="nonempty"):
        fit_mesh(fitted.bundle, box(), steps=1)
    assert (fitted.bundle / "manifest.json").read_bytes() == before


@pytest.mark.parametrize("kind", ["open", "inverted", "reversed_face", "units", "nonfinite"])
def test_invalid_oracle_fails_before_training(tmp_path, kind):
    source = box()
    vertices, faces, units = source.vertices, source.faces, source.units
    if kind == "open":
        faces = faces[:-1]
    elif kind == "inverted":
        faces = tuple((a, c, b) for a, b, c in faces)
    elif kind == "reversed_face":
        a, b, c = faces[0]
        faces = ((a, c, b), *faces[1:])
    elif kind == "units":
        units = "mm"
    else:
        vertices = ((float("nan"), 0, 0), *vertices[1:])
    with pytest.raises(ValueError):
        fit_mesh(tmp_path / "bad.ngo", Mesh(vertices, faces, units=units), steps=1)
    assert not (tmp_path / "bad.ngo").exists()


def test_normal_root_measurement_records_missing_and_multiple_crossings():
    points = np.zeros((16, 3))
    normals = np.tile([1.0, 0.0, 0.0], (16, 1))
    shifted = measure_normal_roots(lambda p: p[:, 0] - 0.02, points, normals, 0.1)
    assert shifted["normal_error_p95_m"] == pytest.approx(0.02, abs=1e-7)
    assert shifted["normal_coverage"] == 1.0
    absent = measure_normal_roots(lambda p: np.ones(len(p)), points, normals, 0.1)
    assert absent["normal_coverage"] == 0.0
    assert absent["normal_missing_roots"] == 16
    assert absent["normal_error_p95_m"] is None
    multiple = measure_normal_roots(
        lambda p: (p[:, 0] + 0.05) * p[:, 0] * (p[:, 0] - 0.05),
        points, normals, 0.1,
    )
    assert multiple["normal_multiple_roots"] == 16
    assert multiple["normal_coverage"] == 0.0


def test_extract_object_keeps_physical_scale_center_and_frame(tmp_path):
    # Explicit synthetic network for transform verification, not a trained result.
    config = FieldConfig(width=1, layers=1, bands=1)
    model = ConditionalTSDF(config)
    with torch.no_grad():
        model.network[0].weight.zero_()
        model.network[0].weight[0, [1, 3, 5]] = -1.0
        model.network[0].bias.fill_(3.0)
        model.network[2].weight.fill_(1.0)
        model.network[2].bias.fill_(-0.1)
    model.eval()
    weights = tmp_path / "weights.safetensors"
    digest, size = save_weights(model, weights)
    center, scale = [10.0, -3.0, 7.0], 4.0
    state = {"field_state": {"value": 0.0}, "controls": {}}
    training = {"purpose": "synthetic network transform unit test"}
    validation = {"status": "unknown"}
    coordinates = {
        "dimension": 3, "frame": "fixture_xyz", "units": "m",
        "bounds": {
            "min": [c - scale * 0.5 for c in center],
            "max": [c + scale * 0.5 for c in center],
        },
        "normalization": IsotropicNormalization(tuple(center), scale).to_dict(),
    }
    manifest = build_manifest(
        object_id="synthetic-transform-test", revision=1, weights=PayloadRef(weights.name, digest, size),
        architecture_id=ISOTROPIC_ARCHITECTURE_ID, architecture_config=config.to_dict(),
        field_spec={
            "quantity": "truncated_signed_distance", "inside_sign": "negative",
            "surface_isovalue": 0, "length_unit": "m", "truncation_distance": 0.1,
        },
        coordinates=coordinates, state=state, training=training, validation=validation,
        lineage=Lineage(), provenance={"purpose": "unit-test"},
    )
    bundle = tmp_path / "test.ngo"
    ObjectStore(bundle).publish(
        files={
            weights.name: weights.read_bytes(), "state.json": dumps_canonical(state),
            "training.json": dumps_canonical(training), "validation.json": dumps_canonical(validation),
        },
        manifest=manifest, expected_parent=None,
        record=TransactionRecord(
            revision=1, parent_revision=None, status=COMMITTED, operation="test",
            weights_sha256=digest,
        ),
    )
    mesh, report, records = extract_object(bundle, resolution=20, output=tmp_path / "export")
    assert report.watertight
    assert report.signed_volume > 0
    assert mesh.coordinate_frame == "fixture_xyz"
    assert mesh.units == "m"
    box_bounds = mesh.bounding_box()
    for axis in range(3):
        assert (box_bounds.minimum[axis] + box_bounds.maximum[axis]) * 0.5 == pytest.approx(
            center[axis], abs=2e-5
        )
        assert 0.37 * scale < box_bounds.sizes[axis] < 0.41 * scale
    assert len(records) == 2
    assert ObjectStore(bundle).manifest().revision == 1
    field = field_from_object(bundle)
    assert field.validity_bounds() == field.bounds()
    sampled = to_mesh(field, 20)
    assert sampled.mesh.vertices == mesh.vertices
    assert sampled.mesh.faces == mesh.faces
