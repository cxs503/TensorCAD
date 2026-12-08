"""Fail-closed normalized NGO contracts; this file needs only the core install."""
from __future__ import annotations

import copy

import pytest

from tensorcad.neural_geometry import (
    ISOTROPIC_ARCHITECTURE_ID,
    IsotropicNormalization,
    Lineage,
    NeuralGeometryFormatError,
    PayloadRef,
    build_manifest,
    parse_manifest,
)


def manifest():
    return build_manifest(
        object_id="normalization-contract", revision=1,
        weights=PayloadRef("weights.safetensors", "0" * 64),
        architecture_id=ISOTROPIC_ARCHITECTURE_ID,
        architecture_config={
            "coordinate_dim": 3, "state_dim": 1, "hidden_width": 8,
            "hidden_layers": 1, "output_dim": 1, "fourier_bands": 1,
        },
        field_spec={
            "quantity": "truncated_signed_distance", "inside_sign": "negative",
            "surface_isovalue": 0, "length_unit": "m", "truncation_distance": 0.1,
        },
        coordinates={
            "dimension": 3, "units": "m", "frame": "test_xyz",
            "bounds": {"min": [-2, -2, -2], "max": [2, 2, 2]},
            "normalization": IsotropicNormalization((0.5, 1.0, -2.0), 3.0).to_dict(),
        },
        state={"field_state": {"value": 0.0}, "controls": {}},
        training={}, validation={"status": "unknown"}, lineage=Lineage(), provenance={},
    )


def test_normalized_contract_and_legacy_contract_are_distinct():
    document = manifest()
    assert parse_manifest(document).architecture_id == ISOTROPIC_ARCHITECTURE_ID
    legacy = copy.deepcopy(document)
    legacy["model"]["architecture_id"] = "tensorcad.mlp_fourier.v1"
    with pytest.raises(NeuralGeometryFormatError, match="requires the isotropic"):
        parse_manifest(legacy)
    legacy["coordinates"]["normalization"] = None
    with pytest.raises(NeuralGeometryFormatError, match="requires the isotropic"):
        parse_manifest(legacy)
    legacy["coordinates"].pop("normalization")
    assert parse_manifest(legacy).architecture_id == "tensorcad.mlp_fourier.v1"


@pytest.mark.parametrize("key,value", [
    ("scale_m", 0), ("scale_m", -1), ("scale_m", True), ("scale_m", [1, 2, 3]),
    ("scale_m", float("nan")), ("center_m", [0, 0]), ("center_m", [0, True, 0]),
    ("center_m", [0, float("inf"), 0]), ("kind", "anisotropic.v1"),
])
def test_invalid_normalization_is_rejected(key, value):
    document = manifest()
    document["coordinates"]["normalization"][key] = value
    with pytest.raises(NeuralGeometryFormatError):
        parse_manifest(document)


@pytest.mark.parametrize("change", ["missing", "units", "state_dim", "bounds", "field_units"])
def test_missing_or_incompatible_contract_parts_fail(change):
    document = manifest()
    if change == "missing":
        del document["coordinates"]["normalization"]
    elif change == "units":
        document["coordinates"]["units"] = "mm"
    elif change == "state_dim":
        document["model"]["architecture_config"]["state_dim"] = 2
    elif change == "bounds":
        document["coordinates"]["bounds"]["max"][0] = -3
    else:
        document["field"]["length_unit"] = "mm"
    with pytest.raises(NeuralGeometryFormatError):
        parse_manifest(document)


def test_identity_transform_for_existing_objects():
    identity = IsotropicNormalization.from_coordinates({"frame": "object_local"}, "tensorcad.mlp_fourier.v1")
    assert identity.center_m == (0.0, 0.0, 0.0)
    assert identity.scale_m == 1.0
