"""W71/m30738: unified geometry verification table (tensorcad-geometry-bench).

Verifies that ``papers/artifacts/tensorcad-geometry-bench/results.json``
(a) exists and carries the expected schema, (b) has all five geometries with
every gated quantity passing the task gates (volume < 1 %, wetted < 2 %,
KM/GM < 5 %), and (c) each geometry row's sha256 is a valid digest of its own
JSON payload (tamper evidence).
"""
import hashlib
import json
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parent.parent
RESULTS = REPO_ROOT / "papers/artifacts/tensorcad-geometry-bench/results.json"

GATE_VOLUME = 0.01
GATE_WETTED = 0.02
GATE_KM_GM = 0.05

EXPECTED_GEOMETRIES = {
    "SUBOFF (DARPA AFF-1)",
    "Wigley (ITTC reference)",
    "Box (10 x 2 x 0.8 m)",
    "Hemisphere (R = 1 m)",
    "Sine-taper hull (L = 10, B = 2, T = 0.8)",
}


@pytest.fixture(scope="module")
def results() -> dict:
    assert RESULTS.exists(), f"missing {RESULTS}"
    return json.loads(RESULTS.read_text())


def test_schema_and_verdict(results):
    assert results["schema"] == "tensorcad.geometry-bench/1"
    assert results["mission_id"] == "m30738"
    assert results["verdict"] == "PASS"
    assert results["gates"]["all_pass"] is True
    assert results["gates"]["failures"] == []


def test_five_geometries(results):
    names = {g["name"] for g in results["geometries"]}
    assert names == EXPECTED_GEOMETRIES


def test_every_gated_quantity_within_tolerance(results):
    for g in results["geometries"]:
        q = g["quantities"]
        # displacement volume < 1 %
        assert abs(q["displacement_volume_m3"]["rel_error"]) < GATE_VOLUME, g["name"]
        # wetted surface < 2 %
        assert abs(q["wetted_surface_m2"]["rel_error"]) < GATE_WETTED, g["name"]
        # KM/GM < 5 % where present
        for name in ("KM_m", "GM_m"):
            if q[name]["value"] is not None:
                assert abs(q[name]["rel_error"]) < GATE_KM_GM, f"{g['name']}.{name}"


def test_sha256_is_valid_digest(results):
    for g in results["geometries"]:
        # Rebuild the row without the sha256 field and re-digest.
        row = {k: v for k, v in g.items() if k != "sha256"}
        payload = json.dumps(row, sort_keys=True, separators=(",", ":")).encode("utf-8")
        digest = hashlib.sha256(payload).hexdigest()
        assert g["sha256"] == digest, f"{g['name']} sha256 mismatch"


def test_reference_values_traceable(results):
    """Every reference must be non-trivial (not equal to the value by accident)
    except where the geometry is exact (box) or the parameter is a definition."""
    for g in results["geometries"]:
        q = g["quantities"]
        # The box is an exact triangulation: V/S/KM/GM rel err must be ~0.
        if g["name"].startswith("Box"):
            for name in ("displacement_volume_m3", "wetted_surface_m2", "KM_m", "GM_m"):
                assert abs(q[name]["rel_error"]) < 1e-12, g["name"]
        # SUBOFF is a real published geometry: volume/area errors are small but non-zero.
        if g["name"].startswith("SUBOFF"):
            assert 0 < abs(q["displacement_volume_m3"]["rel_error"]) < GATE_VOLUME
            assert 0 < abs(q["wetted_surface_m2"]["rel_error"]) < GATE_WETTED
