"""Exercise published-scale reconstruction and explicit legacy scale adoption offline."""
import json
from pathlib import Path

import pytest

from tools.baseline_fleet import adopt_derived_scale as adopt
from tools.baseline_fleet import build_fleet as build


@pytest.fixture
def historical_record(tmp_path):
    path = tmp_path / "jbc_model_scale.json"
    path.write_text(json.dumps({
        "schema": "tensorcad.fleet.model_scale.v1",
        "scale_derived": {"value": 39.72849598755336, "relative_half_spread": .0018},
        "sources": {key: {"sha256": "a"*64} for key in ("particulars_page", "iges_archive")},
        "published_full_scale": {"beam_m": {"value": 45}, "depth_m": {"value": 25}},
    }))
    return path


def test_manifest_and_builder_use_source_table():
    assert adopt.sync(adopt.DEFAULT_SPECS, adopt.DEFAULT_RECORD, write=False) == 0
    scale, basis = build.published_jbc_scale()
    assert scale == 280 / 7
    assert "10.21203/rs.3.rs-7594251/v1" in basis
    assert build.GEOMETRY_SCALE_POLICY["JBC"] == ("published_record", "JBC")


def test_build_specs_reads_published_scale(tmp_path, monkeypatch):
    # Exercise metadata discovery with a synthetic cache. Geometry is not parsed here.
    monkeypatch.setattr(build, "REPO", tmp_path)
    ref = Path("benchmarks/verified/fleet_refs/model_scale.json")
    (tmp_path / ref).parent.mkdir(parents=True)
    (tmp_path / ref).write_bytes((adopt.REPO / ref).read_bytes())
    raw = tmp_path / "raw"
    raw.mkdir()
    (raw / "jbc.igs").write_bytes(b"metadata test")
    (raw / "t2015_jbc.html").write_text("Draft(Full) T (m) 16.5")
    specs, _ = build.build_specs(raw)
    assert len(specs) == 1
    assert (specs[0].name, specs[0].draft, specs[0].geometry_scale) == ("JBC", 16.5, 40.)
    assert "scale ratio of 40" in specs[0].scale_basis


def test_published_manifest_synchronization_is_idempotent(tmp_path, historical_record):
    specs = tmp_path / "fleet_specs.json"
    doc = json.loads(adopt.DEFAULT_SPECS.read_bytes())
    jbc = next(ship for ship in doc["ships"] if ship["name"] == "JBC")
    jbc["geometry_scale"] = 39.72849598755336
    specs.write_text(json.dumps(doc))
    assert adopt.sync(specs, historical_record, write=False) == 1
    assert adopt.sync(specs, historical_record, write=True) == 0
    first = specs.read_bytes()
    jbc["geometry_scale"], jbc["scale_basis"] = build.published_jbc_scale()
    assert json.loads(first) == doc
    assert adopt.sync(specs, historical_record, write=True) == 0
    assert specs.read_bytes() == first


def test_explicit_legacy_replay(tmp_path, historical_record):
    specs = tmp_path / "fleet_specs.json"
    specs.write_text(json.dumps({"ships": [{"name": "JBC", "geometry_scale": None}]}))
    assert adopt.sync(specs, historical_record, write=True) == 0
    assert json.loads(specs.read_bytes())["ships"][0]["geometry_scale"] == 39.72849598755336
    historical_record.write_text(json.dumps({"schema": "unrecognized"}))
    with pytest.raises(SystemExit):
        adopt.sync(specs, historical_record, write=True)


def test_historical_scale_correction_keeps_volume_withheld():
    archive = adopt.REPO / "benchmarks/verified/fleet_refs/model_scale.json"
    result = json.loads(archive.read_bytes())["comparisons"]["JBC"]
    hist = result["benchmark"]
    ratio = result["published_scale_ratio"] / result["derived_scale"]
    volume = hist["got_volume_at_derived_scale_m3"] * ratio**3
    assert volume == pytest.approx(hist["got_volume_at_published_scale_m3"])
    error = 100 * (volume / hist["ref_volume_m3"] - 1)
    assert error == pytest.approx(-16.590147496342666)
    assert hist["verdict_unchanged"] == "WITHHELD"


def test_impact_record_quantifies_the_bias_correctly():
    impact = adopt.REPO / "artifacts/baseline_fleet/jbc_scale_impact.json"
    if not impact.exists():
        pytest.skip("optional historical hull build reports are absent")
    data = json.loads(impact.read_text())
    inferred, derived = data["variants"]["inferred"], data["variants"]["derived"]
    # the x-extent fit is the biased reference: it shrinks the hull
    assert inferred["scale_inferred"] is True and derived["scale_inferred"] is False
    assert inferred["length_waterline_m"] < derived["length_waterline_m"]
    assert -10.0 < inferred["error_percent"]["length_waterline_m"] < -3.0
    assert -10.0 < inferred["error_percent"]["beam_waterline_m"] < -3.0
    # adopting the scale brings the lengths inside the 3 % acceptance band
    assert abs(derived["error_percent"]["length_waterline_m"]) < 3.0
    assert abs(derived["error_percent"]["beam_waterline_m"]) < 3.0
    # the displacement deficit does NOT go away: the publisher archive is not a closed
    # shell, so this stays an honest FAIL and must not be presented as fixed
    assert derived["error_percent"]["volume_m3"] < -5.0
    assert derived["verdict"] == "WITHHELD"
