"""Exercise ONRT frame selection in the normal fleet-spec generation path."""
import hashlib
import json
from pathlib import Path

from tools.baseline_fleet import build_fleet as builder


def test_known_geometry_carries_frame_and_unknown_geometry_is_withheld(tmp_path, monkeypatch):
    directory = Path("docs/benchmarks/onrt-mixed-patches")
    frame = json.loads((builder.REPO / directory / "waterline.json").read_bytes())
    geometry = b"test geometry for metadata discovery"
    frame["iges_sha256"] = hashlib.sha256(geometry).hexdigest()
    (tmp_path / directory).mkdir(parents=True)
    (tmp_path / directory / "waterline.json").write_text(json.dumps(frame))
    monkeypatch.setattr(builder, "REPO", tmp_path)
    raw = tmp_path / "raw"
    raw.mkdir()
    iges = raw / Path(builder.ARCHIVES["ONRT"][1]).name
    iges.write_bytes(geometry)
    (raw / "t2015_onrt.html").write_text("Draft T (m) 5.494")
    (raw / "simman_summary.html").write_text("Table 3 Main Particulars of ONRT Scale 48.9355")
    specs, _ = builder.build_specs(raw)
    spec, = specs
    assert spec.geometry_scale == 154.
    assert spec.waterline_z_file == 0.
    assert spec.waterline_shell_basis_de == (2211, 2373)
    iges.write_bytes(geometry + b" revised")
    specs, evidence = builder.build_specs(raw)
    assert not specs
    assert "differs" in evidence["ONRT"]["skip_reason"]
