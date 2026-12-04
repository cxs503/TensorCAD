"""Rebuild an ONRT specification from archived table cells and measure the official IGES."""
import argparse
import json
import shutil
from pathlib import Path
from tempfile import TemporaryDirectory

from tensorcad.fleet_baseline import build_ship
from tools.baseline_fleet.build_fleet import ARCHIVES, REPO, build_specs
from tools.baseline_fleet.verify_onrt_bare_shell import verify

DOC = REPO / "docs/benchmarks/onrt-mixed-patches"


def measure(iges):
    fleet = REPO / "benchmarks/verified/baseline_fleet/fleet_specs.json"
    hull = next(h for h in json.loads(fleet.read_bytes())["ships"] if h["name"] == "ONRT")
    references = hull["published_references"]

    def published(quantity):
        return next(e["raw"] for e in references[quantity]["entries"] if e["source"] == "t2015_onrt")

    # Only the four NMRI parser rows are reconstructed from archived cells.
    rows = [("Length of waterline L WL (m)", "lwl"), ("Maximum beam of waterline B WL (m)", "beam"),
            ("Draft T (m)", "draft"), ("Block coefficient (CB)", "cb")]
    with TemporaryDirectory(dir=REPO) as location:
        raw = Path(location)
        shutil.copyfile(iges, raw / Path(ARCHIVES["ONRT"][1]).name)
        (raw / "t2015_onrt.html").write_text("\n".join(f"<p>{label} {published(key)}</p>" for label,key in rows))
        specs, evidence = build_specs(raw)
        if not specs:
            raise ValueError(evidence["ONRT"].get("skip_reason", "missing specification"))
        spec, = specs
        _, report = build_ship(spec, dx=1., dz=.25, samples_per_metre=2., ring_points=120)
    ref = json.loads((DOC / "bare-shell.json").read_bytes())["reference_volumes_m3"]
    volume = report["derived"]["volume_m3"]
    frame = report["frame_check"]
    return dict(iges_sha256=spec.iges_sha256, metres_per_file_unit=spec.geometry_scale,
                design_draft_m=spec.draft, waterline_z_file=spec.waterline_z_file,
                shell_basis_de=list(spec.waterline_shell_basis_de), frame_admitted=frame["ok"],
                immersed_depth_m=frame["immersed_depth_m"], immersed_beam_m=2*frame["immersed_half_breadth_m"],
                volume_m3=volume, reference_volumes_m3=ref,
                relative_errors_percent={k:100*(volume/v-1) for k,v in ref.items()},
                verdict=report["verdict"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("iges", type=Path)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    result = measure(args.iges)
    if args.check:
        verify(result, json.loads((DOC / "generated-frame.json").read_bytes()))
    print(json.dumps(result, indent=2, allow_nan=False))
