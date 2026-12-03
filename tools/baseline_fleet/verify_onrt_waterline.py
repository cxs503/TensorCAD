"""Verify a declared ONRT waterplane against the submerged side sheets before clipping."""
import argparse
import json
import math
from pathlib import Path

from tensorcad.fleet_baseline import build_ship, specs_from_json
from tools.baseline_fleet.verify_onrt_bare_shell import verify
from tools.baseline_fleet.verify_onrt_mixed_patches import SPEC

RECORD = SPEC.parents[3]/"docs/benchmarks/onrt-mixed-patches/waterline.json"


def measure(path):
    spec = next(s for s in specs_from_json(SPEC) if s.name == "ONRT")
    spec.iges_path = str(path)
    exact = json.loads((RECORD.parent/"bare-shell.json").read_bytes())
    expected = next(r for r in exact["runs"] if r["samples_per_metre"] == 2 and r["dx_max_m"] == 1.)
    original = spec.waterline_z_file
    rows = []
    for offset in (0., -0.02, 0.02):
        spec.waterline_z_file = original + offset
        _,r = build_ship(spec, dx=1., dz=.25, samples_per_metre=2., ring_points=120)
        frame = r["frame_check"]
        depth = expected["shell_dimensions"]["depth_m"] + offset*spec.geometry_scale
        if not math.isclose(frame["immersed_depth_m"], depth, abs_tol=1e-10):
            raise ValueError("measured draft differs from the independently extracted shell depth and datum shift")
        if frame["ok"] != (offset == 0.):
            raise ValueError("incorrect waterline acceptance")
        if offset == 0. and not math.isclose(r["derived"]["volume_m3"], expected["complete"]["mesh_volume_m3"], abs_tol=1e-9):
            raise ValueError("changing the draft measurement changed the reconstructed volume")
        rows.append(dict(waterplane_file_units=spec.waterline_z_file, shift_from_design_m=offset*spec.geometry_scale,
                         expected_depth_m=depth, measured_depth_m=frame["immersed_depth_m"],
                         measured_beam_m=2*frame["immersed_half_breadth_m"], widest_band_depth_m=frame["depth_at_98_percent_beam_m"],
                         draft_error_percent=frame["draft_relative_error_percent"], frame_admitted=frame["ok"],
                         mesh_volume_m3=r["derived"]["volume_m3"], hull_verdict=r["verdict"]))
    return dict(iges_sha256=spec.iges_sha256, shell_basis_de=list(spec.waterline_shell_basis_de),
                design_draft_m=spec.draft, metres_per_unit=spec.geometry_scale, runs=rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("iges", type=Path)
    parser.add_argument("--check", action="store_true")
    args=parser.parse_args()
    data=measure(args.iges)
    if args.check:
        verify(data,json.loads(RECORD.read_bytes()))
    print(json.dumps(data,indent=2,allow_nan=False))
