"""Reconstruct KCS on frozen IGES bytes and measure the exported displacement."""
import argparse
from dataclasses import fields
import hashlib
import json
import math
from pathlib import Path
import tempfile

from tensorcad.fleet_baseline import ShipSpec, build_ship, write_binary_stl
from tools.baseline_fleet.verify_transom_sampling import exported_volume

ROOT = Path(__file__).resolve().parents[2]
MANIFEST = ROOT / "benchmarks/verified/baseline_fleet/fleet_specs.json"
IGES = ROOT / "work/assets/kcs.igs"


def measure():
    row = next(r for r in json.loads(MANIFEST.read_text())["ships"] if r["name"] == "KCS")
    ref = row["published_references"]["displacement_volume"]
    target = row["published_volume_m3"]
    if ref["independent_families"] < 2 or any(v["value"] != target for v in ref["values"]):
        raise ValueError("reference families do not agree on the KCS displacement")
    digest = hashlib.sha256(IGES.read_bytes()).hexdigest()
    if digest != row["iges_sha256"]:
        raise ValueError("KCS bytes differ from the verified manifest")
    spec = ShipSpec(**{f.name:row[f.name] for f in fields(ShipSpec) if f.name in row})
    spec.iges_path = str(IGES)
    runs = []
    with tempfile.TemporaryDirectory() as tmp:
        stl = Path(tmp)/"hull.stl"
        for dx,dz,ring,density in ((1.,.2,120,4.),(.5,.1,120,4.),(.5,.1,240,4.),(.5,.1,240,8.)):
            mesh,r = build_ship(spec,dx=dx,dz=dz,ring_points=ring,samples_per_metre=density)
            write_binary_stl(mesh,stl)
            exported = exported_volume(stl)
            source = r["source"]
            if source["unit_scale_to_metres"] != 1. or source["geometry_scale_to_full"] != 1. or source["scale_inferred"]:
                raise ValueError("expected the declared full-scale metre geometry")
            volume = r["derived"]["volume_m3"]
            if not math.isclose(exported,volume,rel_tol=3e-7):
                raise ValueError("STL triangle integral differs from in-memory displacement")
            runs.append(dict(dx_m=dx,dz_m=dz,ring_points=ring,samples_per_metre=density,
                             patches_total=source["patches_total"],patches_used=source["patches_used"],
                             samples=source["sample_count"],frame_shift_z=source["frame_shift_z"],
                             volume_m3=volume,field_volume_m3=r["derived"]["field_volume_m3"],
                             stl_volume_m3=exported,reference_error_percent=100*(exported-target)/target,
                             passes_volume_tolerance=abs(exported-target)<=.01*target,
                             watertight=r["mesh"]["is_watertight"],edge_manifold=r["mesh"]["is_edge_manifold"],
                             zero_area_faces=r["mesh"]["zero_area_faces"],verdict=r["verdict"]))
    return dict(iges_sha256=digest,draft_m=spec.draft,length_pp_m=spec.length_pp,beam_m=spec.beam,
                reference_volume_m3=target,reference_families=ref["values"],reference_sources=ref["entries"],
                volume_tolerance_percent=1.,runs=runs)


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--check-against",type=Path)
    a=p.parse_args()
    result=measure()
    if a.check_against:
        expected = json.loads(a.check_against.read_text())
        if result.keys() != expected.keys() or any(result[k] != expected[k] for k in result if k != "runs"):
            raise ValueError("KCS input or reference differs from archive")
        for actual, old in zip(result["runs"], expected["runs"], strict=True):
            for key, value in actual.items():
                if isinstance(value, float):
                    matches = math.isclose(value, old[key], rel_tol=1e-10, abs_tol=1e-10)
                else:
                    matches = value == old[key]
                if not matches:
                    raise ValueError(f"KCS reconstruction differs in {key}")
    print(json.dumps(result,indent=2,allow_nan=False))
