"""Reconstruct KCS on frozen IGES bytes and measure the exported displacement."""
import argparse
from dataclasses import fields
import hashlib
import json
import math
import struct
from pathlib import Path
import tempfile

from tensorcad.fleet_baseline import ShipSpec, build_ship, write_binary_stl
from tools.baseline_fleet.verify_transom_sampling import exported_volume

ROOT = Path(__file__).resolve().parents[2]
MANIFEST = ROOT / "benchmarks/verified/baseline_fleet/fleet_specs.json"
IGES = ROOT / "work/assets/kcs.igs"


def stl_area_partition(path, draft):
    """Measure the exported float32 triangles, including the waterplane closure."""
    data = path.read_bytes()
    count, = struct.unpack_from("<I", data, 80)
    if len(data) != 84 + 50 * count:
        raise ValueError("invalid binary STL length")
    water_z, = struct.unpack("<f", struct.pack("<f", draft))
    wet, cap = [], []
    for row in struct.iter_unpack("<12fH", data[84:]):
        ax, ay, az, bx, by, bz, cx, cy, cz = row[3:12]
        ux, uy, uz = bx-ax, by-ay, bz-az
        vx, vy, vz = cx-ax, cy-ay, cz-az
        area = .5 * math.hypot(uy*vz-uz*vy, uz*vx-ux*vz, ux*vy-uy*vx)
        (cap if az == bz == cz == water_z else wet).append(area)
    return math.fsum(wet), math.fsum(cap)


def measure(*, surface_area=False):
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
            if surface_area:
                wet, cap = stl_area_partition(stl, spec.draft)
                stats = r["mesh"]
                for area, key in ((wet, "wetted_surface_area_m2"), (cap, "waterplane_cap_area_m2")):
                    if not math.isclose(area, stats[key], rel_tol=3e-7):
                        raise ValueError(f"exported area differs from mesh for {key}")
                runs[-1].update(stl_wetted_area_m2=wet, stl_waterplane_cap_m2=cap,
                                mesh_wetted_area_m2=stats["wetted_surface_area_m2"],
                                mesh_cap_m2=stats["waterplane_cap_area_m2"])
    if surface_area:
        references = {"T2015-KCS-T1": 9424., "S2008-KCS-T1": 9530.}
        for run in runs:
            run["wetted_error_percent"] = {
                name: 100 * (run["stl_wetted_area_m2"] / area - 1)
                for name, area in references.items()
            }
        return dict(iges_sha256=digest, draft_m=spec.draft, reference_area_m2=references,
                    source="https://github.com/cxs503/TensorPapers/blob/957b0ca1f584014a4c2954a2a74af8376a72dde9/papers/wetted-surface-geometry/evidence_pack.md",
                    scope="published bare-hull areas as transcribed in the archived comparison", runs=runs)
    return dict(iges_sha256=digest,draft_m=spec.draft,length_pp_m=spec.length_pp,beam_m=spec.beam,
                reference_volume_m3=target,reference_families=ref["values"],reference_sources=ref["entries"],
                volume_tolerance_percent=1.,runs=runs)


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--check-against",type=Path)
    p.add_argument("--surface-area", action="store_true", help="measure exported plating and waterplane separately")
    a=p.parse_args()
    result=measure(surface_area=a.surface_area)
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
