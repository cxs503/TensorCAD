"""Compare waterline-lofted and directly sampled KCS plating at fixed draft."""
import argparse
from dataclasses import fields
import hashlib
import json
from pathlib import Path
import tempfile

from tensorcad.fleet_baseline import ShipSpec, build_ship, write_binary_stl
from tensorcad.geomquality.hull_surface import wetted_area
from tensorcad.iges import read_iges
from tools.baseline_fleet.verify_kcs_displacement import IGES, MANIFEST, stl_area_partition
from tools.baseline_fleet.verify_kcs_model_symmetry import triangulate

ARCHIVE = Path(__file__).resolve().parents[2] / "docs/benchmarks/kcs-displacement"


def measure():
    previous = json.loads((ARCHIVE / "wetted-area.json").read_text())
    manifest = json.loads(MANIFEST.read_text())
    row = next(s for s in manifest["ships"] if s["name"] == "KCS")
    sha = hashlib.sha256(IGES.read_bytes()).hexdigest()
    if sha != previous["iges_sha256"] or sha != row["iges_sha256"]:
        raise ValueError("KCS input differs between surface studies")
    spec = ShipSpec(**{f.name: row[f.name] for f in fields(ShipSpec) if f.name in row})
    spec.iges_path = str(IGES)
    loft = []
    with tempfile.TemporaryDirectory() as root:
        path = Path(root) / "skin.stl"
        for density in (6, 10, 12, 16, 24):
            mesh, report = build_ship(spec, dx=.5, dz=.1, ring_points=240, samples_per_metre=density)
            write_binary_stl(mesh, path)
            wet, cap = stl_area_partition(path, spec.draft)
            loft.append(dict(samples_per_metre=density, samples=report["source"]["sample_count"],
                             wet=wet, cap=cap, volume=report["derived"]["volume_m3"]))
    model = read_iges(str(IGES))
    if model.surface_census()["basis_surfaces_untrimmed"] != 55:
        raise ValueError("expected original untrimmed half-ship sheets")
    surfaces = model.surfaces()
    direct = []
    for axis in (9, 17, 25, 33):
        vertices, faces = triangulate(surfaces, axis)
        kept, discarded = wetted_area(vertices, faces, waterline=spec.draft, half_model=True)
        direct.append(dict(axis=axis, kept_m2=kept, discarded_m2=discarded, raw_m2=kept+discarded))
    return dict(iges_sha256=sha, draft_m=spec.draft, reference_area_m2=previous["reference_area_m2"],
                reference_source=previous["source"], lofted=loft, direct=direct)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check-against", type=Path)
    args = parser.parse_args()
    result = measure()
    if args.check_against and result != json.loads(args.check_against.read_text()):
        parser.exit(1, "KCS surface measurements differ from the archive\n")
    print(json.dumps(result, indent=2, allow_nan=False))
