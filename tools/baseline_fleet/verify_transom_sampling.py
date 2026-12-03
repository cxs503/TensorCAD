"""Rebuild a millimetre IGES box and integrate the exported binary STL triangles."""
import argparse
import hashlib
import json
from pathlib import Path
import struct
import tempfile

from tensorcad.fleet_baseline import ShipSpec, build_ship, write_binary_stl


def exported_volume(path):
    data = path.read_bytes()
    count, = struct.unpack_from("<I", data, 80)
    if len(data) != 84 + count*50:
        raise ValueError("unexpected binary STL length")
    volume = 0.
    for row in struct.iter_unpack("<12fH", data[84:]):
        ax, ay, az, bx, by, bz, cx, cy, cz = row[3:12]
        volume += ax*(by*cz-bz*cy) + ay*(bz*cx-bx*cz) + az*(bx*cy-by*cx)
    return volume/6.


def measure(*, surface_area=False):
    path = Path(__file__).resolve().parents[2] / "docs/benchmarks/transom/prism.igs"
    digest = hashlib.sha256(path.read_bytes()).hexdigest()
    length, beam, draft = 4., 2., 1.
    expected = length * beam * draft
    wetted = length * beam + 2 * (length + beam) * draft
    spec = ShipSpec(name="analytic box", draft=1., length_pp=4., beam=2.,
                    published_volume_m3=expected, iges_path=str(path), iges_sha256=digest)
    rows = []
    with tempfile.TemporaryDirectory() as tmp:
        stl = Path(tmp) / "prism.stl"
        for n in (5, 7, 11, 17, 31, 119, 120):
            mesh, report = build_ship(spec, dx=.3, dz=.3, ring_points=n, samples_per_metre=15)
            write_binary_stl(mesh, stl)
            volume = report["derived"]["volume_m3"]
            if report["source"]["unit_scale_to_metres"] != .001 or not report["checks"]["watertight"]:
                raise ValueError("unexpected IGES length scale or open mesh")
            rows.append(dict(ring_points=n, mesh_volume_m3=volume, exported_stl_volume_m3=exported_volume(stl),
                             volume_error_m3=volume-expected))
            if surface_area:
                stats = report["mesh"]
                rows[-1].update(wetted_area_m2=stats["wetted_surface_area_m2"],
                                cap_area_m2=stats["waterplane_cap_area_m2"],
                                closed_area_m2=stats["closed_surface_area_m2"])
                if max(abs(stats["wetted_surface_area_m2"] - wetted),
                       abs(stats["waterplane_cap_area_m2"] - length * beam)) > 1e-10:
                    raise ValueError("box surface partition differs from the analytic reference")
    if surface_area:
        return dict(source_sha256=digest, analytic_volume_m3=expected, analytic_wetted_m2=wetted,
                    analytic_waterplane_m2=length * beam, runs=rows)
    return dict(source_sha256=digest, analytic_volume_m3=expected, runs=rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--surface-area", action="store_true", help="also verify wetted hull and waterplane cap areas")
    args = parser.parse_args()
    print(json.dumps(measure(surface_area=args.surface_area), indent=2, allow_nan=False))
