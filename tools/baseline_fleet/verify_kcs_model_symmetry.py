"""Hold the KCS surface mesh fixed and compare inferred and documented symmetry."""
import argparse
import hashlib
import json
from pathlib import Path

from tensorcad.geomquality.hull_surface import classify_model, hull_characteristics
from tensorcad.iges import read_iges
from tools.baseline_fleet.verify_kcs_displacement import IGES, MANIFEST


def triangulate(surfaces, n):
    vertices, faces = [], []
    for surface in surfaces:
        start = len(vertices)
        vertices.extend(surface.sample(n, n))
        for j in range(n - 1):
            for i in range(n - 1):
                k = start + j*n + i
                faces.extend(((k, k+1, k+n+1), (k, k+n+1, k+n)))
    return vertices, faces


def measure():
    spec = next(r for r in json.loads(MANIFEST.read_text())["ships"] if r["name"] == "KCS")
    sha = hashlib.sha256(IGES.read_bytes()).hexdigest()
    if sha != spec["iges_sha256"]:
        raise ValueError("unexpected KCS geometry")
    model = read_iges(str(IGES))
    surfaces = model.surfaces()
    if len(surfaces) != 55 or model.surface_census()["basis_surfaces_trimmed"]:
        raise ValueError("expected 55 untrimmed KCS sheets")
    rows = []
    for n in (17, 33):
        vertices, faces = triangulate(surfaces, n)
        inferred = classify_model(vertices)
        for mode, half in (("inferred", None), ("declared_half", True)):
            result = hull_characteristics(vertices, faces, waterline=spec["draft"], stations=19,
                                          levels=12, dedup=False, half_model=half)
            rows.append(dict(samples_per_axis=n, mode=mode, min_y_m=inferred["y_min"],
                             max_y_m=inferred["y_max"], symmetry_factor=result.symmetry_factor,
                             volume_m3=result.volume, beam_m=result.beam, raw_skin_area_m2=result.s_wetted,
                             volume_error_percent=100*(result.volume/spec["published_volume_m3"]-1),
                             beam_error_percent=100*(result.beam/spec["beam"]-1)))
    return dict(iges_sha256=sha, draft_m=spec["draft"], reference_volume_m3=spec["published_volume_m3"],
                reference_beam_m=spec["beam"], reference_url=spec["published_source"],
                sections=19, vertical_intervals=12, runs=rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check-against", type=Path)
    args = parser.parse_args()
    result = measure()
    if args.check_against and result != json.loads(args.check_against.read_text()):
        parser.exit(1, "KCS mesh or hydrostatics differ from the archive\n")
    print(json.dumps(result, indent=2, allow_nan=False))
