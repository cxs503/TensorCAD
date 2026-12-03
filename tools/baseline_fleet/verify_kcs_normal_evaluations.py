"""Count geometric normal evaluations on a direct KCS wetted-area mesh."""
import argparse
import json
from pathlib import Path
from unittest.mock import patch

from tensorcad.geomquality import hull_surface
from tensorcad.iges import read_iges
from tools.baseline_fleet.verify_kcs_model_symmetry import triangulate
from tools.baseline_fleet.verify_kcs_surface_routes import ARCHIVE, IGES


def measure(axis):
    vertices, faces = triangulate(read_iges(str(IGES)).surfaces(), axis)
    calls = 0
    compute = hull_surface._unit_normal

    def count(triangle):
        nonlocal calls
        calls += 1
        return compute(triangle)

    with patch.object(hull_surface, "_unit_normal", count):
        area, discarded = hull_surface.wetted_area(vertices, faces, waterline=10.8, half_model=True)
    reference = json.loads((ARCHIVE / "surface-refinement.json").read_text())
    expected = next(row for row in reference["direct"] if row["axis"] == axis)
    if (area, discarded) != (expected["kept_m2"], expected["discarded_m2"]):
        raise ValueError("wet-skin results differ from the independently repeated mesh")
    return dict(axis=axis, triangles=len(faces), normal_evaluations=calls,
                kept_m2=area, discarded_m2=discarded)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--axis", type=int, choices=[9,17,25,33], default=9)
    p.add_argument("--check-against",type=Path)
    args = p.parse_args()
    result = measure(args.axis)
    if args.check_against:
        records = json.loads(args.check_against.read_text())
        if result not in records:
            p.exit(1, "KCS work count or area differs from archive\n")
    print(json.dumps(result,indent=2,allow_nan=False))
