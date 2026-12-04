"""Compare transverse triangle queries to intersections of the original ONRT faces."""
import argparse
import hashlib
import json
import math
from pathlib import Path

from tensorcad.geomquality.hull_surface import _Slabs, envelope_breadth
from tools.baseline_fleet.verify_onrt_cad_crossings import cuts
from tools.baseline_fleet.verify_onrt_bare_shell import RECORD, verify


def score(values):
    return dict(rms_m=math.sqrt(math.fsum(v*v for v in values)/len(values)),
                max_abs_m=max(map(abs, values)))


def hull_slabs(path, deflection, scale, draft):
    import FreeCAD  # Initialize the native runtime before loading Part.
    import Part

    # Import afresh to avoid reusing a tessellation cached by OCCT.
    model = Part.read(str(path))
    vertices, faces = model.tessellate(deflection/scale)
    points = [(p.x*scale, p.y*scale, p.z*scale+draft) for p in vertices]
    slabs = _Slabs.build(points, faces)
    return slabs, len(faces)


def measure(path):
    import FreeCAD as cad
    import Part

    source = json.loads(RECORD.with_name("cad-crossings.json").read_bytes())
    if hashlib.sha256(path.read_bytes()).hexdigest() != source["iges_sha256"]:
        raise ValueError("unexpected ONRT geometry")
    scale = source["cad_mm_to_ship_m"]
    draft = source["draft_m"]
    shape = Part.read(str(path))
    nodes = [(r["x_m"], r["z_above_keel_m"], r["exact_extreme_half_breadth_m"], "original")
             for r in source["rows"]]
    xmin, xmax = source["x_bounds_m"]
    for fraction in (.23, .46, .71, .91):
        x = xmin + fraction*(xmax-xmin)
        heights = [.21*draft, .69*draft]
        sections = cuts(cad, Part, shape, x/scale, [(z-draft)/scale for z in heights], scale)
        for height, cut in zip(heights, sections, strict=True):
            nodes.append((x, height, max(map(abs, cut["y_m"]), default=0.), "additional"))
    runs = []
    for deflection in (.2, .05, .0125):
        slabs, triangle_count = hull_slabs(path, deflection, scale, draft)
        rows = []
        for x, z, exact, group in nodes:
            predicted = envelope_breadth(slabs, x, z)
            rows.append(dict(group=group, x_m=x, height_m=z, cad_m=exact, triangle_m=predicted,
                             signed_error_m=predicted-exact))
        scores = {group: score([r["signed_error_m"] for r in rows if r["group"] == group])
                  for group in ("original", "additional")}
        runs.append(dict(deflection_m=deflection, triangles=triangle_count, rows=rows, scores=scores))
    return dict(iges_sha256=source["iges_sha256"], freecad_version=cad.Version()[:3],
                occt_version=Part.OCC_VERSION, ship_m_per_cad_mm=scale, draft_m=draft,
                sampled_field_original_rms_m=source["extreme_half_breadth_rms_m"], runs=runs)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("iges", type=Path)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    result = measure(args.iges)
    if args.check:
        verify(result, json.loads(RECORD.with_name("faceted-breadth.json").read_bytes()))
    print(json.dumps(result, indent=2, allow_nan=False))
