"""Attribute ONRT transverse outer extremes to components of the sewn source surfaces."""
import argparse
import hashlib
import json
from pathlib import Path

from tools.baseline_fleet.verify_onrt_bare_shell import RECORD, verify
from tools.baseline_fleet.verify_onrt_cad_crossings import crossings
from tools.baseline_fleet.verify_onrt_shell_boundaries import components


def measure(path):
    import FreeCAD as cad
    import Part

    original=json.loads(RECORD.with_name("faceted-breadth.json").read_bytes())
    boundaries=json.loads(RECORD.with_name("shell-boundaries.json").read_bytes())
    if hashlib.sha256(path.read_bytes()).hexdigest()!=original["iges_sha256"]:
        raise ValueError("unexpected ONRT source")
    shape=Part.read(str(path))
    shape.sewShape()
    scale=original["ship_m_per_cad_mm"]
    parts=sorted(components(shape),key=lambda c:-c.Area)
    for component, recorded in zip(parts,boundaries["components"],strict=True):
        if abs(component.Area*scale**2-recorded["area_m2"])>1.e-6:
            raise ValueError("component identification differs from boundary audit")
    span=shape.BoundBox.DiagonalLength
    rows=[]
    for point in original["runs"][0]["rows"]:
        x,z=point["x_m"]/scale,(point["height_m"]-original["draft_m"])/scale
        line=Part.makeLine(cad.Vector(x,-span,z),cad.Vector(x,span,z))
        hits=[]
        for rank,component in enumerate(parts,1):
            bounds=component.BoundBox
            if bounds.XMin-1.e-6<=x<=bounds.XMax+1.e-6 and bounds.ZMin-1.e-6<=z<=bounds.ZMax+1.e-6:
                yy=crossings(component,line,scale)
                if yy:
                    hits.append(dict(area_rank=rank,crossings_m=yy))
        def extreme(items):
            return max((abs(y) for item in items for y in item["crossings_m"]),default=0.)
        full=extreme(hits)
        major=extreme([item for item in hits if item["area_rank"] in (2,3)])
        rows.append(dict(x_m=point["x_m"],height_m=point["height_m"],group=point["group"],
                         original_cad_m=point["cad_m"],sewn_extreme_m=full,
                         two_large_wet_components_m=major,additional_breadth_m=full-major,
                         component_intersections=hits))
    return dict(iges_sha256=original["iges_sha256"], rows=rows, component_ranks=[2,3],
                max_sewn_minus_original_abs_m=max(abs(r["sewn_extreme_m"]-r["original_cad_m"]) for r in rows))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("iges",type=Path)
    parser.add_argument("--check",action="store_true")
    args=parser.parse_args()
    result=measure(args.iges)
    if args.check:
        verify(result,json.loads(RECORD.with_name("component-breadths.json").read_bytes()))
    print(json.dumps(result,indent=2,allow_nan=False))
