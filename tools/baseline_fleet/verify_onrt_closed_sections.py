"""Measure locally closed transverse sections of two ONRT surface components."""
import argparse
import hashlib
import json
import math
from pathlib import Path

from tools.baseline_fleet.verify_onrt_bare_shell import RECORD, verify
from tools.baseline_fleet.verify_onrt_cad_crossings import crossings
from tools.baseline_fleet.verify_onrt_shell_boundaries import components


def section(cad, part, shape, x, z, scale, span):
    plane=part.makePlane(2*span,2*span,cad.Vector(x,-span,-span),cad.Vector(1,0,0),cad.Vector(0,1,0))
    cut=shape.section(plane)
    wires=[part.Wire(group) for group in part.sortEdges(cut.Edges)]
    if len(wires)!=1 or not wires[0].isClosed() or not wires[0].isValid():
        raise ValueError("expected one valid closed section")
    face=part.Face(wires[0])
    if not face.isValid():
        raise ValueError("invalid closed section face")
    line=part.makeLine(cad.Vector(x,-span,z),cad.Vector(x,span,z))
    yy=crossings(wires[0],line,scale)
    direct=crossings(shape,line,scale)
    if len(yy)!=2 or len(direct)!=2 or max(abs(a-b) for a,b in zip(yy,direct))>1e-5:
        raise ValueError("the two transverse crossings must match the original component")
    middle=cad.Vector(x,sum(yy)/(2*scale),z)
    if not face.isInside(middle,1e-7,True):
        raise ValueError("crossing midpoint lies outside the closed section face")
    return dict(y_bounds_m=yy, direct_y_m=direct,width_m=yy[1]-yy[0],
                section_area_m2=face.Area*scale**2,perimeter_m=wires[0].Length*scale)


def measure(path):
    import FreeCAD as cad
    import Part
    ref=json.loads(RECORD.with_name("component-breadths.json").read_bytes())
    if hashlib.sha256(path.read_bytes()).hexdigest()!=ref["iges_sha256"]:
        raise ValueError("unexpected ONRT source")
    # Intersect the lateral surface of an x-axis cylinder, away from both ends.
    cylinder=Part.makeCylinder(2.,4.,cad.Vector(0.,0.,0.),cad.Vector(1.,0.,0.))
    side=max(cylinder.Faces,key=lambda f:f.Area)
    control=section(cad,Part,side,2.,1.,1.,10.)
    for value,exact in ((control["width_m"],2*math.sqrt(3)),(control["section_area_m2"],4*math.pi)):
        if not math.isclose(value,exact,rel_tol=1e-9):
            raise ValueError("cylinder section differs from the analytic reference")
    pick=max(ref["rows"],key=lambda r:r["additional_breadth_m"])
    meta=json.loads(RECORD.with_name("cad-crossings.json").read_bytes())
    scale=meta["cad_mm_to_ship_m"]
    shape=Part.read(str(path))
    shape.sewShape()
    ranked=sorted(components(shape),key=lambda c:-c.Area)
    height=pick["height_m"]
    runs=[]
    for offset in (-.25,0.,.25):
        x=pick["x_m"]+offset
        pair=[section(cad,Part,ranked[i-1],x/scale,(height-meta["draft_m"])/scale,scale,
                      shape.BoundBox.DiagonalLength) for i in (6,7)]
        left,right=sorted(pair,key=lambda r:r["y_bounds_m"][0])
        gap=right["y_bounds_m"][0]-left["y_bounds_m"][1]
        if gap<=0:
            raise ValueError("expected two separate section intervals")
        runs.append(dict(x_m=x,rank6=pair[0],rank7=pair[1],intervening_width_m=gap,
                         combined_width_m=sum(r["width_m"] for r in pair)))
    return dict(iges_sha256=ref["iges_sha256"],height_above_nominal_keel_m=height,
                cylinder_control=control,runs=runs)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("iges",type=Path)
    parser.add_argument("--check",action="store_true")
    args=parser.parse_args()
    result=measure(args.iges)
    if args.check:
        verify(result,json.loads(RECORD.with_name("closed-sections.json").read_bytes()))
    print(json.dumps(result,indent=2,allow_nan=False))
