"""Audit free boundaries of the sewn ONRT surfaces in the design-waterline frame."""
import argparse
import hashlib
import json
import math
from pathlib import Path

from tools.baseline_fleet.verify_onrt_bare_shell import RECORD, verify


def components(shape):
    if shape.ShapeType == "Compound":
        for child in shape.childShapes():
            yield from components(child)
    elif shape.ShapeType in ("Shell", "Face"):
        yield shape
    else:
        raise ValueError(f"unexpected sewn component {shape.ShapeType}")


def boundaries(component, scale, band):
    import Part

    shell = Part.makeShell([component]) if component.ShapeType == "Face" else component
    edges = shell.getFreeEdges().Edges
    lengths = {"submerged": [], "above": [], "waterline_band_or_crossing": []}
    for edge in edges:
        bounds = edge.BoundBox
        if bounds.ZMax*scale < -band:
            group = "submerged"
        elif bounds.ZMin*scale > band:
            group = "above"
        else:
            group = "waterline_band_or_crossing"
        lengths[group].append(edge.Length*scale)
    return dict(kind=component.ShapeType, faces=len(component.Faces), closed=shell.isClosed(),
                area_m2=component.Area*scale**2,
                z_bounds_m=[component.BoundBox.ZMin*scale,component.BoundBox.ZMax*scale],
                edges={key:dict(count=len(vals),length_m=math.fsum(vals)) for key,vals in lengths.items()})


def measure(path):
    import FreeCAD as cad
    import Part

    ref=json.loads(RECORD.with_name("cad-crossings.json").read_bytes())
    if hashlib.sha256(path.read_bytes()).hexdigest()!=ref["iges_sha256"]:
        raise ValueError("unexpected ONRT geometry")
    band = 1e-6
    box=Part.makeBox(4.,2.,1.,cad.Vector(0.,0.,-2.))
    open_shell=Part.makeShell([face for face in box.Faces if face.CenterOfMass.z < -1.0001])
    controls=[boundaries(shell,1.,band) for shell in (box.Shells[0],open_shell)]
    if sum(g["count"] for g in controls[0]["edges"].values()) or controls[1]["edges"]["submerged"] != dict(count=4,length_m=12.):
        raise ValueError("closed or open box boundary disagrees with its analytic perimeter")
    shape=Part.read(str(path))
    input_faces=len(shape.Faces)
    shape.sewShape()
    rows=sorted((boundaries(c,ref["cad_mm_to_ship_m"],band) for c in components(shape)),
                key=lambda r:-r["area_m2"])
    if sum(r["faces"] for r in rows)!=input_faces:
        raise ValueError("sewed components do not account for input faces")
    totals={key:dict(count=sum(r["edges"][key]["count"] for r in rows),
                     length_m=math.fsum(r["edges"][key]["length_m"] for r in rows))
            for key in controls[0]["edges"]}
    return dict(iges_sha256=ref["iges_sha256"],ship_m_per_cad_mm=ref["cad_mm_to_ship_m"],
                freecad_version=cad.Version()[:3],occt_version=Part.OCC_VERSION,waterline_z_m=0.,
                classification_band_m=band,control_boxes=controls,input_faces=input_faces,
                sewn_shells=len(shape.Shells),solids=len(shape.Solids),components=rows,totals=totals)


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("iges",type=Path)
    parser.add_argument("--check", action="store_true")
    args=parser.parse_args()
    data=measure(args.iges)
    if args.check:
        verify(data,json.loads(RECORD.with_name("shell-boundaries.json").read_bytes()))
    print(json.dumps(data,indent=2,allow_nan=False))
