"""Measure ONRT transverse boundary intersections directly from the original CAD faces."""
import argparse
import hashlib
import json
import math
from pathlib import Path

from tensorcad.fleet_baseline import field_from_points, sample_mixed_sheet
from tensorcad.iges import read_iges
from tools.baseline_fleet.verify_onrt_bare_shell import RECORD, verify


def crossings(shape, transverse_line, scale):
    cut = shape.section(transverse_line)
    if cut.Edges:
        raise ValueError("line and station boundary overlap along an edge")
    return sorted(v.Point.y*scale for v in cut.Vertexes)


def cuts(cad, part, shape, x, heights, scale):
    box = shape.BoundBox
    span = box.DiagonalLength
    ymin, zmin = box.YMin-span, box.ZMin-span
    station = part.makePlane(3*span,3*span,cad.Vector(x,ymin,zmin),cad.Vector(1,0,0),cad.Vector(0,1,0))
    section = shape.section(station)
    result = []
    for z in heights:
        line = part.makeLine(cad.Vector(x,ymin,z),cad.Vector(x,box.YMax+span,z))
        via_station = crossings(section,line,scale)
        direct = crossings(shape,line,scale)
        if len(via_station) != len(direct):
            raise ValueError(f"intersection routes disagree at x={x}, z={z}: {via_station}, {direct}")
        mismatch = max((abs(s-d) for s,d in zip(via_station,direct,strict=True)),default=0.)
        if mismatch>1.e-4:
            raise ValueError(f"CAD routes differ by {mismatch} m")
        result.append(dict(y_m=via_station,direct_y_m=direct,max_route_error_m=mismatch))
    return result


def measure(path):
    import FreeCAD as cad
    import Part as part

    # A pair of disjoint boxes gives four independently known intersections.
    controls = []
    for y in (-2.,1.):
        box = part.makeBox(4.,1.,2.,cad.Vector(0.,y,0.))
        sample, = cuts(cad,part,box,2.,[1.],1.)
        if sample["y_m"] != [y,y+1.] or sample["direct_y_m"] != sample["y_m"]:
            raise ValueError("box intersection control failed")
        controls.append(sample)
    input_report = json.loads(RECORD.with_name("bounded-sheets.json").read_bytes())
    if hashlib.sha256(path.read_bytes()).hexdigest()!=input_report["iges_sha256"]:
        raise ValueError("ONRT source digest mismatch")
    model=read_iges(str(path))
    # FreeCAD returns millimetres. IGES raw coordinates and physical ship
    # coordinates are linked by the scale pinned by the regional study.
    scale=input_report["metres_per_unit"]/(1000.*model.metres_per_unit)
    if model.metres_per_unit!=1. or scale!=.154:
        raise ValueError("unexpected source model units")
    shape=part.read(str(path))
    run=input_report["runs"][-1]
    lo,hi=run["x_bounds_m"]
    dx=(hi-lo)/(run["nx"]-1)
    draft=input_report["reference_draft_m"]
    dz=draft/(run["nz"]-1)
    full,_=sample_mixed_sheet(model,model.surfaces(),1/(input_report["metres_per_unit"]*run["samples_per_metre"]))
    factor=input_report["metres_per_unit"]
    points=[(x*factor,y*factor,z*factor+draft) for x,y,z in full]
    opts=dict(dx=run["dx_max_m"],dz=run["dz_max_m"],min_x=lo,max_x=hi,fit_bounds=True)
    sampled=field_from_points(points,draft,**opts,fill_longitudinal_gaps=False)
    filled=field_from_points(points,draft,**opts)
    if (filled.nx,filled.nz,filled.filled_nodes) != (run["nx"],run["nz"],run["complete"]["observed_nodes"]):
        raise ValueError("sampled envelope differs from the pinned lattice")
    kk=[round(f*(run["nz"]-1)) for f in (.125,.375,.625,.875)]
    heights=[(k*dz-draft)/scale for k in kk]  # design waterline is z=0 in file coordinates
    rows=[]
    for fraction in (.125,.625,.78125,.8125,.875,.9375):
        i=round(fraction*(run["nx"]-1))
        x=lo+i*dx
        samples=cuts(cad,part,shape,x/scale,heights,scale)
        for k,d in zip(kk,samples,strict=True):
            extreme=max(map(abs,d["y_m"]),default=0.)
            rows.append(dict(i=i,k=k,x_m=x,z_above_keel_m=k*dz,**d,
                             directly_sampled=sampled.b[i][k]>0.,envelope_half_breadth_m=filled.b[i][k],
                             exact_extreme_half_breadth_m=extreme,envelope_minus_exact_m=filled.b[i][k]-extreme))
    rms=math.sqrt(math.fsum(r["envelope_minus_exact_m"]**2 for r in rows)/len(rows))
    return dict(iges_sha256=input_report["iges_sha256"],freecad_version=cad.Version()[:3],occt_version=part.OCC_VERSION,
                cad_mm_to_ship_m=scale,draft_m=draft,faces=len(shape.Faces),solids=len(shape.Solids),
                x_bounds_m=[lo,hi],nx=run["nx"],nz=run["nz"],two_box_control=controls,extreme_half_breadth_rms_m=rms,rows=rows)


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("iges",type=Path)
    p.add_argument("--check",action="store_true")
    args=p.parse_args()
    report=measure(args.iges)
    if args.check:
        verify(report,json.loads(RECORD.with_name("cad-crossings.json").read_bytes()))
    print(json.dumps(report,indent=2,allow_nan=False))
