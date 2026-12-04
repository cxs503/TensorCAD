"""Measure unresolved endpoint gaps in the central immersed section of ONRT."""
import argparse
import hashlib
import json
import math
from pathlib import Path

from tools.baseline_fleet.verify_onrt_bare_shell import RECORD, verify
from tools.baseline_fleet.verify_onrt_shell_boundaries import components


def endpoint_pairs(ends, threshold):
    """Match an endpoint only to a unique endpoint of another edge within threshold."""
    pairs, free = [], []
    for i, a in enumerate(ends):
        matches=[]
        for j,b in enumerate(ends):
            if a["edge"] == b["edge"]:
                continue
            d=math.dist(a["yz_m"], b["yz_m"])
            if d<=threshold:
                matches.append((j,d))
        if len(matches)>1:
            raise ValueError("ambiguous endpoint association")
        if not matches:
            free.append(i)
        elif matches[0][0]>i:
            j,d=matches[0]
            pairs.append(dict(i=i,j=j,distance_m=d))
    return dict(pairs=pairs,unmatched=free)


def measure(path):
    import FreeCAD as cad
    import Part
    control=[dict(edge=i//2,yz_m=yz) for i,yz in enumerate(((0.,0.),(0.,1.),(.0005,1.),(.0005,2.)))]
    if endpoint_pairs(control,.001)!=dict(pairs=[dict(i=1,j=2,distance_m=.0005)],unmatched=[0,3]):
        raise ValueError("two-segment analytical control failed")
    meta=json.loads(RECORD.with_name("cad-crossings.json").read_bytes())
    local=json.loads(RECORD.with_name("closed-sections.json").read_bytes())
    if hashlib.sha256(path.read_bytes()).hexdigest()!=meta["iges_sha256"]:
        raise ValueError("unexpected ONRT geometry")
    shape=Part.read(str(path))
    shape.sewShape()
    scale=meta["cad_mm_to_ship_m"]
    span=shape.BoundBox.DiagonalLength
    ranked=sorted(components(shape),key=lambda c:-c.Area)
    rows=[]
    for station in local["runs"]:
        x=station["x_m"]/scale
        plane=Part.makePlane(2*span,2*span,cad.Vector(x,-span,-span),cad.Vector(1,0,0),cad.Vector(0,1,0))
        ends=[]
        for rank in (2,3,5):
            for i,edge in enumerate(ranked[rank-1].section(plane).Edges):
                if edge.isClosed() or len(edge.Vertexes)!=2:
                    raise ValueError("expected separate open arcs in the central three components")
                ends.extend(dict(edge=[rank,i],yz_m=[v.Point.y*scale,v.Point.z*scale]) for v in edge.Vertexes)
        sensitivity=[]
        for tolerance in (1e-5,1e-4,1e-3):
            result=endpoint_pairs(ends,tolerance)
            sensitivity.append(dict(tolerance_m=tolerance,**result))
        free=[ends[i]["yz_m"] for i in sensitivity[-1]["unmatched"]]
        low=[p for p in free if p[1]<-1e-6]
        top=[p for p in free if abs(p[1])<=1e-6]
        if len(low)!=2 or len(top)!=2 or len(free)!=4:
            raise ValueError("expected two submerged ends and two waterline ends at 1 mm")
        rows.append(dict(x_m=station["x_m"],endpoints=ends,associations=sensitivity,
                         underwater_end_spacing_m=math.dist(*low),waterline_end_spacing_m=math.dist(*top)))
    return dict(iges_sha256=meta["iges_sha256"],ranks=[2,3,5],rows=rows)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("iges",type=Path)
    parser.add_argument("--check",action="store_true")
    args=parser.parse_args()
    report=measure(args.iges)
    if args.check:
        verify(report,json.loads(RECORD.with_name("central-section-gaps.json").read_bytes()))
    print(json.dumps(report,indent=2,allow_nan=False))
