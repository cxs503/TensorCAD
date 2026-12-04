"""Analytic cross-section intervals, areas and first moments for separated and hollow prisms."""
import argparse
import json
import math
from pathlib import Path

from tensorcad.bonjean import section_properties, section_waterline_intervals
from tensorcad.geometry import Mesh
from tensorcad.section_gz import prism_mesh

RECORD = Path(__file__).resolve().parents[2]/"docs/benchmarks/sectional-voids/result.json"


def rectangle(left, right, bottom, top):
    return ((left,bottom),(right,bottom),(right,top),(left,top))


def twin_hulls():
    a,b = (prism_mesh(rectangle(left,right,0.,2.),4.) for left,right in ((-2.,-1.),(1.,2.)))
    return Mesh(vertices=a.vertices+b.vertices, faces=a.faces+tuple(tuple(i+len(a.vertices) for i in f) for f in b.faces))


def hollow_prism():
    outer = rectangle(-2.,2.,0.,2.)
    hole = rectangle(-.25,1.25,.5,1.5)
    vertices = tuple((x,y,z) for x in (0.,4.) for ring in (outer,hole) for y,z in ring)
    faces = []
    def quad(a,b,c,d):
        faces.extend(((a,b,c),(a,c,d)))
    for i in range(4):
        j = (i+1)%4
        quad(i,j,8+j,8+i)
        quad(4+j,4+i,12+i,12+j)
        quad(j,i,4+i,4+j)
        quad(8+i,8+j,12+j,12+i)
    return Mesh(vertices=vertices,faces=tuple(faces))


def reference(kind, z):
    """Independent rectangular strips, width in m and moments in m³."""
    if kind == "twin":
        return ((-2.,-1.),(1.,2.)),2*z,0.,.5*z
    depth = min(1.,max(0.,z-.5))
    void = 1.5*depth
    area = 4*z-void
    intervals = ((-2.,-.25),(1.25,2.)) if .5 <= z < 1.5 else ((-2.,2.),)
    return intervals,area,-.5*void/area,(2*z*z-(.5+.5*depth)*void)/area


def measure():
    rows = []
    for kind, mesh in (("twin",twin_hulls()),("hollow",hollow_prism())):
        for station in (.5,2.,3.5):
            for draft in (.25,.5,1.,1.5,1.75,2.):
                intervals,area,y,z = reference(kind,draft)
                if draft == 2.:
                    intervals=()
                observed = section_waterline_intervals(mesh,station,draft)
                section = section_properties(mesh,station,draft)
                if len(observed) != len(intervals):
                    raise ValueError("incorrect number of occupied intervals")
                for actual,wanted in zip(observed,intervals,strict=True):
                    if not all(math.isclose(a,b,abs_tol=1.e-12,rel_tol=0.) for a,b in zip(actual,wanted,strict=True)):
                        raise ValueError("incorrect waterline crossing")
                errors = [section.area-area,section.centroid_y-y,section.centroid_z-z]
                if max(map(abs,errors))>1.e-11:
                    raise ValueError("section area or first moment disagrees with the rectangular reference")
                rows.append(dict(geometry=kind,station_m=station,draft_m=draft,occupied_intervals_m=observed,
                                 area_m2=section.area,reference_area_m2=area,centroid_y_m=section.centroid_y,
                                 centroid_z_m=section.centroid_z,reference_centroid_yz_m=[y,z],
                                 envelope_area_m2=4*draft,area_error_m2=errors[0],centroid_error_m=errors[1:]))
    return dict(length_m=4.,rows=rows)


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--check",action="store_true")
    args=p.parse_args()
    report=json.dumps(measure(),indent=2,allow_nan=False)
    if args.check and json.loads(report)!=json.loads(RECORD.read_bytes()):
        raise ValueError("archived disjoint or nested section changed")
    print(report)
