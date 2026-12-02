#!/usr/bin/env python3
"""Independent review of CAD-BOXGZ-ALLREGIMES (m28988) - part 2.

Check 3 (mesh-integrator sanity) done properly: build boxes with genuinely
different geometry (different depth / different draft) and confirm the mesh
integrator tracks the closed form, i.e. it is NOT returning a hardcoded value
or a disguised call to the B=2/T=0.8/D=2.4 closed form.
"""
import json
import math
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from tensorcad.box_gz import box_gz
from tensorcad.gz import righting_arm_curve
from tensorcad.geometry import MeshBuilder

def make_box(breadth, draft, depth, length=10.0):
    """Closed box mesh (12 triangles) spanning x in [0,L], y in [-B/2,B/2], z in [-T, D-T]."""
    b = MeshBuilder()
    corner = {}
    freeboard = depth - draft
    for x in (0.0, length):
        for y in (-0.5 * breadth, 0.5 * breadth):
            for z in (-draft, freeboard):
                corner[(x, y, z)] = b.add_vertex((x, y, z))
    def quad(p0, p1, p2, p3):
        a, b_, c, d = (corner[p] for p in (p0, p1, p2, p3))
        b.add_triangle(a, b_, c)
        b.add_triangle(a, c, d)
    lo, hi = -0.5 * breadth, 0.5 * breadth
    bottom, top = -draft, freeboard
    left, right = 0.0, length
    quad((left, lo, bottom), (left, hi, bottom), (right, hi, bottom), (right, lo, bottom))
    quad((left, lo, top), (right, lo, top), (right, hi, top), (left, hi, top))
    quad((left, lo, bottom), (right, lo, bottom), (right, lo, top), (left, lo, top))
    quad((left, hi, bottom), (left, hi, top), (right, hi, top), (right, hi, bottom))
    quad((left, lo, bottom), (left, lo, top), (left, hi, top), (left, hi, bottom))
    quad((right, lo, bottom), (right, hi, bottom), (right, hi, top), (right, lo, top))
    return b.build()

cases = [
    # (B, T, D, KG, label) - the benchmark case plus two geometrically different boxes
    (2.0, 0.8, 2.4, 0.6, "benchmark box B=2 T=0.8 D=2.4"),
    (2.0, 0.8, 2.0, 0.6, "shorter box B=2 T=0.8 D=2.0 (deck edge lower)"),
    (3.0, 1.0, 2.5, 0.7, "wider/deeper box B=3 T=1.0 D=2.5"),
]
angles = [10, 30, 45, 60, 85]
print("=== Check 3: mesh integrator tracks the closed form across different boxes ===")
rows = []
for B, T, D, KG, label in cases:
    mesh = make_box(B, T, D)
    curve = righting_arm_curve(mesh, kg=KG, angles_deg=angles, waterline_z=0.0, tolerance=1e-13)
    for i, ang in enumerate(angles):
        ref = box_gz(breadth=B, draft=T, depth=D, kg=KG, heel_deg=ang).righting_arm
        got = curve.gz[i]
        rel = abs(got - ref) / abs(ref) if ref else 0.0
        rows.append({"case": label, "angle": ang, "ref": ref, "got": got, "rel_err": rel})
        print(f"  {label:38s} {ang:5.1f} deg: ref={ref:.12f} got={got:.12f} rel_err={rel:.3e}")

# The three boxes must give DIFFERENT answers at 45 deg (proving no hardcode)
g45 = [r["got"] for r in rows if r["angle"] == 45]
print(f"\n  GZ(45) across the three boxes: {[f'{v:.12f}' for v in g45]}")
print(f"  -> distinct answers: {len(set(g45)) == 3} (must be True for a real integrator)")

out = {"check3_mesh_integrator_tracks_geometry": rows,
       "g45_distinct": len(set(g45)) == 3}
out_path = ROOT / "benchmarks/CAD-BOXGZ-ALLREGIMES/runs/case_cad_boxgz_allregimes/audit_independent2.json"
out_path.parent.mkdir(parents=True, exist_ok=True)
out_path.write_text(json.dumps(out, indent=2))
print("\nwrote", out_path)
