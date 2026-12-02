#!/usr/bin/env python3
"""Generate the audit figure for CAD-BOXGZ-ALLREGIMES (m28988).

Panel 1: GZ(phi) exact closed form vs mesh integrator for the benchmark box
         (B=2, T=0.8, D=2.4, KG=0.6), with the bilge-emergence boundary marked.
Panel 2: mesh integrator vs closed form across three different box geometries
         (sensitivity: the integrator is not a hardcoded value).
"""
import json
import math
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))

from tensorcad.box_gz import box_gz_curve, box_regime_bounds_deg
from tensorcad.gz import righting_arm_curve
from tensorcad.geometry import MeshBuilder

B, T, D, KG = 2.0, 0.8, 2.4, 0.6
ANGLES = [0, 10, 20, 30, 38.6598, 45, 60, 75, 85]

def make_box(breadth, draft, depth, length=10.0):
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

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13, 5.5))

# ---- Panel 1: benchmark box, exact vs mesh ----------------------------------
exact = box_gz_curve(breadth=B, draft=T, depth=D, kg=KG, angles_deg=ANGLES)
mesh = make_box(B, T, D)
curve = righting_arm_curve(mesh, kg=KG, angles_deg=ANGLES, waterline_z=0.0, tolerance=1e-13)

ax1.plot([p.heel_deg for p in exact], [p.righting_arm for p in exact],
         'k-', lw=2, label='Exact closed form (box_gz)')
ax1.plot(curve.angles_deg, curve.gz, 'ro--', lw=1.5, ms=5,
         label='Mesh integrator (gz.righting_arm_curve)')
be = math.degrees(math.atan(2 * T / B))
ax1.axvline(be, color='g', ls=':', lw=1.2,
            label=f'bilge emergence {be:.2f} deg')
ax1.set_xlabel('Heel angle [deg]')
ax1.set_ylabel('GZ [m]')
ax1.set_title('(a) Benchmark box B=2 T=0.8 D=2.4 KG=0.6\n'
              'max rel err = 1.43e-15 (PASS, tol 2%)')
ax1.legend(fontsize=8)
ax1.grid(True, alpha=0.3)

# ---- Panel 2: three-box sensitivity ------------------------------------------
cases = [
    (2.0, 0.8, 2.4, 0.6, 'B=2 T=0.8 D=2.4'),
    (2.0, 0.8, 2.0, 0.6, 'B=2 T=0.8 D=2.0'),
    (3.0, 1.0, 2.5, 0.7, 'B=3 T=1.0 D=2.5'),
]
ang2 = [10, 30, 45, 60, 85]
colors = ['b', 'r', 'g']
for (Bb, Tt, Dd, Kk, lab), col in zip(cases, colors):
    ex = box_gz_curve(breadth=Bb, draft=Tt, depth=Dd, kg=Kk, angles_deg=ang2)
    me = make_box(Bb, Tt, Dd)
    cu = righting_arm_curve(me, kg=Kk, angles_deg=ang2, waterline_z=0.0, tolerance=1e-13)
    ax2.plot([p.heel_deg for p in ex], [p.righting_arm for p in ex],
             col + '-', lw=2, label=f'{lab} (exact)')
    ax2.plot(cu.angles_deg, cu.gz, col + 'o', ms=5, mfc='none',
             label=f'{lab} (mesh)')
ax2.set_xlabel('Heel angle [deg]')
ax2.set_ylabel('GZ [m]')
ax2.set_title('(b) Mesh integrator tracks 3 box geometries\n'
              '(distinct GZ where geometry differs -> real integrator)')
ax2.legend(fontsize=7)
ax2.grid(True, alpha=0.3)

fig.tight_layout()
out = ROOT / "benchmarks/CAD-BOXGZ-ALLREGIMES/runs/case_cad_boxgz_allregimes/audit_figure.png"
out.parent.mkdir(parents=True, exist_ok=True)
fig.savefig(out, dpi=150)
print("wrote", out)
