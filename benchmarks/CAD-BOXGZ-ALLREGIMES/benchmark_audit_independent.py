#!/usr/bin/env python3
"""Independent review of CAD-BOXGZ-ALLREGIMES (m28988) - checks 1 & 2.

1. Wall-sided GZ vs the classical naval-architecture formula
   GZ(phi) = sin(phi) * (GM0 + BM0/2 * tan^2(phi)),  BM0 = B^2/(12T), GM0 = T/2 + BM0 - KG
   (valid only while tan(phi) < 2T/B, i.e. the wall-sided window).

2. Multi-regime GZ by an INDEPENDENT numerical integration of the rotated
   rectangle section: rotate the section corners into the world frame, clip
   against the waterline Z <= c, hold area = B*T by bisection on c, then
   shoelace the clipped polygon for (area, int Y dA, int Z dA).  This is a
   different code path from tensorcad.box_gz (which uses Newton on the exact
   chord derivative); here we use plain bisection + one Newton polish.

Check 3 (mesh-integrator sensitivity to geometry) lives in
audit_independent_check2.py -> audit_independent2.json.
"""
import json
import math
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))

from tensorcad.box_gz import box_gz

B, T, D, KG = 2.0, 0.8, 2.4, 0.6
ANGLES = [0, 10, 20, 30, 38.6598, 45, 60, 75, 85]
BM0 = B * B / (12 * T)
GM0 = T / 2 + BM0 - KG

# ---------- Check 1: wall-sided classical formula --------------------------
def wall_sided_gz(phi_deg):
    phi = math.radians(phi_deg)
    return math.sin(phi) * (GM0 + 0.5 * BM0 * math.tan(phi) ** 2)

print(f"[1] wall-sided limit tan(phi)=2T/B = {math.degrees(math.atan(2*T/B)):.6f} deg")
ws_check = {}
for ang in (10, 20, 30):
    ref = box_gz(breadth=B, draft=T, depth=D, kg=KG, heel_deg=ang).righting_arm
    got = wall_sided_gz(ang)
    ws_check[ang] = {"ref": ref, "classical": got,
                     "rel_err": abs(got - ref) / abs(ref)}
    print(f"    {ang:5.1f} deg: box_gz={ref:.12f} classical={got:.12f} "
          f"rel_err={ws_check[ang]['rel_err']:.3e}")

# ---------- Check 2: independent multi-regime integration -------------------
def rotate_corners(phi):
    half = 0.5 * B
    c, s = math.cos(phi), math.sin(phi)
    return [(y * c + z * s, -y * s + z * c) for (y, z) in
            ((-half, 0.0), (half, 0.0), (half, D), (-half, D))]

def clip_below(poly, h):
    out = []
    n = len(poly)
    for i in range(n):
        cur, nxt = poly[i], poly[(i + 1) % n]
        dc, dn = cur[1] - h, nxt[1] - h
        if dc <= 0:
            out.append(cur)
        if (dc < 0 < dn) or (dn < 0 < dc):
            f = dc / (dc - dn)
            out.append((cur[0] + f * (nxt[0] - cur[0]), h))
    return out

def shoelace(poly):
    a2 = fy = fz = 0.0
    n = len(poly)
    for i in range(n):
        y1, z1 = poly[i]
        y2, z2 = poly[(i + 1) % n]
        cr = y1 * z2 - y2 * z1
        a2 += cr
        fy += (y1 + y2) * cr
        fz += (z1 + z2) * cr
    return 0.5 * a2, fy / 6.0, fz / 6.0

def independent_gz(phi_deg):
    phi = math.radians(phi_deg)
    poly = rotate_corners(phi)
    target = B * T
    lo = min(z for _, z in poly)
    hi = max(z for _, z in poly)
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if mid <= lo or mid >= hi:
            break
        if shoelace(clip_below(poly, mid))[0] < target:
            lo = mid
        else:
            hi = mid
    c = 0.5 * (lo + hi)
    area, fy, fz = shoelace(clip_below(poly, c))
    ys = []
    n = len(poly)
    for i in range(n):
        y1, z1 = poly[i]
        y2, z2 = poly[(i + 1) % n]
        if z1 == z2:
            if z1 == c:
                ys.extend((y1, y2))
            continue
        if min(z1, z2) <= c <= max(z1, z2):
            f = (c - z1) / (z2 - z1)
            ys.append(y1 + f * (y2 - y1))
    if ys:
        chord = max(ys) - min(ys)
        if chord > 1e-15:
            c += (target - area) / chord
            area, fy, fz = shoelace(clip_below(poly, c))
    yB, zB = fy / area, fz / area
    return yB - KG * math.sin(phi)   # KN = Y_B, GZ = KN - KG sin(phi)

indep = {}
for ang in ANGLES:
    if ang == 0:
        continue
    ref = box_gz(breadth=B, draft=T, depth=D, kg=KG, heel_deg=ang).righting_arm
    got = independent_gz(ang)
    indep[ang] = {"ref": ref, "independent": got,
                  "rel_err": abs(got - ref) / abs(ref)}
    print(f"[2] {ang:6.2f} deg: box_gz={ref:.12f} independent={got:.12f} "
          f"rel_err={indep[ang]['rel_err']:.3e}")

out = {"check1_wall_sided_classical": ws_check,
       "check2_independent_integration": indep}
out_path = ROOT / "benchmarks/CAD-BOXGZ-ALLREGIMES/runs/case_cad_boxgz_allregimes/audit_independent.json"
out_path.parent.mkdir(parents=True, exist_ok=True)
out_path.write_text(json.dumps(out, indent=2))
print("\nwrote", out_path)
