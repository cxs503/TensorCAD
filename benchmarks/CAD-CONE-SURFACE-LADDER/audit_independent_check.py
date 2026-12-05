#!/usr/bin/env python3
"""Independent verification of BENCH-CAD-CONE-SURFACE-LADDER (m30380 R1).

Everything here is written from scratch (no tensorcad imports):
  1. reference A = pi*r*l + pi*r^2, r=1, h=2, l=sqrt(5)  [pure math]
  2. independent cone mesh (inscribed N-gonal pyramid + fan base cap)
     and area by 0.5*|cross| summation
  3. analytic closed form for the inscribed-pyramid area deficit
  4. volume by divergence theorem (independent) vs (1/3) pi r^2 h
  5. compare all against the repo's rerun results.json
"""
import json
import math

R, H = 1.0, 2.0
L = math.sqrt(R * R + H * H)

# --- 1. reference, two independent derivations -----------------------------
A_ref = math.pi * R * L + math.pi * R * R          # pi*r*l + pi*r^2
A_ref2 = math.pi * R * (R + L)                       # pi*r*(r+sqrt(r^2+h^2))
V_ref = (1.0 / 3.0) * math.pi * R * R * H            # (1/3) pi r^2 h
print(f"A_ref (pi*r*l+pi*r^2)      = {A_ref!r}")
print(f"A_ref (pi*r*(r+sqrt(r^2+h^2))) = {A_ref2!r}")
print(f"two derivations agree to   = {abs(A_ref-A_ref2)/A_ref:.3e}")
print(f"V_ref (1/3 pi r^2 h)       = {V_ref!r}")

# --- 2. independent mesh + area --------------------------------------------
def cone_area_independent(n):
    """Inscribed N-gonal pyramid: apex at (0,0,H/2), base ring at z=-H/2,
    base cap fanned from centre. Area = sum 0.5*|cross|."""
    pts = [(R * math.cos(2 * math.pi * k / n),
            R * math.sin(2 * math.pi * k / n), -H / 2) for k in range(n)]
    apex = (0.0, 0.0, H / 2)
    centre = (0.0, 0.0, -H / 2)
    def tri_area(a, b, c):
        ux, uy, uz = b[0]-a[0], b[1]-a[1], b[2]-a[2]
        vx, vy, vz = c[0]-a[0], c[1]-a[1], c[2]-a[2]
        cx, cy, cz = uy*vz-uz*vy, uz*vx-ux*vz, ux*vy-uy*vx
        return 0.5 * math.sqrt(cx*cx + cy*cy + cz*cz)
    area = 0.0
    for k in range(n):
        k2 = (k + 1) % n
        area += tri_area(apex, pts[k], pts[k2])      # lateral
        area += tri_area(centre, pts[k2], pts[k])    # base cap
    return area

def cone_volume_independent(n):
    """Divergence theorem: V = (1/3) sum over triangles of
    dot(v0, cross(v1, v2)) for outward-oriented faces."""
    pts = [(R * math.cos(2 * math.pi * k / n),
            R * math.sin(2 * math.pi * k / n), -H / 2) for k in range(n)]
    apex = (0.0, 0.0, H / 2)
    centre = (0.0, 0.0, -H / 2)
    def dot_cross(a, b, c):
        ux, uy, uz = b[0]-a[0], b[1]-a[1], b[2]-a[2]
        vx, vy, vz = c[0]-a[0], c[1]-a[1], c[2]-a[2]
        cx, cy, cz = uy*vz-uz*vy, uz*vx-ux*vz, ux*vy-uy*vx
        return a[0]*cx + a[1]*cy + a[2]*cz
    vol = 0.0
    for k in range(n):
        k2 = (k + 1) % n
        vol += dot_cross(apex, pts[k], pts[k2])       # outward
        vol += dot_cross(centre, pts[k2], pts[k])     # outward (down)
    return abs(vol) / 6.0  # V=(1/6) sum det[v0,v1,v2] (unit tetra check: 1/6)

# --- 3. analytic inscribed-pyramid area (closed form) -----------------------
def cone_area_closed_form(n):
    """Lateral: n triangles, base chord c=2R sin(pi/n), slant height
    sqrt(H^2 + R^2 cos^2(pi/n)); base: regular N-gon (n/2) R^2 sin(2pi/n)."""
    s = math.sin(math.pi / n)
    c = math.cos(math.pi / n)
    lateral = n * R * s * math.sqrt(H * H + R * R * c * c)
    base = 0.5 * n * R * R * math.sin(2 * math.pi / n)
    return lateral + base

# --- 4. compare against repo rerun ------------------------------------------
with open("runs/case_cad_cone_surface_ladder/results.json") as f:
    res = json.load(f)

print("\nrung  n    repo_area            indep_area           closed_form        repo_vol             indep_vol")
ok = True
for rung, n in zip([1, 2, 3], [32, 64, 128]):
    repo_a = res["got"][str(rung)]["surface_area"]
    repo_v = res["got"][str(rung)]["volume"]
    ia = cone_area_independent(n)
    cf = cone_area_closed_form(n)
    iv = cone_volume_independent(n)
    d1 = abs(ia - repo_a) / repo_a
    d2 = abs(cf - repo_a) / repo_a
    d3 = abs(iv - repo_v) / repo_v
    ok &= (d1 < 1e-12 and d2 < 1e-12 and d3 < 1e-12)
    print(f"  {rung}   {n:<4d} {repo_a:.15f} {ia:.15f} {cf:.15f} {repo_v:.15f} {iv:.15f}")
    print(f"       d(indep-repo)={d1:.2e}  d(closed-repo)={d2:.2e}  d(vol)={d3:.2e}")

# --- 5. final gate: finest rung vs spec tolerance ----------------------------
finest = res["abs_rel_error"]["3"]["surface_area"]
print(f"\nfinest-rung abs rel area error (repo) = {finest!r}")
print(f"my independent rel error (n=128)       = {abs(cone_area_independent(128)-A_ref)/A_ref!r}")
print(f"spec tolerance = 0.02 -> gate: {'PASS' if finest <= 0.02 else 'FAIL'}")
print(f"monotonic (repo): {res['monotonicity']}; my check: "
      f"{abs(cone_area_independent(32)-A_ref) > abs(cone_area_independent(64)-A_ref) > abs(cone_area_independent(128)-A_ref)}")
print(f"\nALL INDEPENDENT CHECKS: {'PASS' if ok else 'FAIL'}")
