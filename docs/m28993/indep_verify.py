"""Independent verification of CAD-CURVATURE-TORUS reference values."""
import math
import numpy as np

R, r = 2.0, 0.5

# --- 1. Closed-form principal curvature sum via TorusSurface fundamental forms ---
# Param: x=(R+r cos ph)cos th, y=(R+r cos ph)sin th, z=r sin ph
# First fundamental form: E=<x_th,x_th>, F=<x_th,x_ph>, G=<x_ph,x_ph>
# Second fundamental form: e=<x_thth, n>, f=<x_thph, n>, g=<x_phph, n>
# Principal curvatures: k1 = e/E, k2 = g/G (for this orthogonal parametrization)
def curv_sum(th, ph):
    ct, st = math.cos(th), math.sin(th)
    cp, sp = math.cos(ph), math.sin(ph)
    # derivatives (unscaled by 2pi; use raw angles)
    x_th = (-(R+r*cp)*st, (R+r*cp)*ct, 0.0)
    x_ph = (-r*sp*ct, -r*sp*st, r*cp)
    x_thth = (-(R+r*cp)*ct, -(R+r*cp)*st, 0.0)
    x_phph = (-r*cp*ct, -r*cp*st, -r*sp)
    x_thph = (r*sp*st, -r*sp*ct, 0.0)
    E = sum(a*a for a in x_th)
    G = sum(a*b for a,b in zip(x_ph,x_ph))
    # normal
    n = np.cross(x_th, x_ph)
    n = n / np.linalg.norm(n)
    e = np.dot(x_thth, n)
    g = np.dot(x_phph, n)
    k1 = e / E
    k2 = g / G
    return k1 + k2

# outer equator: ph=0 (any th)
s_outer = curv_sum(0.0, 0.0)
# inner equator: ph=pi
s_inner = curv_sum(0.0, math.pi)
print(f"Independent S(phi=0)  = {s_outer:.10f}  (ref 2.4)")
print(f"Independent S(phi=pi) = {s_inner:.10f}  (ref 1.3333333333)")
print(f"  closed form check: (R+2r)/(r(R+r)) = {(R+2*r)/(r*(R+r)):.10f}")
print(f"  closed form check: (R-2r)/(r(R-r)) = {(R-2*r)/(r*(R-r)):.10f}")

# --- 2. Integral of S dA over closed torus ---
# S = 1/r + cos(ph)/(R+r cos(ph)); dA = r(R+r cos(ph)) dth dph
# integral = int_0^{2pi} int_0^{2pi} [R + 2r cos(ph)] dth dph
N = 400
th = np.linspace(0, 2*np.pi, N, endpoint=False)
ph = np.linspace(0, 2*np.pi, N, endpoint=False)
TH, PH = np.meshgrid(th, ph)
S = 1.0/r + np.cos(PH)/(R + r*np.cos(PH))
dA = r*(R + r*np.cos(PH))
integral = np.sum(S * dA) * (2*np.pi/N)**2
print(f"Independent integral S dA (quadrature) = {integral:.10f}  (ref 4*pi^2*R = {4*math.pi**2*R:.10f})")

# --- 3. Surface area ---
area = np.sum(dA) * (2*np.pi/N)**2
print(f"Independent surface area (quadrature) = {area:.10f}  (ref 4*pi^2*R*r = {4*math.pi**2*R*r:.10f})")

# --- 4. Discrete mesh: check equator vertex count & analytic S at those vertices ---
from tensorcad.mesh_formats import torus
tri = torus(major=R, minor=r, nu=64, nv=32)
pts = tri.points
# find equator vertices (z~0)
eq = [i for i,p in enumerate(pts) if abs(p[2]) < 1e-6]
outer = [i for i in eq if pts[i][0] > 0]
inner = [i for i in eq if pts[i][0] < 0]
print(f"Equator vertices: {len(eq)} (outer {len(outer)}, inner {len(inner)})")
# analytic S at those vertices: recover ph from z = r sin(ph)
def analytic_S_at(p):
    ph = math.asin(p[2]/r) if abs(p[2]/r) < 1 else 0.0
    # z=0 -> ph=0 or pi; determine by x sign
    if p[0] > 0: ph = 0.0
    else: ph = math.pi
    return 1.0/r + math.cos(ph)/(R + r*math.cos(ph))
outer_analytic = [analytic_S_at(pts[i]) for i in outer]
inner_analytic = [analytic_S_at(pts[i]) for i in inner]
print(f"Analytic S outer equator: min={min(outer_analytic):.6f} max={max(outer_analytic):.6f} (should all be 2.4)")
print(f"Analytic S inner equator: min={min(inner_analytic):.6f} max={max(inner_analytic):.6f} (should all be 1.3333)")
