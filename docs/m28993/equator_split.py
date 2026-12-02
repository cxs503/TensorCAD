"""Separate equator vertices by poloidal index j (v=0 outer, v=pi inner)."""
import math, sys
sys.path.insert(0, "/root/tp-agent/work/m28993")
from tensorcad.curvature import vertex_mean_curvature
from tensorcad.geometry import Mesh
from tensorcad.mesh_formats import torus

R, r = 2.0, 0.5
nu, nv = 64, 32
tri = torus(major=R, minor=r, nu=nu, nv=nv)
mesh = Mesh(vertices=tuple(tuple(p) for p in tri.points), faces=tuple(tuple(f) for f in tri.faces))
H = vertex_mean_curvature(mesh)
S = [2.0*h for h in H]

# vertex (i,j) -> index i*nv + j
def idx(i, j): return i*nv + j

# true outer equator: j=0 (v=0), all i
outer_true = [abs(S[idx(i,0)]) for i in range(nu)]
# true inner equator: j=16 (v=pi), all i
inner_true = [abs(S[idx(i,16)]) for i in range(nu)]

def med(v):
    s = sorted(v); n = len(s)
    return (s[n//2-1]+s[n//2])/2 if n%2==0 else s[n//2]

print(f"TRUE outer equator (j=0, v=0): analytic S=2.4")
print(f"  discrete |S|: min={min(outer_true):.6f} max={max(outer_true):.6f} median={med(outer_true):.6f}")
print(f"  rel err vs 2.4: {abs(med(outer_true)-2.4)/2.4*100:.3f}%")
print(f"TRUE inner equator (j=16, v=pi): analytic S=1.3333")
print(f"  discrete |S|: min={min(inner_true):.6f} max={max(inner_true):.6f} median={med(inner_true):.6f}")
print(f"  rel err vs 1.3333: {abs(med(inner_true)-1.3333333333)/1.3333333333*100:.3f}%")

# benchmark's x-sign selection
eq = [i for i,p in enumerate(mesh.vertices) if abs(p[2]) < 1e-6]
outer_x = [abs(S[i]) for i in eq if mesh.vertices[i][0] > 0]
inner_x = [abs(S[i]) for i in eq if mesh.vertices[i][0] < 0]
print(f"\nBenchmark x>0 'outer' selection: n={len(outer_x)} median={med(outer_x):.6f}")
print(f"Benchmark x<0 'inner' selection: n={len(inner_x)} median={med(inner_x):.6f}")
# how many of each are actually from v=0 vs v=pi?
from collections import Counter
def v_of(i): return (i % nv)
print("  x>0 selection: v-index counts =", Counter(v_of(i) for i in eq if mesh.vertices[i][0] > 0))
print("  x<0 selection: v-index counts =", Counter(v_of(i) for i in eq if mesh.vertices[i][0] < 0))
