#!/usr/bin/env python3
"""Diagnostic: does the volume integration converge correctly once the
floating-point stern-tip artifact (r(L)=sin(pi)=1.22e-16) is snapped to 0?
This isolates 'pole handling' from 'integration'. Not a gate."""
import math
import sys
from pathlib import Path

_REPO_ROOT = Path(__file__).resolve().parents[2]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))

from tensorcad import volume_xval as vx

L, R = 2.0, 1.0
ref = math.pi * R * R * L / 2.0
SNAP = 1e-12

def radius_raw(x):
    return R * math.sin(math.pi * x / L)

def radius_snapped(x):
    r = R * math.sin(math.pi * x / L)
    return 0.0 if r < SNAP else r

print(f"ref volume = {ref!r}")
for name, rad in [("raw", radius_raw), ("snapped", radius_snapped)]:
    print(f"--- {name} ---")
    prev = None
    for stations, segments in [(16, 32), (32, 64), (64, 128)]:
        try:
            mesh = vx.solid_of_revolution(rad, length=L, stations=stations, segments=segments)
            vol = vx.volume_divergence(mesh)
            topo = vx.topology_report(mesh)
            rel = (vol - ref) / ref
            mono = "n/a" if prev is None else ("ok" if abs(rel) < prev else "NOT-MONOTONIC")
            print(f"  {stations}x{segments}: vol={vol:.10f} rel={rel:+.6e} "
                  f"watertight={topo['watertight']} faces={topo['faces']} mono={mono}")
            prev = abs(rel)
        except Exception as e:
            print(f"  {stations}x{segments}: RAISED {type(e).__name__}: {e}")
            break
# triangle-free cross-check
sec = vx.volume_revolution_sectional(radius_raw, length=L, samples=200_001)
print(f"sectional (triangle-free) = {sec!r}  rel={(sec-ref)/ref:+.3e}")
