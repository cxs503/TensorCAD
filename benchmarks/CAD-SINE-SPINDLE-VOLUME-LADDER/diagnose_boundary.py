#!/usr/bin/env python3
"""Diagnostic: replicate solid_of_revolution construction for the sine spindle
and locate the boundary edges (the public function raises before returning)."""
import math
import sys
from collections import Counter
from pathlib import Path

import numpy as np

_REPO_ROOT = Path(__file__).resolve().parents[2]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))

from tensorcad import mesh as meshlib
from tensorcad.geometry import MeshBuilder
from tensorcad.volume_xval import cosine_stations

L, R = 2.0, 1.0
radius = lambda x: R * math.sin(math.pi * x / L)

for stations, segments in [(16, 32), (32, 64), (64, 128)]:
    xs = cosine_stations(L, stations)
    radii = [float(radius(x)) for x in xs]
    axis_height = max(radii)
    thetas = [2.0 * math.pi * j / segments for j in range(segments)]
    builder = MeshBuilder(units="m")
    rings = []
    for x, r in zip(xs, radii):
        rings.append([builder.add_vertex((x, r * math.sin(t), axis_height + r * math.cos(t))) for t in thetas])
    for i in range(len(xs) - 1):
        for k in range(segments):
            nxt = (k + 1) % segments
            builder.add_quad(rings[i][k], rings[i][nxt], rings[i + 1][nxt], rings[i + 1][k])
    mesh = meshlib.remove_degenerate_faces(builder.build())
    counts = meshlib.edge_face_counts(mesh)
    boundary = [e for e, c in counts.items() if c == 1]
    nonman = [e for e, c in counts.items() if c > 2]
    # locate boundary edges by x of their endpoints
    vx = mesh.vertices
    bx = sorted(set(round(vx[a][0], 6) for a, b in boundary) | set(round(vx[b][0], 6) for a, b in boundary))
    print(f"stations={stations} segments={segments}: faces={len(mesh.faces)} verts={len(mesh.vertices)} "
          f"boundary={len(boundary)} nonmanifold={len(nonman)}")
    print(f"  r(0)={radii[0]!r}  r(L)={radii[-1]!r}  axis_height={axis_height!r}")
    print(f"  boundary-edge endpoint x-values: {bx}")
    # signed volume of the (open) mesh for reference
    try:
        print(f"  total_signed_volume={meshlib.total_signed_volume(mesh)!r}")
    except Exception as e:
        print(f"  volume err: {e}")
