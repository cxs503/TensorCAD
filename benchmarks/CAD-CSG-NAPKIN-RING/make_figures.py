#!/usr/bin/env python3
"""Report figures for CAD-CSG-NAPKIN-RING (m31751).

Fig 1: the extracted napkin-ring mesh (finest rung 192) as a 3D surface.
Fig 2: volume rel-error convergence ladder vs the 2 % gate and an O(h^2) slope.

All numbers are read from runs/case_cad_csg_napkin_ring/results.json and the
finest-mesh .npy artifacts -- zero hand-copy.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d.art3d import Poly3DCollection

RUN = Path("runs/case_cad_csg_napkin_ring")
OUT = Path("runs/case_cad_csg_napkin_ring/figures")
OUT.mkdir(parents=True, exist_ok=True)

results = json.loads((RUN / "results.json").read_text())
verts = np.load(RUN / "finest_vertices.npy")
faces = np.load(RUN / "finest_faces.npy")

# --- Fig 1: extracted mesh -------------------------------------------------
fig = plt.figure(figsize=(7.2, 6.0))
ax = fig.add_subplot(111, projection="3d")
tris = verts[faces]
# decimate for display: every 4th triangle keeps the shape, speeds the render
polys = Poly3DCollection(tris[::4], facecolors="#4878b0", edgecolors="none", alpha=0.95)
ax.add_collection3d(polys)
lim = 1.15
ax.set_xlim(-lim, lim)
ax.set_ylim(-lim, lim)
ax.set_zlim(-lim, lim)
ax.set_box_aspect((1, 1, 1))
ax.set_xlabel("x / m")
ax.set_ylabel("y / m")
ax.set_zlabel("z / m")
ax.set_title(
    "CSG difference(Sphere R=1, Cylinder a=0.5) at 192^3\n"
    f"V_mesh = {results[-1]['volume_m3']:.6f} m^3 (ref 2.720699 m^3)"
)
fig.tight_layout()
fig.savefig(OUT / "fig1_mesh.png", dpi=150)
plt.close(fig)

# --- Fig 2: convergence ladder ---------------------------------------------
rungs = [r["rung"] for r in results]
errs = [r["rel_error"] for r in results]
fig, ax = plt.subplots(figsize=(6.4, 4.6))
ax.loglog(rungs, errs, "o-", color="#d65f5f", lw=2, ms=7, label="mesh volume rel. error")
# O(h^2) reference through the finest point (h ~ 1/rung)
slope = np.array([1.0 / r for r in rungs])
ref2 = errs[-1] * (slope / slope[-1]) ** 2
ax.loglog(rungs, ref2, "k--", lw=1, label="O(h$^2$) reference")
ax.axhline(0.02, color="gray", ls=":", lw=1.5, label="gate: rel_tol = 2 %")
ax.set_xlabel("grid resolution (cells per axis)")
ax.set_ylabel("rel. error of mesh volume")
ax.set_title("Napkin-ring volume convergence (3 rungs)")
ax.grid(True, which="both", alpha=0.3)
ax.legend(fontsize=8)
fig.tight_layout()
fig.savefig(OUT / "fig2_convergence.png", dpi=150)
plt.close(fig)

print("figures written to", OUT)
