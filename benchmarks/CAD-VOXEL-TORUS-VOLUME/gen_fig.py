#!/usr/bin/env python3
"""Figures for CAD-VOXEL-TORUS-VOLUME (reads runs/results.json; re-runs the
finest rung for the occupancy slice, ~16 s).

fig1_convergence.png   |rel_err| vs actual spacing, log-log, with the 2 % gate
                       line and the O(h) worst-case bound A*h/2 for scale.
fig2_occupancy_slice.png  z=0 occupancy slice of the finest rung (staircase
                       boundary of the parity fill).
"""
from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

_REPO_ROOT = Path(__file__).resolve().parents[2]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))

base = Path(__file__).resolve().parent
results = json.loads((base / "runs" / "results.json").read_text())
rows = results["rungs"]
ref = results["ref"]["value"]
rel_tol = results["gate"]["rel_tol"]
R = float(results["params"]["R_m"])
r = float(results["params"]["r_m"])
area = 4.0 * math.pi**2 * R * r  # Pappus first theorem, torus surface area

# -- fig 1: convergence ladder ----------------------------------------------
fig, ax = plt.subplots(figsize=(7.0, 4.6), dpi=150)
h = [row["actual_spacing_m"][0] for row in rows]
err = [row["abs_rel_error"] for row in rows]
ax.loglog(h, err, "o-", color="tab:blue", lw=1.6, ms=7,
          label="|rel err| voxel vs Pappus")
ax.axhline(rel_tol, color="tab:red", ls="--", lw=1.2,
           label=f"gate rel_tol = {rel_tol:g}")
h_grid = np.logspace(math.log10(min(h)) - 0.1, math.log10(max(h)) + 0.1, 100)
ax.loglog(h_grid, area * h_grid / 2.0 / ref, ":", color="tab:gray", lw=1.4,
          label="O(h) worst case A$\\cdot$h/2")
ax.set_xlabel("actual cell spacing [m]")
ax.set_ylabel("|V$_{voxel}$ - V$_{ref}$| / V$_{ref}$")
ax.set_title("CAD-VOXEL-TORUS-VOLUME: 3-rung parity-fill ladder\n"
             f"V$_{{ref}}$ = 2$\\pi^2$Rr$^2$ = {ref:.6f} m$^3$ (R={R:g}, r={r:g})")
ax.grid(True, which="both", alpha=0.3)
ax.legend(fontsize=8)
fig.tight_layout()
fig.savefig(base / "fig1_convergence.png")
plt.close(fig)

# -- fig 2: occupancy slice, finest rung --------------------------------------
from tensorcad.mesh_volume import as_geometry_mesh, torus_mesh
from tensorcad.voxel_solid import solid_lattice

spacing = rows[-1]["nominal_spacing_m"]
mesh = as_geometry_mesh(torus_mesh(major=R, minor=r, nu=128, nv=64))
lat = solid_lattice(mesh, spacing=spacing)
nx, ny, nz = lat.shape
occ = np.frombuffer(lat.occupancy, dtype=np.uint8).reshape(nx, ny, nz)
k0 = nz // 2  # z = 0 plane (torus is z-symmetric)
slice2d = occ[:, :, k0].T  # rows = y, cols = x
fig, ax = plt.subplots(figsize=(7.2, 3.4), dpi=150)
im = ax.imshow(slice2d, origin="lower", cmap="Blues",
               extent=[-2.8, 2.8, -2.8, 2.8], aspect="auto")
ax.set_xlabel("x [m]")
ax.set_ylabel("y [m]")
ax.set_title(f"z=0 occupancy slice, finest rung (spacing {spacing} m, "
             f"shape {nx}x{ny}x{nz})\nsolid cells = {lat.solid_count}, "
             f"V = {lat.solid_volume:.4f} m$^3$")
fig.colorbar(im, ax=ax, label="occupancy (0 fluid / 1 solid)")
fig.tight_layout()
fig.savefig(base / "fig2_occupancy_slice.png")
plt.close(fig)

print("wrote", base / "fig1_convergence.png")
print("wrote", base / "fig2_occupancy_slice.png")
