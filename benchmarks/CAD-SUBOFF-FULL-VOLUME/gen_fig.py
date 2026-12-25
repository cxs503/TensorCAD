#!/usr/bin/env python3
"""Figures for CAD-SUBOFF-FULL-VOLUME: occupancy slices + error ladder.

Reads runs/case_cad_suboff_full_volume/results.json (zero hand transcription)
and regenerates the fine voxel grid for the two field slices. Writes
figure_slices_errors.png into the same runs directory.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

_REPO_ROOT = Path(__file__).resolve().parents[2]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from tensorcad import SuboffFullField, to_voxel_grid


def main() -> int:
    runs_dir = _REPO_ROOT / "runs" / "case_cad_suboff_full_volume"
    results = json.loads((runs_dir / "results.json").read_text())
    rows = results["rows"]
    ref_vol = results["ref_volume_m3"]
    rel_tol = results["gates"]["rel_tol"]

    # -- fine grid slices ------------------------------------------------------
    fine = rows[-1]["resolution"]
    grid = to_voxel_grid(SuboffFullField(), tuple(fine))
    sdf = grid.sdf
    ox, oy, oz = grid.origin
    hx, hy, hz = grid.spacing
    nx, ny, nz = grid.shape

    j0 = int(round((0.0 - oy) / hy - 0.5))  # y ~ 0 plane
    k0 = int(round((0.0 - oz) / hz - 0.5))  # z ~ 0 plane
    xz = sdf[:, j0, :] < 0.0                # (nx, nz)
    xy = sdf[:, :, k0] < 0.0                # (nx, ny)

    x_min, x_max = ox, ox + nx * hx
    y_min, y_max = oy, oy + ny * hy
    z_min, z_max = oz, oz + nz * hz

    fig, axes = plt.subplots(1, 3, figsize=(15.0, 4.2))
    ax1, ax2, ax3 = axes

    ax1.imshow(xz.T, origin="lower", aspect="equal", cmap="gray_r",
               extent=[x_min, x_max, z_min, z_max], interpolation="nearest")
    ax1.set_title(f"SUBOFF full config, y=0 slice ({fine[0]}x{fine[1]}x{fine[2]} cells)")
    ax1.set_xlabel("x [m]")
    ax1.set_ylabel("z [m]")

    ax2.imshow(xy.T, origin="lower", aspect="equal", cmap="gray_r",
               extent=[x_min, x_max, y_min, y_max], interpolation="nearest")
    ax2.set_title("z=0 slice: hull + horizontal fin pair")
    ax2.set_xlabel("x [m]")
    ax2.set_ylabel("y [m]")

    cell = [row["cell_size_m"] for row in rows]
    err = [100.0 * row["rel_error_volume"] for row in rows]
    err_hard = [100.0 * row["rel_error_occupied"] for row in rows]
    ax3.plot(cell, err, "o-", label="VoxelGrid.volume() (partial fill)")
    ax3.plot(cell, err_hard, "s--", label="occupied_volume (hard count)")
    ax3.axhline(100.0 * rel_tol, color="r", ls=":",
                label=f"predeclared rel_tol = {rel_tol:.0%}")
    for c, e, r in zip(cell, err, rows):
        ax3.annotate(f"{e:.3f}% @ {r['resolution']}", (c, e),
                     textcoords="offset points", xytext=(6, 6), fontsize=8)
    ax3.set_xscale("log")
    ax3.set_yscale("log")
    ax3.set_xlabel("characteristic cell size [m]")
    ax3.set_ylabel("|rel err| vs 0.70754064 m$^3$ [%]")
    ax3.set_title("2-rung voxel ladder vs closed-form union volume")
    ax3.legend(fontsize=8)
    ax3.grid(True, which="both", alpha=0.3)

    fig.suptitle("CAD-SUBOFF-FULL-VOLUME: min-union voxel volume conserves the "
                 "closed-form quadrature reference", fontsize=11)
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    out = runs_dir / "figure_slices_errors.png"
    fig.savefig(out, dpi=150)
    print(f"figure -> {out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
