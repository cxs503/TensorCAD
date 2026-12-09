#!/usr/bin/env python3
"""Convergence figure for CAD-SUBOFF-VOXEL-VOLUME (m30938).

Plots the partial-fill and boolean-occupancy voxel volume errors against the
published DARPA SUBOFF displacement (0.699211 m^3) across the three rungs,
with the 2% tolerance band. All numbers are read from results.json (zero
hand-transcription).
"""
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

_REPO_ROOT = Path(__file__).resolve().parents[2]
results = json.loads((_REPO_ROOT / "runs" / "case_cad_suboff_voxel" / "results.json").read_text())
rows = results["rows"]
ref = results["ref_volume_m3"]
tol = results["gates"]["rel_tol"]

resolutions = [f"{r['resolution'][0]}×{r['resolution'][1]}×{r['resolution'][2]}" for r in rows]
cell_sizes = [r["cell_size_m"] for r in rows]
partial_err = [r["rel_error_volume"] for r in rows]
hard_err = [r["rel_error_occupied"] for r in rows]

fig, ax = plt.subplots(figsize=(7, 4.5))
x = range(len(rows))
ax.plot(x, [100 * e for e in partial_err], "o-", color="#1f77b4", label="partial-fill $VoxelGrid.volume()$")
ax.plot(x, [100 * e for e in hard_err], "s--", color="#d62728", label="boolean occupancy $occupied_volume()$")
ax.axhline(100 * tol, color="gray", ls=":", lw=1, label=f"rel_tol = {100*tol:.0f}%")
ax.axhline(0, color="black", lw=0.8)
ax.set_xticks(x)
ax.set_xticklabels(resolutions, fontsize=8)
ax.set_xlabel("grid rung (cells per axis)")
ax.set_ylabel("|volume − 0.699211| / 0.699211  (%)")
ax.set_title("SUBOFF bare-hull SDF voxel volume vs published displacement\n"
             "(Groves, Huang & Chang 1989, DTRC/SHD-1298-01)")
ax.legend(fontsize=8, loc="upper right")
ax.grid(alpha=0.3)
for i, (e, h) in enumerate(zip(partial_err, hard_err)):
    ax.annotate(f"{100*e:+.4f}%", (i, 100 * e), textcoords="offset points",
                xytext=(0, 8), fontsize=8, color="#1f77b4")
    ax.annotate(f"{100*h:+.4f}%", (i, 100 * h), textcoords="offset points",
                xytext=(0, -14), fontsize=8, color="#d62728")
fig.tight_layout()
out = _REPO_ROOT / "benchmarks" / "CAD-SUBOFF-VOXEL-VOLUME" / "runs" / "suboff_voxel_convergence.png"
out.parent.mkdir(parents=True, exist_ok=True)
fig.savefig(out, dpi=150)
print(f"figure written to {out}")
