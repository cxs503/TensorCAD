#!/usr/bin/env python3
"""Generate convergence figures for CAD-S60-MESH-CLOSEDFORM-LADDER."""
from __future__ import annotations

import json
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
results_path = ROOT / "runs" / "case_cad_s60_mesh_ladder" / "results.json"

with open(results_path) as f:
    data = json.load(f)

rungs = ["1", "2", "3"]
grids = [81, 161, 321]
vol_errors = [data["abs_rel_error"][r]["displacement_volume"] for r in rungs]
area_errors = [data["abs_rel_error"][r]["maximum_section_area"] for r in rungs]

fig, ax = plt.subplots(figsize=(8, 6))
ax.plot(grids, vol_errors, 'o-', label='Displacement Volume', linewidth=2)
ax.plot(grids, area_errors, 's-', label='Maximum Section Area', linewidth=2)
ax.axhline(y=0.02, color='r', linestyle='--', label='Tolerance (2%)')
ax.set_xlabel('Number of Stations (nx)')
ax.set_ylabel('Relative Error')
ax.set_title('Series 60 (Cb=0.7) Mesh Integration Convergence')
ax.legend()
ax.grid(True, alpha=0.3)
ax.set_yscale('log')

fig.savefig(ROOT / "runs" / "case_cad_s60_mesh_ladder" / "convergence.png")
plt.close(fig)

print("Figure saved to runs/case_cad_s60_mesh_ladder/convergence.png")
