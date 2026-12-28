#!/usr/bin/env python3
"""Generate convergence plot for CAD-CSG-SPHERE-SHELL benchmark."""
import json
import math
import sys
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

# Load verdict
verdict_path = Path("benchmarks/CAD-CSG-SPHERE-SHELL/verdict.json")
with open(verdict_path) as f:
    verdict = json.load(f)

ref = verdict["ref"]["shell_volume"]
rungs = verdict["rungs"]
resolutions = [r["resolution"] for r in rungs]
rel_errors = [r["rel_error"] for r in rungs]
volumes = [r["volume"] for r in rungs]

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 5))

# Plot 1: Volume convergence
ax1.semilogy(resolutions, rel_errors, 'o-', color='#2196F3', linewidth=2, markersize=8, label='rel_error')
ax1.axhline(y=verdict["tolerance"]["rel_tol"], color='red', linestyle='--', linewidth=1.5, label=f'tolerance ({verdict["tolerance"]["rel_tol"]*100}%)')
ax1.set_xlabel('Resolution (cells/axis)')
ax1.set_ylabel('Relative Error (log scale)')
ax1.set_title('CSG Sphere-Shell: Volume Convergence')
ax1.legend()
ax1.grid(True, alpha=0.3)
ax1.set_xticks(resolutions)

# Plot 2: Volume vs resolution
ax2.plot(resolutions, volumes, 's-', color='#4CAF50', linewidth=2, markersize=8, label='Computed Volume')
ax2.axhline(y=ref, color='red', linestyle='--', linewidth=1.5, label=f'Reference (7π/6 = {ref:.6f})')
ax2.set_xlabel('Resolution (cells/axis)')
ax2.set_ylabel('Volume (m³)')
ax2.set_title('CSG Sphere-Shell: Volume vs Resolution')
ax2.legend()
ax2.grid(True, alpha=0.3)
ax2.set_xticks(resolutions)

plt.tight_layout()
out_path = Path("benchmarks/CAD-CSG-SPHERE-SHELL/convergence.png")
fig.savefig(str(out_path), dpi=150, bbox_inches='tight')
plt.close()
print(f"Plot saved to {out_path}")
