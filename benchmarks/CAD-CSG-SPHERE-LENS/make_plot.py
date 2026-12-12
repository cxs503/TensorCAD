#!/usr/bin/env python3
"""Generate convergence plot for CAD-CSG-SPHERE-LENS benchmark."""
import json
import math
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# Load verdict
verdict_path = Path("benchmarks/CAD-CSG-SPHERE-LENS/verdict.json")
with open(verdict_path) as f:
    verdict = json.load(f)

ref_vol = verdict["ref"]["lens_volume"]
rungs = verdict["rungs"]
resolutions = [r["resolution"] for r in rungs]
volumes = [r["volume"] for r in rungs]
rel_errors = [r["rel_error"] for r in rungs]

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 5))

# Volume convergence
ax1.semilogy(resolutions, volumes, "o-", label="Computed Volume")
ax1.axhline(ref_vol, color="r", linestyle="--", label=f"Reference ({ref_vol:.6f})")
ax1.set_xlabel("Resolution (cells/axis)")
ax1.set_ylabel("Volume (m³)")
ax1.set_title("Volume Convergence")
ax1.legend()
ax1.grid(True, which="both", alpha=0.3)

# Relative error convergence
ax2.semilogy(resolutions, rel_errors, "s-", color="b")
ax2.axhline(verdict["tolerance"]["rel_tol"], color="r", linestyle="--", label=f"Tolerance ({verdict['tolerance']['rel_tol']})")
ax2.set_xlabel("Resolution (cells/axis)")
ax2.set_ylabel("Relative Error")
ax2.set_title("Relative Error vs Resolution")
ax2.legend()
ax2.grid(True, which="both", alpha=0.3)

plt.tight_layout()
plot_path = Path("benchmarks/CAD-CSG-SPHERE-LENS/convergence_plot.png")
fig.savefig(plot_path, dpi=150)
plt.close(fig)

print(f"Plot saved to {plot_path}")
