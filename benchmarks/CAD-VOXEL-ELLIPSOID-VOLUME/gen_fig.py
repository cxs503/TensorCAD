#!/usr/bin/env python3
"""Generate report figures for CAD-VOXEL-ELLIPSOID-VOLUME from results.json (zero hand-copy)."""
from __future__ import annotations

import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

base = Path(__file__).resolve().parent
_REPO = base.parents[1]
res = json.loads((_REPO / "runs" / "case_cad_voxel_ellipsoid" / "results.json").read_text())
rows = res["rows"]
ref = res["ref_volume_m3"]

# Fig 1: convergence ladder, log-log, with 2nd-order reference line
fig, ax = plt.subplots(figsize=(6.4, 4.4))
h = [r["cell_size_m"] for r in rows]
e = [r["rel_error_volume"] for r in rows]
eh = [r["rel_error_occupied"] for r in rows]
ax.loglog(h, e, "o-", color="tab:blue", label="partial-fill VoxelGrid.volume()")
ax.loglog(h, eh, "s--", color="tab:orange", label="hard-count occupied_volume()")
h_ref = np.array(h)
ax.loglog(h_ref, e[0] * (h_ref / h[0]) ** -2, ":", color="tab:blue", alpha=0.6,
          label="2nd-order reference (slope -2)")
ax.axhline(0.02, color="red", lw=0.8, ls="-.", label="rel_tol = 0.02")
ax.set_xlabel("characteristic cell size (m)")
ax.set_ylabel("abs relative volume error")
ax.set_title("CAD-VOXEL-ELLIPSOID-VOLUME: 3-rung convergence\n"
             f"ref = (4/3)·pi·a·b·c = {ref:.6f} m³, a,b,c = 1.0, 0.7, 0.5")
ax.grid(True, which="both", alpha=0.3)
ax.legend(fontsize=8)
fig.tight_layout()
fig.savefig(_REPO / "runs" / "case_cad_voxel_ellipsoid" / "fig_convergence.png", dpi=130)
plt.close(fig)

# Fig 2: volume vs analytic, per rung (bar + ref line)
fig, ax = plt.subplots(figsize=(6.4, 4.2))
labels = [f"n={r['resolution']}" for r in rows]
vols = [r["volume_m3"] for r in rows]
bars = ax.bar(labels, vols, color="tab:blue", alpha=0.85)
ax.axhline(ref, color="red", lw=1.2, ls="--", label=f"analytic {ref:.6f} m³")
for b, v, r in zip(bars, vols, rows):
    ax.annotate(f"{v:.6f}\n({r['rel_error_volume']:.2e})",
                (b.get_x() + b.get_width() / 2, v),
                ha="center", va="bottom", fontsize=8)
ax.set_ylabel("voxel partial-fill volume (m³)")
ax.set_title("Voxel-grid volume vs analytic ellipsoid volume")
ax.set_ylim(min(vols) * 0.999, max(vols) * 1.001)
ax.legend(fontsize=8)
fig.tight_layout()
fig.savefig(_REPO / "runs" / "case_cad_voxel_ellipsoid" / "fig_volume_vs_ref.png", dpi=130)
plt.close(fig)
print("figures written")
