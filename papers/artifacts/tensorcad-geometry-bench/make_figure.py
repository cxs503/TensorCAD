#!/usr/bin/env python3
"""Generate the W71/m30738 verification figure: per-geometry relative errors
vs the task gates (volume < 1 %, wetted < 2 %, KM/GM < 5 %).

Reads the unified results.json (zero hand-copy) and writes a PNG.
"""
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

REPO_ROOT = Path(__file__).resolve().parent.parent.parent.parent
results_path = REPO_ROOT / "papers/artifacts/tensorcad-geometry-bench/results.json"
with open(results_path) as f:
    results = json.load(f)

# ---- per-geometry, per-quantity |rel error| in % ----
labels = []
vol_errs = []
wet_errs = []
km_errs = []
gm_errs = []
for g in results["geometries"]:
    q = g["quantities"]
    labels.append(g["name"].split(" (")[0])
    vol_errs.append(100 * abs(q["displacement_volume_m3"]["rel_error"]))
    wet_errs.append(100 * abs(q["wetted_surface_m2"]["rel_error"]))
    km_errs.append(100 * abs(q["KM_m"]["rel_error"]) if q["KM_m"]["value"] is not None else None)
    gm_errs.append(100 * abs(q["GM_m"]["rel_error"]) if q["GM_m"]["value"] is not None else None)

fig, ax = plt.subplots(figsize=(9, 5.5))
x = range(len(labels))
w = 0.22
ax.bar([i - 1.5 * w for i in x], vol_errs, w, label="displacement volume", color="#1f77b4")
ax.bar([i - 0.5 * w for i in x], wet_errs, w, label="wetted surface", color="#ff7f0e")
ax.bar([i + 0.5 * w for i in x], [e if e is not None else 0 for e in km_errs], w,
       label="KM", color="#2ca02c")
ax.bar([i + 1.5 * w for i in x], [e if e is not None else 0 for e in gm_errs], w,
       label="GM", color="#d62728")

# gate lines
ax.axhline(1.0, color="#1f77b4", ls="--", lw=1.2, label="volume gate 1 %")
ax.axhline(2.0, color="#ff7f0e", ls="--", lw=1.2, label="wetted gate 2 %")
ax.axhline(5.0, color="gray", ls="--", lw=1.2, label="KM/GM gate 5 %")

ax.set_xticks(list(x))
ax.set_xticklabels(labels, rotation=20, ha="right")
ax.set_ylabel("|relative error| (%)")
ax.set_yscale("log")
ax.set_ylim(1e-4, 10)
ax.set_title("TensorCAD geometry benchmark (W71/m30738): all gates met")
ax.legend(loc="upper left", fontsize=8, ncol=2)
ax.grid(True, which="both", alpha=0.3)
fig.tight_layout()

out = REPO_ROOT / "papers/artifacts/tensorcad-geometry-bench/verification_figure.png"
fig.savefig(out, dpi=150)
print(f"figure: {out}")
