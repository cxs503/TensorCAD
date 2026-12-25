#!/usr/bin/env python3
"""Audit figures for m35131 (independent re-verification of CAD-PC6-HYDRO-LADDER).

Fig 1: convergence ladder of the re-run (rel error vs resolution, tol 1e-3).
Fig 2: independent reference check - direct 2-D quadrature convergence ladder
       (N vs rel deviation, predeclared threshold 1e-6) + adaptive-quad point.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parent.parent
FIG_DIR = HERE / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

results = json.loads((REPO_ROOT / "runs/case_cad_pc6_hydro_ladder/results.json").read_text())
iv = json.loads((HERE / "independent_verify.json").read_text())

# ---- Fig 1: convergence ladder (re-run) ----
rungs = results["rungs"]
grids = [r["longitudinal_stations"] for r in rungs]
labels = {
    "displacement_volume": "displacement volume $\\nabla$ (gated)",
    "waterplane_area": "waterplane area $A_{wp}$ (gated)",
    "block_coefficient": "block coefficient $C_b$ (gated)",
    "prismatic_coefficient": "prismatic coefficient $C_p$ (reported)",
    "midship_coefficient": "midship coefficient $C_m$ (reported)",
}
fig, ax = plt.subplots(figsize=(7.6, 4.8), dpi=110)
for key, label in labels.items():
    series = [r["relative_error"][key] for r in rungs]
    ax.loglog(grids, series, "o-", linewidth=1.6, markersize=5, label=label)
ax.axhline(1e-3, color="crimson", linestyle="--", linewidth=1.4, label="gate: rel tol 1e-3")
ax.set_xlabel("longitudinal stations (levels = 2*stations - 1)")
ax.set_ylabel("abs rel error vs analytic closed form")
ax.set_title("CAD-PC6-HYDRO-LADDER - re-run m35131 (deterministic, byte-identical to m35127)")
ax.grid(True, which="both", alpha=0.3)
ax.legend(fontsize=8, loc="upper right")
fig.tight_layout()
fig.savefig(FIG_DIR / "convergence_ladder_audit.png")
plt.close(fig)

# ---- Fig 2: independent reference check ----
ladder = iv["direct_2d_convergence"]["rel_dev_ladder"]
Ns = [2001, 4001, 8001, 16001, 32001, 64001]
fig, ax = plt.subplots(figsize=(7.6, 4.8), dpi=110)
ax.loglog(Ns, ladder, "o-", linewidth=1.6, markersize=5,
          label="direct 2-D quadrature (non-separated formulation)")
ax.axhline(1e-6, color="crimson", linestyle="--", linewidth=1.4,
           label="predeclared threshold 1e-6")
# adaptive quad deviations (from ref_check: independent[1] is the quad value)
for key, color in (("displacement_volume", "tab:green"),
                   ("waterplane_area", "tab:blue"),
                   ("block_coefficient", "tab:orange")):
    rc = iv["ref_check"][key]
    dev = abs(rc["independent"][1] - rc["declared"]) / abs(rc["declared"])
    ax.axhline(dev, color=color, linestyle=":", linewidth=1.4,
               label=f"adaptive quad {key.split('_')[0]} dev {dev:.0e}")
ax.set_xlabel("grid resolution N (per axis)")
ax.set_ylabel("abs rel deviation vs declared ref")
ax.set_title("Independent reference check - declared refs converge from an independent path")
ax.grid(True, which="both", alpha=0.3)
ax.legend(fontsize=7.5, loc="lower left")
fig.tight_layout()
fig.savefig(FIG_DIR / "independent_ref_check.png")
plt.close(fig)
print("figures written to", FIG_DIR)
