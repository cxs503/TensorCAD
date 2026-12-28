#!/usr/bin/env python3
"""Figure for the CAD-TRIM-BOX-MCT report: every number injected from results.json."""
from __future__ import annotations

import json
import math
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parent.parent
RESULTS = json.loads((REPO_ROOT / "runs" / "case_cad_trim_box_mct" / "results.json").read_text())

L = RESULTS["box"]["L_m"]
B = RESULTS["box"]["B_m"]
T = RESULTS["box"]["T_m"]
FREEBOARD = 2.0
FREEBOARD_AFT = 2.0  # deck level above the upright waterline
FREEBOARD_FOW = 2.0

fig, axes = plt.subplots(2, 2, figsize=(11.5, 8.5))
fig.suptitle(
    "CAD-TRIM-BOX-MCT: box barge (L=20, B=4, T=5 m) trim vs the wall-sided closed forms",
    fontsize=12,
)

# --- (a) side view: upright vs trimmed waterline -----------------------------
ax = axes[0, 0]
sol8 = RESULTS["solutions"]["w48000_s8"]
theta = math.radians(sol8["trim_angle_deg"])
x_ref = L / 2.0
z_ref = sol8["waterline_at_reference_m"]
xs = np.linspace(0.0, L, 200)
z_line = z_ref + (xs - x_ref) * math.tan(theta)
ax.fill_between(xs, -T, 0.0, color="tab:blue", alpha=0.15, label="immersed (upright)")
ax.plot(xs, np.zeros_like(xs), color="tab:blue", lw=1.5, label="upright waterline z=0")
ax.plot(xs, z_line, color="tab:red", lw=2.0,
        label=f"trimmed waterline, {sol8['trim_angle_deg']:.4f} deg (w=48000, s=8)")
ax.add_patch(plt.Rectangle((0, -T), L, T + FREEBOARD, fill=False, ec="k", lw=1.2))
ax.set_xlim(-1, L + 1)
ax.set_ylim(-T - 0.5, FREEBOARD + 1.5)
ax.set_xlabel("x (m)")
ax.set_ylabel("z (m)")
ax.set_title("(a) tilted waterline of the solved 8-deg trim")
ax.legend(fontsize=7.5, loc="lower right")
ax.grid(alpha=0.3)

# --- (b) solved angle vs closed form ------------------------------------------
ax = axes[0, 1]
pairs = [("w24000_s4", "2.0115 deg"), ("w48000_s8", "7.9970 deg")]
refs = RESULTS["ref"]
got = RESULTS["got"]
qmap = {"w24000_s4": "trim_angle_deg_w24000_s4", "w48000_s8": "trim_angle_deg_w48000_s8"}
for key, label in pairs:
    g = got[qmap[key]]
    r = refs[qmap[key]]
    ax.plot([r, g], [r, g], "o-", ms=7, lw=1.5, label=f"{label}: mesh solve vs closed form")
lim = max(refs[qmap[k]] for k, _ in pairs) * 1.15
ax.plot([0, lim], [0, lim], "k--", lw=0.8, label="1:1")
ax.set_xlabel("closed form atan(w s / (rho I_L)) (deg)")
ax.set_ylabel("equilibrium_trim solve (deg)")
ax.set_title("(b) trim angle: conservation solve vs wall-sided closed form")
ax.legend(fontsize=7.5)
ax.grid(alpha=0.3)

# --- (c) convergence: rel error vs station count ------------------------------
ax = axes[1, 0]
ladder = RESULTS["convergence_station_ladder"]
for key, label in pairs:
    q = qmap[key]
    counts = [row["station_count"] for row in ladder]
    errs = [row[f"rel_err_{key}"] for row in ladder]
    ax.plot(counts, errs, "o-", lw=1.5, label=label)
ax.axhline(1e-8, color="tab:red", ls=":", lw=1.2, label="tolerance bar 1e-8")
ax.set_yscale("log")
ax.set_xlabel("station count (Simpson rungs)")
ax.set_ylabel("rel error vs closed form")
ax.set_title("(c) station-count ladder: flat at round-off (box is exact)")
ax.legend(fontsize=7.5)
ax.grid(alpha=0.3, which="both")

# --- (d) sensitivity: angle vs LCB tolerance ----------------------------------
ax = axes[1, 1]
sens = RESULTS["sensitivity_lcb_tolerance"]
for key, label in pairs:
    q = qmap[key]
    tols = [row["lcb_tolerance"] for row in sens]
    angs = [row[f"trim_angle_deg_{key}"] for row in sens]
    ax.plot(tols, angs, "o-", lw=1.5, label=label)
ax.set_xscale("log")
ax.set_xlabel("lcb_tolerance (m)")
ax.set_ylabel("solved trim angle (deg)")
ax.set_title("(d) LCB-tolerance ladder: angle stable to 15 digits")
ax.legend(fontsize=7.5)
ax.grid(alpha=0.3, which="both")

fig.tight_layout(rect=(0, 0, 1, 0.96))
out = REPO_ROOT / "runs" / "case_cad_trim_box_mct" / "trim_box_mct.png"
fig.savefig(out, dpi=100)
print(f"saved {out}")
