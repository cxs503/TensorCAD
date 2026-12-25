#!/usr/bin/env python3
"""Reviewer figure for m35136: fillet-solid volume ladder + error decomposition."""
import json
import math
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, "/root/tp-agent/work/m35136")

W, H, L, R = 2.0, 1.0, 4.0, 0.25
V = (W * H - (4 - math.pi) * R * R) * L
RINGS = [8, 16, 32]

res = json.load(open("/root/tp-agent/work/m35136/runs/case_cad_fillet_solid_volume/results.json"))
rows = {r["arc_points"]: r for r in res["results"]}

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4.2))

# left: volume ladder
ax1.plot(RINGS, [rows[n]["volume_mesh"] for n in RINGS], "o-", color="tab:blue",
         label="mesh volume (divergence theorem)")
ax1.axhline(V, color="tab:red", ls="--", label=f"closed form {V:.6f} m$^3$")
ax1.set_xlabel("arc_points (chords per fillet arc)")
ax1.set_ylabel("volume (m$^3$)")
ax1.set_title("3-D fillet solid: mesh volume ladder")
ax1.legend(fontsize=8)
ax1.grid(alpha=0.3)

# right: rel error vs analytic chord-deficit prediction
errs = [rows[n]["rel_error"] for n in RINGS]
pred = [4 * L * (math.pi / 4 - (n / 2) * math.sin(math.pi / (2 * n))) * R * R / V for n in RINGS]
ax2.loglog(RINGS, errs, "o-", color="tab:blue", label="observed rel. error")
ax2.loglog(RINGS, pred, "s--", color="tab:green", label="analytic chord-deficit prediction")
ax2.axhline(1e-4, color="tab:red", ls=":", label="tolerance 1e-4")
ax2.set_xlabel("arc_points")
ax2.set_ylabel("rel. error vs closed form")
ax2.set_title("Convergence: O(h$^2$), ratios 3.99 / 4.00")
ax2.legend(fontsize=8)
ax2.grid(alpha=0.3, which="both")

fig.suptitle("CAD-FILLET-SOLID-VOLUME — R1 independent review (m35136)", fontsize=10)
fig.tight_layout()
fig.savefig("/root/tp-agent/work/m35136/docs/m35136/convergence_review.png", dpi=130)
print("saved")
