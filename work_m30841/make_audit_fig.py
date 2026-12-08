#!/usr/bin/env python3
"""Audit figure for m30841: independent-route convergence data."""
import json
import math

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

data = json.load(open("/root/tp-agent/work/m30841/work_m30841/independent_recompute.json"))
rungs = data["rungs"]
R = 1.0

hs = [2.0 * math.pi * R / r["grid"][0] for r in rungs]
errs = [abs(r["rel_error_A"]) for r in rungs]
mc = [r["vol_routeC_monte_carlo"] for r in rungs]
mc_se = [r["mc_standard_error"] for r in rungs]
ref = data["ref_evaluated"]

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4.6))

ax1.loglog(hs, errs, "o-", color="tab:blue", label="|rel vol err|, own divergence-theorem route")
ax1.loglog([hs[0], hs[-1]], [errs[0], errs[0] * (hs[0] / hs[-1]) ** 2], "--", color="gray",
           label="O(h^2) reference slope")
ax1.axhline(0.02, color="r", ls=":", label="tolerance 0.02")
ax1.set_xlabel("radial arc length 2*pi*r/n_radial (m)")
ax1.set_ylabel("|relative volume error|")
ax1.set_title("Independent recompute (m30841): volume deficit vs 2*pi")
ax1.legend(fontsize=8)
ax1.grid(True, which="both", alpha=0.3)

ax2.semilogx(hs, mc, "s-", color="tab:green", label="Monte Carlo estimate (4e5 pts)")
ax2.errorbar(hs, mc, yerr=mc_se, fmt="none", color="tab:green", alpha=0.5, capsize=4)
ax2.axhline(ref, color="k", ls="--", label=f"2*pi = {ref:.6f}")
ax2.set_xlabel("radial arc length 2*pi*r/n_radial (m)")
ax2.set_ylabel("volume (m^3)")
ax2.set_title("Independent MC route vs analytic reference")
ax2.legend(fontsize=8)
ax2.grid(True, which="both", alpha=0.3)

fig.suptitle("CAD-CYLINDER-VOLUME-LADDER - independent audit m30841 (audits m30813)", fontsize=10)
fig.tight_layout()
fig.savefig("/root/tp-agent/work/m30841/work_m30841/audit_convergence.png", dpi=150)
print("figure written")
