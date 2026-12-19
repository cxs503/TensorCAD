#!/usr/bin/env python3
"""Report figures for m33466 audit of BENCH-CAD-CONE-CURVATURE-LADDER."""
import json
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

REPO = Path(__file__).resolve().parents[1]
RERUN = json.loads((REPO / "runs" / "CAD-CONE-CURVATURE-LADDER" / "results.json").read_text())
OUT = REPO / "work_m33466" / "figs"
OUT.mkdir(parents=True, exist_ok=True)

a = math.radians(30.0)
COT = 1.0 / math.tan(a)
got = RERUN["got"]["curvatures_by_step"]

# ---- Fig 1: convergence (log-log error vs h) ----
fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.4), dpi=110)
for ax, s in zip(axes, (2.0, 4.0)):
    hs, errs = [], []
    for h in (0.008, 0.004, 0.002, 0.001):
        row = got[f"s{s}_h{h}"]
        ref = COT / s
        hs.append(h)
        errs.append(abs(row["kappa_circumferential"] - ref) / ref)
    ax.loglog(hs, errs, "o-", color="tab:blue", lw=1.2, ms=4, label="kappa_circ rel. error (rerun)")
    h0 = np.array(hs)
    ax.loglog(h0, errs[0] * (h0 / hs[0]) ** 4, "k--", lw=1, label="O(h$^4$) reference")
    ax.set_xlabel("step h (m)")
    ax.set_ylabel("relative error")
    ax.set_title(f"s = {s} m")
    ax.grid(True, which="both", alpha=0.3)
    ax.legend(fontsize=7, loc="upper right")
fig.suptitle("Richardson-extrapolated level-set curvature: convergence ladder (auditor rerun)", fontsize=9)
fig.tight_layout()
fig.savefig(OUT / "fig1_convergence.png", bbox_inches="tight")
plt.close(fig)

# ---- Fig 2: 1/s scaling ----
fig, ax = plt.subplots(figsize=(5.4, 3.6), dpi=110)
ss = np.linspace(1.0, 6.0, 100)
ax.loglog(ss, COT / ss, "k-", lw=1.2, label=r"analytic $\kappa_c=\cot(30^\circ)/s$")
for s, mk in ((2.0, "o"), (4.0, "s")):
    row = got[f"s{s}_h0.001"]
    ax.loglog([s], [row["kappa_circumferential"]], mk, color="tab:red", ms=7,
              label=f"rerun s={s} m (h=1 mm)")
ax.set_xlabel("slant distance s (m)")
ax.set_ylabel(r"$\kappa_{circ}$ (1/m)")
ax.set_title(r"1/s scaling of circumferential curvature (exponent $-1$)", fontsize=9)
ax.grid(True, which="both", alpha=0.3)
ax.legend(fontsize=7)
fig.tight_layout()
fig.savefig(OUT / "fig2_scaling.png", bbox_inches="tight")
plt.close(fig)

# ---- Fig 3: cone surface + probes + normal ----
fig = plt.figure(figsize=(5.4, 4.2), dpi=110)
ax = fig.add_subplot(projection="3d")
t = np.linspace(0, 2 * np.pi, 60)
sgrid = np.linspace(0.5, 5.0, 40)
S, T = np.meshgrid(sgrid, t)
X = S * math.sin(a) * np.cos(T)
Y = S * math.sin(a) * np.sin(T)
Z = S * math.cos(a)
ax.plot_surface(X, Y, Z, alpha=0.25, color="tab:blue", rstride=4, cstride=4)
for s in (2.0, 4.0):
    p = np.array([s * math.sin(a), 0.0, s * math.cos(a)])
    n = np.array([math.cos(a), 0.0, -math.sin(a)])
    ax.scatter(*p, color="tab:red", s=28, zorder=5)
    ax.quiver(*p, *n, length=0.9, color="tab:red", arrow_length_ratio=0.3)
    ax.text(p[0] + 0.15, 0.15, p[2], f"s={s} m\nk_c={COT / s:.4f}", fontsize=7)
ax.set_box_aspect((1, 1, 1.4))
ax.set_title("Cone (half-angle 30 deg), probes and outward normals", fontsize=9)
fig.tight_layout()
fig.savefig(OUT / "fig3_cone.png", bbox_inches="tight")
plt.close(fig)

for f in sorted(OUT.glob("*.png")):
    print(f.name, f.stat().st_size, "bytes")
