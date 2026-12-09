#!/usr/bin/env python3
"""Audit figure for m30983: Kovasznay u/v fields + module-vs-independent-vs-spec probe check.

All probe numbers are read from audit_independent.json (zero hand-copy).
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT))

from tensorcad.kovasznay import KovasznayFlow  # noqa: E402

indep = json.loads((HERE / "audit_independent.json").read_text())
flow = KovasznayFlow(reynolds_number=40.0)
probes = ((0.0, 0.25), (0.0, 0.5), (0.5, 0.25))

xs = [x / 100.0 for x in range(-50, 151)]
ys = [y / 100.0 for y in range(-50, 151)]
U = [[flow.velocity(x, y)[0] for x in xs] for y in ys]
V = [[flow.velocity(x, y)[1] for x in xs] for y in ys]

fig, axes = plt.subplots(1, 3, figsize=(15, 4.6))
for ax, field, title in ((axes[0], U, "u = 1 - e$^{\\lambda x}$ cos(2$\\pi$y)"),
                         (axes[1], V, "v = $\\lambda$/2$\\pi$ e$^{\\lambda x}$ sin(2$\\pi$y)")):
    im = ax.contourf(xs, ys, field, levels=40, cmap="RdBu_r")
    fig.colorbar(im, ax=ax, label="velocity [non-dim]")
    for (px, py) in probes:
        ax.plot(px, py, "ko", ms=6, mfc="yellow", mec="k")
    ax.set_xlabel("x"); ax.set_ylabel("y")
    ax.set_title(title)
    ax.set_aspect("equal")

# probe-point comparison: module vs independent closed form (the reference route)
ax = axes[2]
labels, mod_vals, ind_vals = [], [], []
for idx, row in enumerate(indep["rows"], start=1):
    for comp in ("u", "v"):
        labels.append(f"p{idx} {comp}")
        mod_vals.append(row["module"][comp])
        ind_vals.append(row["indep"][comp])
xpos = np.arange(len(labels))
w = 0.38
ax.bar(xpos - w / 2, mod_vals, w, label="module (KovasznayFlow)", color="tab:blue")
ax.bar(xpos + w / 2, ind_vals, w, label="independent closed form (ref)", color="tab:orange")
# spec reference markers for p1 (the only spec-defined probe)
ax.plot(0 - w / 2, 1.0, "k^", ms=9, label="spec ref u(0,0.25)=1.0")
ax.plot(1 - w / 2, -0.15338407146682986, "k^", ms=9, label="spec ref v(0,0.25)")
ax.set_xticks(xpos); ax.set_xticklabels(labels, rotation=45, ha="right", fontsize=8)
ax.set_ylabel("velocity [non-dim]")
ax.set_title("probe points: module vs independent (max rel diff "
             f"{indep['worst']['velocity_rel_error_module_vs_indep']:.1e})")
ax.legend(fontsize=7)
ax.axhline(0.0, color="k", lw=0.5)

fig.suptitle("Kovasznay (1948) exact steady NS, Re=40 — audit m30983 "
             f"(NS residual {indep['worst']['ns_residual_scratch']:.1e}, round-off)")
fig.tight_layout()

out = ROOT / "runs" / "case_cad_kovasznay" / "figures"
out.mkdir(parents=True, exist_ok=True)
fig.savefig(out / "audit_m30983_fields_probecheck.png", dpi=150)
plt.close(fig)
print(out / "audit_m30983_fields_probecheck.png")
