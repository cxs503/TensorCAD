#!/usr/bin/env python3
"""Figure for CAD-KOVASZNAY-EXACT report: Kovasznay u/v fields + probe-point check."""
from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from tensorcad.kovasznay import KovasznayFlow  # noqa: E402

flow = KovasznayFlow(reynolds_number=40.0)
probes = ((0.0, 0.25), (0.0, 0.5), (0.5, 0.25))

# --- field grid ------------------------------------------------------------
xs = [x / 100.0 for x in range(-50, 151)]
ys = [y / 100.0 for y in range(-50, 151)]
U = [[flow.velocity(x, y)[0] for x in xs] for y in ys]
V = [[flow.velocity(x, y)[1] for x in xs] for y in ys]

fig, axes = plt.subplots(1, 2, figsize=(11, 4.6))
for ax, field, title in ((axes[0], U, "u = 1 - e^{lam x} cos(2πy)"),
                         (axes[1], V, "v = lam/(2π) e^{lam x} sin(2πy)")):
    im = ax.contourf(xs, ys, field, levels=40, cmap="RdBu_r")
    fig.colorbar(im, ax=ax, label="velocity [non-dim]")
    for (px, py) in probes:
        ax.plot(px, py, "ko", ms=6, mfc="yellow", mec="k")
    ax.set_xlabel("x"); ax.set_ylabel("y")
    ax.set_title(title)
    ax.set_aspect("equal")
fig.suptitle("Kovasznay (1948) exact steady NS solution, Re = 40 (probe points ●)")
fig.tight_layout()

out = ROOT / "runs" / "case_cad_kovasznay" / "figures"
out.mkdir(parents=True, exist_ok=True)
fig.savefig(out / "kovasznay_fields_probes.png", dpi=150)
plt.close(fig)
print(out / "kovasznay_fields_probes.png")
