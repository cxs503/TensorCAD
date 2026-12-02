#!/usr/bin/env python3
"""Generate audit summary figure for m17023 / FEAT-LBM-VERIFY-BENCH board-audit (m29077)."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

fig, axes = plt.subplots(1, 2, figsize=(13, 5.2))
fig.suptitle("Board-audit m29077: m17023 vs anchor FEAT-LBM-VERIFY-BENCH", fontsize=12, fontweight="bold")

# ---- Left panel: anchor -> mission mapping ----
ax = axes[0]
ax.set_xlim(0, 10); ax.set_ylim(0, 10); ax.axis("off")
ax.set_title("Anchor -> mission mapping (who actually delivered)", fontsize=10)

def box(ax, x, y, w, h, text, fc, ec="k", fs=8.5, tc="k"):
    b = FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.25",
                       linewidth=1.4, edgecolor=ec, facecolor=fc)
    ax.add_patch(b)
    ax.text(x + w/2, y + h/2, text, ha="center", va="center", fontsize=fs, color=tc, wrap=True)

box(ax, 2.2, 8.2, 5.6, 1.4,
    "anchor FEAT-LBM-VERIFY-BENCH\n(domain=lbm, TensorLBM MCMP calib/falsify bench)",
    "#fff3cd", ec="#b8860b")
box(ax, 0.4, 4.6, 4.2, 2.2,
    "m8636  repo=TensorLBM\nPR#1520 merged\ntests/benchmarks/\ntest_mcmp_verify_bench.py\n24+3 passed\n=> ACTUAL anchor delivery",
    "#d9f2d9", ec="#2e7d32")
box(ax, 5.4, 4.6, 4.2, 2.2,
    "m17023  repo=TensorCAD\nPR#371 merged\nRE-ANCHORED -> elliptic_section\n(different anchor)\n=> did NOT deliver this anchor",
    "#f8d7da", ec="#c0392b")
box(ax, 2.2, 0.6, 5.6, 1.6,
    "tensor_benchmark_cases\nanchor_slug='FEAT-LBM-VERIFY-BENCH'\n=> 0 rows (no ref-vs-got possible)",
    "#e8e8e8", ec="#555")

for (x1, y1, x2, y2, c) in [(4.0, 8.2, 2.5, 6.8, "#2e7d32"), (6.0, 8.2, 7.5, 6.8, "#c0392b"), (5.0, 4.6, 5.0, 2.2, "#555")]:
    ax.add_patch(FancyArrowPatch((x1, y1), (x2, y2), arrowstyle="-|>", mutation_scale=16, color=c, lw=1.6))

# ---- Right panel: acceptance triple + level ----
ax = axes[1]
ax.set_xlim(0, 10); ax.set_ylim(0, 10); ax.axis("off")
ax.set_title("Acceptance triple for m17023 vs the anchor", fontsize=10)

items = [
    ("run_artifacts (anchor LBM MCMP)", "ABSENT", "#c0392b"),
    ("benchmark ref-vs-got (anchor)", "0 cases -> N/A", "#c0392b"),
    ("repro_cmd (anchor)", "ABSENT", "#c0392b"),
    ("m17023 real work (elliptic_section)", "24 tests pass, PR#371", "#2e7d32"),
]
y = 8.6
for label, status, c in items:
    ax.text(0.3, y, label, ha="left", va="center", fontsize=8.8)
    box(ax, 6.2, y - 0.42, 3.5, 0.84, status, "#ffffff", ec=c, fs=8.5, tc=c)
    y -= 1.55

box(ax, 0.3, 0.6, 9.4, 1.5,
    "VERDICT (board-audit): level = L0 for 'm17023 FEAT-LBM-VERIFY-BENCH'\n"
    "m17023 re-anchored; anchor actually delivered by m8636 (TensorLBM).\n"
    "Do NOT close FEAT-LBM-VERIFY-BENCH on the strength of m17023.",
    "#fdecea", ec="#c0392b", fs=9)

plt.tight_layout(rect=[0, 0, 1, 0.95])
out = "/root/tp-agent/work/m29077/artifacts/audit_m17023_figure.png"
import os
os.makedirs(os.path.dirname(out), exist_ok=True)
plt.savefig(out, dpi=130, bbox_inches="tight")
print("saved", out)
