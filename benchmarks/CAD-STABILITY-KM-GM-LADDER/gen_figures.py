#!/usr/bin/env python3
"""Convergence figure for CAD-STABILITY-KM-GM-LADDER.

Draws the hull-ladder |GM error| against the grid step (log-log) and the
hemisphere KM error against the analytic value, plus the box exact point.
Reads the numbers from ``runs/case_cad_stability_km_gm/results.json`` (zero
hand-transcription) and writes ``convergence.png`` into the same directory.
"""
from __future__ import annotations

import json
import math
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent.parent
sys.path.insert(0, str(REPO_ROOT))

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt


def main() -> int:
    out_dir = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("runs/case_cad_stability_km_gm")
    with open(out_dir / "results.json") as f:
        results = json.load(f)

    hull = results["hull"]
    levels = hull["levels"]
    steps = [level["step"] for level in levels]
    gm_errors = [abs(level["gm_transverse_error"]) for level in levels]
    km_errors = [abs(level["km_transverse_error"]) for level in levels]

    figure, axes = plt.subplots(1, 2, figsize=(10.4, 4.0))

    # Left: hull ladder |GM| and |KM| error vs grid step (log-log).
    ax = axes[0]
    ax.loglog(steps, gm_errors, "-o", label="|GM error|", color="#d62728", markersize=5)
    ax.loglog(steps, km_errors, "-s", label="|KM error|", color="#1f77b4", markersize=5)
    ax.loglog(
        steps,
        [steps[0] ** 2 / step * gm_errors[0] for step in steps],
        "k--",
        linewidth=0.9,
        label="slope 2 reference",
    )
    ax.axhline(0.02, color="gray", linestyle=":", linewidth=1.0, label="rel_tol = 2 %")
    ax.set_xlabel("grid step 1/(nx−1)")
    ax.set_ylabel("|relative error|")
    ax.set_title("Parametric hull: GM/KM convergence on the 3-rung ladder")
    ax.legend(fontsize=7)
    ax.grid(alpha=0.3)

    # Right: the three bodies' finest-rung KM/GM error against the 2 % bar.
    ax = axes[1]
    labels = ["box GM", "hemisphere KM", "hull GM (81×25)"]
    values = [
        abs(results["rel_error"]["box_GM_T"]),
        abs(results["rel_error"]["hemisphere_KM_T"]),
        abs(results["rel_error"]["hull_GM_T_finest"]),
    ]
    bars = ax.bar(labels, [v * 100 for v in values], color=["#2ca02c", "#1f77b4", "#d62728"])
    ax.axhline(2.0, color="gray", linestyle=":", linewidth=1.0, label="rel_tol = 2 %")
    for bar, v in zip(bars, values):
        ax.text(
            bar.get_x() + bar.get_width() / 2,
            bar.get_height() + 0.05,
            f"{v * 100:.3f} %",
            ha="center",
            va="bottom",
            fontsize=8,
        )
    ax.set_ylabel("|relative error| [%]")
    ax.set_title("Finest-rung KM/GM error vs the 2 % bar")
    ax.legend(fontsize=7)
    ax.grid(alpha=0.3, axis="y")

    figure.tight_layout()
    figure.savefig(out_dir / "convergence.png", dpi=140)
    plt.close(figure)
    print(f"wrote {out_dir / 'convergence.png'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
