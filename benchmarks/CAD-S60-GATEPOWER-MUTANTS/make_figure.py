#!/usr/bin/env python3
"""Generate the report figure for CAD-S60-GATEPOWER-MUTANTS.

This is a meta-benchmark of the test suite (mutation testing), not a physical
field simulation, so there are no field-quantity contour plots. The figure shows
the per-mutant kill status (the 21 Series-60 single-defect mutants) and the
resulting kill rate against the pre-declared gate (>= 0.80).
"""
from __future__ import annotations

import base64
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
RESULTS = ROOT / "runs" / "case_cad_s60_gatepower" / "results.json"
OUT_PNG = ROOT / "runs" / "case_cad_s60_gatepower" / "kill_status.png"


def main() -> None:
    results = json.loads(RESULTS.read_text())
    ids = [k for k in results if k.startswith("S60-")]
    # order by numeric suffix
    ids.sort(key=lambda s: int(s.split("-")[1]))
    killed = [results[i]["run"]["killed"] for i in ids]
    labels = [i.split("-", 2)[1] for i in ids]  # "1-transom-blend-area" -> "1-..."
    labels = [f"S60-{i.split('-')[1]}" for i in ids]

    kill_rate = sum(killed) / len(killed)
    gate = 0.80

    fig, (ax0, ax1) = plt.subplots(2, 1, figsize=(11, 7),
                                   gridspec_kw={"height_ratios": [1, 1.4]})
    # top: kill rate vs gate
    ax0.bar(["kill rate"], [kill_rate], color="#2a9d8f", width=0.4)
    ax0.axhline(gate, color="#e76f51", linestyle="--", linewidth=2,
                label=f"gate = {gate:.2f}")
    ax0.axhline(1.0, color="#457b9d", linestyle=":", linewidth=1.5,
                label="reference = 1.0")
    ax0.set_ylim(0, 1.15)
    ax0.set_ylabel("mutant kill rate")
    ax0.set_title(f"Series 60 gate-power: kill rate = {kill_rate:.3f} "
                  f"({sum(killed)}/{len(killed)} killed)  ->  "
                  f"{'PASS' if kill_rate >= gate else 'FAIL'}", fontsize=12)
    ax0.legend(loc="lower right")
    ax0.text(0, kill_rate + 0.03, f"{kill_rate:.3f}", ha="center", fontsize=11,
             fontweight="bold")

    # bottom: per-mutant kill status
    colors = ["#2a9d8f" if k else "#e63946" for k in killed]
    ax1.bar(range(len(ids)), [1 if k else 0 for k in killed], color=colors, width=0.7)
    ax1.set_xticks(range(len(ids)))
    ax1.set_xticklabels(labels, rotation=90, fontsize=7)
    ax1.set_yticks([0, 1])
    ax1.set_yticklabels(["SURVIVED", "KILLED"])
    ax1.set_ylabel("status")
    ax1.set_ylim(-0.1, 1.3)
    ax1.axhline(0.5, color="grey", linestyle=":", linewidth=0.8)
    ax1.set_title("Per-mutant kill status (green = killed by its guard tests, "
                  "red = survived)", fontsize=11)

    fig.tight_layout()
    OUT_PNG.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT_PNG, dpi=110)
    print(f"figure written to {OUT_PNG}")

    # emit base64 for the report
    b64 = base64.b64encode(OUT_PNG.read_bytes()).decode()
    (ROOT / "runs" / "case_cad_s60_gatepower" / "kill_status.b64").write_text(b64)
    print(f"base64 length: {len(b64)}")


if __name__ == "__main__":
    main()
