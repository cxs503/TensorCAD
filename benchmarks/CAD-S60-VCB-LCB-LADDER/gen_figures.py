#!/usr/bin/env python3
"""Generate the convergence figure for CAD-S60-VCB-LCB-LADDER.

Reads runs/case_cad_s60_vcb_lcb_ladder/results.json (programmatic, zero
hand-transcription) and plots:
  left  - VCB above keel (m) vs analytic closed form across the 3-rung ladder
          with the 2% rel-tol band
  right - abs rel error (%) vs grid resolution (log-log) for VCB and LCB,
          with the 2% tolerance line
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

CASE = Path(__file__).parent / "case.json"
RESULTS = ROOT / "runs" / "case_cad_s60_vcb_lcb_ladder" / "results.json"
OUT = ROOT / "runs" / "case_cad_s60_vcb_lcb_ladder" / "convergence.png"


def main() -> None:
    with open(RESULTS) as f:
        data = json.load(f)
    case = json.loads(CASE.read_text())
    grid_sizes = [tuple(g) for g in case["params"]["grids"]]

    rungs = [int(k) for k in data["got"]]
    vcb_ref = data["ref"]["vertical_centre_buoyancy_above_keel"]
    lcb_ref = data["ref"]["longitudinal_centre_buoyancy"]
    vcb_got = [data["got"][str(r)]["vertical_centre_buoyancy_above_keel"] for r in rungs]
    lcb_got = [data["got"][str(r)]["longitudinal_centre_buoyancy"] for r in rungs]
    vcb_abs = [data["abs_rel_error"][str(r)]["vertical_centre_buoyancy_above_keel"] for r in rungs]
    lcb_abs = [data["abs_rel_error"][str(r)]["longitudinal_centre_buoyancy"] for r in rungs]
    tol = data["tolerance"]["rel_tol"]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4.5))

    # Left: VCB above keel vs analytic closed form
    ax1.axhline(vcb_ref, color="tab:green", ls="--", lw=1.5,
                label=f"analytic VCB/T=(m+1)/(2m+1) = {vcb_ref:.6f} m")
    ax1.plot(rungs, vcb_got, "o-", color="tab:blue", label="mesh-integrated VCB (above keel)")
    ax1.fill_between(rungs, vcb_ref * (1 - tol), vcb_ref * (1 + tol),
                     color="tab:green", alpha=0.12, label=f"±{tol*100:.0f}% rel-tol band")
    ax1.set_xticks(rungs)
    ax1.set_xticklabels([f"{nx}x{nz}" for nx, nz in grid_sizes])
    ax1.set_xlabel("grid rung (stations × waterlines)")
    ax1.set_ylabel("VCB above keel [m]")
    ax1.set_title("Series 60 (Cb=0.70) VCB vs analytic closed form")
    ax1.legend(loc="lower right", fontsize=8)
    ax1.grid(alpha=0.3)

    # Right: abs rel error vs resolution (log-log)
    h = [1.0 / nx for nx, _ in grid_sizes]
    ax2.loglog(h, [e * 100 for e in vcb_abs], "o-", color="tab:blue",
               label="VCB above keel")
    ax2.loglog(h, [max(e, 1e-14) * 100 for e in lcb_abs], "s--", color="tab:orange",
               label="LCB (symmetry-conserved)")
    ax2.axhline(tol * 100, color="tab:red", ls=":", lw=1.5, label=f"rel-tol {tol*100:.0f}%")
    ax2.set_xlabel("station spacing h = 1/nx [1/m]")
    ax2.set_ylabel("abs rel error [%]")
    ax2.set_title("Convergence on the 3-rung ladder")
    ax2.legend(fontsize=8)
    ax2.grid(alpha=0.3, which="both")

    fig.tight_layout()
    OUT.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT, dpi=150)
    print(f"wrote {OUT}")


if __name__ == "__main__":
    main()
