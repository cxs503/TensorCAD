#!/usr/bin/env python3
"""Figures for the CAD-PC6-HYDRO-LADDER benchmark (mission 35127).

Two figures:

* ``convergence_ladder.png`` -- the relative error of every pinned quantity
  against the resolution ladder, with the declared 1e-3 tolerance drawn in;
* ``hull_form.png`` -- the PC6 ice-class hull form: profile with the raked stem
  and flat transom, body plan at four stations, waterlines from keel to DWL,
  i.e. the analytic surface the mesh integrator samples.

Usage:
    python benchmarks/CAD-PC6-HYDRO-LADDER/make_figures.py
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

BENCH_DIR = Path(__file__).resolve().parent
REPO_ROOT = BENCH_DIR.parent.parent
sys.path.insert(0, str(REPO_ROOT))

from tensorcad.pc6 import (  # noqa: E402
    PC6Parameters,
    analytic_form,
    build_mesh,
    half_breadth,
    longitudinal_ratio,
    section_ratio,
    stem_x,
)

FIG_DIR = REPO_ROOT / "docs" / "m35127" / "figures"

LABELS = {
    "displacement_volume": "displacement volume $\\nabla$",
    "waterplane_area": "waterplane area $A_{wp}$",
    "block_coefficient": "block coefficient $C_b$",
    "prismatic_coefficient": "prismatic coefficient $C_p$ (reported)",
    "midship_coefficient": "midship coefficient $C_m$ (reported)",
}


def convergence_figure(results: dict, out: Path) -> None:
    rungs = results["rungs"]
    grids = [r["longitudinal_stations"] for r in rungs]
    fig, ax = plt.subplots(figsize=(7.6, 4.6), dpi=100)
    for key, label in LABELS.items():
        series = [r["relative_error"][key] for r in rungs]
        ax.loglog(grids, series, "o-", linewidth=1.6, markersize=5, label=label)
    tol = results["reference"]["values"] and 1e-3
    ax.axhline(tol, color="crimson", linestyle="--", linewidth=1.4,
               label=f"declared gate tolerance {tol:.0e}")
    ax.set_xlabel("longitudinal stations $n_s$ (vertical levels $n_u \\approx (n_s+1)/5$)")
    ax.set_ylabel("relative error vs the analytic closed form")
    ax.set_title("CAD-PC6-HYDRO-LADDER: PC6 ice-class hull mesh error vs the\n"
                 "analytic closed form (raked stem, flared topsides, transom stern)",
                 fontsize=10)
    ax.grid(True, which="both", alpha=0.3)
    ax.legend(fontsize=7.5, ncol=2, loc="lower left")
    fig.tight_layout()
    fig.savefig(out)
    plt.close(fig)


def hull_form_figure(out: Path) -> None:
    p = PC6Parameters(
        length=200.0, beam=24.0, draft=11.0, stem_rake=8.0,
        transom_ratio=0.88, bilge_ratio=0.95, bilge_height=0.08,
        flare=0.15, aft_exponent=1.1, fore_exponent=0.22,
        midship_fraction=0.62, longitudinal_stations=97, vertical_levels=19,
    )
    L, B, T = p.length, p.beam, p.draft

    # Profile: starboard half-breadth at the DWL and at the keel, plus the stem.
    ss = np.linspace(0.0, 1.0, 400)
    y_dwl = [half_breadth(p, s, 1.0) for s in ss]
    y_keel = [half_breadth(p, s, 0.0) for s in ss]
    x_dwl = [s * stem_x(p, 0.0) for s in ss]
    x_keel = [s * stem_x(p, -T) for s in ss]

    # Body plan at four stations.
    stations = [0.0, 0.25, p.midship_fraction, 0.85]
    us = np.linspace(0.0, 1.0, 200)
    zs = [-T * (1.0 - u) for u in us]

    # Waterlines from keel to DWL.
    wls = [0.0, 0.25, 0.5, 0.75, 1.0]

    fig, axes = plt.subplots(1, 3, figsize=(12.6, 4.2), dpi=100)

    # --- profile ---
    ax = axes[0]
    ax.plot(x_dwl, [0.0] * len(x_dwl), "b-", linewidth=1.6, label="DWL (deck)")
    ax.plot(x_keel, [-T] * len(x_keel), "k-", linewidth=1.6, label="keel")
    ax.plot([stem_x(p, 0.0), stem_x(p, -T)], [0.0, -T], "r-", linewidth=2.0,
            label="raked stem")
    ax.plot([0.0, 0.0], [0.0, -T], "g-", linewidth=2.0, label="transom")
    ax.set_xlabel("x from AP [m]")
    ax.set_ylabel("z [m]")
    ax.set_title("Profile (raked stem, flat transom)", fontsize=10)
    ax.invert_yaxis()
    ax.legend(fontsize=7, loc="lower right")
    ax.set_aspect("equal")

    # --- body plan ---
    ax = axes[1]
    for s in stations:
        y = [half_breadth(p, s, u) for u in us]
        ax.plot(y, zs, "-", linewidth=1.4, label=f"s={s:.2f}")
    ax.set_xlabel("half-breadth y [m]")
    ax.set_ylabel("z [m]")
    ax.set_title("Body plan (flared topsides, flat of bottom)", fontsize=10)
    ax.invert_yaxis()
    ax.legend(fontsize=7, loc="lower right")
    ax.set_aspect("equal")

    # --- waterlines ---
    ax = axes[2]
    for w in wls:
        y = [half_breadth(p, s, w) for s in ss]
        x = [s * stem_x(p, -T * (1.0 - w)) for s in ss]
        ax.plot(x, y, "-", linewidth=1.4, label=f"u={w:.2f}")
    ax.set_xlabel("x from AP [m]")
    ax.set_ylabel("half-breadth y [m]")
    ax.set_title("Waterlines (keel to DWL)", fontsize=10)
    ax.legend(fontsize=7, loc="lower right")
    ax.set_aspect("equal")

    fig.suptitle("PC6 ice-class hull form: L=200 m, B=24 m, T=11 m "
                 "(analytic surface the mesh integrator samples)", fontsize=11)
    fig.tight_layout()
    fig.savefig(out)
    plt.close(fig)


def main() -> None:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    with open(BENCH_DIR / "verdict.json") as f:
        verdict = json.load(f)
    with open(REPO_ROOT / "runs" / "case_cad_pc6_hydro_ladder" / "results.json") as f:
        results = json.load(f)

    convergence_figure(results, FIG_DIR / "convergence_ladder.png")
    hull_form_figure(FIG_DIR / "hull_form.png")
    print(f"figures written to {FIG_DIR}")


if __name__ == "__main__":
    main()
