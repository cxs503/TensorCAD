#!/usr/bin/env python3
"""Figure for CAD-GAUSS-BONNET-MULTI-TOPO.

Every number plotted is read from the frozen deliverable
``benchmarks/cad-gauss-bonnet/multi_topology_validation.json`` (sha256 printed
on stdout and registered in the report); nothing is re-simulated here.

    python benchmarks/cad-gauss-bonnet/make_figure.py \
        --json benchmarks/cad-gauss-bonnet/multi_topology_validation.json \
        --out docs/m31854/gauss_bonnet_multi_topology.png
"""
from __future__ import annotations

import argparse
import hashlib
import os
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
GATE = 1e-6


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--json", default="benchmarks/cad-gauss-bonnet/multi_topology_validation.json")
    ap.add_argument("--out", default="docs/m31854/gauss_bonnet_multi_topology.png")
    args = ap.parse_args()

    jpath = ROOT / args.json
    raw = jpath.read_bytes()
    d = json.loads(raw)
    tops = d["topologies"]

    fig = plt.figure(figsize=(15.5, 4.6))
    gs = fig.add_gridspec(1, 3, width_ratios=[1.15, 1.0, 0.85], wspace=0.32)

    # ---------------------------------------------------------------- (a)
    ax = fig.add_subplot(gs[0, 0], projection="3d")
    fld = tops["klein_bottle"]["angle_defect_field"]
    pts = np.array(fld["points"], dtype=float)
    xyz, defl = pts[:, :3], pts[:, 3]
    lim = np.abs(defl).max()
    sc = ax.scatter(xyz[:, 0], xyz[:, 1], xyz[:, 2], c=defl, cmap="coolwarm",
                    vmin=-lim, vmax=lim, s=42, linewidths=0)
    ax.set_title("a) Klein bottle (chi=0): angle-defect field\n"
                 "sum of defects = %+.3e rad" % tops["klein_bottle"]["sum_defect"], fontsize=10)
    ax.set_xlabel("x [m]", fontsize=8)
    ax.set_ylabel("y [m]", fontsize=8)
    ax.set_zlabel("z [m]", fontsize=8)
    ax.tick_params(labelsize=7)
    cb = fig.colorbar(sc, ax=ax, shrink=0.62, pad=0.02)
    cb.set_label("angle defect [rad]", fontsize=8)
    cb.ax.tick_params(labelsize=7)

    # ---------------------------------------------------------------- (b)
    ax = fig.add_subplot(gs[0, 1])
    markers = {"sphere": "o", "torus": "s", "klein_bottle": "^"}
    for name, t in tops.items():
        sw = t["resolution_sweep"]
        x = np.arange(1, len(sw) + 1)
        y = np.array([s["abs_error_vs_2pi_chi"] for s in sw])
        ax.semilogy(x, y, marker=markers[name], lw=1.4, ms=5,
                    label="%s (chi=%d)" % (name, t["chi"]))
    ax.axhline(GATE, color="crimson", ls="--", lw=1.2)
    ax.text(1.02, GATE, " gate 1e-6", color="crimson", fontsize=8, va="bottom")
    ax.set_xticks(np.arange(1, 5))
    ax.set_xticklabels(["1 (coarse)", "2", "3", "4 (fine)"], fontsize=8)
    ax.set_xlabel("resolution index (per-topology resolutions in the JSON)", fontsize=9)
    ax.set_ylabel(r"$|\Sigma\,\mathrm{defect} - 2\pi\chi|$  [rad]", fontsize=9)
    ax.set_title("b) residual vs resolution: round-off flat,\nno discretisation drift", fontsize=10)
    ax.grid(True, which="both", alpha=0.3)
    ax.legend(fontsize=8, loc="lower right")
    ax.tick_params(labelsize=8)

    # ---------------------------------------------------------------- (c)
    ax = fig.add_subplot(gs[0, 2])
    rec = d["reference_recomputation"]
    routes = rec["routes"]
    ulp = rec["ulp_deviation_vs_60dps_reference"]
    labels = ["R1 math.pi", "R2 np.pi", "R3 mpmath\n60 dps", "R4 Machin\n(Decimal, from scratch)",
              "R5 naive float\nMachin (diagnostic)"]
    vals = [ulp["R1_stdlib_math_pi"], ulp["R2_numpy_pi"], ulp["R3_mpmath_pi_60dps"],
            ulp["R4_machin_decimal_60dps_from_scratch"],
            rec["naive_float_machin_diagnostic"]["ulp_deviation_vs_60dps_reference"]]
    colors = ["#2b6cb0"] * 4 + ["#a0aec0"]
    bars = ax.bar(range(5), vals, color=colors, width=0.62)
    ax.axhline(1.0, color="crimson", ls="--", lw=1.2)
    ax.text(0.02, 1.02, "criterion: <= 1 ulp", color="crimson", fontsize=8, va="bottom")
    ax.set_xticks(range(5))
    ax.set_xticklabels(labels, fontsize=6.5, rotation=25, ha="right")
    ax.set_ylabel("deviation from pi (60 dps) [ulp]", fontsize=9)
    ax.set_title("c) four independent pi routes\n(ulp deviation, 1 ulp = %.2e)" % rec["reference_ulp"],
                 fontsize=10)
    ax.grid(True, axis="y", alpha=0.3)
    ax.tick_params(labelsize=8)
    for b, v in zip(bars, vals):
        ax.text(b.get_x() + b.get_width() / 2, v, "%.3f" % v, ha="center",
                va="bottom", fontsize=7)

    fig.suptitle(
        "CAD-GAUSS-BONNET-MULTI-TOPO  |  discrete Gauss-Bonnet: sum of vertex angle defects vs 2*pi*chi"
        "  |  sphere (chi=2), torus (chi=0), Klein bottle (chi=0)  |  verdict: %s" % d["verdict"],
        fontsize=11)
    out = ROOT / args.out
    out.parent.mkdir(parents=True, exist_ok=True)
    # the platform caps the report payload at ~250 KB and the PNG is embedded as
    # base64 (x4/3), so the figure must stay small -> dpi 72 + PNG optimise
    fig.savefig(out, dpi=int(os.environ.get("FIG_DPI", "72")), bbox_inches="tight",
                pil_kwargs={"optimize": True, "compress_level": 9})
    print("figure size  =", out.stat().st_size, "bytes")
    print("figure  ->", out)
    print("input   ->", jpath)
    print("sha256(input json) =", hashlib.sha256(raw).hexdigest())
    print("sha256(figure)     =", hashlib.sha256(out.read_bytes()).hexdigest())


if __name__ == "__main__":
    main()
