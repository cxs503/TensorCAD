#!/usr/bin/env python3
"""Report figures for CAD-CSG-SPHERE-UNION.

Generates two figures into ``<out>/figures/`` (default
``runs/case_cad_csg_sphere_union/figures/``):

  fig1_field.png      z=0 slice of the CSG union signed-distance field (the
                      field cloud map) with the zero level set and the two
                      analytic sphere outlines.
  fig2_convergence.png  convergence ladder: mesh volume rel_err vs resolution
                      (log-log) with the 2% tolerance line, and the rung
                      volumes against the closed-form reference.

All numbers are read from the case's ``verdict.json`` (zero hand-copying);
the field slice is computed from the same ``tensorcad.csg.union`` field the
runner uses.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

REPO_ROOT = Path(__file__).resolve().parent.parent.parent
CASE_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(REPO_ROOT))

from tensorcad.csg import union
from tensorcad.geometry_field import SphereField


def field_figure(case, verdict, out_png):
    p = case["params"]
    R = float(p["R_m"])
    d = float(p["d_m"])
    f = union(SphereField(radius=R, center=(0.0, 0.0, 0.0)),
              SphereField(radius=R, center=(d, 0.0, 0.0)))
    fn = f.numpy_callable()

    xs = np.linspace(-R - 0.3, d + R + 0.3, 300)
    ys = np.linspace(-R - 0.3, R + 0.3, 300)
    X, Y = np.meshgrid(xs, ys)
    pts = np.stack([X.ravel(), Y.ravel(), np.zeros(X.size)], axis=1)
    sdf = fn(pts).reshape(X.shape)

    fig, ax = plt.subplots(figsize=(5.8, 3.5))
    im = ax.pcolormesh(X, Y, sdf, shading="auto", cmap="coolwarm",
                       vmin=-0.6, vmax=0.6)
    cs = ax.contour(X, Y, sdf, levels=[0.0], colors="black", linewidths=1.6)
    ax.clabel(cs, fmt="sdf=0", fontsize=8)
    theta = np.linspace(0, 2 * np.pi, 400)
    ax.plot(R * np.cos(theta), R * np.sin(theta), "k--", lw=0.8, alpha=0.5,
            label=f"sphere 1: centre (0,0,0), R={R}")
    ax.plot(d + R * np.cos(theta), R * np.sin(theta), "k--", lw=0.8, alpha=0.5,
            label=f"sphere 2: centre ({d},0,0), R={R}")
    fig.colorbar(im, ax=ax, label="union signed distance (m, min(a,b))")
    ax.set_aspect("equal")
    ax.set_xlabel("x (m)")
    ax.set_ylabel("y (m)")
    ax.set_title(
        "CAD-CSG-SPHERE-UNION: z=0 slice of the CSG union field\n"
        f"ref V_union = {verdict['ref']['union_volume']:.6f} m^3 "
        f"(9*pi/4), d/R = {d / R:.2f}"
    )
    ax.legend(loc="upper right", fontsize=7)
    fig.tight_layout()
    fig.savefig(out_png, dpi=92)
    plt.close(fig)


def convergence_figure(verdict, out_png):
    rungs = verdict["rungs"]
    res = [r["resolution"] for r in rungs]
    rel = [r["rel_error"] for r in rungs]
    vol = [r["volume"] for r in rungs]
    ref = verdict["ref"]["union_volume"]
    tol = verdict["tolerance"]["rel_tol"]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.2, 3.6))

    ax1.loglog(res, rel, "o-", color="#1f77b4", lw=2, ms=7,
               label="mesh rel_err (divergence theorem)")
    ax1.axhline(tol, color="red", ls="--", lw=1.5,
                label=f"tolerance rel_tol = {tol:.0%}")
    for r, e in zip(res, rel):
        ax1.annotate(f"{e:.2e}", (r, e), textcoords="offset points",
                     xytext=(0, 9), ha="center", fontsize=8)
    ax1.set_xlabel("grid resolution (cells per axis)")
    ax1.set_ylabel("relative volume error |V - V_ref| / V_ref")
    ax1.set_title("Convergence ladder vs closed-form union volume")
    ax1.grid(True, which="both", alpha=0.3)
    ax1.set_xlim(30, 300)
    ax1.set_ylim(max(min(rel) / 5, 1e-6), min(tol * 5, 1.0))
    ax1.legend(fontsize=8)

    idx = np.arange(len(res))
    ax2.plot(idx, vol, "s-", color="#2ca02c", lw=1.8, ms=7, label="mesh volume")
    ax2.axhline(ref, color="black", ls="--", lw=1.5,
                label=f"closed form 9*pi/4 = {ref:.6f} m^3")
    ax2.set_xticks(idx)
    ax2.set_xticklabels([f"{r}^3" for r in res])
    ax2.set_xlabel("resolution rung")
    ax2.set_ylabel("union volume (m$^3$)")
    ax2.set_title("Ref vs got by rung")
    span = max(vol) - min(vol)
    ax2.set_ylim(ref - span * 0.6 - 1e-3, ref + span * 0.9 + 1e-3)
    for i, (v, e) in enumerate(zip(vol, rel)):
        ax2.annotate(f"{v:.6f}\n(rel_err {e:.2e})", (i, v),
                     textcoords="offset points", xytext=(0, 8),
                     ha="center", fontsize=7)
    ax2.legend(fontsize=8)
    ax2.grid(True, alpha=0.3)

    fig.suptitle(
        f"CAD-CSG-SPHERE-UNION — CSG boolean union of two equal spheres "
        f"(verdict: {verdict['verdict']})",
        fontsize=11, y=1.02,
    )
    fig.tight_layout()
    fig.savefig(out_png, dpi=92)
    plt.close(fig)


def main() -> int:
    parser = argparse.ArgumentParser(description="CAD-CSG-SPHERE-UNION figures")
    parser.add_argument("--out", default="runs/case_cad_csg_sphere_union",
                        help="run output directory (figures written to <out>/figures)")
    args = parser.parse_args()

    out_dir = Path(args.out)
    fig_dir = out_dir / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)

    case = json.loads((CASE_DIR / "case.json").read_text())
    verdict = json.loads((CASE_DIR / "verdict.json").read_text())

    f1 = fig_dir / "fig1_field.png"
    f2 = fig_dir / "fig2_convergence.png"
    field_figure(case, verdict, f1)
    convergence_figure(verdict, f2)
    print("figures written:", f1, f2)
    return 0


if __name__ == "__main__":
    sys.exit(main())
