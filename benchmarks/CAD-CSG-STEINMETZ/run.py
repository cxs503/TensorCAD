#!/usr/bin/env python3
"""Benchmark: CAD-CSG-STEINMETZ

CSG boolean intersection of two perpendicular equal cylinders (radius r,
height 2r, axes x and y) must recover the Steinmetz bicylinder volume

    V = 16 r^3 / 3        (Steinmetz 1884 closed form; r = 1 -> 16/3)

as the voxel sampling grid is refined.  The solid is non-convex with edge
singularities along the four crossing curves, so it stresses the composed
signed-distance field (max of the two cylinder SDFs) and the partial-fill
volume rule of the voxel grid.

Method (reuses existing TensorCAD capability, no new machinery):
  1. CylinderField(r, h=2r) along x and y, composed with csg.intersection.
  2. to_voxel_grid(field, res) + VoxelGrid.volume() (partial-fill rule) on a
     3-rung ladder 64^3 / 128^3 / 256^3.
  3. Independent cross-check: plain NumPy indicator integration
     1[(x^2+z^2<=r^2) & (y^2+z^2<=r^2)] on a 401^3 grid over [-r, r]^3
     (no CSG / no SDF machinery at all).

Verdict: PASS iff max abs rel err over the 3-rung ladder <= rel_tol (0.02).
"""
from __future__ import annotations

import argparse
import json
import math
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent.parent))

from tensorcad.csg import intersection
from tensorcad.geometry_field import CylinderField
from tensorcad.voxel import to_voxel_grid


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="runs/case_cad_csg_steinmetz")
    args = ap.parse_args()
    out_dir = Path(args.out)
    out_dir.mkdir(parents=True, exist_ok=True)

    case = json.loads((HERE / "case.json").read_text())
    r = float(case["params"]["radius_m"])
    h = float(case["params"]["height_m"])
    rungs = [int(g[0]) for g in case["params"]["voxel_grids"]]
    rel_tol = float(case["tolerance"]["rel_tol"])
    ref_value = float(case["ref"][0]["value"])

    # ------------------------------------------------------------------
    # Reference: Steinmetz closed form, recomputed in-repo (zero hand-copy)
    # ------------------------------------------------------------------
    ref_closed = 16.0 * r**3 / 3.0
    assert math.isclose(ref_closed, ref_value, rel_tol=1e-9), (
        f"case.json ref {ref_value} disagrees with closed form {ref_closed}"
    )
    print(f"Reference volume (16 r^3 / 3, r={r}): {ref_closed:.15f}")

    # ------------------------------------------------------------------
    # Build the CSG field: intersection of the two perpendicular cylinders
    # ------------------------------------------------------------------
    cyl_x = CylinderField(radius=r, height=h, center=(0.0, 0.0, 0.0), axis=(1.0, 0.0, 0.0))
    cyl_y = CylinderField(radius=r, height=h, center=(0.0, 0.0, 0.0), axis=(0.0, 1.0, 0.0))
    field = intersection(cyl_x, cyl_y)
    print(f"Intersection field bounds: {field.bounds()}")

    # ------------------------------------------------------------------
    # Voxel ladder
    # ------------------------------------------------------------------
    rungs_out = []
    for res in rungs:
        t0 = time.perf_counter()
        grid = to_voxel_grid(field, res)
        vol = grid.volume()
        occ = grid.occupied_volume()
        dt = time.perf_counter() - t0
        rel_err = abs(vol - ref_closed) / ref_closed
        rungs_out.append({
            "resolution": res,
            "volume": vol,
            "occupied_volume": occ,
            "rel_error": rel_err,
            "occupied_rel_error": abs(occ - ref_closed) / ref_closed,
            "seconds": dt,
        })
        print(f"  {res}^3: volume={vol:.10f}  rel_err={rel_err:.6e}  ({dt:.2f} s)")

    # ------------------------------------------------------------------
    # Independent cross-check: indicator integration, no CSG machinery
    # ------------------------------------------------------------------
    n = 401
    t0 = time.perf_counter()
    ax = np.linspace(-r, r, n)
    X, Y, Z = np.meshgrid(ax, ax, ax, indexing="ij")
    indicator = ((X * X + Z * Z <= r * r) & (Y * Y + Z * Z <= r * r)).astype(np.float64)
    cell = (2.0 * r / (n - 1)) ** 3
    cross_vol = float(indicator.sum()) * cell
    cross_rel = abs(cross_vol - ref_closed) / ref_closed
    cross_dt = time.perf_counter() - t0
    print(f"  cross-check {n}^3 indicator: {cross_vol:.10f}  rel_err={cross_rel:.6e}  ({cross_dt:.2f} s)")

    # ------------------------------------------------------------------
    # Verdict
    # ------------------------------------------------------------------
    max_rel = max(x["rel_error"] for x in rungs_out)
    passed = max_rel <= rel_tol
    verdict = {
        "mission_id": "m35250",
        "round": 1,
        "verdict": "PASS" if passed else "FAIL",
        "ref": {
            "intersection_volume": ref_closed,
            "unit": "m^3",
            "source": "Steinmetz (1884) closed form V = 16 r^3 / 3 at r = 1",
        },
        "got": {
            "intersection_volume": rungs_out[-1]["volume"],
            "resolution": rungs_out[-1]["resolution"],
            "cross_check_indicator_volume": cross_vol,
            "cross_check_grid": f"{n}^3",
        },
        "rel_error": {
            "max_over_ladder": max_rel,
            "per_rung": {str(x["resolution"]): x["rel_error"] for x in rungs_out},
            "cross_check": cross_rel,
        },
        "tolerance": {
            "rel_tol": rel_tol,
            "quantity": "max abs rel err over the 3-rung voxel ladder",
        },
        "rungs": rungs_out,
        "repro_cmd": "python benchmarks/CAD-CSG-STEINMETZ/run.py --out runs/case_cad_csg_steinmetz",
        "artifacts": [
            "benchmarks/CAD-CSG-STEINMETZ/case.json",
            "benchmarks/CAD-CSG-STEINMETZ/run.py",
            "benchmarks/CAD-CSG-STEINMETZ/verdict.json",
            "runs/case_cad_csg_steinmetz/results.json",
            "runs/case_cad_csg_steinmetz/fig_convergence.png",
            "runs/case_cad_csg_steinmetz/fig_slices.png",
        ],
        "notes": (
            f"max abs rel err over ladder = {max_rel:.6e} vs rel_tol {rel_tol}; "
            f"independent indicator cross-check rel err {cross_rel:.6e}. "
            f"{'PASS' if passed else 'FAIL'}"
        ),
    }
    (HERE / "verdict.json").write_text(json.dumps(verdict, indent=2) + "\n")

    results = {
        "case": case["code"],
        "ref_volume": ref_closed,
        "rungs": rungs_out,
        "cross_check": {"grid": f"{n}^3", "volume": cross_vol, "rel_error": cross_rel},
        "verdict": verdict["verdict"],
    }
    (out_dir / "results.json").write_text(json.dumps(results, indent=2) + "\n")

    # ------------------------------------------------------------------
    # Figures
    # ------------------------------------------------------------------
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        # fig 1: convergence
        fig, ax = plt.subplots(figsize=(6.4, 4.2))
        res_arr = [x["resolution"] for x in rungs_out]
        err_arr = [x["rel_error"] for x in rungs_out]
        ax.loglog(res_arr, err_arr, "o-", label="voxel partial-fill (this work)")
        ax.loglog(res_arr, [x["occupied_rel_error"] for x in rungs_out], "s--",
                  label="hard cell count (1st order)")
        ax.axhline(rel_tol, color="r", ls=":", label=f"rel_tol = {rel_tol}")
        ax.set_xlabel("voxel resolution (cells per axis)")
        ax.set_ylabel("abs rel error vs 16r$^3$/3")
        ax.set_title("CAD-CSG-STEINMETZ: bicylinder volume convergence")
        ax.legend(fontsize=8)
        ax.grid(True, which="both", alpha=0.3)
        fig.tight_layout()
        fig.savefig(out_dir / "fig_convergence.png", dpi=140)
        plt.close(fig)

        # fig 2: occupancy slices of the finest grid
        grid = to_voxel_grid(field, rungs[-1])
        occ = grid.sdf < 0.0  # shape (nx, ny, nz)
        nz = occ.shape[2]
        spacing = 2.0 * r / rungs[-1]
        z0 = nz // 2                                   # z = 0 plane
        z1 = int(round((0.5 + r) / spacing - 0.5))     # z = +0.5 plane
        fig, axs = plt.subplots(1, 2, figsize=(8.0, 3.8))
        axs[0].imshow(occ[:, :, z0].T, origin="lower", cmap="Blues",
                      extent=[-r, r, -r, r])
        axs[0].set_title(f"slice z = 0 (square, half-width {r})")
        axs[0].set_xlabel("x"); axs[0].set_ylabel("y")
        axs[1].imshow(occ[:, :, z1].T, origin="lower", cmap="Blues",
                      extent=[-r, r, -r, r])
        axs[1].set_title(f"slice z = +0.5 (half-width {math.sqrt(r*r-0.25):.3f})")
        axs[1].set_xlabel("x"); axs[1].set_ylabel("y")
        fig.suptitle("Steinmetz bicylinder voxel occupancy (256$^3$)", fontsize=10)
        fig.tight_layout()
        fig.savefig(out_dir / "fig_slices.png", dpi=140)
        plt.close(fig)
        print(f"figures written to {out_dir}")
    except Exception as exc:  # figures are nice-to-have, never fail the verdict
        print(f"figure generation skipped: {exc!r}")

    print(f"\nVerdict: {verdict['verdict']}  (max rel err {max_rel:.6e} vs tol {rel_tol})")
    return 0 if passed else 1


if __name__ == "__main__":
    raise SystemExit(main())
