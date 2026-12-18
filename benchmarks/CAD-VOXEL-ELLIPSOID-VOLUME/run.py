#!/usr/bin/env python3
"""Benchmark runner for CAD-VOXEL-ELLIPSOID-VOLUME.

SDF voxel-grid volume sampling of a triaxial ellipsoid (semi-axes a, b, c):
the cell-centred partial-fill volume of ``to_voxel_grid`` (``VoxelGrid.volume()``)
must converge to the analytic ``(4/3)*pi*a*b*c`` as the grid is refined over
three rungs, and the absolute relative error must decrease monotonically
rung to rung.

This is a *new geometry* for the voxel/SDF method: every prior voxel case in
this repo is the SUBOFF hull; here the smooth quadric surface exposes the
curvature bias of the plane-cut partial-fill rule on a body with no flat faces.

Reference cross-check inside the runner: ``tensorcad.analytic_solids.ellipsoid_volume``
and ``tensorcad.mesh_volume.analytic_ellipsoid_volume`` both evaluate the same
closed form, so the reference is independently reproduced by the codebase and
any voxel error is attributable to the grid integration, not to the reference.

Exits non-zero when a gate breaks (any rung > rel_tol, or non-monotone
abs(rel_err)), so CI cannot drift.
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

_REPO_ROOT = Path(__file__).resolve().parents[2]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))

from tensorcad import EllipsoidField, to_voxel_grid
from tensorcad.analytic_solids import ellipsoid_volume
from tensorcad.mesh_volume import analytic_ellipsoid_volume


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=None,
                        help="output directory for results.json (default: <case>/runs)")
    args = parser.parse_args()

    base_dir = Path(__file__).resolve().parent
    case = json.loads((base_dir / "case.json").read_text())

    ref_vol = case["ref"][0]["value"]
    rel_tol = case["tolerance"]["rel_tol"]
    grids = case["params"]["grids"]
    semi_axes = tuple(case["params"]["semi_axes_m"])
    out_dir = args.out if args.out is not None else base_dir / "runs"
    out_dir.mkdir(parents=True, exist_ok=True)

    # -- independent reference cross-check (two codebase paths, same closed form)
    ref_a = ellipsoid_volume(semi_axes)
    ref_b = analytic_ellipsoid_volume(semi_axes)
    cross_rel = abs(ref_a - ref_b) / ref_b
    spec_rel = abs(ref_vol - ref_a) / ref_a
    print(f"reference cross-check: analytic_solids {ref_a:.12f} m^3 vs "
          f"mesh_volume {ref_b:.12f} m^3 -> rel {cross_rel:.3e}; "
          f"case.json spec value rel {spec_rel:.3e}")

    # -- run the three rungs --------------------------------------------------
    field = EllipsoidField(semi_axes=semi_axes)
    rows = []
    for rung, resolution in enumerate(grids, start=1):
        start = time.perf_counter()
        grid = to_voxel_grid(field, int(resolution))
        elapsed = time.perf_counter() - start
        volume = grid.volume()
        occupied = grid.occupied_volume()
        rel_err = abs(volume - ref_vol) / ref_vol
        rel_err_hard = abs(occupied - ref_vol) / ref_vol
        rows.append({
            "rung": rung,
            "resolution": int(resolution),
            "cells": grid.cells,
            "cell_size_m": grid.characteristic_cell_size,
            "spacing_m": list(grid.spacing),
            "volume_m3": volume,
            "occupied_volume_m3": occupied,
            "rel_error_volume": rel_err,
            "rel_error_occupied": rel_err_hard,
            "elapsed_s": elapsed,
        })
        print(f"rung {rung}: n={resolution} cells={grid.cells} "
              f"V={volume:.9f} m^3 rel_err={rel_err:.6e} "
              f"(hard-count rel_err={rel_err_hard:.6e}) {elapsed:.2f}s")

    # -- gates ----------------------------------------------------------------
    max_rel = max(row["rel_error_volume"] for row in rows)
    monotone = all(
        rows[i]["rel_error_volume"] >= rows[i + 1]["rel_error_volume"]
        for i in range(len(rows) - 1)
    )
    verdict = "PASS" if (max_rel <= rel_tol and monotone) else "FAIL"
    print(f"max abs rel_err = {max_rel:.6e} (tol {rel_tol}); "
          f"monotone = {monotone} -> {verdict}")

    results = {
        "case": case["code"],
        "semi_axes_m": list(semi_axes),
        "ref_volume_m3": ref_vol,
        "ref_cross_check": {
            "analytic_solids_m3": ref_a,
            "mesh_volume_m3": ref_b,
            "rel_between_paths": cross_rel,
            "rel_spec_vs_analytic_solids": spec_rel,
        },
        "rows": rows,
        "max_abs_rel_err_volume": max_rel,
        "monotone_abs_rel_err": monotone,
        "rel_tol": rel_tol,
        "verdict": verdict,
    }
    out_path = out_dir / "results.json"
    out_path.write_text(json.dumps(results, indent=1) + "\n")
    print(f"wrote {out_path}")
    return 0 if verdict == "PASS" else 1


if __name__ == "__main__":
    sys.exit(main())
