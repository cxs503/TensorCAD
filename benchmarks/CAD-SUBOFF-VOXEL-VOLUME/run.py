#!/usr/bin/env python3
"""Benchmark runner for CAD-SUBOFF-VOXEL-VOLUME.

SDF voxel-grid volume sampling of the DARPA SUBOFF bare hull (AFF-1): the
cell-centred partial-fill volume of ``to_voxel_grid`` must converge to the
published*published* displacement volume 0.699211 m^3 (Groves, Huang & Chang
1989, DTRC/SHD-1298-01) as the grid is refined over three rungs, and the
absolute relative error must decrease monotonically rung to rung.

This is a *new Regime*: every existing SUBOFF benchmark integrates a surface
mesh; here the quantity under test is the cell-centred signed-distance
integration (``VoxelGrid.volume()``, the partial-fill rule), which is what a
finite-volume / LBM / L2-encoder consumer actually reads.

Reference cross-check inside the runner: ``suboff_reference_geometry()``
(offset-table quadrature, 1e6 samples) gives 0.699210785 m^3, i.e. 3.1e-7
relative to the published value -- so the published reference is independently
reproduced by the same offset table the field is built from, and any voxel error
is attributable to the grid integration, not to the reference.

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

from tensorcad import SuboffHullField, to_voxel_grid
from tensorcad.suboff import suboff_reference_geometry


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
    out_dir = args.out if args.out is not None else base_dir / "runs"
    out_dir.mkdir(parents=True, exist_ok=True)

    # -- independent reference cross-check (offset-table quadrature) ----------
    quad = suboff_reference_geometry()
    quad_vol = quad["fine"]["volume"]
    quad_rel = abs(quad_vol - ref_vol) / ref_vol
    print(f"reference cross-check: offset-table quadrature {quad_vol:.9f} m^3 "
          f"vs published {ref_vol:.6f} m^3 -> rel {quad_rel:.3e}")

    # -- run the three rungs --------------------------------------------------
    field = SuboffHullField()
    rows = []
    for rung, resolution in enumerate(grids, start=1):
        start = time.perf_counter()
        grid = to_voxel_grid(field, tuple(resolution))
        elapsed = time.perf_counter() - start
        volume = grid.volume()
        occupied = grid.occupied_volume()
        rel_err = abs(volume - ref_vol) / ref_vol
        rel_err_hard = abs(occupied - ref_vol) / ref_vol
        rows.append({
            "rung": rung,
            "resolution": list(resolution),
            "cells": grid.cells,
            "cell_size_m": grid.characteristic_cell_size,
            "volume_m3": volume,
            "occupied_volume_m3": occupied,
            "rel_error_volume": rel_err,
            "rel_error_occupied": rel_err_hard,
            "inside_fraction": grid.inside_count() / grid.cells,
            "seconds": elapsed,
        })
        print(f"rung {rung} {resolution}: volume {volume:.9f} m^3 "
              f"(rel {rel_err:+.4%}), occupied {occupied:.9f} m^3 "
              f"(rel {rel_err_hard:+.4%}), {grid.cells:,} cells, {elapsed:.2f} s")

    # -- gates ----------------------------------------------------------------
    max_rel = max(row["rel_error_volume"] for row in rows)
    monotone = all(
        rows[i]["rel_error_volume"] < rows[i - 1]["rel_error_volume"]
        for i in range(1, len(rows))
    )
    all_within = all(row["rel_error_volume"] <= rel_tol for row in rows)
    gates = {
        "all_rungs_within_rel_tol": all_within,
        "monotone_abs_rel_err": monotone,
        "max_abs_rel_err": max_rel,
        "rel_tol": rel_tol,
    }
    print(f"gates: max_abs_rel_err {max_rel:.4%} vs rel_tol {rel_tol:.2%} "
          f"-> {'OK' if all_within else 'FAIL'}; "
          f"monotone {'OK' if monotone else 'FAIL'}")

    # -- write results ---------------------------------------------------------
    results = {
        "case": case["code"],
        "ref_volume_m3": ref_vol,
        "ref_source": case["ref"][0]["source"],
        "offset_table_quadrature_m3": quad_vol,
        "offset_table_quadrature_rel_err": quad_rel,
        "rows": rows,
        "gates": gates,
    }
    (out_dir / "results.json").write_text(json.dumps(results, indent=2) + "\n")

    # -- verdict ---------------------------------------------------------------
    verdict = "PASS" if all_within and monotone else "FAIL"
    notes = []
    if not all_within:
        notes.append(f"max abs rel err {max_rel:.4%} > rel_tol {rel_tol:.2%}")
    if not monotone:
        notes.append("abs(rel_err) does not decrease monotonically across rungs")
    if not notes:
        notes.append(f"all 3 rungs within {rel_tol:.2%}; "
                     f"abs(rel_err) monotone {rows[0]['rel_error_volume']:.4%} -> "
                     f"{rows[-1]['rel_error_volume']:.4%}; "
                     f"offset-table quadrature cross-check {quad_rel:.2e}")

    verdict_data = {
        "mission_id": "m30938",
        "round": 1,
        "verdict": verdict,
        "ref": {
            "displacement_volume_m3": ref_vol,
            "source": case["ref"][0]["source"],
            "offset_table_quadrature_m3": quad_vol,
        },
        "got": {
            "volume_m3": [row["volume_m3"] for row in rows],
            "occupied_volume_m3": [row["occupied_volume_m3"] for row in rows],
            "resolutions": [row["resolution"] for row in rows],
        },
        "rel_error": {
            "voxel_volume_over_3_rungs": [row["rel_error_volume"] for row in rows],
            "max_abs_rel_err": max_rel,
            "offset_table_quadrature": quad_rel,
        },
        "tolerance": {
            "rel_tol": rel_tol,
            "quantity": "max_abs_rel_err_voxel_volume_over_3_rungs",
        },
        "repro_cmd": "python benchmarks/CAD-SUBOFF-VOXEL-VOLUME/run.py --out runs/case_cad_suboff_voxel",
        "artifacts": [str(out_dir / "results.json")],
        "notes": "; ".join(notes),
    }
    (base_dir / "verdict.json").write_text(json.dumps(verdict_data, indent=2) + "\n")

    print(f"verdict: {verdict}")
    print(f"notes: {verdict_data['notes']}")
    return 0 if verdict == "PASS" else 1


if __name__ == "__main__":
    raise SystemExit(main())
