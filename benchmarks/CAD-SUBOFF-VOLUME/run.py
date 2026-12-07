#!/usr/bin/env python3
"""Benchmark runner for CAD-SUBOFF-VOLUME.

Generates meshes at three grid resolutions, integrates volume/area,
and compares against the published DARPA SUBOFF reference values.
"""
import json
import math
import os
import sys
from pathlib import Path

import numpy as np

# Add the repo root to the path so we can import tensorcad
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from tensorcad.geometry_field import to_mesh
from tensorcad.highorder.quadrature import mesh_area_and_volume
from tensorcad.suboff import SuboffHullField, suboff_reference_geometry


def main():
    base_dir = Path(__file__).resolve().parent
    case_path = base_dir / "case.json"
    with open(case_path) as f:
        case = json.load(f)

    ref_vol = case["ref"]["displacement_volume_m3"]
    ref_area = case["ref"]["wetted_area_m2"]
    tol = case["tolerance"]["rel_tol"]
    grids = case["params"]["grids"]

    # Create output directory
    runs_dir = base_dir / "runs"
    runs_dir.mkdir(exist_ok=True)
    results_path = runs_dir / "results.json"

    results = []
    for grid in grids:
        n_axial, n_radial = grid
        # to_mesh resolution is cells per axis. For a slender body, we use anisotropic grid.
        # The field bounds are [0, L] x [-R, R] x [-R, R].
        # We map [n_axial, n_radial] to cells_per_axis.
        # Since to_mesh takes a single int or a sequence of 3 ints, we pass (n_axial, n_radial, n_radial).
        resolution = (n_axial, n_radial, n_radial)

        # Create the field
        field = SuboffHullField()

        # Extract mesh
        sampled = to_mesh(field, resolution=resolution, validate=False)
        mesh = sampled.mesh

        # Calculate volume and area
        area, volume = mesh_area_and_volume(mesh)
        # Volume from mesh_area_and_volume is signed. For a closed shell, it should be positive if oriented outward.
        # If negative, take absolute value.
        volume = abs(volume)

        rel_error_vol = abs(volume - ref_vol) / ref_vol
        rel_error_area = abs(area - ref_area) / ref_area

        results.append({
            "grid": grid,
            "volume_m3": volume,
            "wetted_area_m2": area,
            "rel_error_volume": rel_error_vol,
            "rel_error_area": rel_error_area,
            "passes_vol": rel_error_vol < tol,
            "passes_area": rel_error_area < 0.03  # 3% for area
        })

    # Write results
    with open(results_path, "w") as f:
        json.dump(results, f, indent=2)

    print(f"Results written to {results_path}")

    # Determine verdict
    finest = results[-1]
    verdict = "PASS" if finest["passes_vol"] and finest["passes_area"] else "FAIL"
    notes = []
    if not finest["passes_vol"]:
        notes.append(f"Volume error {finest['rel_error_vol']:.4%} > {tol:.2%}")
    if not finest["passes_area"]:
        notes.append(f"Area error {finest['rel_error_area']:.4%} > 3%")

    verdict_data = {
        "mission_id": "m30550",
        "round": 1,
        "verdict": verdict,
        "ref": {
            "displacement_volume_m3": ref_vol,
            "wetted_area_m2": ref_area
        },
        "got": {
            "volume_m3": finest["volume_m3"],
            "wetted_area_m2": finest["wetted_area_m2"]
        },
        "rel_error": {
            "displacement_volume": finest["rel_error_volume"],
            "wetted_area": finest["rel_error_area"]
        },
        "tolerance": {
            "rel_tol": tol,
            "quantity": "abs_rel_error_displacement_volume_at_finest_rung"
        },
        "repro_cmd": f"python {Path(__file__).relative_to(base_dir.parent)} --out runs/case_cad_suboff_volume",
        "artifacts": [str(results_path)],
        "notes": "; ".join(notes) if notes else "All tolerances met."
    }

    verdict_path = base_dir / "verdict.json"
    with open(verdict_path, "w") as f:
        json.dump(verdict_data, f, indent=2)

    print(f"Verdict: {verdict}")
    print(f"Notes: {verdict_data['notes']}")

    return verdict_data


if __name__ == "__main__":
    main()
