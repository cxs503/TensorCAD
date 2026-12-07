#!/usr/bin/env python3
"""Benchmark runner for CAD-SUBOFF-WETTED.

Mesh-integrated wetted surface area of the DARPA SUBOFF bare hull
(L = 4.3561 m, R = 0.2540 m, L/D = 8.575) vs the published experimental
wetted area of 5.998 m^2 (Groves, Huang & Chang 1989, DTRC/SHD-1298-01).

Pipeline: the examples/suboff route — analytic signed-distance field
(SuboffHullField) -> to_mesh at the example's default resolutions
(coarse (109,13,13), fine (218,26,26), margin=2) -> mesh-integrated
surface area from the sampled report.

Primary gate: |mesh_area - 5.998| / 5.998 <= 0.02 at the fine (default)
resolution. Secondary cross-check: mesh area vs the analytic offset-table
quadrature (suboff_reference_geometry, 5.988264 m^2) for convergence.
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from tensorcad.geometry_field import to_mesh
from tensorcad.suboff import (
    SUBOFF_LENGTH_M,
    SUBOFF_RADIUS_M,
    SuboffHullField,
    suboff_reference_geometry,
)

EXPERIMENTAL_WETTED_AREA = 5.998  # m^2, published (docs/suboff.md)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--out", default="", help="write results.json here (default: case dir /runs)")
    args = parser.parse_args(argv)

    base_dir = Path(__file__).resolve().parent
    case = json.loads((base_dir / "case.json").read_text(encoding="utf-8"))
    ref = case["ref"][0]
    ref_value = ref["value"]
    rel_tol = case["tolerance"]["rel_tol"]
    grids = [tuple(g) for g in case["params"]["grids"]]

    out_dir = Path(args.out) if args.out else base_dir / "runs"
    out_dir.mkdir(parents=True, exist_ok=True)

    field = SuboffHullField()
    analytic = suboff_reference_geometry()

    # sanity: geometry must match the published model before any mesh is trusted
    assert abs(field.length - SUBOFF_LENGTH_M) < 1e-9, "length mismatch"
    assert abs(field.max_radius - SUBOFF_RADIUS_M) < 1e-9, "radius mismatch"

    rows = []
    for cells in grids:
        t0 = time.perf_counter()
        sampled = to_mesh(field, cells, margin=2)
        elapsed = time.perf_counter() - t0
        area = float(sampled.report.surface_area)
        volume = float(sampled.report.signed_volume)
        rel_err_exp = abs(area - ref_value) / ref_value
        rel_err_analytic = abs(area - analytic["wetted_area"]) / analytic["wetted_area"]
        rows.append({
            "cells": list(cells),
            "triangles": sampled.report.triangles,
            "vertices": sampled.report.vertices,
            "wetted_area_m2": area,
            "signed_volume_m3": volume,
            "watertight": sampled.report.watertight,
            "edge_manifold": sampled.report.edge_manifold,
            "euler_characteristic": sampled.report.euler_characteristic,
            "rel_error_vs_experimental": rel_err_exp,
            "rel_error_vs_analytic": rel_err_analytic,
            "passes": rel_err_exp <= rel_tol,
            "elapsed_s": round(elapsed, 3),
        })

    results = {
        "case": case["code"],
        "ref": {"wetted_surface_area_m2": ref_value, "source": ref["source"]},
        "analytic_offset_table_wetted_area_m2": analytic["wetted_area"],
        "tolerance": {"rel_tol": rel_tol, "quantity": "wetted_surface_area"},
        "rungs": rows,
        "primary_rung": "fine (218,26,26) = example default export resolution",
    }
    (out_dir / "results.json").write_text(json.dumps(results, indent=2), encoding="utf-8")

    # primary judgment at the fine (default) rung
    fine = rows[-1]
    verdict = "PASS" if fine["passes"] else "FAIL"
    notes = (
        f"fine mesh wetted area {fine['wetted_area_m2']:.6f} m^2 vs experimental "
        f"{ref_value:.3f} m^2: rel_error {fine['rel_error_vs_experimental']:.4%} "
        f"(<= {rel_tol:.0%}); analytic offset-table cross-check "
        f"{fine['rel_error_vs_analytic']:.4%}; coarse rung "
        f"{rows[0]['rel_error_vs_experimental']:.4%}."
    )

    verdict_data = {
        "mission_id": "m30661",
        "round": 1,
        "verdict": verdict,
        "ref": {"wetted_surface_area_m2": ref_value, "source": ref["source"]},
        "got": {
            "wetted_surface_area_m2": fine["wetted_area_m2"],
            "cells": fine["cells"],
            "triangles": fine["triangles"],
        },
        "rel_error": {
            "wetted_surface_area_vs_experimental": fine["rel_error_vs_experimental"],
            "wetted_surface_area_vs_analytic": fine["rel_error_vs_analytic"],
        },
        "tolerance": {"rel_tol": rel_tol, "quantity": "wetted_surface_area"},
        "repro_cmd": "python benchmarks/CAD-SUBOFF-WETTED/run.py",
        "artifacts": [str(out_dir / "results.json")],
        "notes": notes,
    }
    (base_dir / "verdict.json").write_text(json.dumps(verdict_data, indent=2), encoding="utf-8")

    print(f"case {case['code']}: {verdict}")
    for r in rows:
        print(f"  cells {r['cells']}: area {r['wetted_area_m2']:.6f} m^2, "
              f"vs exp {r['rel_error_vs_experimental']:.4%}, vs analytic {r['rel_error_vs_analytic']:.4%}, "
              f"{r['elapsed_s']:.2f} s")
    print(f"  analytic offset-table wetted area: {analytic['wetted_area']:.6f} m^2 "
          f"({100 * (analytic['wetted_area'] / ref_value - 1):+.3f} % vs experimental)")
    print(f"  results -> {out_dir / 'results.json'}; verdict -> {base_dir / 'verdict.json'}")
    return 0 if verdict == "PASS" else 1


if __name__ == "__main__":
    raise SystemExit(main())
