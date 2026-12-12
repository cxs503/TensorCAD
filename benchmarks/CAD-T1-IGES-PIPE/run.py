"""Benchmark runner for CAD-T1-IGES-PIPE.

Runs the IGES import pipeline on the KCS half-hull file and verifies
geometry quality against reference values from the SVA Hamburg KCS dataset.

Usage:
    python3 benchmarks/CAD-T1-IGES-PIPE/run.py

Produces:
    benchmarks/CAD-T1-IGES-PIPE/results.json  – full numeric results
    benchmarks/CAD-T1-IGES-PIPE/verdict.json  – PASS/FAIL verdict
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

# Add the repository root to the path
sys.path.insert(0, str(Path(__file__).parent.parent))

from tensorcad.geomquality.trim_mesh import import_cad


def main():
    # Load case specification
    case_path = Path(__file__).parent / "case.json"
    with open(case_path, "r") as f:
        case = json.load(f)

    case_name = case["case"]["name"]
    iges_file = Path(__file__).parent.parent.parent / case["case"]["file"]
    ref = case["case"]["reference"]
    config = case["test_config"]
    criteria = case["acceptance_criteria"]

    print(f"Running benchmark: {case_name}")
    print(f"IGES file: {iges_file}")
    print(f"Reference volume: {ref['volume_m3']} m³")
    print(f"Reference area: {ref['area_m2']} m²")
    print()

    # Import the IGES file
    # NOTE: seam_tolerance=None means "measure open boundary without changing mesh".
    # For half-hull models (untrimmed patch sets), seam welding distorts the geometry
    # because the patch boundaries are not coincident – they are the publisher's
    # symmetry cut, not a seam.  Weld-only (weld_tolerance) is sufficient to fix
    # orientation and merge duplicate vertices without moving surface points.
    start_time = time.time()
    result = import_cad(
        iges_file,
        u_samples=config["u_samples"],
        v_samples=config["v_samples"],
        weld_tolerance=config["weld_tolerance"],
        seam_tolerance=None,  # no seam welding for half-hull
        symmetry_closure=config["symmetry_closure"],
        seal_openings=config["seal_openings"],
    )
    elapsed = time.time() - start_time

    mesh = result.mesh
    report = result.report
    after = report.get("after_repair", {})
    import_info = report.get("import", {})

    # Extract metrics
    got_volume = after.get("signed_volume", 0)
    got_area = after.get("area", 0)
    got_watertight = after.get("watertight", False)
    got_components = after.get("components", 0)
    got_closed_components = after.get("closed_components", 0)
    got_free_edges = after.get("free_edges", 0)
    faces_in_file = import_info.get("faces_in_file", 0)
    faces_tessellated = import_info.get("faces_tessellated", 0)
    faces_refused = import_info.get("faces_refused", 0)

    print(f"Import completed in {elapsed:.2f}s")
    print(f"Vertices: {len(mesh.vertices)}")
    print(f"Triangles: {len(mesh.faces)}")
    print(f"Volume: {got_volume:.4f} m³")
    print(f"Area: {got_area:.4f} m²")
    print(f"Watertight: {got_watertight}")
    print(f"Components: {got_components} (closed: {got_closed_components})")
    print(f"Free edges: {got_free_edges}")
    print(f"Faces: {faces_tessellated}/{faces_in_file} tessellated, {faces_refused} refused")
    print()

    # Compute errors
    vol_error = abs(got_volume - ref["volume_m3"]) / ref["volume_m3"] * 100
    area_error = abs(got_area - ref["area_m2"]) / ref["area_m2"] * 100
    faces_read_pct = (faces_tessellated / faces_in_file * 100) if faces_in_file > 0 else 0

    print(f"Volume error: {vol_error:.4f}%")
    print(f"Area error: {area_error:.4f}%")
    print(f"Faces read: {faces_read_pct:.1f}%")
    print()

    # Check acceptance criteria
    verdicts = {}
    verdicts["volume_error"] = {
        "got": vol_error,
        "limit": criteria["volume_error_pct"],
        "passed": vol_error <= criteria["volume_error_pct"]
    }
    verdicts["area_error"] = {
        "got": area_error,
        "limit": criteria["area_error_pct"],
        "passed": area_error <= criteria["area_error_pct"]
    }
    verdicts["watertight"] = {
        "got": got_watertight,
        "limit": criteria["watertight"],
        "passed": got_watertight == criteria["watertight"]
    }
    # Fix: use explicit comparison instead of chained comparison
    verdicts["positive_volume"] = {
        "got": got_volume > 0,
        "limit": criteria["positive_volume"],
        "passed": (got_volume > 0) == criteria["positive_volume"]
    }
    verdicts["positive_area"] = {
        "got": got_area > 0,
        "limit": criteria["positive_area"],
        "passed": (got_area > 0) == criteria["positive_area"]
    }
    verdicts["single_component"] = {
        "got": got_components == 1,
        "limit": criteria["single_component"],
        "passed": (got_components == 1) == criteria["single_component"]
    }
    verdicts["faces_read_pct"] = {
        "got": faces_read_pct,
        "limit": criteria["faces_read_pct"],
        "passed": faces_read_pct >= criteria["faces_read_pct"]
    }
    verdicts["max_free_edges"] = {
        "got": got_free_edges,
        "limit": criteria["max_free_edges"],
        "passed": got_free_edges <= criteria["max_free_edges"]
    }

    all_passed = all(v["passed"] for v in verdicts.values())

    # Write results
    results = {
        "benchmark_id": case["benchmark_id"],
        "case_name": case_name,
        "elapsed_seconds": elapsed,
        "mesh_stats": {
            "vertices": len(mesh.vertices),
            "faces": len(mesh.faces),
            "components": got_components,
            "closed_components": got_closed_components,
            "free_edges": got_free_edges
        },
        "geometry": {
            "volume_m3": got_volume,
            "area_m2": got_area,
            "watertight": got_watertight
        },
        "import_stats": {
            "faces_in_file": faces_in_file,
            "faces_tessellated": faces_tessellated,
            "faces_refused": faces_refused,
            "faces_read_pct": faces_read_pct
        },
        "errors": {
            "volume_error_pct": vol_error,
            "area_error_pct": area_error
        },
        "verdicts": verdicts,
        "all_passed": all_passed
    }

    results_path = Path(__file__).parent / "results.json"
    with open(results_path, "w") as f:
        json.dump(results, f, indent=2)

    # Write verdict
    verdict = {
        "benchmark_id": case["benchmark_id"],
        "verdict": "PASS" if all_passed else "FAIL",
        "details": verdicts
    }

    verdict_path = Path(__file__).parent / "verdict.json"
    with open(verdict_path, "w") as f:
        json.dump(verdict, f, indent=2)

    print(f"Result: {'PASS' if all_passed else 'FAIL'}")
    print(f"Results written to: {results_path}")
    print(f"Verdict written to: {verdict_path}")

    return 0 if all_passed else 1


if __name__ == "__main__":
    sys.exit(main())
