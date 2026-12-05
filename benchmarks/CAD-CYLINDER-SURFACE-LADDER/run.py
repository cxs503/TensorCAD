#!/usr/bin/env python3
"""Benchmark runner for CAD-CYLINDER-SURFACE-LADDER.

Cylinder mesh-integrated surface area vs the analytic ``A = 2*pi*r*h + 2*pi*r^2``
(= ``2*pi*r*(r+h)``) on a 3-rung resolution ladder.  Each rung is the closed
cylinder mesh from :func:`tensorcad.meshes.cylinder` (an inscribed N-gonal prism
with triangulated caps) at ``[n_radial, n_axial]`` = [radial divisions, axial
divisions].  The two circular rim edges (side-cap junctions) are the sharp-edge
regime of the case: every cap triangle and every side quad share a rim chord, so
the triangulation's convergence *at* the rim is what the ladder measures.

The mesh is an inscribed polyhedron (all side/cap vertices lie on the cylinder
surface, the faces are chords), so the mesh-integrated area is *below* the
analytic value and the deficit must go to zero at ``O(1/n_radial^2)`` as the
mesh is refined -- reported as an observed order, not assumed.

The measurement reuses TensorCAD's existing closed-body machinery
(:mod:`tensorcad.mesh_volume`): the divergence-theorem volume, a second
centroid-tet summation route, the triangle area, and the watertightness/topology
audit.  The analytic reference is evaluated in code (``2*pi*r*(r+h)`` and the
expanded ``2*pi*r*h + 2*pi*r^2`` form), never transcribed.

    python benchmarks/CAD-CYLINDER-SURFACE-LADDER/run.py --out runs/case_cad_cylinder_surface_ladder

Writes ``results.json`` and ``convergence.png`` into the output directory and the
``verdict.json`` into the benchmark directory (the committed artifact).  Prints
the verdict and exits non-zero when a gate breaks.
"""
from __future__ import annotations

import argparse
import json
import math
import sys
import time
from pathlib import Path

import numpy as np

_REPO_ROOT = Path(__file__).resolve().parents[2]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))

from tensorcad.mesh_volume import (
    analytic_cylinder_area,
    analytic_cylinder_volume,
    check_closed_body,
    cylinder_mesh,
    observed_order,
)


def run_benchmark(out_dir: str) -> dict:
    out_path = Path(out_dir)
    out_path.mkdir(parents=True, exist_ok=True)
    bench_dir = Path(__file__).parent

    case_path = bench_dir / "case.json"
    with open(case_path) as f:
        case = json.load(f)

    params = case["params"]
    r = float(params["r_m"])
    h = float(params["h_m"])
    grids = [tuple(g) for g in params["grids"]]
    tolerance = float(params["tolerance"])

    # analytic reference, evaluated in code (two equivalent closed forms)
    ref_area = analytic_cylinder_area(r, h)
    ref_area_expanded = 2.0 * math.pi * r * h + 2.0 * math.pi * r**2
    ref_volume = analytic_cylinder_volume(r, h)
    if abs(ref_area - ref_area_expanded) / ref_area > 1e-15:
        raise RuntimeError("reference derivations disagree -- do not trust the ref")

    rows = []
    for rung, (nr, na) in enumerate(grids, start=1):
        mesh = cylinder_mesh(r, h, n_radial=nr, n_axial=na)
        check = check_closed_body(
            mesh,
            name=f"cylinder_r{r:g}_h{h:g}_nr{nr}_na{na}",
            family="cylinder",
            reference_volume=ref_volume,
            reference_area=ref_area,
            length=2.0 * max(r, h),
        )
        rows.append(
            {
                "rung": rung,
                "grid": {"n_radial": nr, "n_axial": na},
                "triangles": check.faces,
                "vertices": check.vertices,
                "mean_edge_length": check.mean_edge_length,
                "mesh_values": {
                    "volume": check.measured_volume,
                    "tet_volume": check.tet_volume,
                    "area": check.measured_area,
                },
                "rel_errors": {
                    "volume": check.volume_error,
                    "area": check.area_error,
                },
                "abs_rel_errors": {
                    "volume": abs(check.volume_error),
                    "area": abs(check.area_error),
                },
                "route_difference": check.route_difference,
                "topology": {
                    "open_edges": check.open_edges,
                    "euler": check.euler_characteristic,
                    "watertight": check.watertight,
                    "defects": list(check.audit_defects),
                },
            }
        )

    # -- gates (declared before the run, in the case spec) ------------------
    area_errors = [row["abs_rel_errors"]["area"] for row in rows]
    monotonic = all(
        area_errors[j] > area_errors[j + 1] for j in range(len(area_errors) - 1)
    )
    finest = rows[-1]
    area_err_finest = finest["abs_rel_errors"]["area"]
    vol_err_finest = finest["abs_rel_errors"]["volume"]
    pass_tol = area_err_finest <= tolerance

    # observed order of the area deficit (least-squares slope of log|err| vs log h)
    order = observed_order(
        [check_closed_body(cylinder_mesh(r, h, n_radial=nr, n_axial=na),
                           name=f"o{nr}x{na}", family="cylinder",
                           reference_volume=ref_volume, reference_area=ref_area,
                           length=2.0 * max(r, h)) for nr, na in grids],
        metric="area_error",
    )

    verdict = "PASS" if (monotonic and pass_tol) else "FAIL"

    output = {
        "mission_id": "m30364",
        "round": 1,
        "verdict": verdict,
        "ref": {
            "surface_area": ref_area,
            "surface_area_expanded": ref_area_expanded,
            "volume": ref_volume,
        },
        "got": {row["rung"]: row["mesh_values"] for row in rows},
        "rel_error": {row["rung"]: row["rel_errors"] for row in rows},
        "abs_rel_error": {row["rung"]: row["abs_rel_errors"] for row in rows},
        "tolerance": {
            "rel_tol": tolerance,
            "quantity": "abs_rel_error_surface_area_at_finest_rung",
        },
        "monotonicity": monotonic,
        "observed_order_area": order,
        "repro_cmd": f"python {Path(__file__).relative_to(_REPO_ROOT)} --out {out_dir}",
        "artifacts": [
            str(out_path / "results.json"),
            str(bench_dir / "verdict.json"),
            str(out_path / "convergence.png"),
        ],
        "notes": (
            f"Verdict: {verdict}. Grids interpreted as [n_radial, n_axial] "
            f"(radial x axial) cylinder-mesh divisions. Monotonicity: {monotonic}. "
            f"Finest rung ({finest['grid']['n_radial']}x{finest['grid']['n_axial']}) "
            f"abs rel area error: {area_err_finest:.6f}; tolerance {tolerance}. "
            f"Observed order of area deficit: {order:.3f} "
            f"(second order expected for a piecewise-linear inscribed prism). "
            f"Reference provenance: 2*pi*r*(r+h) vs 2*pi*r*h + 2*pi*r^2 agree to "
            f"{abs(ref_area - ref_area_expanded) / ref_area:.1e}. "
            f"Rim-edge regime: the two circular side-cap junctions are the sharp "
            f"edges of the case; every cap triangle and side quad share a rim chord, "
            f"so the ladder measures triangulation convergence at the rim."
        ),
    }

    with open(out_path / "results.json", "w") as f:
        json.dump(output, f, indent=2)
    with open(bench_dir / "verdict.json", "w") as f:
        json.dump(output, f, indent=2)

    # -- convergence figure -------------------------------------------------
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        fig, ax = plt.subplots(figsize=(7, 5))
        hs = [row["mean_edge_length"] for row in rows]
        ax.loglog(hs, area_errors, "o-", label="|surface-area rel err| (cylinder)")
        ax.loglog(
            [hs[0], hs[-1]],
            [area_errors[0], area_errors[0] * (hs[0] / hs[-1]) ** 2],
            "--",
            color="gray",
            label="O(h^2) reference slope",
        )
        ax.axhline(tolerance, color="r", ls=":", label=f"tolerance {tolerance}")
        ax.set_xlabel("mean edge length h (m)")
        ax.set_ylabel("|relative surface-area error|")
        ax.set_title("CAD-CYLINDER-SURFACE-LADDER: surface-area convergence")
        ax.legend()
        fig.tight_layout()
        fig.savefig(out_path / "convergence.png", dpi=150)
        plt.close(fig)
    except Exception as exc:  # figure is a nicety, not a gate
        print(f"[warn] convergence figure not written: {exc}", file=sys.stderr)

    print(json.dumps(output, indent=2))
    return output


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=str, default="runs/case_cad_cylinder_surface_ladder")
    args = parser.parse_args()
    result = run_benchmark(args.out)
    # a broken gate must break the run (exit non-zero), not just print
    sys.exit(0 if result["verdict"] == "PASS" else 1)
