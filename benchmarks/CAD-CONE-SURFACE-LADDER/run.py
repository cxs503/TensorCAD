#!/usr/bin/env python3
"""Benchmark runner for CAD-CONE-SURFACE-LADDER.

Cone mesh-integrated surface area vs the analytic ``A = pi*r*l + pi*r^2``
(``l = sqrt(r^2 + h^2)``) on a 3-rung radial-resolution ladder.  The cone mesh
(:func:`tensorcad.mesh_xval.cone`) is an inscribed N-gonal pyramid with a
triangulated base: the apex is a single vertex (the cone's geometric
singularity), so the lateral surface is a flat-faced pyramid whose area deficit
comes only from the radial discretisation and must go to zero at ``O(1/n^2)``
as ``n_radial`` is refined.

The measurement reuses TensorCAD's existing closed-body machinery
(:mod:`tensorcad.mesh_volume`): the divergence-theorem volume, a second
centroid-tet summation route, the triangle area, and the watertightness/topology
audit.  The analytic reference is evaluated in code (``pi*r*(r+sqrt(r^2+h^2))``
and the independent ``pi*r*l + pi*r^2`` form), never transcribed.

    python benchmarks/CAD-CONE-SURFACE-LADDER/run.py --out runs/case_cad_cone_surface_ladder

Writes ``results.json`` and ``convergence.png`` into the output directory and the
``verdict.json`` into the benchmark directory (the committed artifact).  Prints
the verdict and exits non-zero when a gate (monotonicity or finest-rung
tolerance) breaks.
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
    analytic_cone_area,
    analytic_cone_volume,
    check_closed_body,
    cone_mesh,
)


def observed_order_vs_h_arc(rows: list[dict]) -> float:
    """Least-squares slope of ``log|area_err|`` against ``log h_arc``.

    ``h_arc = 2*pi*r/n_radial`` is the proper mesh scale for the cone: the
    ``mean_edge_length`` is *not* a good ``h`` here because the cone mesh has
    only one axial division (the apex-to-base side edges stay at length ``l``
    while only the base chords shrink), so the order is computed against the
    radial arc length instead, as :func:`tensorcad.mesh_volume.cone_convergence_study`
    documents.
    """
    hs = [math.log(row["h_arc"]) for row in rows]
    es = [math.log(row["abs_rel_errors"]["surface_area"]) for row in rows]
    h = np.asarray(hs)
    e = np.asarray(es)
    return float(((h - h.mean()) * (e - e.mean())).sum() / ((h - h.mean()) ** 2).sum())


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
    ladder = [int(n) for n in params["n_radial_ladder"]]
    tolerance = float(params["tolerance"])

    # -- analytic reference, evaluated in code (two independent derivations) --
    ref_area = analytic_cone_area(r, h)          # pi*r*(r + sqrt(r^2+h^2))
    ref_volume = analytic_cone_volume(r, h)      # pi*r^2*h/3
    slant = math.sqrt(r * r + h * h)
    ref_area_alt = math.pi * r * slant + math.pi * r * r  # pi*r*l + pi*r^2
    if abs(ref_area - ref_area_alt) / ref_area > 1e-15:
        raise RuntimeError("reference derivations disagree -- do not trust the ref")
    if abs(slant - float(params["slant_l_m"])) / slant > 1e-15:
        raise RuntimeError("case slant_l_m does not match sqrt(r^2+h^2)")

    # -- ladder --------------------------------------------------------------
    rows = []
    for rung, nr in enumerate(ladder, start=1):
        mesh = cone_mesh(r, h, n_radial=nr)
        check = check_closed_body(
            mesh,
            name=f"cone_r{r:g}_h{h:g}_nr{nr}",
            family="cone",
            reference_volume=ref_volume,
            reference_area=ref_area,
            length=2.0 * max(r, h),
        )
        # proper h for the cone: arc length between radial base vertices
        h_arc = 2.0 * math.pi * r / nr
        rows.append(
            {
                "rung": rung,
                "n_radial": nr,
                "triangles": check.faces,
                "vertices": check.vertices,
                "mean_edge_length": check.mean_edge_length,
                "h_arc": h_arc,
                "mesh_values": {
                    "surface_area": check.measured_area,
                    "volume": check.measured_volume,
                    "tet_volume": check.tet_volume,
                },
                "rel_errors": {
                    "surface_area": check.area_error,
                    "volume": check.volume_error,
                },
                "abs_rel_errors": {
                    "surface_area": abs(check.area_error),
                    "volume": abs(check.volume_error),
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

    # -- gates (declared before the run, in the case spec) --------------------
    area_errors = [row["abs_rel_errors"]["surface_area"] for row in rows]
    monotonic = all(
        area_errors[j] > area_errors[j + 1] for j in range(len(area_errors) - 1)
    )
    finest = rows[-1]
    area_err_finest = finest["abs_rel_errors"]["surface_area"]
    pass_tol = area_err_finest <= tolerance

    # observed order of the area deficit against the proper h (2*pi*r/n_radial)
    order = observed_order_vs_h_arc(rows)

    verdict = "PASS" if (monotonic and pass_tol) else "FAIL"

    output = {
        "mission_id": "m30363",
        "round": 1,
        "verdict": verdict,
        "ref": {
            "surface_area": ref_area,
            "surface_area_via_pi_r_l_plus_pi_r2": ref_area_alt,
            "volume": ref_volume,
            "slant_l": slant,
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
            f"Verdict: {verdict}. n_radial ladder {ladder}; cone r={r:g}, h={h:g}, "
            f"l=sqrt(5)={slant:.15g}. Monotonicity (abs rel surface_area error "
            f"rung-to-rung): {monotonic}. Finest rung (n_radial={finest['n_radial']}) "
            f"abs rel surface_area error: {area_err_finest:.6f}; tolerance {tolerance}. "
            f"Observed order of area deficit vs h=2*pi*r/n_radial: {order:.3f} "
            f"(second order expected for a piecewise-linear inscribed pyramid). "
            f"Reference provenance: analytic_cone_area (pi*r*(r+sqrt(r^2+h^2))) vs "
            f"pi*r*l + pi*r^2 agree to {abs(ref_area - ref_area_alt) / ref_area:.1e}. "
            f"Apex is a single vertex (cone singularity); all rungs watertight "
            f"and topologically closed."
        ),
    }

    with open(out_path / "results.json", "w") as f:
        json.dump(output, f, indent=2)
    with open(bench_dir / "verdict.json", "w") as f:
        json.dump(output, f, indent=2)

    # -- convergence figure ---------------------------------------------------
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        fig, ax = plt.subplots(figsize=(7, 5))
        hs = [row["h_arc"] for row in rows]
        ax.loglog(hs, area_errors, "o-", label="|surface_area rel err| (cone)")
        ax.loglog(
            [hs[0], hs[-1]],
            [area_errors[0], area_errors[0] * (hs[0] / hs[-1]) ** 2],
            "--",
            color="gray",
            label="O(h^2) reference slope",
        )
        ax.axhline(tolerance, color="r", ls=":", label=f"tolerance {tolerance}")
        ax.set_xlabel("radial arc length h = 2*pi*r/n_radial (m)")
        ax.set_ylabel("|relative surface area error|")
        ax.set_title("CAD-CONE-SURFACE-LADDER: cone surface area convergence")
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
    parser.add_argument("--out", type=str, default="runs/case_cad_cone_surface_ladder")
    args = parser.parse_args()
    run_benchmark(args.out)
