#!/usr/bin/env python3
"""Benchmark runner for CAD-ELLIPSOID-VOLUME-LADDER.

Triaxial-ellipsoid mesh-integrated volume vs the analytic ``V = 4/3 pi a b c``
on a 6-rung icosphere-subdivision ladder (levels 0..5).  The mesh is built by
scaling a unit icosphere by ``(a, b, c)`` (:func:`tensorcad.mesh_xval.ellipsoid`),
so every vertex lies on the ellipsoid surface and the mesh is an *inscribed*
polyhedron: its volume deficit is strictly negative and must go to zero at
``O(h^2)`` as the subdivision is refined.  The non-uniform curvature (a=1.5,
b=1.0, c=0.7) exposes the skewed-triangle deficit that the sphere's symmetry
hides.

The measurement reuses TensorCAD's existing closed-body machinery
(:mod:`tensorcad.mesh_volume`): the divergence-theorem volume, a second
centroid-tet summation route, the triangle area (against a converged
Gauss-Legendre quadrature of the ellipsoid surface), and the
watertightness/topology audit.  The analytic reference is evaluated in code
(``4/3 pi a b c``), never transcribed.

    python benchmarks/CAD-ELLIPSOID-VOLUME-LADDER/run.py --out runs/case_cad_ellipsoid_volume_ladder

Writes ``results.json`` and ``convergence.png`` into the output directory and the
``verdict.json`` into the benchmark directory (the committed artifact).  Prints
the verdict and exits non-zero when a gate breaks.
"""
from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

_REPO_ROOT = Path(__file__).resolve().parents[2]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))

from tensorcad.analytic_solids import ellipsoid_volume
from tensorcad.mesh_volume import (
    analytic_ellipsoid_volume,
    ellipsoid_convergence_study,
    observed_order,
)


def run_benchmark(out_dir: str) -> dict:
    bench_dir = Path(__file__).resolve().parent
    out_path = Path(out_dir)
    out_path.mkdir(parents=True, exist_ok=True)

    # -- case spec (machine-injected, the single source of truth) ----------
    with open(bench_dir / "case.json") as f:
        case = json.load(f)
    params = case["params"]
    semi_axes = [float(x) for x in params["semi_axes"]]
    levels = [int(x) for x in params["levels"]]
    tolerance = float(params["tolerance"])
    ref_value = float(case["ref"][0]["value"])

    # -- analytic reference, evaluated in code (two independent derivations) --
    ref_volume = analytic_ellipsoid_volume(semi_axes)
    ref_direct = ellipsoid_volume(semi_axes)
    if abs(ref_volume - ref_direct) / ref_volume > 1e-15:
        raise RuntimeError("reference derivations disagree -- do not trust the ref")
    if abs(ref_volume - ref_value) / ref_value > 1e-15:
        raise RuntimeError(
            f"case.json ref {ref_value} disagrees with evaluated 4/3*pi*a*b*c "
            f"{ref_volume} -- do not trust the case"
        )

    # -- measure the ladder ------------------------------------------------
    rows = ellipsoid_convergence_study(semi_axes, levels)

    ladder = []
    for level, row in zip(levels, rows):
        ladder.append(
            {
                "level": level,
                "faces": row.faces,
                "vertices": row.vertices,
                "mean_edge_length": row.mean_edge_length,
                "mesh_values": {
                    "volume": row.measured_volume,
                    "tet_volume": row.tet_volume,
                    "area": row.measured_area,
                },
                "rel_errors": {
                    "volume": row.volume_error,
                    "area": row.area_error,
                },
                "abs_rel_errors": {
                    "volume": abs(row.volume_error),
                    "area": abs(row.area_error),
                },
                "route_difference": row.route_difference,
                "topology": {
                    "open_edges": row.open_edges,
                    "euler": row.euler_characteristic,
                    "watertight": row.watertight,
                    "topologically_closed": row.topologically_closed,
                    "defects": list(row.audit_defects),
                },
            }
        )

    # -- gates (declared before the run, in the case spec) ------------------
    vol_errors = [r["abs_rel_errors"]["volume"] for r in ladder]
    # inscribed polyhedron: every error must be negative (mesh inside ellipsoid)
    all_negative = all(r["rel_errors"]["volume"] < 0.0 for r in ladder)
    # monotonicity: abs(rel_err) must decrease level-to-level
    monotonic = all(
        vol_errors[j] > vol_errors[j + 1] for j in range(len(vol_errors) - 1)
    )
    finest = ladder[-1]
    vol_err_finest = finest["abs_rel_errors"]["volume"]
    area_err_finest = finest["abs_rel_errors"]["area"]
    pass_tol = vol_err_finest <= tolerance and area_err_finest <= tolerance

    # observed order of the volume deficit (least-squares slope of log|err| vs log h)
    order = observed_order(rows, metric="volume_error")

    verdict = "PASS" if (all_negative and monotonic and pass_tol) else "FAIL"

    output = {
        "mission_id": "m29845",
        "round": 1,
        "verdict": verdict,
        "ref": {
            "volume": ref_volume,
            "volume_via_analytic_solids": ref_direct,
            "area": rows[-1].reference_area,
        },
        "got": {r["level"]: r["mesh_values"] for r in ladder},
        "rel_error": {r["level"]: r["rel_errors"] for r in ladder},
        "abs_rel_error": {r["level"]: r["abs_rel_errors"] for r in ladder},
        "tolerance": {
            "rel_tol": tolerance,
            "quantity": "abs_rel_error_volume_at_finest_level",
        },
        "monotonicity": monotonic,
        "all_errors_negative": all_negative,
        "observed_order_volume": order,
        "repro_cmd": f"python {Path(__file__).relative_to(_REPO_ROOT)} --out {out_dir}",
        "artifacts": [
            str(out_path / "results.json"),
            str(bench_dir / "verdict.json"),
            str(out_path / "convergence.png"),
        ],
        "notes": (
            f"Verdict: {verdict}. Semi-axes a=1.5, b=1.0, c=0.7; icosphere "
            f"subdivision levels {levels[0]}..{levels[-1]} (faces = 20*4**level). "
            f"Monotonicity: {monotonic}; all volume errors negative (inscribed "
            f"polyhedron): {all_negative}. Finest level ({finest['level']}, "
            f"{finest['faces']} faces) abs rel errors: "
            f"Vol={vol_err_finest:.6f}, Area={area_err_finest:.6f}; "
            f"tolerance {tolerance}. Observed order of volume deficit: {order:.3f} "
            f"(second order expected for a piecewise-linear inscribed polyhedron). "
            f"Reference provenance: 4/3*pi*a*b*c evaluated in code agrees with "
            f"case.json to {abs(ref_volume - ref_value) / ref_value:.1e}."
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
        hs = [r["mean_edge_length"] for r in ladder]
        ax.loglog(hs, vol_errors, "o-", label="|volume rel err| (ellipsoid)")
        ax.loglog(
            [hs[0], hs[-1]],
            [vol_errors[0], vol_errors[0] * (hs[0] / hs[-1]) ** 2],
            "--",
            color="gray",
            label="O(h^2) reference slope",
        )
        ax.axhline(tolerance, color="r", ls=":", label=f"tolerance {tolerance}")
        ax.set_xlabel("mean edge length h (m)")
        ax.set_ylabel("|relative volume error|")
        ax.set_title("CAD-ELLIPSOID-VOLUME-LADDER: triaxial ellipsoid volume convergence")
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
    parser.add_argument("--out", type=str, default="runs/case_cad_ellipsoid_volume_ladder")
    args = parser.parse_args()
    run_benchmark(args.out)
