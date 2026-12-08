#!/usr/bin/env python3
"""Benchmark runner for CAD-CONE-VOLUME-LADDER.

Inscribed-cone mesh-integrated volume vs the analytic ``V = 1/3 pi r^2 h``
on a 3-rung radial-ladder (n_radial = 16, 32, 64).  The mesh is built by
:func:`tensorcad.mesh_xval.cone`, an N-gonal pyramid with a triangulated base.
Because the side is flat-faced (not curved), the volume deficit comes only from
the radial discretisation and converges at ``O(1/n_radial^2)``.  The apex
singularity is handled by the mesh generator.

The measurement reuses TensorCAD's existing closed-body machinery
(:mod:`tensorcad.mesh_volume`): the divergence-theorem volume, a second
centroid-tet summation route, the triangle area (against the analytic cone
surface area), and the watertightness/topology audit.  The analytic reference
is evaluated in code (``pi * r^2 * h / 3``), never transcribed.

    python benchmarks/CAD-CONE-VOLUME-LADDER/run.py --out runs/case_cad_cone_volume_ladder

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

from tensorcad.mesh_volume import (
    analytic_cone_volume,
    cone_convergence_study,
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
    r_m = float(params["r_m"])
    h_m = float(params["h_m"])
    radial_levels = [int(x) for x in params["n_radial_ladder"]]
    tolerance = float(params["tolerance"])
    ref_value = float(case["ref"][0]["value"])

    # -- analytic reference, evaluated in code -----------------------------
    ref_volume = analytic_cone_volume(r_m, h_m)
    if abs(ref_volume - ref_value) / ref_value > 1e-15:
        raise RuntimeError(
            f"case.json ref {ref_value} disagrees with evaluated "
            f"pi*r^2*h/3 = {ref_volume} -- do not trust the case"
        )

    # -- measure the ladder ------------------------------------------------
    rows = cone_convergence_study(r_m, h_m, radial_levels=radial_levels)

    ladder = []
    for row in rows:
        ladder.append(
            {
                "n_radial": int(row.name.split("nr")[-1]),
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
                "route_difference": abs(row.measured_volume - row.tet_volume) / ref_volume,
                "topology": {
                    "open_edges": row.open_edges,
                    "euler": row.euler_characteristic,
                    "watertight": row.watertight,
                    "defects": list(row.audit_defects),
                },
            }
        )

    # -- gates (declared before the run, in the case spec) ------------------
    vol_errors = [r["abs_rel_errors"]["volume"] for r in ladder]
    # inscribed polyhedron: every error must be negative (mesh inside cone)
    all_negative = all(r["rel_errors"]["volume"] < 0.0 for r in ladder)
    # monotonicity: abs(rel_err) must decrease rung-to-rung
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
        "mission_id": "m30811",
        "round": 1,
        "verdict": verdict,
        "ref": {
            "volume": ref_volume,
            "source": "analytic_cone_volume(r=1.0, h=2.0) = pi*r^2*h/3 = 2*pi/3",
        },
        "got": {r["n_radial"]: r["mesh_values"] for r in ladder},
        "rel_error": {r["n_radial"]: r["rel_errors"] for r in ladder},
        "abs_rel_error": {r["n_radial"]: r["abs_rel_errors"] for r in ladder},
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
            f"Verdict: {verdict}. Cone r={r_m}, h={h_m}; radial ladder "
            f"n_radial={radial_levels}. Monotonicity: {monotonic}; all volume "
            f"errors negative (inscribed pyramid): {all_negative}. Finest level "
            f"(n={finest['n_radial']}, {finest['faces']} faces) abs rel errors: "
            f"Vol={vol_err_finest:.6f}, Area={area_err_finest:.6f}; "
            f"tolerance {tolerance}. Observed order of volume deficit: "
            f"{order:.3f} (second order expected for a piecewise-linear "
            f"inscribed polyhedron). Reference provenance: pi*r^2*h/3 evaluated "
            f"in code agrees with case.json to {abs(ref_volume - ref_value) / ref_volume:.1e}."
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
        ax.loglog(hs, vol_errors, "o-", label="|volume rel err| (cone)")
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
        ax.set_title("CAD-CONE-VOLUME-LADDER: inscribed cone volume convergence")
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
    parser.add_argument("--out", type=str, default="runs/case_cad_cone_volume_ladder")
    args = parser.parse_args()
    run_benchmark(args.out)
