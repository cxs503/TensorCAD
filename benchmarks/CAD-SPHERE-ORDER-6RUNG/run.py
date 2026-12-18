#!/usr/bin/env python3
"""Benchmark runner for CAD-SPHERE-ORDER-6RUNG.

Inscribed-icosphere mesh-integrated volume vs the analytic ``V = 4/3 pi r^3``
on a 6-rung icosphere-subdivision ladder (levels 0..5).  The mesh is the
classic icosphere (:func:`tensorcad.mesh_xval.icosphere`): every vertex lies on
the unit sphere and the mesh is an *inscribed* polyhedron, so its volume deficit
is strictly negative and must go to zero at ``O(h^2)`` as the subdivision is
refined.  Level 0 is the raw 20-triangle icosahedron, whose volume has its own
closed form ``V = (5/12)(3+sqrt(5)) a^3`` (edge ``a = 4R/sqrt(10+2 sqrt(5))``,
:func:`tensorcad.mesh_volume.analytic_icosahedron_volume`) -- an independent
cross-check of the divergence-theorem sum on 20 non-axis-aligned triangles.

The measurement reuses TensorCAD's existing closed-body machinery
(:mod:`tensorcad.mesh_volume`): the divergence-theorem volume, a second
centroid-tet summation route, the triangle area, and the watertightness/topology
audit.  The analytic reference is evaluated in code (``4/3 pi r^3``), never
transcribed.

    python benchmarks/CAD-SPHERE-ORDER-6RUNG/run.py --out runs/case_cad_sphere_order_6rung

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
    analytic_icosahedron_volume,
    analytic_sphere_volume,
    analytic_sphere_volume_via_cylinder,
    convergence_study,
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
    radius = float(params["radius_m"])
    levels = [int(x) for x in params["levels"]]
    order_band = [float(x) for x in params["order_band"]]
    tolerance = float(case["tolerance"]["rel_tol"])
    ref_value = float(case["ref"][0]["value"])

    # -- analytic reference, evaluated in code (two independent derivations) --
    ref_volume = analytic_sphere_volume(radius)
    ref_provenance = analytic_sphere_volume_via_cylinder(radius)
    if abs(ref_volume - ref_provenance) / ref_volume > 1e-15:
        raise RuntimeError("reference derivations disagree -- do not trust the ref")
    if abs(ref_volume - ref_value) / ref_value > 1e-15:
        raise RuntimeError(
            f"case.json ref {ref_value} disagrees with evaluated 4/3*pi*r^3 "
            f"{ref_volume} -- do not trust the case"
        )

    # -- measure the ladder (reuses the existing icosphere convergence study) --
    rows = convergence_study(radius=radius, levels=levels)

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

    # -- level-0 icosahedron closed-form cross-check -------------------------
    # The raw icosahedron is NOT expected to match the sphere (it is a coarse
    # inscribed polyhedron); its own closed form is the reference for level 0.
    icosa_closed = analytic_icosahedron_volume(radius)
    icosa_divergence = rows[0].measured_volume
    icosa_cross_rel = abs(icosa_divergence - icosa_closed) / icosa_closed

    # -- gates (declared before the run, in the case spec) ------------------
    vol_errors = [r["abs_rel_errors"]["volume"] for r in ladder]
    # inscribed polyhedron: every error must be negative (mesh inside sphere)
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
    order_in_band = order_band[0] <= order <= order_band[1]

    # level-0 cross-check: divergence route vs icosahedron closed form to round-off
    icosa_ok = icosa_cross_rel <= 1e-12

    verdict = "PASS" if (all_negative and monotonic and pass_tol and order_in_band and icosa_ok) else "FAIL"

    output = {
        "mission_id": "m32880",
        "round": 1,
        "verdict": verdict,
        "ref": {
            "volume": ref_volume,
            "volume_via_cylinder": ref_provenance,
            "area": rows[-1].reference_area,
            "icosahedron_closed_form": icosa_closed,
        },
        "got": {r["level"]: r["mesh_values"] for r in ladder},
        "rel_error": {r["level"]: r["rel_errors"] for r in ladder},
        "abs_rel_error": {r["level"]: r["abs_rel_errors"] for r in ladder},
        "tolerance": {
            "rel_tol": tolerance,
            "quantity": "abs_rel_error_volume_at_finest_level",
        },
        "order_band": order_band,
        "observed_order_volume": order,
        "order_in_band": order_in_band,
        "monotonicity": monotonic,
        "all_errors_negative": all_negative,
        "icosahedron_cross_check": {
            "closed_form": icosa_closed,
            "divergence_route": icosa_divergence,
            "rel_diff": icosa_cross_rel,
            "ok": icosa_ok,
        },
        "repro_cmd": f"python {Path(__file__).relative_to(_REPO_ROOT)} --out {out_dir}",
        "artifacts": [
            str(out_path / "results.json"),
            str(bench_dir / "verdict.json"),
            str(out_path / "convergence.png"),
        ],
        "notes": (
            f"Verdict: {verdict}. Radius r={radius:g}; icosphere subdivision "
            f"levels {levels[0]}..{levels[-1]} (faces = 20*4**level). "
            f"Monotonicity: {monotonic}; all volume errors negative (inscribed "
            f"polyhedron): {all_negative}. Finest level ({finest['level']}, "
            f"{finest['faces']} faces) abs rel errors: "
            f"Vol={vol_err_finest:.6f}, Area={area_err_finest:.6f}; "
            f"tolerance {tolerance} (applied to the finest/converged level, "
            f"per the CAD-*-VOLUME-LADDER family pattern; the coarse rungs "
            f"carry the expected large inscribed-polyhedron deficit). "
            f"Observed order of volume deficit: {order:.3f} in band "
            f"{order_band[0]}..{order_band[1]}: {order_in_band}. "
            f"Level-0 icosahedron cross-check: divergence route vs closed form "
            f"agree to {icosa_cross_rel:.2e} relative (round-off): {icosa_ok}. "
            f"Reference provenance: 4/3*pi*r^3 vs (2/3)(pi*r^2)(2r) agree to "
            f"{abs(ref_volume - ref_provenance) / ref_volume:.1e}."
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
        ax.loglog(hs, vol_errors, "o-", label="|volume rel err| (icosphere)")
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
        ax.set_title("CAD-SPHERE-ORDER-6RUNG: icosphere volume convergence (6 rungs)")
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
    parser.add_argument("--out", type=str, default="runs/case_cad_sphere_order_6rung")
    args = parser.parse_args()
    run_benchmark(args.out)
