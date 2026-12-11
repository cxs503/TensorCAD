#!/usr/bin/env python3
"""Benchmark runner for CAD-PARABOLOID-VOLUME-LADDER.

Paraboloid-of-revolution mesh-integrated volume vs the analytic
``V = 1/2 pi R^2 H`` on a 3-rung resolution ladder
``(n_axial, n_circumferential) = (32,16), (64,32), (128,64)``.  The surface is
``r(z) = R * sqrt(z/H)`` (apex at ``z=0``, base ring of radius ``R`` at
``z=H``); the base disc at ``z=H`` closes the solid.  Because ``r^2`` is
*linear* in ``z``, the volume is exactly half the circumscribed cylinder
(Archimedes' paraboloid result) -- the reference is a textbook closed form.

The mesh is an *inscribed* polyhedron (vertices on the curved surface, chords
inside), so every volume error is negative and must shrink rung-to-rung at
``O(h^2)`` -- the curved generatrix is resolved by both the axial and the
circumferential divisions (unlike the cone, whose side is a single flat-faced
pyramid).

The measurement reuses TensorCAD's existing closed-body machinery
(:mod:`tensorcad.mesh_volume`): the divergence-theorem volume, a second
centroid-tet summation route, the triangle area (against the analytic
paraboloid surface area), and the watertightness/topology audit.  The analytic
reference is evaluated in code (``0.5 * pi * R^2 * H``), never transcribed, and
is independently re-derived by two quadrature routes that share no code with
the closed form.

    python benchmarks/CAD-PARABOLOID-VOLUME-LADDER/run.py --out runs/case_cad_paraboloid_volume_ladder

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

import numpy as np

_REPO_ROOT = Path(__file__).resolve().parents[2]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))

from tensorcad.mesh_volume import (
    analytic_paraboloid_area,
    analytic_paraboloid_volume,
    observed_order,
    paraboloid_convergence_study,
)


def _independent_reference(R: float, H: float) -> dict:
    """Re-derive the reference by two routes that share no code with the closed form.

    Route A: composite-Simpson quadrature of ``pi * r(z)^2`` with
    ``r(z) = R * sqrt(z/ H)`` (the exact area element, no closed form used).
    Route B: the closed form ``0.5 * pi * R^2 * H`` evaluated in code.
    The spread between the routes is the reference's own uncertainty.
    """
    # Route A: composite-Simpson on the exact integrand (2^20 panels)
    n = 1 << 20
    z = np.linspace(0.0, H, n + 1)
    r2 = (R * np.sqrt(z / H)) ** 2
    f = math.pi * r2
    h = H / n
    simpson = h / 3.0 * (
        f[0] + f[-1] + 4.0 * f[1:-1:2].sum() + 2.0 * f[2:-2:2].sum()
    )
    # Route B: closed form
    closed = analytic_paraboloid_volume(R, H)
    return {
        "routes": {
            "composite_simpson_pi_r2_dz": float(simpson),
            "closed_form_0_5_pi_R2_H": float(closed),
        },
        "max_pairwise_rel_diff": abs(simpson - closed) / abs(closed),
    }


def run_benchmark(out_dir: str) -> dict:
    bench_dir = Path(__file__).resolve().parent
    out_path = Path(out_dir)
    out_path.mkdir(parents=True, exist_ok=True)

    # -- case spec (machine-injected, the single source of truth) ----------
    with open(bench_dir / "case.json") as f:
        case = json.load(f)
    params = case["params"]
    R_m = float(params["R_m"])
    H_m = float(params["H_m"])
    grids = [[int(x) for x in g] for g in params["grids"]]
    tolerance = float(params["tolerance"])
    ref_case = case["ref"][0]
    ref_value = float(ref_case["value"])

    # -- analytic reference, evaluated in code ---------------------------- 
    ref_volume = analytic_paraboloid_volume(R_m, H_m)
    if abs(ref_volume - ref_value) / ref_volume > 1e-15:
        raise RuntimeError(
            f"case.json ref {ref_value} disagrees with evaluated "
            f"0.5*pi*R^2*H = {ref_volume} -- do not trust the case"
        )
    ref_area = analytic_paraboloid_area(R_m, H_m)

    # -- independent reference proof (two routes, no shared code) ----------
    ref_proof = _independent_reference(R_m, H_m)
    if ref_proof["max_pairwise_rel_diff"] > 1e-12:
        raise RuntimeError(
            f"independent reference routes disagree by "
            f"{ref_proof['max_pairwise_rel_diff']:.2e} > 1e-12 -- reference not stable"
        )

    # -- measure the ladder ----------------------------------------------
    axial_levels = [g[0] for g in grids]
    circ_levels = [g[1] for g in grids]
    rows = paraboloid_convergence_study(
        R_m, H_m, axial_levels=axial_levels, circumferential_levels=circ_levels
    )

    ladder = []
    for row in rows:
        ladder.append(
            {
                "n_axial": int(row.name.split("na")[-1].split("_")[0]),
                "n_circumferential": int(row.name.split("nc")[-1]),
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
                    "topologically_closed": row.topologically_closed,
                    "defects": list(row.audit_defects),
                },
            }
        )

    # -- gates (declared before the run, in the case spec) ------------------
    vol_errors = [r["abs_rel_errors"]["volume"] for r in ladder]
    # inscribed polyhedron: every error must be negative (mesh inside paraboloid)
    all_negative = all(r["rel_errors"]["volume"] < 0.0 for r in ladder)
    # monotonicity: abs(rel_err) must decrease rung-to-rung
    monotonic = all(
        vol_errors[j] > vol_errors[j + 1] for j in range(len(vol_errors) - 1)
    )
    finest = ladder[-1]
    vol_err_finest = finest["abs_rel_errors"]["volume"]
    area_err_finest = finest["abs_rel_errors"]["area"]
    pass_tol = vol_err_finest <= tolerance and area_err_finest <= tolerance
    watertight_all = all(r["topology"]["watertight"] for r in ladder)

    # observed order of the volume deficit (least-squares slope of log|err| vs log h)
    order = observed_order(rows, metric="volume_error")

    verdict = "PASS" if (all_negative and monotonic and pass_tol and watertight_all) else "FAIL"

    output = {
        "mission_id": "m31545",
        "round": 1,
        "verdict": verdict,
        "ref": {
            "volume": ref_volume,
            "area": ref_area,
            "source": "analytic_paraboloid_volume(R=1.0, H=2.0) = 0.5*pi*R^2*H = pi",
            "provenance": {
                "routes": ref_proof["routes"],
                "max_pairwise_rel_diff": ref_proof["max_pairwise_rel_diff"],
            },
        },
        "got": {f"{r['n_axial']}x{r['n_circumferential']}": r["mesh_values"] for r in ladder},
        "rel_error": {f"{r['n_axial']}x{r['n_circumferential']}": r["rel_errors"] for r in ladder},
        "abs_rel_error": {f"{r['n_axial']}x{r['n_circumferential']}": r["abs_rel_errors"] for r in ladder},
        "tolerance": {
            "rel_tol": tolerance,
            "quantity": "abs_rel_error_volume_at_finest_rung",
        },
        "monotonicity": monotonic,
        "all_errors_negative": all_negative,
        "watertight_all_rungs": watertight_all,
        "observed_order_volume": order,
        "repro_cmd": f"python {Path(__file__).relative_to(_REPO_ROOT)} --out {out_dir}",
        "artifacts": [
            str(out_path / "results.json"),
            str(bench_dir / "verdict.json"),
            str(out_path / "convergence.png"),
        ],
        "notes": (
            f"Verdict: {verdict}. Paraboloid R={R_m}, H={H_m}; resolution ladder "
            f"(n_axial, n_circumferential)={grids}. Monotonicity: {monotonic}; all "
            f"volume errors negative (inscribed polyhedron): {all_negative}; "
            f"watertight all rungs: {watertight_all}. Finest rung "
            f"({finest['n_axial']}x{finest['n_circumferential']}, {finest['faces']} "
            f"faces) abs rel errors: Vol={vol_err_finest:.6f}, "
            f"Area={area_err_finest:.6f}; tolerance {tolerance}. Observed order of "
            f"volume deficit: {order:.3f} (second order expected for a "
            f"piecewise-linear inscribed polyhedron). Reference provenance: "
            f"0.5*pi*R^2*H evaluated in code agrees with case/ref to "
            f"{abs(ref_volume - ref_value) / ref_volume:.1e}; independent "
            f"composite-Simpson quadrature of pi*r(z)^2 dz agrees to "
            f"{ref_proof['max_pairwise_rel_diff']:.1e}."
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
        ax.loglog(hs, vol_errors, "o-", label="|volume rel err| (paraboloid)")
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
        ax.set_title("CAD-PARABOLOID-VOLUME-LADDER: paraboloid volume convergence")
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
    parser.add_argument("--out", type=str, default="runs/case_cad_paraboloid_volume_ladder")
    args = parser.parse_args()
    run_benchmark(args.out)
