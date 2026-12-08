#!/usr/bin/env python3
"""Benchmark runner for CAD-CYLINDER-VOLUME-LADDER.

Mesh-integrated volume of an inscribed cylinder (r=1, h=2) vs the analytic
``V = pi r^2 h`` on a 3-rung radial ladder ``[n_radial, n_axial] =
[32, 8], [64, 16], [128, 32]``.  The mesh is a regular N-gonal prism with
triangulated caps (:func:`tensorcad.mesh_volume.cylinder_mesh`), so every
vertex lies on the cylinder surface and the caps are *exact* triangles: the
volume deficit comes only from the flat-prism side and must go to zero at
``O(1/n_radial^2)`` as the radial resolution is refined.

The measurement reuses TensorCAD's existing closed-body machinery
(:mod:`tensorcad.mesh_volume`): the divergence-theorem volume, a second
centroid-tet summation route, the triangle area, and the
watertightness/topology audit.  The analytic reference is evaluated in code
(``pi r^2 h``), never transcribed, and cross-checked against an independent
closed form for the inscribed N-gonal prism volume
``V_n = (n/2) r^2 sin(2 pi / n) h``.

    python benchmarks/CAD-CYLINDER-VOLUME-LADDER/run.py --out runs/case_cad_cylinder_volume_ladder

Writes ``results.json`` and ``convergence.png`` into the output directory and
the ``verdict.json`` into the benchmark directory (the committed artifact).
Prints the verdict and exits non-zero when a gate breaks.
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
    analytic_cylinder_area,
    analytic_cylinder_volume,
    check_closed_body,
    cylinder_mesh,
)

MISSION_ID = "m30813"
ROUND = 1


def ngonal_prism_volume(n: int, radius: float, height: float) -> float:
    """Independent closed form: volume of the inscribed regular N-gonal prism.

    ``V_n = (n/2) r^2 sin(2 pi / n) h`` -- the exact volume of the polyhedron
    the mesh integrates, derived from the polygon area times the height.
    """
    return 0.5 * n * float(radius) ** 2 * math.sin(2.0 * math.pi / n) * float(height)


def run_benchmark(out_dir: str) -> dict:
    bench_dir = Path(__file__).resolve().parent
    out_path = Path(out_dir)
    out_path.mkdir(parents=True, exist_ok=True)

    # -- case spec (machine-injected, the single source of truth) ----------
    with open(bench_dir / "case.json") as f:
        case = json.load(f)
    params = case["params"]
    r = float(params["r_m"])
    h = float(params["h_m"])
    grids = [[int(g[0]), int(g[1])] for g in params["grids"]]
    tolerance = float(params["tolerance"])
    ref_value = float(case["ref"][0]["value"])

    # -- analytic reference, evaluated in code (two independent derivations) --
    ref_volume = analytic_cylinder_volume(r, h)
    if abs(ref_volume - ref_value) / ref_value > 1e-15:
        raise RuntimeError(
            f"case.json ref {ref_value} disagrees with evaluated pi*r^2*h "
            f"{ref_volume} -- do not trust the case"
        )

    # -- measure the ladder ------------------------------------------------
    ref_area = analytic_cylinder_area(r, h)
    ladder = []
    for n_radial, n_axial in grids:
        mesh = cylinder_mesh(r, h, n_radial=n_radial, n_axial=n_axial)
        row = check_closed_body(
            mesh,
            name=f"cylinder_r{r:g}_h{h:g}_nr{n_radial}_na{n_axial}",
            family="cylinder",
            reference_volume=ref_volume,
            reference_area=ref_area,
            length=2.0 * max(r, h),
        )
        # independent closed form of the *polyhedron* the mesh integrates
        prism_exact = ngonal_prism_volume(n_radial, r, h)
        ladder.append(
            {
                "grid": [n_radial, n_axial],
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
                "prism_closed_form": prism_exact,
                "integrator_vs_prism_closed_form": (
                    row.measured_volume - prism_exact
                ) / prism_exact,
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
    vol_errors = [row["abs_rel_errors"]["volume"] for row in ladder]
    # inscribed prism: every error must be negative (mesh inside cylinder)
    all_negative = all(row["rel_errors"]["volume"] < 0.0 for row in ladder)
    # monotonicity: abs(rel_err) must decrease rung-to-rung
    monotonic = all(
        vol_errors[j] > vol_errors[j + 1] for j in range(len(vol_errors) - 1)
    )
    finest = ladder[-1]
    vol_err_finest = finest["abs_rel_errors"]["volume"]
    area_err_finest = finest["abs_rel_errors"]["area"]
    pass_tol = vol_err_finest <= tolerance and area_err_finest <= tolerance
    # the integrator must reproduce the exact polyhedron volume to round-off
    integrator_ok = all(
        abs(row["integrator_vs_prism_closed_form"]) < 1e-10 for row in ladder
    )

    verdict = "PASS" if (
        all_negative and monotonic and pass_tol and integrator_ok
    ) else "FAIL"

    # observed order of the volume deficit against the radial arc length
    # h_arc = 2 pi r / n_radial (the docstring of cylinder_convergence_study
    # warns mean_edge_length is not a good h when the axial grid co-refines)
    pairs = [
        (2.0 * math.pi * r / g[0], e)
        for g, e in zip(grids, vol_errors)
        if e > 0.0
    ]
    hs = [math.log(p[0]) for p in pairs]
    es = [math.log(p[1]) for p in pairs]
    if len(hs) >= 2:
        hbar, ebar = sum(hs) / len(hs), sum(es) / len(es)
        order = sum((x - hbar) * (y - ebar) for x, y in zip(hs, es)) / sum(
            (x - hbar) ** 2 for x in hs
        )
    else:
        order = float("nan")

    output = {
        "mission_id": MISSION_ID,
        "round": ROUND,
        "verdict": verdict,
        "ref": {
            "volume": ref_volume,
            "volume_case_json": ref_value,
            "area": ref_area,
        },
        "got": {
            f"{g[0]}x{g[1]}": row["mesh_values"]
            for g, row in zip(grids, ladder)
        },
        "rel_error": {
            f"{g[0]}x{g[1]}": row["rel_errors"] for g, row in zip(grids, ladder)
        },
        "abs_rel_error": {
            f"{g[0]}x{g[1]}": row["abs_rel_errors"] for g, row in zip(grids, ladder)
        },
        "tolerance": {
            "rel_tol": tolerance,
            "quantity": "abs_rel_error_volume_at_finest_level",
        },
        "monotonicity": monotonic,
        "all_errors_negative": all_negative,
        "integrator_reproduces_prism_closed_form": integrator_ok,
        "observed_order_volume": order,
        "repro_cmd": f"python {Path(__file__).relative_to(_REPO_ROOT)} --out {out_dir}",
        "artifacts": [
            str(out_path / "results.json"),
            str(bench_dir / "verdict.json"),
            str(out_path / "convergence.png"),
        ],
        "notes": (
            f"Verdict: {verdict}. Cylinder r=1.0, h=2.0; radial ladder "
            f"{grids} ([n_radial, n_axial]). Monotonicity: {monotonic}; all "
            f"volume errors negative (inscribed prism): {all_negative}. "
            f"Finest rung (128x32, {finest['faces']} faces) abs rel errors: "
            f"Vol={vol_err_finest:.6f}, Area={area_err_finest:.6f}; "
            f"tolerance {tolerance}. Observed order of the volume deficit "
            f"against 2*pi*r/n_radial: {order:.3f} (second order expected for "
            f"a piecewise-linear inscribed prism). The divergence-theorem "
            f"integrator reproduces the exact N-gonal-prism closed form to "
            f"<1e-10 at every rung, so the measured deficit is pure "
            f"tessellation error. Reference provenance: pi*r^2*h evaluated "
            f"in code agrees with case.json to "
            f"{abs(ref_volume - ref_value) / ref_value:.1e}."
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
        ax.loglog(hs, vol_errors, "o-", label="|volume rel err| (cylinder)")
        ax.loglog(
            [hs[0], hs[-1]],
            [vol_errors[0], vol_errors[0] * (hs[0] / hs[-1]) ** 2],
            "--",
            color="gray",
            label="O(h^2) reference slope",
        )
        ax.axhline(tolerance, color="r", ls=":", label=f"tolerance {tolerance}")
        ax.set_xlabel("radial arc length 2*pi*r/n_radial (m)")
        ax.set_ylabel("|relative volume error|")
        ax.set_title("CAD-CYLINDER-VOLUME-LADDER: cylinder volume convergence")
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
    parser.add_argument("--out", type=str, default="runs/case_cad_cylinder_volume_ladder")
    args = parser.parse_args()
    out = run_benchmark(args.out)
    sys.exit(0 if out["verdict"] == "PASS" else 1)
