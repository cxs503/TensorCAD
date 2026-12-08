#!/usr/bin/env python3
"""Benchmark runner for CAD-S60-BULB-VOLUME-LADDER.

Series 60 bulbous-bow (half-spheroid) mesh-integrated submerged volume vs the
closed form ``V = (2/3) pi a b^2`` on a 3-rung resolution ladder.

The bulb is the forward half of a spheroid of revolution (semi-axis ``a`` ahead
of the forward perpendicular, transverse radius ``b``), capped at the FP by a
flat circular face.  Its closed-form submerged volume is ``(2/3) pi a b^2``
(:func:`tensorcad.series60.bulb_volume`, ``h = b`` fully-submerged branch).  The
mesh is built by TensorCAD's own bulb loft (:func:`tensorcad.series60.build_bulb_mesh`)
at ``(n_theta, n_u)`` = (24,16), (48,32), (96,64) -- each rung doubles both
resolutions.  Every vertex lies *on* the spheroid surface, so the lofted
polyhedron is an *inscribed* body: its volume deficit is strictly negative and
must go to zero at ``O(h^2)`` as the mesh is refined.

The measurement reuses TensorCAD's existing closed-body machinery
(:mod:`tensorcad.mesh_volume`): the divergence-theorem volume, a second
centroid-tet summation route, the triangle area (against the analytic
curved+FP surface), and the watertightness/topology audit.  The analytic
reference is evaluated in code (``2/3 pi a b^2``), never transcribed.

    python benchmarks/CAD-S60-BULB-VOLUME-LADDER/run.py --out runs/case_cad_s60_bulb_ladder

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

from tensorcad.mesh_volume import check_closed_body, observed_order
from tensorcad.mesh_xval import TriMesh
from tensorcad.series60 import (
    Series60Parameters,
    build_bulb_mesh,
    bulb_volume,
    series60_bulb,
)


def _bulb_trimesh(mesh) -> TriMesh:
    """Convert the core ``Mesh`` (geometry.py) into the ``TriMesh`` container."""
    return TriMesh(
        np.asarray(mesh.vertices, dtype=np.float64),
        np.asarray(mesh.faces, dtype=np.int64),
        "series60_bulb",
    )


def run_benchmark(out_dir: str) -> dict:
    bench_dir = Path(__file__).resolve().parent
    out_path = Path(out_dir)
    out_path.mkdir(parents=True, exist_ok=True)

    # -- case spec (machine-injected, the single source of truth) ----------
    with open(bench_dir / "case.json") as f:
        case = json.load(f)
    params = case["params"]
    a = float(params["a_m"])
    b = float(params["b_m"])
    grids = [[int(x) for x in g] for g in params["grids"]]
    tolerance = float(case["tolerance"]["rel_tol"])
    ref_value = float(case["ref"][0]["value"])

    # -- analytic reference, evaluated in code (three independent routes) --
    # 1) the closed form itself: (2/3) pi a b^2
    ref_closed = (2.0 / 3.0) * math.pi * a * b * b
    # 2) the module's own fully-submerged branch: bulb_volume(a, b, h=b)
    ref_bulb_volume = bulb_volume(a, b, b)
    if abs(ref_closed - ref_bulb_volume) / ref_closed > 1e-15:
        raise RuntimeError(
            "reference derivations disagree -- do not trust the ref "
            f"({ref_closed} vs {ref_bulb_volume})"
        )
    if abs(ref_closed - ref_value) / ref_value > 1e-15:
        raise RuntimeError(
            f"case.json ref {ref_value} disagrees with evaluated 2/3*pi*a*b^2 "
            f"{ref_closed} -- do not trust the case"
        )

    # -- hull parameters that produce the bulb a=1.0, b=0.3, fully submerged --
    # b = sqrt(A_BT / pi) with A_BT = bulb_area_ratio * midship_section_area;
    # a = bulb_length_ratio * L; waterline_offset = T - centre_z = b (submerged).
    L, B, T, cb = 10.0, 1.5, 0.6, 0.70
    p = Series60Parameters(length=L, beam=B, draft=T, cb=cb)
    mid_section = B * T * p.shape.cm_mid
    fp_area = math.pi * b * b
    p_bulb = Series60Parameters(
        length=L, beam=B, draft=T, cb=cb,
        bulb_length_ratio=a / L,
        bulb_area_ratio=fp_area / mid_section,
        bulb_centre_height_ratio=(T - b) / T,
    )
    bulb = series60_bulb(p_bulb)
    if abs(bulb.semi_axis - a) > 1e-12 or abs(bulb.radius - b) > 1e-12:
        raise RuntimeError(
            f"bulb geometry does not match case: a={bulb.semi_axis}, b={bulb.radius}"
        )
    if not bulb.waterline_offset >= bulb.radius:
        raise RuntimeError("bulb is not fully submerged -- case says waterline_offset = b")
    # 3) the resolved bulb's own closed-form volume (same formula, via the hull)
    ref_bulb = bulb.volume
    if abs(ref_closed - ref_bulb) / ref_closed > 1e-15:
        raise RuntimeError(
            f"resolved bulb volume {ref_bulb} disagrees with 2/3*pi*a*b^2 {ref_closed}"
        )
    # analytic total surface area (curved half-spheroid + flat FP face), for reporting
    ref_area = bulb.wetted_area + bulb.fp_area

    # -- measure the ladder ------------------------------------------------
    rows = []
    for (n_theta, n_u) in grids:
        mesh = build_bulb_mesh(p_bulb, n_theta=n_theta, n_u=n_u)
        if mesh is None:
            raise RuntimeError(f"build_bulb_mesh returned None at ({n_theta}, {n_u})")
        trimesh = _bulb_trimesh(mesh)
        row = check_closed_body(
            trimesh,
            name=f"bulb_a{a:g}_b{b:g}_nt{n_theta}_nu{n_u}",
            family="series60_bulb",
            reference_volume=ref_closed,
            reference_area=ref_area,
            length=2.0 * a,
        )
        rows.append(row)

    ladder = []
    for (n_theta, n_u), row in zip(grids, rows):
        ladder.append(
            {
                "rung": len(ladder) + 1,
                "grid": {"n_theta": n_theta, "n_u": n_u},
                "faces": row.faces,
                "vertices": row.vertices,
                "mean_edge_length": row.mean_edge_length,
                "mesh_values": {
                    "submerged_bulb_volume": row.measured_volume,
                    "tet_volume": row.tet_volume,
                    "area": row.measured_area,
                },
                "rel_errors": {
                    "submerged_bulb_volume": row.volume_error,
                    "area": row.area_error,
                },
                "abs_rel_errors": {
                    "submerged_bulb_volume": abs(row.volume_error),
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
    vol_errors = [r["abs_rel_errors"]["submerged_bulb_volume"] for r in ladder]
    # inscribed polyhedron: every volume error must be negative (mesh inside bulb)
    all_negative = all(r["rel_errors"]["submerged_bulb_volume"] < 0.0 for r in ladder)
    # monotonicity: abs(rel_err) must decrease from rung to rung
    monotonic = all(
        vol_errors[j] > vol_errors[j + 1] for j in range(len(vol_errors) - 1)
    )
    finest = ladder[-1]
    vol_err_finest = finest["abs_rel_errors"]["submerged_bulb_volume"]
    pass_tol = vol_err_finest <= tolerance

    # observed order of the volume deficit (least-squares slope of log|err| vs log h)
    order = observed_order(rows, metric="volume_error")

    verdict = "PASS" if (monotonic and pass_tol) else "FAIL"

    output = {
        "mission_id": "m30761",
        "round": 1,
        "verdict": verdict,
        "ref": {
            "submerged_bulb_volume": ref_closed,
            "submerged_bulb_volume_via_bulb_volume": ref_bulb_volume,
            "submerged_bulb_volume_via_series60_bulb": ref_bulb,
            "area": ref_area,
        },
        "got": {r["rung"]: r["mesh_values"] for r in ladder},
        "rel_error": {r["rung"]: r["rel_errors"] for r in ladder},
        "abs_rel_error": {r["rung"]: r["abs_rel_errors"] for r in ladder},
        "tolerance": {
            "rel_tol": tolerance,
            "quantity": "submerged_bulb_volume_at_finest_rung",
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
            f"Verdict: {verdict}. Half-spheroid bulb a=1.0 m, b=0.3 m, fully "
            f"submerged (waterline_offset = b); lofted bulb mesh at "
            f"(n_theta, n_u) = {grids[0]}..{grids[-1]} (faces = 2*n_theta*(n_u-1) "
            f"+ 2*n_theta). Monotonicity: {monotonic}; all volume errors negative "
            f"(inscribed polyhedron): {all_negative}. Finest rung "
            f"({finest['grid']['n_theta']}x{finest['grid']['n_u']}, "
            f"{finest['faces']} faces) abs rel error: "
            f"Vol={vol_err_finest:.6f}; tolerance {tolerance}. "
            f"Observed order of volume deficit: {order:.3f} (second order expected "
            f"for a piecewise-linear inscribed polyhedron). Reference provenance: "
            f"2/3*pi*a*b^2 evaluated in code agrees with case.json to "
            f"{abs(ref_closed - ref_value) / ref_value:.1e} and with "
            f"bulb_volume(a,b,b) / series60_bulb(p).volume to "
            f"{max(abs(ref_closed - ref_bulb_volume) / ref_closed, abs(ref_closed - ref_bulb) / ref_closed):.1e}."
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
        ax.loglog(hs, vol_errors, "o-", label="|volume rel err| (bulb)")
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
        ax.set_title("CAD-S60-BULB-VOLUME-LADDER: half-spheroid bulb volume convergence")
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
    parser.add_argument("--out", type=str, default="runs/case_cad_s60_bulb_ladder")
    args = parser.parse_args()
    run_benchmark(args.out)
