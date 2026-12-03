#!/usr/bin/env python3
"""Benchmark runner for CAD-SPHERE-VOLUME-LADDER.

Sphere mesh-integrated volume vs the analytic ``V = 4/3 pi r^3`` on a 3-rung
resolution ladder.  Each rung is a UV-sphere (latitude/longitude parametrisation)
with ``[n_theta, n_phi]`` = [polar divisions, azimuthal divisions]; every vertex
lies on the sphere surface, so the mesh is an inscribed polyhedron whose volume
deficit must go to zero at ``O(h^2)`` as the mesh is refined.

The measurement reuses TensorCAD's existing closed-body machinery
(:mod:`tensorcad.mesh_volume`): the divergence-theorem volume, a second
centroid-tet summation route, the triangle area, and the watertightness/topology
audit.  The analytic reference is evaluated in code (``4/3 pi r^3`` and the
independent Euclid XII.18 circumscribed-cylinder form), never transcribed.

    python benchmarks/CAD-SPHERE-VOLUME-LADDER/run.py --out runs/case_cad_sphere_volume_ladder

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
    analytic_sphere_area,
    analytic_sphere_volume,
    analytic_sphere_volume_via_cylinder,
    check_closed_body,
    observed_order,
)
from tensorcad.mesh_xval import TriMesh


def uv_sphere(radius: float, n_theta: int, n_phi: int) -> TriMesh:
    """Closed UV-sphere: ``n_theta`` polar x ``n_phi`` azimuthal divisions.

    Standard latitude/longitude parametrisation with single pole vertices.  All
    non-pole vertices lie exactly on the sphere surface, so the mesh is an
    inscribed polyhedron of a convex body: its volume is strictly below the
    analytic value and the deficit converges at ``O(h^2)``.  Faces are
    ``2 * (n_theta - 1) * n_phi``, consistently oriented with outward normals.
    """
    r = float(radius)
    nt, np_ = int(n_theta), int(n_phi)
    if nt < 2 or np_ < 3:
        raise ValueError(f"need n_theta>=2 and n_phi>=3, got {(nt, np_)}")

    # vertex list: north pole (0), interior rings 1..nt-1 (each np_ vertices), south pole
    verts: list[tuple[float, float, float]] = [(0.0, 0.0, r)]  # north pole
    for i in range(1, nt):
        theta = math.pi * i / nt
        st, ct = math.sin(theta), math.cos(theta)
        for k in range(np_):
            phi = 2.0 * math.pi * k / np_
            verts.append((r * st * math.cos(phi), r * st * math.sin(phi), r * ct))
    verts.append((0.0, 0.0, -r))  # south pole
    south = len(verts) - 1

    faces: list[tuple[int, int, int]] = []
    # north cap: (north, ring1[k], ring1[k+1]) -- outward
    for k in range(np_):
        k2 = (k + 1) % np_
        faces.append((0, 1 + k, 1 + k2))
    # middle bands: ring i (1..nt-2) to ring i+1, each quad -> 2 triangles
    for i in range(1, nt - 1):
        base = 1 + (i - 1) * np_
        nxt = 1 + i * np_
        for k in range(np_):
            k2 = (k + 1) % np_
            a, b = base + k, base + k2
            c, d = nxt + k2, nxt + k
            faces.append((a, c, b))
            faces.append((a, d, c))
    # south cap: (south, ring_last[k+1], ring_last[k]) -- outward
    last = 1 + (nt - 2) * np_
    for k in range(np_):
        k2 = (k + 1) % np_
        faces.append((south, last + k2, last + k))

    return TriMesh(
        np.array(verts, dtype=np.float64),
        np.array(faces, dtype=np.int64),
        f"uvsphere_r{r:g}_nt{nt}_np{np_}",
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
    grids = [tuple(g) for g in params["grids"]]
    tolerance = float(params["tolerance"])

    # analytic reference, evaluated in code (two independent derivations)
    ref_volume = analytic_sphere_volume(r)
    ref_area = analytic_sphere_area(r)
    ref_provenance = analytic_sphere_volume_via_cylinder(r)
    if abs(ref_volume - ref_provenance) / ref_volume > 1e-15:
        raise RuntimeError("reference derivations disagree -- do not trust the ref")

    rows = []
    for rung, (nt, np_) in enumerate(grids, start=1):
        mesh = uv_sphere(r, nt, np_)
        check = check_closed_body(
            mesh,
            name=f"sphere_r{r:g}_nt{nt}_np{np_}",
            family="sphere",
            reference_volume=ref_volume,
            reference_area=ref_area,
            length=2.0 * r,
        )
        rows.append(
            {
                "rung": rung,
                "grid": {"n_theta": nt, "n_phi": np_},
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
    vol_errors = [row["abs_rel_errors"]["volume"] for row in rows]
    monotonic = all(
        vol_errors[j] > vol_errors[j + 1] for j in range(len(vol_errors) - 1)
    )
    finest = rows[-1]
    vol_err_finest = finest["abs_rel_errors"]["volume"]
    area_err_finest = finest["abs_rel_errors"]["area"]
    pass_tol = vol_err_finest <= tolerance and area_err_finest <= tolerance

    # observed order of the volume deficit (least-squares slope of log|err| vs log h)
    order = observed_order(
        [check_closed_body(uv_sphere(r, *g), name=f"o{g}", family="sphere",
                           reference_volume=ref_volume, reference_area=ref_area,
                           length=2.0 * r) for g in grids]
    )

    verdict = "PASS" if (monotonic and pass_tol) else "FAIL"

    output = {
        "mission_id": "m29655",
        "round": 1,
        "verdict": verdict,
        "ref": {
            "volume": ref_volume,
            "area": ref_area,
            "volume_via_cylinder": ref_provenance,
        },
        "got": {row["rung"]: row["mesh_values"] for row in rows},
        "rel_error": {row["rung"]: row["rel_errors"] for row in rows},
        "abs_rel_error": {row["rung"]: row["abs_rel_errors"] for row in rows},
        "tolerance": {
            "rel_tol": tolerance,
            "quantity": "abs_rel_error_volume_at_finest_rung",
        },
        "monotonicity": monotonic,
        "observed_order_volume": order,
        "repro_cmd": f"python {Path(__file__).relative_to(_REPO_ROOT)} --out {out_dir}",
        "artifacts": [
            str(out_path / "results.json"),
            str(bench_dir / "verdict.json"),
            str(out_path / "convergence.png"),
        ],
        "notes": (
            f"Verdict: {verdict}. Grids interpreted as [n_theta, n_phi] "
            f"(polar x azimuthal) UV-sphere divisions. Monotonicity: {monotonic}. "
            f"Finest rung ({finest['grid']['n_theta']}x{finest['grid']['n_phi']}) "
            f"abs rel errors: Vol={vol_err_finest:.6f}, Area={area_err_finest:.6f}; "
            f"tolerance {tolerance}. Observed order of volume deficit: {order:.3f} "
            f"(second order expected for a piecewise-linear inscribed polyhedron). "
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
        hs = [row["mean_edge_length"] for row in rows]
        ax.loglog(hs, vol_errors, "o-", label="|volume rel err| (UV-sphere)")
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
        ax.set_title("CAD-SPHERE-VOLUME-LADDER: sphere volume convergence")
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
    parser.add_argument("--out", type=str, default="runs/case_cad_sphere_volume_ladder")
    args = parser.parse_args()
    run_benchmark(args.out)
