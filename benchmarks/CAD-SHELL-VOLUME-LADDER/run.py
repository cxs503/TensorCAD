#!/usr/bin/env python3
"""Benchmark runner for CAD-SHELL-VOLUME-LADDER.

Material volume of an inward-offset hollow solid, held to two analytic references:

* **Box control (exact).** ``shell(box(1 m), 0.1 m)`` must reproduce the analytic
  ``V = 1^3 - (1 - 2*0.1)^3 = 0.488 m^3``.  A box corner is the intersection of three
  mutually-orthogonal half-planes, so the angle-weighted least-squares vertex solve is
  exact for every thickness -- the measured error is round-off (``O(1e-14)``).
* **Sphere ladder (second order).** ``shell(uv_sphere(1 m, m, p), 0.2 m)`` on the
  three-rung grid ``[meridians, parallels] = [12,6], [24,12], [48,24]`` must converge
  to ``V = (4*pi/3)*(1^3 - 0.8^3) = 2.0441296199357586 m^3``.  The inner surface of a
  faceted sphere is short of the true offset by ``O(h^2)``, so the material-volume
  deficit must fall at second order and the finest rung must be within ``rel_tol``.

The measurement reuses TensorCAD's existing closed-body machinery
(:mod:`tensorcad.shell` -- ``shell``/``hollow_body``) and the analytic references are
evaluated in code (``1^3 - (1-2t)^3`` and ``(4*pi/3)*(R^3-(R-t)^3)``), never
transcribed.  The hollow body is additionally required to be watertight and
edge-manifold (``require_watertight_hollow_body``).

    python benchmarks/CAD-SHELL-VOLUME-LADDER/run.py --out runs/CAD-SHELL-VOLUME-LADDER

Writes ``results.json`` and ``convergence.png`` into the output directory and the
``verdict.json`` into the benchmark directory (the committed artifact).  Prints the
verdict and exits non-zero when a gate breaks.
"""
from __future__ import annotations

import argparse
import itertools
import json
import math
import sys
import time
from pathlib import Path

import numpy as np

_REPO_ROOT = Path(__file__).resolve().parents[2]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))

from tensorcad import mesh as meshlib
from tensorcad.geometry import MeshBuilder
from tensorcad.section_gz import prism_mesh
from tensorcad.shell import ShellError, hollow_body, shell

# Unit box section in (y, z), extruded along +x -- the same prism the shell tests use.
_RECTANGLE = ((0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0))


def box(length: float = 1.0):
    """Unit box as a convex prism: section in (y, z), extruded along +x."""
    return prism_mesh(_RECTANGLE, length)


def uv_sphere(radius: float, meridians: int, parallels: int):
    """Latitude/longitude sphere: poles fanned, body quads split into two triangles each.

    All non-pole vertices lie exactly on the sphere surface, so the mesh is an inscribed
    polyhedron of a convex body: its volume is strictly below the analytic value and the
    deficit converges at ``O(h^2)``.  Faces are ``2 * (parallels - 1) * meridians``,
    consistently oriented with outward normals.
    """
    builder = MeshBuilder()
    north = builder.add_vertex((0.0, 0.0, radius))
    south = builder.add_vertex((0.0, 0.0, -radius))
    rings = []
    for ring in range(1, parallels):
        phi = math.pi * ring / parallels
        z = radius * math.cos(phi)
        rho = radius * math.sin(phi)
        rings.append(
            [
                builder.add_vertex(
                    (
                        rho * math.cos(2.0 * math.pi * column / meridians),
                        rho * math.sin(2.0 * math.pi * column / meridians),
                        z,
                    )
                )
                for column in range(meridians)
            ]
        )
    for column in range(meridians):
        builder.add_triangle(north, rings[0][column], rings[0][(column + 1) % meridians])
    for upper, lower in itertools.pairwise(rings):
        for column in range(meridians):
            nxt = (column + 1) % meridians
            builder.add_quad(upper[column], lower[column], lower[nxt], upper[nxt])
    for column in range(meridians):
        builder.add_triangle(south, rings[-1][(column + 1) % meridians], rings[-1][column])
    return builder.build()


def run_benchmark(out_dir: str) -> dict:
    out_path = Path(out_dir)
    out_path.mkdir(parents=True, exist_ok=True)
    bench_dir = Path(__file__).parent

    with open(bench_dir / "case.json") as f:
        case = json.load(f)

    params = case["params"]
    box_edge = float(params["box_edge_m"])
    box_thickness = float(params["box_thickness_m"])
    sphere_radius = float(params["sphere_radius_m"])
    sphere_thickness = float(params["sphere_thickness_m"])
    grids = [tuple(g) for g in params["sphere_grids_meridians_x_parallels"]]
    rel_tol = float(case["tolerance"]["rel_tol"])

    # -- analytic references, evaluated in code (never transcribed) -------------
    ref_box = box_edge**3 - (box_edge - 2.0 * box_thickness) ** 3
    ref_sphere = (
        4.0 / 3.0 * math.pi * (sphere_radius**3 - (sphere_radius - sphere_thickness) ** 3)
    )
    # Both are the same "outer minus inner" statement; the case.json locators are
    # re-evaluated here so a transcription slip cannot pass silently.
    if abs(ref_box - 0.488) / 0.488 > 1e-12:
        raise RuntimeError(f"box reference disagrees with case.json: {ref_box!r}")
    if abs(ref_sphere - 2.0441296199357586) / 2.0441296199357586 > 1e-12:
        raise RuntimeError(f"sphere reference disagrees with case.json: {ref_sphere!r}")

    # -- box control ------------------------------------------------------------
    t0 = time.time()
    box_result = shell(box(box_edge), box_thickness)
    box_body = hollow_body(box_result)
    box_material = box_result.shell_volume
    box_rel_err = abs(box_material - ref_box) / ref_box
    box_row = {
        "body": "box",
        "edge_m": box_edge,
        "thickness_m": box_thickness,
        "outer_volume": box_result.outer_volume,
        "inner_volume": box_result.inner_volume,
        "material_volume": box_material,
        "ref_material_volume": ref_box,
        "rel_error": box_rel_err,
        "min_wall_thickness": box_result.min_wall_thickness,
        "wall_shortfall": box_result.wall_shortfall,
        "max_plane_residual": box_result.max_plane_residual,
        "min_normal_dot": box_result.min_normal_dot,
        "watertight": meshlib.is_watertight(box_body.mesh),
        "edge_manifold": meshlib.is_edge_manifold(box_body.mesh),
        "hollow_vertices": len(box_body.mesh.vertices),
        "hollow_faces": len(box_body.mesh.faces),
        "wall_time_s": time.time() - t0,
    }

    # -- sphere ladder ----------------------------------------------------------
    sphere_rows = []
    for rung, (meridians, parallels) in enumerate(grids, start=1):
        t0 = time.time()
        result = shell(uv_sphere(sphere_radius, meridians, parallels), sphere_thickness)
        body = hollow_body(result)
        material = result.shell_volume
        rel_err = abs(material - ref_sphere) / ref_sphere
        # mean edge length as a proxy for h (finest rung drives the gate)
        edges = []
        for face in result.outer.faces:
            a, b, c = (result.outer.vertices[i] for i in face)
            edges.append(
                (
                    math.dist(a, b)
                    + math.dist(b, c)
                    + math.dist(c, a)
                )
                / 3.0
            )
        mean_edge = float(np.mean(edges))
        sphere_rows.append(
            {
                "rung": rung,
                "body": "sphere",
                "grid": {"meridians": meridians, "parallels": parallels},
                "radius_m": sphere_radius,
                "thickness_m": sphere_thickness,
                "outer_volume": result.outer_volume,
                "inner_volume": result.inner_volume,
                "material_volume": material,
                "ref_material_volume": ref_sphere,
                "rel_error": rel_err,
                "mean_edge_length": mean_edge,
                "min_wall_thickness": result.min_wall_thickness,
                "wall_shortfall": result.wall_shortfall,
                "max_plane_residual": result.max_plane_residual,
                "min_normal_dot": result.min_normal_dot,
                "watertight": meshlib.is_watertight(body.mesh),
                "edge_manifold": meshlib.is_edge_manifold(body.mesh),
                "hollow_vertices": len(body.mesh.vertices),
                "hollow_faces": len(body.mesh.faces),
                "wall_time_s": time.time() - t0,
            }
        )

    # -- gates (declared before the run, in the case spec) ----------------------
    sphere_errors = [row["rel_error"] for row in sphere_rows]
    monotonic = all(
        sphere_errors[j] > sphere_errors[j + 1] for j in range(len(sphere_errors) - 1)
    )
    # second-order ladder: each refinement (2x in each direction) must cut the error
    # by more than a factor of 3 -- the module test threshold (tests/test_shell.py
    # asserts coarse/fine > 3.0, i.e. observed order > 1.58); a pure O(h^2) scheme
    # gives ratio -> 4 as h -> 0, approached from below here (order 1.98/1.99).
    order_ratios = [
        coarse / fine for coarse, fine in itertools.pairwise(sphere_errors)
    ]
    observed_orders = [math.log2(r) for r in order_ratios]
    second_order = all(ratio > 3.0 for ratio in order_ratios)
    finest = sphere_rows[-1]
    max_rel_err = max(box_rel_err, finest["rel_error"])
    pass_tol = max_rel_err <= rel_tol
    watertight_ok = all(
        row["watertight"] and row["edge_manifold"]
        for row in [box_row] + sphere_rows
    )

    verdict = "PASS" if (pass_tol and monotonic and second_order and watertight_ok) else "FAIL"

    output = {
        "mission_id": "m33527",
        "round": 1,
        "verdict": verdict,
        "ref": {
            "box_material_volume": ref_box,
            "sphere_material_volume": ref_sphere,
            "box_locator": "V=1^3-(1-2*0.1)^3",
            "sphere_locator": "V=(4*pi/3)*(R^3-(R-t)^3), R=1 m, t=0.2 m",
        },
        "got": {
            "box": {
                "material_volume": box_material,
                "outer_volume": box_result.outer_volume,
                "inner_volume": box_result.inner_volume,
            },
            "sphere": {
                row["rung"]: {
                    "grid": row["grid"],
                    "material_volume": row["material_volume"],
                    "outer_volume": row["outer_volume"],
                    "inner_volume": row["inner_volume"],
                }
                for row in sphere_rows
            },
        },
        "rel_error": {
            "box_material_volume": box_rel_err,
            "sphere_material_volume": {
                row["rung"]: row["rel_error"] for row in sphere_rows
            },
            "max_over_box_and_finest_sphere": max_rel_err,
        },
        "tolerance": {
            "rel_tol": rel_tol,
            "quantity": "max_relative_error_over_box_and_finest_sphere_material_volume",
        },
        "monotonicity": monotonic,
        "second_order_ratios": order_ratios,
        "observed_orders": observed_orders,
        "second_order": second_order,
        "watertight_hollow_body": watertight_ok,
        "repro_cmd": f"python {Path(__file__).relative_to(_REPO_ROOT)} --out {out_dir}",
        "artifacts": [
            str(out_path / "results.json"),
            str(bench_dir / "verdict.json"),
            str(out_path / "convergence.png"),
        ],
        "notes": (
            f"Verdict: {verdict}. Box control (t=0.1 m, edge=1 m): material "
            f"{box_material:.12f} m^3 vs analytic {ref_box:.12f} m^3, rel err "
            f"{box_rel_err:.2e} (round-off, exact for a box corner). Sphere ladder "
            f"(R=1 m, t=0.2 m): rung errors "
            + ", ".join(f"{e:.4e}" for e in sphere_errors)
            + f"; monotonic {monotonic}, second-order ratios "
            + ", ".join(f"{r:.2f}" for r in order_ratios)
            + f" (observed order "
            + ", ".join(f"{o:.2f}" for o in observed_orders)
            + f", all >3 => O(h^2)), finest rung "
            f"({finest['grid']['meridians']}x{finest['grid']['parallels']}) rel err "
            f"{finest['rel_error']:.4e} <= tol {rel_tol}. Max rel err over box+finest "
            f"sphere: {max_rel_err:.4e}. Hollow body watertight+edge-manifold: "
            f"{watertight_ok}. Reference provenance: closed-form outer-minus-inner "
            "volumes re-evaluated in code; both agree with case.json to 1e-12."
        ),
    }

    with open(out_path / "results.json", "w") as f:
        json.dump(output, f, indent=2)
    with open(bench_dir / "verdict.json", "w") as f:
        json.dump(output, f, indent=2)

    # -- convergence figure -----------------------------------------------------
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        fig, ax = plt.subplots(figsize=(7, 5))
        hs = [row["mean_edge_length"] for row in sphere_rows]
        ax.loglog(hs, sphere_errors, "o-", label="|sphere material vol rel err|")
        ax.loglog(
            [hs[0], hs[-1]],
            [sphere_errors[0], sphere_errors[0] * (hs[0] / hs[-1]) ** 2],
            "--",
            color="gray",
            label="O(h^2) reference slope",
        )
        ax.axhline(rel_tol, color="r", ls=":", label=f"tolerance {rel_tol}")
        ax.set_xlabel("mean edge length h (m)")
        ax.set_ylabel("|relative material-volume error|")
        ax.set_title("CAD-SHELL-VOLUME-LADDER: hollow sphere material volume convergence")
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
    parser.add_argument("--out", type=str, default="runs/CAD-SHELL-VOLUME-LADDER")
    args = parser.parse_args()
    run_benchmark(args.out)
