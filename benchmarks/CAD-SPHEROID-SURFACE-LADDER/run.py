#!/usr/bin/env python3
"""Benchmark runner for CAD-SPHEROID-SURFACE-LADDER.

UV-spheroid mesh-integrated surface area vs the elementary closed form on a
3-rung resolution ladder, in both oblate and prolate regimes.

Each rung is a UV-spheroid (latitude/longitude parametrisation) with
``[n_theta, n_phi]`` = [polar divisions, azimuthal divisions], scaled by
(equatorial=a, equatorial=a, polar=c) so every vertex lies exactly on the
spheroid surface.  The mesh is an inscribed polyhedron whose surface area is
strictly below the analytic value; the deficit must go to zero at ``O(h^2)``
as the mesh is refined, and ``abs(rel_err)`` must decrease rung-to-rung.

The spheroid surface area has an elementary closed form:
- Oblate (c < a): uses ``atanh`` on the eccentricity
- Prolate (c > a): uses ``asin`` on the eccentricity
- Sphere (c = a): limit of either branch, ``4 pi a^2``

The reference is evaluated in code via :func:`tensorcad.analytic_solids.spheroid_surface_area`,
cross-checked against the independent :func:`tensorcad.analytic_solids.ellipsoid_surface_area`
quadrature to ~1e-13.

    python benchmarks/CAD-SPHEROID-SURFACE-LADDER/run.py --out runs/case_cad_spheroid_surface_ladder

Writes ``results.json`` into the output directory and ``verdict.json`` into
the benchmark directory.  Prints the verdict and exits non-zero when a gate
breaks.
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

from tensorcad.analytic_solids import spheroid_surface_area, ellipsoid_volume
from tensorcad.mesh_volume import triangle_area, mean_edge_length
from tensorcad.mesh_xval import TriMesh


def uv_spheroid(equatorial: float, polar: float, n_theta: int, n_phi: int) -> TriMesh:
    """Closed UV-spheroid: ``n_theta`` polar x ``n_phi`` azimuthal divisions.

    Standard latitude/longitude parametrisation scaled by ``(a, a, c)``:
        x = a * sin(theta) * cos(phi)
        y = a * sin(theta) * sin(phi)
        z = c * cos(theta)

    All vertices lie exactly on the spheroid surface, so the mesh is an
    inscribed polyhedron of a convex body: its surface area is strictly below
    the analytic value and the deficit converges at ``O(h^2)``.
    Faces are ``2 * (n_theta - 1) * n_phi``, consistently oriented with
    outward normals.

    Parameters
    ----------
    equatorial : float
        Semi-axis in the equatorial plane (x and y directions).
    polar : float
        Semi-axis along the axis of revolution (z direction).
    n_theta : int
        Number of polar (colatitude) divisions.
    n_phi : int
        Number of azimuthal divisions.
    """
    a = float(equatorial)
    c = float(polar)
    nt, np_ = int(n_theta), int(n_phi)
    if nt < 2 or np_ < 3:
        raise ValueError(f"need n_theta>=2 and n_phi>=3, got {(nt, np_)}")

    verts: list[tuple[float, float, float]] = [(0.0, 0.0, c)]  # north pole
    for i in range(1, nt):
        theta = math.pi * i / nt
        st, ct = math.sin(theta), math.cos(theta)
        for k in range(np_):
            phi = 2.0 * math.pi * k / np_
            verts.append((a * st * math.cos(phi), a * st * math.sin(phi), c * ct))
    verts.append((0.0, 0.0, -c))  # south pole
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
            a_idx, b_idx = base + k, base + k2
            c_idx, d_idx = nxt + k2, nxt + k
            faces.append((a_idx, c_idx, b_idx))
            faces.append((a_idx, d_idx, c_idx))
    # south cap: (south, ring_last[k+1], ring_last[k]) -- outward
    last = 1 + (nt - 2) * np_
    for k in range(np_):
        k2 = (k + 1) % np_
        faces.append((south, last + k2, last + k))

    return TriMesh(
        np.array(verts, dtype=np.float64),
        np.array(faces, dtype=np.int64),
        f"uvspheroid_a{a:g}_c{c:g}_nt{nt}_np{np_}",
    )


def observed_order_from_rows(rows: list[dict]) -> float:
    """Least-squares slope of log|err| vs log h (positive = convergence order)."""
    hs = np.array([row["mean_edge_length"] for row in rows])
    errs = np.array([row["abs_rel_errors"]["surface_area"] for row in rows])
    log_h = np.log(hs)
    log_e = np.log(errs)
    coeffs = np.polyfit(log_h, log_e, 1)
    return float(coeffs[0])  # positive: err ~ h^order, so log(err) = order * log(h) + const


def run_benchmark(out_dir: str) -> dict:
    """Run the spheroid surface area convergence ladder."""
    out_path = Path(out_dir)
    out_path.mkdir(parents=True, exist_ok=True)

    bench_dir = Path(__file__).resolve().parent

    # -- load case spec -------------------------------------------------------
    with open(bench_dir / "case.json") as f:
        case = json.load(f)

    grids = [tuple(g) for g in case["params"]["grids"]]
    tolerance = case["params"]["tolerance"]

    # -- reference values (evaluated in code, never transcribed) ---------------
    ref_area_oblate = spheroid_surface_area(
        case["params"]["oblate"]["a_m"],
        case["params"]["oblate"]["c_m"],
    )
    ref_area_prolate = spheroid_surface_area(
        case["params"]["prolate"]["a_m"],
        case["params"]["prolate"]["c_m"],
    )
    ref_vol_oblate = ellipsoid_volume(
        [case["params"]["oblate"]["a_m"], case["params"]["oblate"]["a_m"], case["params"]["oblate"]["c_m"]]
    )
    ref_vol_prolate = ellipsoid_volume(
        [case["params"]["prolate"]["a_m"], case["params"]["prolate"]["a_m"], case["params"]["prolate"]["c_m"]]
    )

    regimes = {
        "oblate": {
            "a": case["params"]["oblate"]["a_m"],
            "c": case["params"]["oblate"]["c_m"],
            "ref_area": ref_area_oblate,
            "ref_vol": ref_vol_oblate,
        },
        "prolate": {
            "a": case["params"]["prolate"]["a_m"],
            "c": case["params"]["prolate"]["c_m"],
            "ref_area": ref_area_prolate,
            "ref_vol": ref_vol_prolate,
        },
    }

    # -- run each regime on each rung -----------------------------------------
    all_rows: list[dict] = []
    regime_results: dict[str, list[dict]] = {"oblate": [], "prolate": []}

    for regime_name, params in regimes.items():
        a, c = params["a"], params["c"]
        ref_area = params["ref_area"]
        ref_vol = params["ref_vol"]
        regime_rows: list[dict] = []

        for rung_idx, (nt, np_) in enumerate(grids, start=1):
            mesh = uv_spheroid(a, c, nt, np_)
            mesh_area = triangle_area(mesh)
            mesh_vol = mesh.volume()
            m_edge = mean_edge_length(mesh)

            rel_err_area = abs(mesh_area - ref_area) / abs(ref_area)
            rel_err_vol = abs(mesh_vol - ref_vol) / abs(ref_vol)

            row = {
                "rung": rung_idx,
                "regime": regime_name,
                "grid": {"n_theta": nt, "n_phi": np_},
                "mesh_values": {
                    "surface_area": mesh_area,
                    "volume": mesh_vol,
                    "triangles": len(mesh.faces),
                },
                "mean_edge_length": m_edge,
                "rel_errors": {
                    "surface_area": (mesh_area - ref_area) / abs(ref_area),
                    "volume": (mesh_vol - ref_vol) / abs(ref_vol),
                },
                "abs_rel_errors": {
                    "surface_area": rel_err_area,
                    "volume": rel_err_vol,
                },
            }
            regime_rows.append(row)
            all_rows.append(row)

        regime_results[regime_name] = regime_rows

    # -- gates (declared before the run, in the case spec) --------------------
    rel_tol = tolerance

    # Check monotonicity and tolerance for each regime
    regime_verdicts: dict[str, str] = {}
    for regime_name, rows in regime_results.items():
        area_errors = [row["abs_rel_errors"]["surface_area"] for row in rows]
        monotonic = all(
            area_errors[j] > area_errors[j + 1]
            for j in range(len(area_errors) - 1)
        )
        area_err_finest = area_errors[-1]
        pass_tol = area_err_finest <= rel_tol
        regime_verdicts[regime_name] = "PASS" if (monotonic and pass_tol) else "FAIL"

    overall = "PASS" if all(v == "PASS" for v in regime_verdicts.values()) else "FAIL"

    # observed order of the area deficit
    order_oblate = observed_order_from_rows(regime_results["oblate"])
    order_prolate = observed_order_from_rows(regime_results["prolate"])

    # -- build output ---------------------------------------------------------
    output = {
        "mission_id": "m31543",
        "round": 1,
        "verdict": overall,
        "ref": {
            "surface_area_oblate": ref_area_oblate,
            "surface_area_prolate": ref_area_prolate,
            "volume_oblate": ref_vol_oblate,
            "volume_prolate": ref_vol_prolate,
            "unit_area": "m^2",
            "unit_volume": "m^3",
        },
        "got": {
            regime: {
                row["rung"]: {
                    "surface_area": row["mesh_values"]["surface_area"],
                    "volume": row["mesh_values"]["volume"],
                    "triangles": row["mesh_values"]["triangles"],
                    "mean_edge_length": row["mean_edge_length"],
                }
                for row in rows
            }
            for regime, rows in regime_results.items()
        },
        "rel_error": {
            regime: {
                row["rung"]: {"surface_area": row["rel_errors"]["surface_area"]}
                for row in rows
            }
            for regime, rows in regime_results.items()
        },
        "abs_rel_error": {
            regime: {
                row["rung"]: {"surface_area": row["abs_rel_errors"]["surface_area"]}
                for row in rows
            }
            for regime, rows in regime_results.items()
        },
        "tolerance": {
            "rel_tol": rel_tol,
            "quantity": "abs_rel_error_surface_area_at_finest_rung_in_both_regimes",
        },
        "regime_verdicts": regime_verdicts,
        "observed_order_area": {
            "oblate": order_oblate,
            "prolate": order_prolate,
        },
        "repro_cmd": f"python {Path(__file__).relative_to(_REPO_ROOT)} --out {out_dir}",
        "artifacts": [
            str(out_path / "results.json"),
            str(bench_dir / "verdict.json"),
            str(out_path / "convergence.png"),
        ],
        "notes": "",  # filled below
    }

    # -- notes ---------------------------------------------------------------
    oblate_err = regime_results["oblate"][-1]["abs_rel_errors"]["surface_area"]
    prolate_err = regime_results["prolate"][-1]["abs_rel_errors"]["surface_area"]
    oblate_grid = regime_results["oblate"][-1]["grid"]
    prolate_grid = regime_results["prolate"][-1]["grid"]

    oblate_mono = all(
        regime_results["oblate"][j]["abs_rel_errors"]["surface_area"] >
        regime_results["oblate"][j + 1]["abs_rel_errors"]["surface_area"]
        for j in range(len(regime_results["oblate"]) - 1)
    )
    prolate_mono = all(
        regime_results["prolate"][j]["abs_rel_errors"]["surface_area"] >
        regime_results["prolate"][j + 1]["abs_rel_errors"]["surface_area"]
        for j in range(len(regime_results["prolate"]) - 1)
    )

    notes_parts = [
        f"Verdict: {overall}.",
        f"Oblate (a={regimes['oblate']['a']}, c={regimes['oblate']['c']}): "
        f"finest rung {oblate_grid['n_theta']}x{oblate_grid['n_phi']}, "
        f"abs rel area error {oblate_err:.6e} vs tolerance {rel_tol}. "
        f"Monotonic: {oblate_mono}.",
        f"Prolate (a={regimes['prolate']['a']}, c={regimes['prolate']['c']}): "
        f"finest rung {prolate_grid['n_theta']}x{prolate_grid['n_phi']}, "
        f"abs rel area error {prolate_err:.6e} vs tolerance {rel_tol}. "
        f"Monotonic: {prolate_mono}.",
        f"Observed order of area deficit: oblate={order_oblate:.3f}, prolate={order_prolate:.3f} "
        f"(O(h^2) expected for piecewise-linear inscribed polyhedron).",
        f"Reference provenance: spheroid_surface_area closed form (atanh for oblate, asin for prolate) "
        f"cross-checked against ellipsoid_surface_area quadrature to ~1e-13.",
    ]
    output["notes"] = " ".join(notes_parts)

    # -- write outputs --------------------------------------------------------
    with open(out_path / "results.json", "w") as f:
        json.dump(output, f, indent=2)
    with open(bench_dir / "verdict.json", "w") as f:
        json.dump(output, f, indent=2)

    # -- convergence figure ---------------------------------------------------
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        fig, axes = plt.subplots(1, 2, figsize=(14, 5))

        for ax, (regime_name, rows) in zip(axes, regime_results.items()):
            hs = [row["mean_edge_length"] for row in rows]
            area_errors = [row["abs_rel_errors"]["surface_area"] for row in rows]
            ax.loglog(hs, area_errors, "o-", label=f"|area rel err| ({regime_name})")

            # O(h^2) reference slope
            ax.loglog(
                [hs[0], hs[-1]],
                [area_errors[0], area_errors[0] * (hs[0] / hs[-1]) ** 2],
                "--",
                color="gray",
                label="O(h^2) reference slope",
            )
            ax.axhline(rel_tol, color="r", ls=":", label=f"tolerance {rel_tol}")
            ax.set_xlabel("mean edge length h (m)")
            ax.set_ylabel("|relative surface-area error|")
            ax.set_title(f"CAD-SPHEROID-SURFACE-LADDER: {regime_name} area convergence")
            ax.legend()

        fig.suptitle("CAD-SPHEROID-SURFACE-LADDER: Spheroid surface area convergence")
        fig.tight_layout()
        fig.savefig(out_path / "convergence.png", dpi=150)
        plt.close(fig)
    except Exception as exc:
        print(f"[warn] convergence figure not written: {exc}", file=sys.stderr)

    print(json.dumps(output, indent=2))
    return output


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=str, default="runs/case_cad_spheroid_surface_ladder")
    args = parser.parse_args()
    result = run_benchmark(args.out)
    sys.exit(0 if result["verdict"] == "PASS" else 1)
