#!/usr/bin/env python3
"""Benchmark runner for CAD-SPHERICAL-WEDGE-VOLUME-LADDER.

Spherical wedge ("pizza slice" of a sphere of radius ``r`` bounded by two
half-planes at dihedral angle ``theta`` and the sphere surface) mesh-integrated
volume and total surface area vs the exact closed forms

    V = (2/3) theta r^3          (= (theta/2pi) * 4/3 pi r^3)
    A = 2 theta r^2 + pi r^2     (curved lune + two half-disk cut faces)

on a 3-rung ``[n_polar, n_dihedral]`` resolution ladder.  The body has *both*
curved and flat boundary components: the curved patch is a spherical lune
triangulated on an ``n_polar x n_dihedral`` grid with single pole vertices,
and the two planar cut faces are half-disks triangulated as fans from the
sphere centre.  Every vertex lies on the sphere or on a cut-face semicircle,
so the mesh is an inscribed polyhedron of a convex body: the volume deficit
and the total-area deficit are negative and must shrink monotonically at
``O(h^2)`` as the grid is refined.

The measurement reuses TensorCAD's closed-body machinery
(:mod:`tensorcad.mesh_volume`: divergence-theorem volume, centroid-tet second
route, triangle area, watertightness/topology audit) and the
:func:`tensorcad.mesh_xval.spherical_wedge` mesh generator.  The analytic
references are evaluated in code and independently re-derived by numerical
quadrature, never transcribed.

    python benchmarks/CAD-SPHERICAL-WEDGE-VOLUME-LADDER/run.py \
        --out runs/case_cad_spherical_wedge_volume_ladder

Writes ``results.json`` and ``convergence.png`` into the output directory and
the committed ``verdict.json`` into the benchmark directory.  Exits non-zero
when a gate breaks.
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
    analytic_spherical_wedge_curved_area,
    analytic_spherical_wedge_cut_face_area,
    analytic_spherical_wedge_volume,
    check_closed_body,
    observed_order,
    spherical_wedge_curved_area,
    spherical_wedge_mesh,
)

MISSION_ID = "m35376"


def _independent_reference(r: float, theta: float) -> dict:
    """Re-derive the wedge volume and curved area without the closed forms.

    Route A (volume): composite Simpson quadrature of the horizontal
    cross-section area ``(theta/2) (r^2 - z^2)`` (a circular sector of angle
    ``theta`` at height ``z``) over ``z in [-r, r]``.
    Route B (volume): the closed form ``(2/3) theta r^3``.
    Route C (volume): the sphere-fraction identity
    ``(theta/2pi) * (4/3 pi r^3)``.
    Route A (area): 2-D Gauss-Legendre quadrature of the exact surface element
    ``r^2 sin(a) da dphi`` over ``a in [0, pi], phi in [0, theta]``.
    Route B (area): the closed form ``2 theta r^2`` (hat-box theorem).
    """
    # -- volume: composite Simpson on pi-sector cross-sections -------------
    n = 1 << 20
    z = np.linspace(-r, r, n + 1)
    f = (theta / 2.0) * (r * r - z * z)
    dz = 2.0 * r / n
    v_simpson = float(
        dz / 3.0 * (f[0] + f[-1] + 4.0 * f[1:-1:2].sum() + 2.0 * f[2:-2:2].sum())
    )
    v_closed = analytic_spherical_wedge_volume(r, theta)
    v_fraction = (theta / (2.0 * math.pi)) * (4.0 / 3.0 * math.pi * r**3)

    # -- curved area: 2-D Gauss-Legendre of the exact element --------------
    ag, wag = np.polynomial.legendre.leggauss(300)
    pg, wpg = np.polynomial.legendre.leggauss(300)
    a = 0.5 * math.pi * (1.0 + ag)
    wag_s = 0.5 * math.pi * wag
    p = 0.5 * theta * (1.0 + pg)
    wpg_s = 0.5 * theta * wpg
    a_quad = float(np.sum(wag_s * np.sin(a)) * np.sum(wpg_s) * r * r)
    a_closed = analytic_spherical_wedge_curved_area(r, theta)

    routes_v = {
        "composite_simpson_sector_cross_sections": v_simpson,
        "closed_form_2_over_3_theta_r3": float(v_closed),
        "sphere_fraction_theta_over_2pi": float(v_fraction),
    }
    routes_a = {
        "gauss_legendre_r2_sin_a_da_dphi": a_quad,
        "closed_form_2_theta_r2": float(a_closed),
    }
    spread_v = max(
        abs(routes_v[x] - routes_v[y]) / abs(v_closed)
        for x in routes_v
        for y in routes_v
        if x < y
    )
    spread_a = abs(a_quad - a_closed) / abs(a_closed)
    return {
        "routes_volume": routes_v,
        "routes_curved_area": routes_a,
        "max_pairwise_rel_diff_volume": float(spread_v),
        "max_pairwise_rel_diff_curved_area": float(spread_a),
        "max_pairwise_rel_diff": float(max(spread_v, spread_a)),
    }


def run_benchmark(out_dir: str) -> dict:
    bench_dir = Path(__file__).resolve().parent
    out_path = Path(out_dir)
    out_path.mkdir(parents=True, exist_ok=True)

    # -- case spec (machine-injected, the single source of truth) ----------
    with open(bench_dir / "case.json") as f:
        case = json.load(f)
    params = case["params"]
    r_m = float(params["r_m"])
    theta = float(params["theta_rad"])
    ladder_spec = [[int(x[0]), int(x[1])] for x in params["grids"]]
    tolerance = float(case["tolerance"]["rel_tol"])

    ref_by_quantity = {r["quantity"]: float(r["value"]) for r in case["ref"]}

    # -- analytic reference, evaluated in code ----------------------------
    ref_volume = analytic_spherical_wedge_volume(r_m, theta)
    ref_curved_area = analytic_spherical_wedge_curved_area(r_m, theta)
    ref_cut_area = analytic_spherical_wedge_cut_face_area(r_m)
    ref_total_area = ref_curved_area + 2.0 * ref_cut_area

    if abs(ref_volume - ref_by_quantity["displacement_volume"]) / ref_volume > 1e-15:
        raise RuntimeError(
            f"case.json volume ref {ref_by_quantity['displacement_volume']} "
            f"disagrees with evaluated (2/3)*theta*r^3 = {ref_volume} -- "
            f"do not trust the case"
        )
    if abs(ref_total_area - ref_by_quantity["total_surface_area"]) / ref_total_area > 1e-15:
        raise RuntimeError(
            f"case.json area ref {ref_by_quantity['total_surface_area']} "
            f"disagrees with evaluated 2*theta*r^2 + pi*r^2 = {ref_total_area} "
            f"-- do not trust the case"
        )

    # -- independent reference proof (routes share no code) ----------------
    ref_proof = _independent_reference(r_m, theta)
    if ref_proof["max_pairwise_rel_diff"] > 1e-10:
        raise RuntimeError(
            f"independent reference routes disagree by "
            f"{ref_proof['max_pairwise_rel_diff']:.2e} > 1e-10 -- reference not stable"
        )

    # -- measure the ladder ----------------------------------------------
    ladder = []
    rows_for_order = []
    for rung, (n_polar, n_dihedral) in enumerate(ladder_spec, start=1):
        mesh = spherical_wedge_mesh(r_m, theta, n_polar=n_polar, n_dihedral=n_dihedral)
        check = check_closed_body(
            mesh,
            name=f"spherical_wedge_r{r_m:g}_th{theta:g}_np{n_polar}_nd{n_dihedral}",
            family="spherical_wedge",
            reference_volume=ref_volume,
            reference_area=ref_total_area,
            length=2.0 * r_m,
        )
        rows_for_order.append(check)
        curved_area = spherical_wedge_curved_area(mesh, r_m)
        flat_area = check.measured_area - curved_area

        vol_err = check.volume_error
        area_err = (check.measured_area - ref_total_area) / ref_total_area
        ladder.append(
            {
                "rung": rung,
                "n_polar": n_polar,
                "n_dihedral": n_dihedral,
                "faces": check.faces,
                "vertices": check.vertices,
                "mean_edge_length": check.mean_edge_length,
                "mesh_values": {
                    "volume": check.measured_volume,
                    "tet_volume": check.tet_volume,
                    "curved_surface_area": curved_area,
                    "flat_cut_area": flat_area,
                    "total_surface_area": check.measured_area,
                },
                "rel_errors": {
                    "volume": vol_err,
                    "curved_surface_area": (curved_area - ref_curved_area) / ref_curved_area,
                    "flat_cut_area": (flat_area - 2.0 * ref_cut_area) / (2.0 * ref_cut_area),
                    "total_surface_area": area_err,
                },
                "abs_rel_errors": {
                    "volume": abs(vol_err),
                    "total_surface_area": abs(area_err),
                },
                "route_difference": check.route_difference,
                "topology": {
                    "open_edges": check.open_edges,
                    "euler": check.euler_characteristic,
                    "watertight": check.watertight,
                    "topologically_closed": check.topologically_closed,
                    "defects": list(check.audit_defects),
                },
            }
        )

    # -- gates (declared in the case spec before the run) -------------------
    vol_errors = [r["abs_rel_errors"]["volume"] for r in ladder]
    area_errors = [r["abs_rel_errors"]["total_surface_area"] for r in ladder]
    monotonic_volume = all(
        vol_errors[j] > vol_errors[j + 1] for j in range(len(vol_errors) - 1)
    )
    watertight_all = all(r["topology"]["watertight"] for r in ladder)

    finest = ladder[-1]
    vol_err_finest = finest["abs_rel_errors"]["volume"]
    area_err_finest = finest["abs_rel_errors"]["total_surface_area"]
    max_err_finest = max(vol_err_finest, area_err_finest)
    pass_tol = max_err_finest <= tolerance

    order_volume = observed_order(rows_for_order, metric="volume_error")

    verdict = "PASS" if (monotonic_volume and pass_tol and watertight_all) else "FAIL"

    label = lambda r: f"{r['n_polar']}x{r['n_dihedral']}"  # noqa: E731
    output = {
        "mission_id": MISSION_ID,
        "round": 1,
        "verdict": verdict,
        "ref": {
            "displacement_volume": ref_volume,
            "curved_surface_area": ref_curved_area,
            "flat_cut_area": 2.0 * ref_cut_area,
            "total_surface_area": ref_total_area,
            "source": (
                "V = (2/3)*theta*r^3 and A = 2*theta*r^2 + pi*r^2 at "
                f"r={r_m}, theta={theta} (pi/2), evaluated in code"
            ),
            "provenance": ref_proof,
        },
        "got": {label(r): r["mesh_values"] for r in ladder},
        "rel_error": {label(r): r["rel_errors"] for r in ladder},
        "abs_rel_error": {label(r): r["abs_rel_errors"] for r in ladder},
        "tolerance": {
            "rel_tol": tolerance,
            "quantity": "max_abs_rel_error_volume_and_total_area_at_finest_rung",
        },
        "monotonicity": monotonic_volume,
        "monotonicity_detail": {"volume": monotonic_volume},
        "all_errors_negative": {
            "volume": all(r["rel_errors"]["volume"] < 0.0 for r in ladder),
            "total_surface_area": all(
                r["rel_errors"]["total_surface_area"] < 0.0 for r in ladder
            ),
        },
        "watertight_all_rungs": watertight_all,
        "observed_order_volume": order_volume,
        "max_abs_rel_error_finest_rung": max_err_finest,
        "repro_cmd": f"python {Path(__file__).relative_to(_REPO_ROOT)} --out {out_dir}",
        "artifacts": [
            str(out_path / "results.json"),
            str(bench_dir / "verdict.json"),
            str(out_path / "convergence.png"),
        ],
        "notes": (
            f"Verdict: {verdict}. Spherical wedge r={r_m}, theta={theta} "
            f"(pi/2); ladder [n_polar, n_dihedral]={ladder_spec}. "
            f"Monotonicity (volume): {monotonic_volume}; watertight all rungs: "
            f"{watertight_all}. Finest rung ({label(finest)}, {finest['faces']} "
            f"faces) abs rel errors: Vol={vol_err_finest:.6e}, "
            f"TotalArea={area_err_finest:.6e}; max={max_err_finest:.6e} vs "
            f"tolerance {tolerance}. Observed order of volume deficit: "
            f"{order_volume:.3f} (second order expected for a piecewise-linear "
            f"inscribed polyhedron). Reference provenance: closed forms "
            f"evaluated in code agree with case/ref to <=1e-15; independent "
            f"Simpson/Gauss-Legendre/sphere-fraction routes agree to "
            f"{ref_proof['max_pairwise_rel_diff']:.1e}."
        ),
    }

    # -- outputs -----------------------------------------------------------
    (out_path / "results.json").write_text(json.dumps(output, indent=2))
    (bench_dir / "verdict.json").write_text(json.dumps(output, indent=2))

    try:
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4.2))
        rungs = [label(r) for r in ladder]
        ax1.semilogy(rungs, vol_errors, "o-", label="|volume rel err|")
        ax1.semilogy(rungs, area_errors, "s-", label="|total area rel err|")
        ax1.axhline(tolerance, color="r", ls="--", lw=1, label=f"rel_tol={tolerance}")
        ax1.set_xlabel("rung [n_polar x n_dihedral]")
        ax1.set_ylabel("abs relative error")
        ax1.set_title("Spherical wedge: convergence ladder")
        ax1.legend(fontsize=8)
        ax1.grid(True, which="both", alpha=0.3)

        # mesh render of the finest rung (curved patch + flat cut faces)
        from mpl_toolkits.mplot3d.art3d import Poly3DCollection  # noqa: F401

        ax3 = fig.add_subplot(1, 2, 2, projection="3d")
        mesh = spherical_wedge_mesh(r_m, theta, n_polar=ladder_spec[-1][0],
                                    n_dihedral=ladder_spec[-1][1])
        tri = mesh.points[mesh.faces]
        norms = np.linalg.norm(mesh.points, axis=1)
        curved = np.all(np.abs(norms[mesh.faces] - r_m) <= 1e-12 * r_m, axis=1)
        polys_c = [tri[i] for i in range(len(tri)) if curved[i]]
        polys_f = [tri[i] for i in range(len(tri)) if not curved[i]]
        ax3.add_collection3d(Poly3DCollection(polys_c, facecolors="tab:blue",
                                              edgecolors="k", linewidths=0.1, alpha=0.85))
        ax3.add_collection3d(Poly3DCollection(polys_f, facecolors="tab:orange",
                                              edgecolors="k", linewidths=0.3, alpha=0.9))
        ax3.set_box_aspect((1, 1, 1))
        ax3.set_title("Finest rung (blue=curved lune, orange=cut faces)")
        ax3.set_xlim(-r_m, r_m)
        ax3.set_ylim(-r_m, r_m)
        ax3.set_zlim(-r_m, r_m)
        fig.tight_layout()
        fig.savefig(out_path / "convergence.png", dpi=140)
        plt.close(fig)
    except Exception as exc:  # figure is diagnostic, never gates the verdict
        print(f"WARNING: figure generation failed: {exc}", file=sys.stderr)

    return output


def main() -> None:
    parser = argparse.ArgumentParser(description="CAD-SPHERICAL-WEDGE-VOLUME-LADDER benchmark")
    parser.add_argument("--out", type=str,
                        default="runs/case_cad_spherical_wedge_volume_ladder",
                        help="Output directory")
    args = parser.parse_args()
    output = run_benchmark(args.out)
    print(json.dumps(
        {k: output[k] for k in
         ("verdict", "monotonicity", "watertight_all_rungs",
          "observed_order_volume", "max_abs_rel_error_finest_rung")},
        indent=2,
    ))
    if output["verdict"] != "PASS":
        sys.exit(1)


if __name__ == "__main__":
    main()
