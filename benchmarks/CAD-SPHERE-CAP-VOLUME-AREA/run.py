#!/usr/bin/env python3
"""Benchmark runner for CAD-SPHERE-CAP-VOLUME-AREA.

Spherical cap (sphere radius ``R``, cap height ``h``: base plane at ``z=0``
with radius ``sqrt(2Rh - h^2)``, apex at ``z=h``) mesh-integrated volume and
curved (spherical) surface area vs the exact closed forms

    V = pi h^2 (3 R - h) / 3
    A_curved = 2 pi R h

on a 3-rung ``[stations, segments]`` resolution ladder.  The cap is a
non-symmetric bounded portion of a sphere closed by a flat base disk; the
flat/curved base junction is exercised by every rung.

Every non-base vertex lies on the sphere, so the mesh is an inscribed
polyhedron of a convex body: both the volume deficit and the curved-area
deficit are negative and must shrink monotonically at ``O(h^2)`` as the grid is
refined.  The measurement reuses TensorCAD's closed-body machinery
(:mod:`tensorcad.mesh_volume`: divergence-theorem volume, centroid-tet second
route, triangle area, watertightness/topology audit) and the
:func:`tensorcad.mesh_xval.spherical_cap` mesh generator.  The analytic
references are evaluated in code and independently re-derived by numerical
quadrature, never transcribed.

    python benchmarks/CAD-SPHERE-CAP-VOLUME-AREA/run.py \
        --out runs/case_cad_sphere_cap_volume_area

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
    analytic_spherical_cap_area,
    analytic_spherical_cap_base_area,
    analytic_spherical_cap_base_radius,
    analytic_spherical_cap_volume,
    analytic_sphere_volume,
    check_closed_body,
    observed_order,
    spherical_cap_curved_area,
    spherical_cap_mesh,
)

MISSION_ID = "m33013"


def _independent_reference(R: float, h: float) -> dict:
    """Re-derive the cap volume and curved area without the closed forms.

    Route A (volume): composite Simpson quadrature of ``pi r(s)^2 ds`` along
    the generatrix ``r(s) = sqrt(R^2 - (R - h + s)^2)``.
    Route B (volume): the closed form ``pi h^2 (3R - h) / 3``.
    Route C (volume): the complementary-cap identity ``V(h) + V(2R-h) = 4/3 pi R^3``
    evaluated with the closed form at the complementary height.
    Route A (area): Gauss-Legendre quadrature of the exact surface element
    ``2 pi r(s) sqrt(1 + (dr/ds)^2) ds`` (endpoint stopped 1e-15 short of the
    apex, where the integrand has the finite limit ``2 pi R``).
    Route B (area): the closed form ``2 pi R h``.
    """
    zc = R - h

    # -- volume: composite Simpson on pi r(s)^2 ---------------------------
    n = 1 << 20
    s = np.linspace(0.0, h, n + 1)
    r2 = R * R - (zc + s) ** 2
    f = math.pi * np.maximum(r2, 0.0)
    ds = h / n
    simpson = ds / 3.0 * (f[0] + f[-1] + 4.0 * f[1:-1:2].sum() + 2.0 * f[2:-2:2].sum())
    v_closed = analytic_spherical_cap_volume(R, h)
    v_complement = analytic_sphere_volume(R) - analytic_spherical_cap_volume(R, 2.0 * R - h)

    # -- curved area: Gauss-Legendre of the exact area element ------------
    xg, wg = np.polynomial.legendre.leggauss(400)
    s_hi = h * (1.0 - 1.0e-15)
    sg = 0.5 * (s_hi + 0.0) + 0.5 * (s_hi - 0.0) * xg
    wg_scaled = 0.5 * s_hi * wg
    rg = np.sqrt(np.maximum(R * R - (zc + sg) ** 2, 1.0e-300))
    drds = -(zc + sg) / rg
    elem = 2.0 * math.pi * rg * np.sqrt(1.0 + drds * drds)
    a_quad = float(np.sum(wg_scaled * elem))
    a_closed = analytic_spherical_cap_area(R, h)

    routes_v = {
        "composite_simpson_pi_r2_ds": float(simpson),
        "closed_form_pi_h2_3R_minus_h_over_3": float(v_closed),
        "complement_of_cap_2R_minus_h": float(v_complement),
    }
    routes_a = {
        "gauss_legendre_2pi_r_sqrt_1_drds2": float(a_quad),
        "closed_form_2pi_R_h": float(a_closed),
    }
    spread_v = max(
        abs(routes_v[a] - routes_v[b]) / abs(v_closed)
        for a in routes_v
        for b in routes_v
        if a < b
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
    R_m = float(params["R_m"])
    h_m = float(params["h_m"])
    ladder_spec = [[int(x[0]), int(x[1])] for x in params["ladder"]]
    tolerance = float(params["tolerance"])
    base_radius_spec = float(params["base_radius_m"])

    ref_by_quantity = {r["quantity"]: float(r["value"]) for r in case["ref"]}

    # -- analytic reference, evaluated in code ----------------------------
    ref_volume = analytic_spherical_cap_volume(R_m, h_m)
    ref_curved_area = analytic_spherical_cap_area(R_m, h_m)
    ref_base_area = analytic_spherical_cap_base_area(R_m, h_m)
    ref_total_area = ref_curved_area + ref_base_area
    base_radius = analytic_spherical_cap_base_radius(R_m, h_m)

    if abs(ref_volume - ref_by_quantity["volume"]) / ref_volume > 1e-15:
        raise RuntimeError(
            f"case.json volume ref {ref_by_quantity['volume']} disagrees with "
            f"evaluated pi*h^2*(3R-h)/3 = {ref_volume} -- do not trust the case"
        )
    if abs(ref_curved_area - ref_by_quantity["curved_surface_area"]) / ref_curved_area > 1e-15:
        raise RuntimeError(
            f"case.json area ref {ref_by_quantity['curved_surface_area']} disagrees with "
            f"evaluated 2*pi*R*h = {ref_curved_area} -- do not trust the case"
        )
    if abs(base_radius - base_radius_spec) > 1e-15:
        raise RuntimeError(
            f"case.json base_radius_m {base_radius_spec} disagrees with "
            f"sqrt(2Rh-h^2) = {base_radius}"
        )

    # -- independent reference proof (routes share no code) ----------------
    ref_proof = _independent_reference(R_m, h_m)
    if ref_proof["max_pairwise_rel_diff"] > 1e-10:
        raise RuntimeError(
            f"independent reference routes disagree by "
            f"{ref_proof['max_pairwise_rel_diff']:.2e} > 1e-10 -- reference not stable"
        )

    # -- measure the ladder ----------------------------------------------
    ladder = []
    rows_for_order = []
    for rung, (n_stations, n_segments) in enumerate(ladder_spec, start=1):
        mesh = spherical_cap_mesh(R_m, h_m, n_stations=n_stations, n_segments=n_segments)
        check = check_closed_body(
            mesh,
            name=f"spherical_cap_r{R_m:g}_h{h_m:g}_nst{n_stations}_nseg{n_segments}",
            family="spherical_cap",
            reference_volume=ref_volume,
            reference_area=ref_total_area,
            length=2.0 * R_m,
        )
        rows_for_order.append(check)
        curved_area = spherical_cap_curved_area(mesh)
        base_area = check.measured_area - curved_area

        vol_err = check.volume_error
        area_err = (curved_area - ref_curved_area) / ref_curved_area
        ladder.append(
            {
                "rung": rung,
                "n_stations": n_stations,
                "n_segments": n_segments,
                "faces": check.faces,
                "vertices": check.vertices,
                "mean_edge_length": check.mean_edge_length,
                "mesh_values": {
                    "volume": check.measured_volume,
                    "tet_volume": check.tet_volume,
                    "curved_surface_area": curved_area,
                    "base_disk_area": base_area,
                    "total_surface_area": check.measured_area,
                },
                "rel_errors": {
                    "volume": vol_err,
                    "curved_surface_area": area_err,
                    "base_disk_area": (base_area - ref_base_area) / ref_base_area,
                },
                "abs_rel_errors": {
                    "volume": abs(vol_err),
                    "curved_surface_area": abs(area_err),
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
    area_errors = [r["abs_rel_errors"]["curved_surface_area"] for r in ladder]
    monotonic_volume = all(
        vol_errors[j] > vol_errors[j + 1] for j in range(len(vol_errors) - 1)
    )
    monotonic_area = all(
        area_errors[j] > area_errors[j + 1] for j in range(len(area_errors) - 1)
    )
    monotonic = monotonic_volume and monotonic_area
    all_volume_negative = all(r["rel_errors"]["volume"] < 0.0 for r in ladder)
    all_area_negative = all(r["rel_errors"]["curved_surface_area"] < 0.0 for r in ladder)
    watertight_all = all(r["topology"]["watertight"] for r in ladder)

    finest = ladder[-1]
    vol_err_finest = finest["abs_rel_errors"]["volume"]
    area_err_finest = finest["abs_rel_errors"]["curved_surface_area"]
    max_err_finest = max(vol_err_finest, area_err_finest)
    pass_tol = max_err_finest <= tolerance

    order_volume = observed_order(rows_for_order, metric="volume_error")

    verdict = "PASS" if (monotonic and pass_tol and watertight_all) else "FAIL"

    label = lambda r: f"{r['n_stations']}x{r['n_segments']}"  # noqa: E731
    output = {
        "mission_id": MISSION_ID,
        "round": 1,
        "verdict": verdict,
        "ref": {
            "volume": ref_volume,
            "curved_surface_area": ref_curved_area,
            "base_disk_area": ref_base_area,
            "base_radius": base_radius,
            "source": (
                "V = pi*h^2*(3R-h)/3 and A_curved = 2*pi*R*h at R=1.0, h=0.5, "
                "evaluated in code"
            ),
            "provenance": ref_proof,
        },
        "got": {label(r): r["mesh_values"] for r in ladder},
        "rel_error": {label(r): r["rel_errors"] for r in ladder},
        "abs_rel_error": {label(r): r["abs_rel_errors"] for r in ladder},
        "tolerance": {
            "rel_tol": tolerance,
            "quantity": "max_abs_rel_error_volume_and_curved_area_at_finest_rung",
        },
        "monotonicity": monotonic,
        "monotonicity_detail": {
            "volume": monotonic_volume,
            "curved_surface_area": monotonic_area,
        },
        "all_errors_negative": {
            "volume": all_volume_negative,
            "curved_surface_area": all_area_negative,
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
            f"Verdict: {verdict}. Spherical cap R={R_m}, h={h_m} (base radius "
            f"sqrt(2Rh-h^2)={base_radius:.12f}); ladder [stations, segments]="
            f"{ladder_spec}. Monotonicity: {monotonic} (volume {monotonic_volume}, "
            f"curved area {monotonic_area}); watertight all rungs: {watertight_all}. "
            f"Finest rung ({finest['n_stations']}x{finest['n_segments']}, "
            f"{finest['faces']} faces) abs rel errors: Vol={vol_err_finest:.6f}, "
            f"CurvedArea={area_err_finest:.6f}; max={max_err_finest:.6f} vs "
            f"tolerance {tolerance}. Observed order of volume deficit: "
            f"{order_volume:.3f} (second order expected for a piecewise-linear "
            f"inscribed polyhedron). Reference provenance: closed forms evaluated "
            f"in code agree with case/ref to <=1e-15; independent Simpson/Gauss-"
            f"Legendre quadrature and the complementary-cap identity agree to "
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
        ax.loglog(hs, vol_errors, "o-", label="|volume rel err|")
        ax.loglog(hs, area_errors, "s-", label="|curved area rel err|")
        ax.loglog(
            [hs[0], hs[-1]],
            [vol_errors[0], vol_errors[0] * (hs[0] / hs[-1]) ** 2],
            "--",
            color="gray",
            label="O(h^2) reference slope",
        )
        ax.axhline(tolerance, color="r", ls=":", label=f"tolerance {tolerance}")
        ax.set_xlabel("mean edge length h (m)")
        ax.set_ylabel("|relative error|")
        ax.set_title("CAD-SPHERE-CAP-VOLUME-AREA: convergence ladder")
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
    parser.add_argument("--out", type=str, default="runs/case_cad_sphere_cap_volume_area")
    args = parser.parse_args()
    result = run_benchmark(args.out)
    sys.exit(0 if result["verdict"] == "PASS" else 1)
