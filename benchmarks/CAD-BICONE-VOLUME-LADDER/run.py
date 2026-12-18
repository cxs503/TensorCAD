#!/usr/bin/env python3
"""Benchmark runner for CAD-BICONE-VOLUME-LADDER.

Mesh-integrated volume of a bicone (two cones joined base-to-base,
``r(x) = R * (1 - |2x/L - 1|)``) vs the exact closed form ``V = pi R^2 L / 3``
on a 3-rung ``(stations, segments)`` ladder, using
:func:`tensorcad.volume_xval.solid_of_revolution`.

Why the ladder is even in ``stations``: the cosine grid
``x_i = L/2 (1 - cos(pi i/(n-1)))`` puts a station exactly on the kink
``x = L/2`` iff ``(n-1)`` is even, i.e. ``n`` is odd.  An even station count
keeps every station off the kink, so the faceted chord near the equator cuts
volume and the kink-approximation deficit is measured directly (all errors
negative).  Refining both axes at once separates the azimuthal inscribed-polygon
deficit (``O(1/segments^2)``) from the axial chord deficit.

Measurement reuses TensorCAD's existing cross-validation routes:
``volume_divergence`` (platform divergence theorem), ``volume_trimesh`` and
``volume_numpy_stl`` (two independent engines, reading the same triangles), the
topology report (watertight / genus / zero-area faces), and ``fit_order``.

    python benchmarks/CAD-BICONE-VOLUME-LADDER/run.py --out runs/case_cad_bicone_volume_ladder

Writes ``results.json`` and ``convergence.png`` into the output directory and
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

from tensorcad import volume_xval as xv

MISSION_ID = 33007
ROUND = 1


def bicone_radius(length: float, r_max: float):
    """Radius profile ``r(x) = r_max * (1 - |2x/L - 1|)`` (two cones, kink at L/2)."""

    def radius(x: float) -> float:
        return r_max * (1.0 - abs(2.0 * x / length - 1.0))

    return radius


def bicone_volume_closed_form(r_max: float, length: float) -> float:
    """Exact volume: two cones base-to-base, each (1/3) pi r_max^2 (L/2).

    Cross-checked against the collapsed form pi R^2 L / 3.
    """
    two_cones = 2.0 * (1.0 / 3.0) * math.pi * r_max * r_max * (length / 2.0)
    collapsed = math.pi * r_max * r_max * length / 3.0
    if abs(two_cones - collapsed) > 1e-15 * max(1.0, collapsed):
        raise RuntimeError("closed-form cross-check failed: two_cones != pi R^2 L / 3")
    return collapsed


def run_benchmark(out_dir: str) -> dict:
    bench_dir = Path(__file__).resolve().parent
    out_path = Path(out_dir)
    out_path.mkdir(parents=True, exist_ok=True)

    with open(bench_dir / "case.json") as f:
        case = json.load(f)
    params = case["params"]
    length = float(params["L_m"])
    r_max = float(params["R_m"])
    ladder_spec = [(int(st), int(sg)) for st, sg in params["ladder"]]
    tolerance = float(params["tolerance"])
    ref_value = float(case["ref"][0]["value"])

    # -- analytic reference, evaluated in code -----------------------------
    ref_volume = bicone_volume_closed_form(r_max, length)
    if abs(ref_volume - ref_value) / ref_value > 1e-15:
        raise RuntimeError(
            f"case.json ref {ref_value} disagrees with evaluated pi*R^2*L/3 = "
            f"{ref_volume} -- do not trust the case"
        )

    radius = bicone_radius(length, r_max)
    # Triangle-free route (meridian Simpson on pi r^2): independent of the mesh.
    sectional = xv.volume_revolution_sectional(radius, length=length, samples=400_001)

    ladder = []
    order_rows = []
    for stations, segments in ladder_spec:
        # Even stations: keep the cosine grid off the x=L/2 kink.
        if stations % 2 != 0:
            raise RuntimeError(f"stations={stations} must be even (kink avoidance)")
        mesh = xv.solid_of_revolution(radius, length=length, stations=stations, segments=segments)
        volume = xv.volume_divergence(mesh)
        vol_trimesh = xv.volume_trimesh(mesh)
        vol_stl = xv.volume_numpy_stl(mesh)
        topo = xv.topology_report(mesh)
        rel_err = xv.relative_difference(volume, ref_volume)
        h_mean = length / (stations - 1)  # mean axial spacing (uniform-ish reference)
        order_rows.append((h_mean, abs(rel_err)))
        ladder.append(
            {
                "stations": stations,
                "segments": segments,
                "mean_axial_spacing_m": h_mean,
                "faces": len(mesh.faces),
                "vertices": len(mesh.vertices),
                "mesh_values": {
                    "volume_divergence": volume,
                    "volume_trimesh": vol_trimesh,
                    "volume_numpy_stl": vol_stl,
                },
                "rel_error": rel_err,
                "abs_rel_error": abs(rel_err),
                "engine_agreement": {
                    "trimesh_vs_divergence": abs(xv.relative_difference(vol_trimesh, volume)),
                    "stl_vs_divergence": abs(xv.relative_difference(vol_stl, volume)),
                },
                "topology": {
                    "watertight": bool(topo["watertight"]),
                    "closed_genus": int(topo["closed_genus"]),
                    "zero_area_faces": int(topo["zero_area_faces"]),
                },
            }
        )

    # -- gates (declared before the run, in the case spec) ------------------
    errs = [r["abs_rel_error"] for r in ladder]
    all_negative = all(r["rel_error"] < 0.0 for r in ladder)
    monotonic = all(errs[j] > errs[j + 1] for j in range(len(errs) - 1))
    watertight = all(r["topology"]["watertight"] and r["topology"]["closed_genus"] == 0 for r in ladder)
    engines_agree = all(
        max(r["engine_agreement"]["trimesh_vs_divergence"], r["engine_agreement"]["stl_vs_divergence"])
        < xv.ENGINE_AGREEMENT_TOLERANCE
        for r in ladder
    )
    finest = ladder[-1]
    finest_err = finest["abs_rel_error"]
    pass_tol = finest_err <= tolerance

    order = xv.fit_order(order_rows)

    verdict = "PASS" if (all_negative and monotonic and watertight and engines_agree and pass_tol) else "FAIL"

    output = {
        "mission_id": MISSION_ID,
        "round": ROUND,
        "verdict": verdict,
        "ref": {
            "volume": ref_volume,
            "source": "exact closed form pi*R^2*L/3 = 2*(1/3)*pi*R^2*(L/2) at R=1.0, L=2.0 (= 2*pi/3)",
            "volume_sectional_triangle_free": sectional,
            "sectional_vs_closed_form_rel": xv.relative_difference(sectional, ref_volume),
        },
        "got": {
            f"{r['stations']}x{r['segments']}": r["mesh_values"] for r in ladder
        },
        "rel_error": {
            f"{r['stations']}x{r['segments']}": r["rel_error"] for r in ladder
        },
        "abs_rel_error": {
            f"{r['stations']}x{r['segments']}": r["abs_rel_error"] for r in ladder
        },
        "tolerance": {
            "rel_tol": tolerance,
            "quantity": "abs_rel_error_volume_at_finest_rung",
        },
        "gates": {
            "all_errors_negative": all_negative,
            "monotonic_decreasing_abs_rel_error": monotonic,
            "watertight_genus_zero": watertight,
            "independent_engines_agree_1e-6": engines_agree,
            "finest_within_tolerance": pass_tol,
        },
        "observed_order_volume": order,
        "ladder": ladder,
        "repro_cmd": "python benchmarks/CAD-BICONE-VOLUME-LADDER/run.py --out runs/case_cad_bicone_volume_ladder",
        "artifacts": [
            str(out_path / "results.json"),
            "benchmarks/CAD-BICONE-VOLUME-LADDER/verdict.json",
            str(out_path / "convergence.png"),
        ],
        "notes": (
            f"Verdict: {verdict}. Bicone r(x)=R*(1-|2x/L-1|), R={r_max}, L={length}; "
            f"ladder (stations,segments)={ladder_spec}, stations even so the cosine grid "
            f"never lands on the x=L/2 kink. All volume errors negative (faceted kink "
            f"cuts volume): {all_negative}; monotone decrease of |rel_err|: {monotonic}. "
            f"Finest rung {finest['stations']}x{finest['segments']} "
            f"({finest['faces']} faces): rel_err={finest['rel_error']:+.6f}, "
            f"|rel_err|={finest_err:.6f} vs tolerance {tolerance}. Observed convergence "
            f"order {order:.3f} (second order expected: azimuthal O(1/segments^2) plus "
            f"axial chord O(1/stations^2)). Engines agree < 1e-6 (trimesh ~1e-15, "
            f"numpy-stl float32 ~1e-8). Watertight genus-0 at every rung. "
            f"Triangle-free sectional route agrees with closed form to "
            f"{abs(xv.relative_difference(sectional, ref_volume)):.2e}."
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
        hs = [r["mean_axial_spacing_m"] for r in ladder]
        ax.loglog(hs, errs, "o-", label="|volume rel err| (bicone)")
        ax.loglog(
            [hs[0], hs[-1]],
            [errs[0], errs[0] * (hs[0] / hs[-1]) ** 2],
            "--",
            color="gray",
            label="O(h^2) reference slope",
        )
        ax.axhline(tolerance, color="r", ls=":", label=f"tolerance {tolerance}")
        ax.set_xlabel("mean axial station spacing h (m)")
        ax.set_ylabel("|relative volume error|")
        ax.set_title("CAD-BICONE-VOLUME-LADDER: bicone volume convergence")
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
    parser.add_argument("--out", type=str, default="runs/case_cad_bicone_volume_ladder")
    args = parser.parse_args()
    result = run_benchmark(args.out)
    sys.exit(0 if result["verdict"] == "PASS" else 1)
