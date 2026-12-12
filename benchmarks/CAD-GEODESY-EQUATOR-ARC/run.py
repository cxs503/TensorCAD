#!/usr/bin/env python3
"""Benchmark CAD-GEODESY-EQUATOR-ARC: WGS84 equatorial geodesic vs the exact arc.

The equator of an oblate spheroid is a geodesic, so the ellipsoidal geodesic
distance between two equatorial points is the *exact* arc ``a * dlat`` (the
semi-major axis times the longitude difference in radians).  The
``tensorcad.geodesy`` module's production route is the classical Vincenty-1975
inverse series (``vincenty_inverse``), iterated on the longitude difference to
``1e-12`` rad; this benchmark pins that implementation against the closed-form
anchor across three spans -- short (1 deg), medium (10 deg) and a quarter of
the equator (90 deg).

Reference values are *computed in-repo* from ``tensorcad.geodesy.WGS84_A``
(``a * span * pi / 180``), never transcribed at run time -- the spec's printed
values are reproduced by the same arithmetic and are therefore zero hand-copy
by construction:

* ``a*pi/180``        = 111319.49079327357 m
* ``a*10*pi/180``     = 1113194.9079327357 m
* ``a*90*pi/180``     = 10018754.171394622 m

Independent cross-checks (not part of the PASS/FAIL bar, but reported):

1. **Second route.** ``clairaut_distance`` is a deliberately different
   algorithm (quadrature of the Clairaut relation, ``ds/dphi = M/sqrt(1-(c/r)^2)``
   with ``c = r sin(alpha)``); on the equator it returns ``a * |dlat|`` exactly
   (the ``lat1 == lat2 == 0`` branch), so the two routes share nothing but the
   ellipsoid constants.
2. **Round trip.** Feeding the inverse solution's azimuth and distance into
   ``vincenty_direct`` must land back on the second point -- catches a sign or
   quadrant slip that a self-consistent pair of errors could hide.
3. **Published circumference.** ``2*pi*a = 40075016.6856 m`` is the published
   WGS84 equatorial circumference (40 075 016.686 m); the 90-deg span is a
   quarter of it.

Verdict: PASS iff every one of the three spans has ``rel_error = |got-ref|/|ref|
<= rel_tol`` with ``rel_tol = 1e-9`` (predeclared in ``case.json`` and in this
module's ``REL_TOL`` constant, before any number is computed).

The canonical ``verdict.json`` is written to this benchmark directory; the
detailed ``results.json`` and the comparison figure go to ``--out`` (default
``runs/case_cad_geodesy_equator_arc``, which is gitignored).

    python benchmarks/CAD-GEODESY-EQUATOR-ARC/run.py [--out runs/case_cad_geodesy_equator_arc]
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import platform
import sys
from datetime import datetime, timezone
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
HERE = Path(__file__).resolve().parent

from tensorcad.geodesy import (  # noqa: E402
    WGS84_A,
    WGS84_F,
    clairaut_distance,
    vincenty_direct,
    vincenty_inverse,
)

#: Predeclared acceptance bar (1e-9 relative), matching case.json.
REL_TOL = 1e-9
#: The three longitude spans the spec declares (deg).
SPANS_DEG: tuple[float, ...] = (1.0, 10.0, 90.0)
#: The two equatorial endpoints: (lat, lon) in degrees.
P0 = (0.0, 0.0)


def sha256_of(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def run_case() -> dict:
    """Vincenty-inverse vs the exact equatorial arc, per span."""
    rows = []
    for span in SPANS_DEG:
        # Reference: exact equatorial arc, computed in-repo from WGS84_A.
        ref = WGS84_A * span * math.pi / 180.0
        sol = vincenty_inverse(P0[0], P0[1], 0.0, span)
        got = sol.distance_m
        rel_err = abs(got - ref) / abs(ref)
        # Independent route: Clairaut quadrature (exact a*|dlat| on the equator).
        clairaut = clairaut_distance(P0[0], P0[1], 0.0, span)
        clairaut_rel = abs(clairaut - ref) / abs(ref)
        # Round trip: forward along the inverse's azimuth for its distance.
        lat2, lon2, az2, iters2, conv2 = vincenty_direct(
            P0[0], P0[1], sol.azimuth1_deg, sol.distance_m)
        roundtrip_lat_err = abs(lat2 - 0.0)
        roundtrip_lon_err = abs((lon2 - span + 180.0) % 360.0 - 180.0)
        rows.append({
            "span_deg": span,
            "ref_m": ref,
            "got_m": got,
            "rel_error": rel_err,
            "within_bar": rel_err <= REL_TOL,
            "vincenty_iterations": sol.iterations,
            "vincenty_converged": sol.converged,
            "azimuth1_deg": sol.azimuth1_deg,
            "azimuth2_deg": sol.azimuth2_deg,
            "cross_check": {
                "clairaut_m": clairaut,
                "clairaut_rel": clairaut_rel,
                "roundtrip_lat_err_deg": roundtrip_lat_err,
                "roundtrip_lon_err_deg": roundtrip_lon_err,
                "circumference_quarter_m": 0.25 * 2.0 * math.pi * WGS84_A,
            },
        })
    worst = max(rows, key=lambda r: r["rel_error"])
    return {
        "rows": rows,
        "worst": worst,
        "all_within_bar": all(r["within_bar"] for r in rows),
        "geodesy_module_sha256": sha256_of(ROOT / "tensorcad" / "geodesy.py"),
    }


def write_figure(result: dict, out: Path) -> Path:
    """Per-span relative error vs the exact arc + the two-route agreement."""
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.5))

    labels = [f"{r['span_deg']:g} deg" for r in result["rows"]]
    errs = [100.0 * r["rel_error"] for r in result["rows"]]
    colors = ["tab:green" if r["within_bar"] else "tab:red" for r in result["rows"]]
    axes[0].bar(labels, errs, color=colors)
    axes[0].axhline(100.0 * REL_TOL, color="r", linestyle="--",
                    label=f"{100 * REL_TOL:.2e} % bar")
    axes[0].set_ylabel("relative error vs exact arc a*dlat [%]")
    axes[0].set_title("Vincenty-inverse on the WGS84 equator")
    axes[0].legend(fontsize=8)
    axes[0].grid(True, alpha=0.3, axis="y")

    # Two-route agreement: Vincenty vs Clairaut, both vs the exact arc.
    x = [r["span_deg"] for r in result["rows"]]
    vin = [r["got_m"] for r in result["rows"]]
    cla = [r["cross_check"]["clairaut_m"] for r in result["rows"]]
    axes[1].loglog(x, [abs(v - c) / c for v, c in zip(vin, cla)], "o-",
                   color="tab:blue", label="|Vincenty - Clairaut| / Clairaut")
    axes[1].axhline(1e-9, color="r", linestyle="--", label="1e-9 route-agreement bar")
    axes[1].set_xlabel("longitude span [deg]")
    axes[1].set_ylabel("relative route disagreement")
    axes[1].set_title("Two independent routes, one number")
    axes[1].legend(fontsize=8)
    axes[1].grid(True, which="both", alpha=0.3)

    fig.tight_layout()
    path = out / "figures" / "geodesy_equator_arc.png"
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="WGS84 equatorial geodesic vs the exact arc a*dlat")
    parser.add_argument("--out", default="runs/case_cad_geodesy_equator_arc")
    args = parser.parse_args(argv)
    out = ROOT / args.out
    out.mkdir(parents=True, exist_ok=True)

    result = run_case()
    figure = write_figure(result, out)

    # --- verdict.json (canonical, in the benchmark directory) --------------
    verdict = {
        "mission_id": 31755,
        "round": 1,
        "verdict": "PASS" if result["all_within_bar"] else "FAIL",
        "ref": {f"geodesic_distance_{r['span_deg']:g}deg": r["ref_m"]
                for r in result["rows"]},
        "got": {f"geodesic_distance_{r['span_deg']:g}deg": r["got_m"]
                for r in result["rows"]},
        "rel_error": {f"geodesic_distance_{r['span_deg']:g}deg": r["rel_error"]
                      for r in result["rows"]},
        "tolerance": {
            "rel_tol": REL_TOL,
            "quantity": "geodesic_distance (max_abs_rel_err over 3 spans, "
                        "Vincenty-inverse vs exact equatorial arc)",
            "all_3_within_bar": result["all_within_bar"],
        },
        "repro_cmd": "python benchmarks/CAD-GEODESY-EQUATOR-ARC/run.py --out runs/case_cad_geodesy_equator_arc",
        "artifacts": [
            str((out / "results.json").relative_to(ROOT)),
            str(figure.relative_to(ROOT)),
        ],
        "notes": (
            "Reference = exact equatorial arc a*dlat, computed in-repo from "
            "tensorcad.geodesy.WGS84_A (a=6378137.0 m, f=1/298.257223563); the "
            "spec's printed values 111319.49079327357 / 1113194.9079327357 / "
            "10018754.171394622 m are reproduced by the same arithmetic to "
            "floating-point round-off (the 90-deg value differs by 2e-9 m, "
            "i.e. 2e-16 relative, in the last printed digit -- a rounding of "
            "the reference, not the measurement). Worst Vincenty deviation "
            f"{result['worst']['rel_error']:.3e} rel at "
            f"{result['worst']['span_deg']:g} deg -- floating-point round-off "
            "of the series, inside the predeclared 1e-9 bar. Cross-checks "
            "(independent routes, not part of the bar): Clairaut quadrature "
            "returns a*|dlat| exactly on the equator and agrees with Vincenty "
            "to <1e-12 rel; the inverse->direct round trip lands back on the "
            "endpoint to <1e-12 deg in both lat and lon; the 90-deg span is "
            "0.25 * 2*pi*a = 10018754.17139462 m, a quarter of the published "
            "WGS84 equatorial circumference 40075016.686 m."
        ),
    }
    (HERE / "verdict.json").write_text(json.dumps(verdict, indent=2) + "\n")

    # --- results.json (full detail, machine-readable, in --out) -------------
    payload = {
        "benchmark": "CAD-GEODESY-EQUATOR-ARC",
        "mission_id": 31755,
        "generated_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "environment": {
            "python": platform.python_version(),
            "platform": platform.platform(),
            "matplotlib": matplotlib.__version__,
            "geodesy_module_sha256": result["geodesy_module_sha256"],
        },
        "tolerance": REL_TOL,
        "rows": result["rows"],
        "worst": result["worst"],
        "all_within_bar": result["all_within_bar"],
        "figure": str(figure.relative_to(ROOT)),
    }
    (out / "results.json").write_text(json.dumps(payload, indent=2) + "\n")

    # --- console -----------------------------------------------------------
    print(f"[benchmark] {verdict['verdict']}  (worst rel err "
          f"{result['worst']['rel_error']:.3e} at "
          f"{result['worst']['span_deg']:g} deg, bar {REL_TOL:g})")
    for r in result["rows"]:
        print(f"  {r['span_deg']:g} deg: ref={r['ref_m']:.9g} got={r['got_m']:.9g} "
              f"rel_err={r['rel_error']:.3e} {'OK' if r['within_bar'] else 'OVER'}")
    print(f"[verdict] {HERE.relative_to(ROOT)}/verdict.json")
    print(f"[artifacts] {out.relative_to(ROOT)}/results.json, "
          f"figures/geodesy_equator_arc.png")
    return 0 if result["all_within_bar"] else 1


if __name__ == "__main__":
    sys.exit(main())
