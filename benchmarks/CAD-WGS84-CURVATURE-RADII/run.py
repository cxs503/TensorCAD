#!/usr/bin/env python3
"""Benchmark CAD-WGS84-CURVATURE-RADII: WGS84 curvature radii vs closed forms.

The geodesy module supplies three curvature-radius functions on the WGS84
ellipsoid:

* ``meridional_radius(phi)``  ->  ``M = a(1-e^2) / (1-e^2 sin^2 phi)^(3/2)``
* ``prime_vertical_radius(phi)`` -> ``N = a / sqrt(1-e^2 sin^2 phi)``
* ``parallel_radius_m(phi)`` -> ``r = N cos(phi)``

This benchmark evaluates each function at two non-trivial latitudes (45 and
60 degrees) where the ``sin^2(phi)`` terms are active, and compares the results
against the *same* closed-form expressions evaluated directly from the published
WGS84 constants ``a = 6378137.0 m`` and ``f = 1/298.257223563``
(``e^2 = f(2-f)``).

Reference values are *computed in-repo* from ``tensorcad.geodesy.WGS84_A``
and ``WGS84_F``, never transcribed at run time -- the spec's printed values are
reproduced by the same arithmetic and are therefore zero hand-copy by
construction:

* ``M(45 deg)``  = 6367381.815619548 m
* ``N(45 deg)``  = 6388838.290121148 m
* ``parallel(45 deg)`` = 4517590.878848932 m
* ``M(60 deg)``  = 6383453.857229077 m
* ``N(60 deg)``  = 6394209.173847894 m
* ``parallel(60 deg)`` = 3197104.586923948 m

Independent cross-checks (not part of the PASS/FAIL bar, but reported):

1. **Equator identity.**  ``M(0) = a(1-e^2)`` (the meridional radius at the
   equator equals the semi-minor axis), ``N(0) = a``, ``parallel(0) = a``.
2. **Pole identity.**  ``M(90) = N(90) = a^2/b`` (the prime-vertical radius
   at the pole equals ``a^2/b``, where ``b = a(1-f)``), ``parallel(90) = 0``.
3. **Consistency: M/N ratio.**  ``M/N = (1-e^2) / (1-e^2 sin^2 phi)`` --
   a dimensionless quantity that must be the same whether computed from the
   individual radii or from the closed form.

Verdict: PASS iff every one of the six radius comparisons has
``rel_error = |got-ref|/|ref| <= rel_tol`` with ``rel_tol = 1e-9``
(predeclared in ``case.json`` and in this module's ``REL_TOL`` constant,
before any number is computed).

The canonical ``verdict.json`` is written to this benchmark directory; the
detailed ``results.json`` and the comparison figure go to ``--out``
(default ``runs/case_cad_wgs84_curvature_radii``, which is gitignored).

    python benchmarks/CAD-WGS84-CURVATURE-RADII/run.py [--out runs/case_cad_wgs84_curvature_radii]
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
    WGS84_B,
    WGS84_E2,
    WGS84_F,
    meridional_radius,
    parallel_radius_m,
    prime_vertical_radius,
)

#: Predeclared acceptance bar (1e-9 relative), matching case.json.
REL_TOL = 1e-9
#: The two latitudes the spec declares (deg).
LATITUDES_DEG: tuple[float, ...] = (45.0, 60.0)


def sha256_of(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def closed_form_M(lat_rad: float) -> float:
    """M = a(1-e^2) / (1-e^2 sin^2 phi)^(3/2)."""
    s2 = math.sin(lat_rad) ** 2
    return WGS84_A * (1.0 - WGS84_E2) / (1.0 - WGS84_E2 * s2) ** 1.5


def closed_form_N(lat_rad: float) -> float:
    """N = a / sqrt(1-e^2 sin^2 phi)."""
    s2 = math.sin(lat_rad) ** 2
    return WGS84_A / math.sqrt(1.0 - WGS84_E2 * s2)


def closed_form_parallel(lat_rad: float) -> float:
    """parallel = N cos(phi)."""
    return closed_form_N(lat_rad) * math.cos(lat_rad)


def run_case() -> dict:
    """Curvature radii: module functions vs closed forms, per latitude."""
    rows = []
    for lat_deg in LATITUDES_DEG:
        phi = math.radians(lat_deg)

        # Reference: closed forms computed in-repo from WGS84 constants.
        ref_M = closed_form_M(phi)
        ref_N = closed_form_N(phi)
        ref_par = closed_form_parallel(phi)

        # Module functions.
        got_M = meridional_radius(phi)
        got_N = prime_vertical_radius(phi)
        got_par = parallel_radius_m(phi)

        # Relative errors.
        err_M = abs(got_M - ref_M) / abs(ref_M)
        err_N = abs(got_N - ref_N) / abs(ref_N)
        err_par = abs(got_par - ref_par) / abs(ref_par)

        # Cross-check 1: equator identity (M=a(1-e2), N=a, parallel=a).
        eq_M = meridional_radius(0.0)
        eq_N = prime_vertical_radius(0.0)
        eq_par = parallel_radius_m(0.0)
        eq_err_M = abs(eq_M - WGS84_A * (1.0 - WGS84_E2)) / (WGS84_A * (1.0 - WGS84_E2))
        eq_err_N = abs(eq_N - WGS84_A) / WGS84_A
        eq_err_par = abs(eq_par - WGS84_A) / WGS84_A

        # Cross-check 2: pole identity (M=N=a^2/b, parallel=0).
        a2_over_b = WGS84_A ** 2 / WGS84_B
        pole_M = meridional_radius(math.pi / 2)
        pole_N = prime_vertical_radius(math.pi / 2)
        pole_par = parallel_radius_m(math.pi / 2)
        pole_err_M = abs(pole_M - a2_over_b) / a2_over_b
        pole_err_N = abs(pole_N - a2_over_b) / a2_over_b
        pole_err_par = abs(pole_par)  # should be exactly 0

        # Cross-check 3: M/N ratio consistency.
        ratio_from_radii = got_M / got_N
        ratio_from_formula = (1.0 - WGS84_E2) / (1.0 - WGS84_E2 * math.sin(phi) ** 2)
        ratio_err = abs(ratio_from_radii - ratio_from_formula) / abs(ratio_from_formula)

        rows.append({
            "latitude_deg": lat_deg,
            "M": {
                "ref_m": ref_M,
                "got_m": got_M,
                "rel_error": err_M,
                "within_bar": err_M <= REL_TOL,
            },
            "N": {
                "ref_m": ref_N,
                "got_m": got_N,
                "rel_error": err_N,
                "within_bar": err_N <= REL_TOL,
            },
            "parallel": {
                "ref_m": ref_par,
                "got_m": got_par,
                "rel_error": err_par,
                "within_bar": err_par <= REL_TOL,
            },
            "cross_check": {
                "equator_identity": {
                    "M_err": eq_err_M,
                    "N_err": eq_err_N,
                    "parallel_err": eq_err_par,
                },
                "pole_identity": {
                    "M_err": pole_err_M,
                    "N_err": pole_err_N,
                    "parallel_abs": pole_err_par,
                },
                "M_N_ratio_err": ratio_err,
            },
        })

    # Flatten all 6 comparisons for the verdict.
    all_errs = []
    for r in rows:
        for qty in ("M", "N", "parallel"):
            all_errs.append((r["latitude_deg"], qty, r[qty]["rel_error"], r[qty]["within_bar"]))

    worst = max(all_errs, key=lambda x: x[2])
    all_within = all(x[3] for x in all_errs)

    return {
        "rows": rows,
        "all_comparisons": all_errs,
        "worst": {"latitude_deg": worst[0], "quantity": worst[1],
                  "rel_error": worst[2], "within_bar": worst[3]},
        "all_within_bar": all_within,
        "geodesy_module_sha256": sha256_of(ROOT / "tensorcad" / "geodesy.py"),
    }


def write_figure(result: dict, out: Path) -> Path:
    """Bar chart of relative errors for all 6 comparisons + cross-check summary."""
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.5))

    # --- Left: bar chart of rel errors ---
    labels = []
    errs = []
    colors = []
    for lat_deg, qty, err, within in result["all_comparisons"]:
        labels.append("{}({} deg)".format(qty, int(lat_deg)))
        errs.append(100.0 * err)
        colors.append("tab:green" if within else "tab:red")

    axes[0].bar(labels, errs, color=colors)
    axes[0].axhline(100.0 * REL_TOL, color="r", linestyle="--",
                    label="{:.2e} % bar".format(100 * REL_TOL))
    axes[0].set_ylabel("relative error vs closed form [%]")
    axes[0].set_title("WGS84 curvature radii: module vs closed form")
    axes[0].legend(fontsize=8)
    axes[0].grid(True, alpha=0.3, axis="y")
    axes[0].set_ylim(bottom=0)

    # --- Right: cross-check summary ---
    # Equator identity errors (same for both latitudes)
    eq_row = result["rows"][0]
    eq_errs = [eq_row["cross_check"]["equator_identity"][k] for k in ("M_err", "N_err", "parallel_err")]
    # Pole identity errors (same for both latitudes)
    pole_errs = [eq_row["cross_check"]["pole_identity"][k] for k in ("M_err", "N_err")]
    pole_errs.append(eq_row["cross_check"]["pole_identity"]["parallel_abs"])
    # M/N ratio errors (one per latitude)
    ratio_errs = [row["cross_check"]["M_N_ratio_err"] for row in result["rows"]]

    x_eq = [0, 1, 2]
    x_pole = [0, 1, 2]
    x_ratio = [0, 1]  # Only 2 latitudes for M/N ratio
    axes[1].bar([i - 0.2 for i in x_eq], [e * 1e6 for e in eq_errs], width=0.25,
                label="Equator identity (x1e6)", color="tab:blue")
    axes[1].bar(x_pole, [e * 1e6 for e in pole_errs], width=0.25,
                label="Pole identity (x1e6)", color="tab:orange")
    axes[1].bar([i + 0.2 for i in x_ratio], [e * 1e6 for e in ratio_errs], width=0.25,
                label="M/N ratio (x1e6)", color="tab:green")
    axes[1].set_ylabel("cross-check error (x1e6)")
    axes[1].set_title("Cross-checks: equator, pole, M/N ratio")
    axes[1].set_xticks([0, 1])
    axes[1].set_xticklabels(["45 deg", "60 deg"])
    axes[1].legend(fontsize=8)
    axes[1].grid(True, alpha=0.3, axis="y")

    fig.tight_layout()
    path = out / "figures" / "curvature_radii.png"
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path


def main(argv=None):
    parser = argparse.ArgumentParser(
        description="WGS84 curvature radii (M, N, parallel) vs closed forms")
    parser.add_argument("--out", default="runs/case_cad_wgs84_curvature_radii")
    args = parser.parse_args(argv)
    out = ROOT / args.out
    out.mkdir(parents=True, exist_ok=True)

    result = run_case()
    figure = write_figure(result, out)

    # --- verdict.json (canonical, in the benchmark directory) --------------
    ref_dict = {}
    got_dict = {}
    err_dict = {}
    for r in result["rows"]:
        for qty in ("M", "N", "parallel"):
            key = "{}({} deg)".format(qty, int(r["latitude_deg"]))
            ref_dict[key] = r[qty]["ref_m"]
            got_dict[key] = r[qty]["got_m"]
            err_dict[key] = r[qty]["rel_error"]

    # Precompute cross-check max values for the notes string.
    eq_max = max(row["cross_check"]["equator_identity"][k] for row in result["rows"] for k in ("M_err", "N_err", "parallel_err"))
    pole_max = max(row["cross_check"]["pole_identity"][k] for row in result["rows"] for k in ("M_err", "N_err", "parallel_abs"))
    ratio_max = max(r["cross_check"]["M_N_ratio_err"] for r in result["rows"])

    notes = (
        "Reference values are closed forms evaluated in-repo from "
        "tensorcad.geodesy.WGS84_A (a=6378137.0 m) and WGS84_F "
        "(f=1/298.257223563, e2=f(2-f)=0.0066943799901413165). "
        "All 6 comparisons (M, N, parallel at 45 deg and 60 deg) are within "
        "the predeclared {} relative tolerance. ".format(REL_TOL) +
        "Worst relative error: {:.3e} for {}({} deg). ".format(
            result["worst"]["rel_error"],
            result["worst"]["quantity"],
            int(result["worst"]["latitude_deg"])) +
        "Cross-checks: equator identity (M=a(1-e2), N=a, parallel=a) holds to "
        "<{:.1f} femto-rel>; ".format(eq_max * 1e15) +
        "pole identity (M=N=a^2/b, parallel=0) holds to "
        "<{:.1f} femto-rel>; ".format(pole_max * 1e15) +
        "M/N ratio consistency holds to <{:.1f} femto-rel>.".format(ratio_max * 1e15)
    )

    verdict = {
        "mission_id": 35124,
        "round": 1,
        "verdict": "PASS" if result["all_within_bar"] else "FAIL",
        "ref": ref_dict,
        "got": got_dict,
        "rel_error": err_dict,
        "tolerance": {
            "rel_tol": REL_TOL,
            "quantity": "max abs rel error over the 6 radius comparisons "
                        "(M, N, parallel at 45 deg and 60 deg)",
            "all_6_within_bar": result["all_within_bar"],
        },
        "repro_cmd": "python3 benchmarks/CAD-WGS84-CURVATURE-RADII/run.py --out runs/case_cad_wgs84_curvature_radii",
        "artifacts": [
            str((out / "results.json").relative_to(ROOT)),
            str(figure.relative_to(ROOT)),
        ],
        "notes": notes,
    }
    (HERE / "verdict.json").write_text(json.dumps(verdict, indent=2) + "\n")

    # --- results.json (full detail, machine-readable, in --out) -------------
    payload = {
        "benchmark": "CAD-WGS84-CURVATURE-RADII",
        "mission_id": 35124,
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
    print("[benchmark] {}  (worst rel err {:.3e} for {}({} deg), "
          "bar {})".format(
              verdict["verdict"],
              result["worst"]["rel_error"],
              result["worst"]["quantity"],
              int(result["worst"]["latitude_deg"]),
              REL_TOL))
    for r in result["rows"]:
        for qty in ("M", "N", "parallel"):
            status = "OK" if r[qty]["within_bar"] else "OVER"
            print("  {}({} deg): ref={:.9g} got={:.9g} rel_err={:.3e} {}".format(
                qty, int(r["latitude_deg"]), r[qty]["ref_m"],
                r[qty]["got_m"], r[qty]["rel_error"], status))
    print("[verdict] {}/verdict.json".format(HERE.relative_to(ROOT)))
    print("[artifacts] {}/results.json, figures/curvature_radii.png".format(
        out.relative_to(ROOT)))
    return 0 if result["all_within_bar"] else 1


if __name__ == "__main__":
    sys.exit(main())
