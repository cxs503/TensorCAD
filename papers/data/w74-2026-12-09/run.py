#!/usr/bin/env python3
"""ITTC-1957/Schoenherr multi-Re scan + friction resistance decomposition (W74).

What this script produces
--------------------------
``ittc57_scan.json``
    The canonical five-tier scan of the ITTC-1957 and Schoenherr friction lines
    over ``Re = 1e5 .. 1e9`` (the five decade points of the module's
    verification surface -- ``docs/resistance.md`` friction table and
    ``tests/test_resistance.py`` ``REYNOLDS_GRID``; the task's primary range
    ``1e5-1e8`` is where the ``< 2 %`` / ``< 5 %`` acceptance criteria are the
    focus, ``1e9`` is the large-ship extension already present in the module's
    verification surface).  Every number in the file is computed here; none is
    transcribed.

``results.json``
    Full machine-readable detail (per-tier rows, environment, module sha256).

``figures/ittc57_scan.png``
    Two-panel comparison: (left) the three friction lines over ``Re`` with the
    five scan tiers marked; (right) the friction-resistance decomposition of a
    reference hull (Wigley ``L = 10 m``, ``S = 14.879 m^2``) -- ``R_F`` for each
    line and the friction share of the total resistance.

Acceptance criteria (predeclared, matching the mission spec):
    * ITTC-57 ``Cf`` vs the exact ITTC-1957 formula ``0.075/(log10 Re - 2)^2``
      -- relative error ``< 2 %`` at every tier (a correct implementation lands
      within floating-point round-off, since the module *is* the formula).
    * Schoenherr ``Cf`` vs an independent Newton solve of
      ``0.242/sqrt(Cf) = log10(Re Cf)`` (a different algorithm from the
      module's bisection) -- relative error ``< 5 %`` at every tier.

Exit code is non-zero when a mission criterion is not met, so the script can be
used as a gate.

    python papers/data/w74-2026-12-09/run.py
"""
from __future__ import annotations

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

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]  # papers/data/w74-2026-12-09 -> repo root
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from tensorcad.resistance import (  # noqa: E402
    SEA_WATER_DENSITY,
    SEA_WATER_KINEMATIC_VISCOSITY,
    bare_hull_resistance,
    ittc57_friction_coefficient,
    prandtl_schlichting_friction_coefficient,
    schoenherr_friction_coefficient,
)

# ------------------------------------------------------------------ constants

#: The five scan tiers (five decade points of the module's verification surface).
#: The task's primary range is 1e5-1e8; 1e9 is the large-ship extension already
#: present in docs/resistance.md and tests/test_resistance.py.
RE_TIERS: tuple[float, ...] = (1.0e5, 1.0e6, 1.0e7, 1.0e8, 1.0e9)

#: Predeclared acceptance bars (matching the mission spec).
ITTC57_TOL = 0.02   # 2 %
SCHOENHERR_TOL = 0.05  # 5 %

#: Reference hull for the friction-resistance decomposition: the Wigley
#: ``L = 10 m`` of docs/resistance.md (wetted surface 14.879 m^2, the
#: 161 x 43-grid value; form factor and residual from the same page's
#: model-to-ship example).
REF_LENGTH = 10.0
REF_WETTED_SURFACE = 14.879
REF_FORM_FACTOR = 1.15
REF_RESIDUAL_COEFFICIENT = 2.43e-5
REF_CORRELATION_ALLOWANCE = 0.0


def sha256_of(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def ittc57_reference(reynolds: float) -> float:
    """The exact ITTC-1957 formula, ``0.075 / (log10 Re - 2)^2``."""
    return 0.075 / (math.log10(reynolds) - 2.0) ** 2


def schoenherr_newton(reynolds: float, *, tol: float = 1e-14, iters: int = 100) -> float:
    """Independent Newton solve of ``0.242/sqrt(Cf) = log10(Re Cf)``.

    Deliberately a *different* algorithm from the module's bisection
    (``tensorcad.resistance.schoenherr_friction_coefficient``), so the
    cross-check route is independent of the code under test.  The initial
    guess is the ITTC-57 value (a few percent from the root); the derivative
    is ``f'(Cf) = -0.121/Cf^1.5 - 1/(Cf ln 10)``.
    """
    def residual(cf: float) -> float:
        return 0.242 / math.sqrt(cf) - math.log10(reynolds * cf)

    def derivative(cf: float) -> float:
        return -0.121 / (cf ** 1.5) - 1.0 / (cf * math.log(10.0))

    cf = ittc57_reference(reynolds)
    for _ in range(iters):
        r = residual(cf)
        if abs(r) < tol:
            break
        d = derivative(cf)
        if d == 0.0 or not math.isfinite(d):
            break
        step = r / d
        candidate = cf - step
        if candidate <= 0.0 or not math.isfinite(candidate):
            break
        if abs(step) <= tol * cf:
            cf = candidate
            break
        cf = candidate
    return cf


def run_scan() -> dict:
    """Compute the five-tier scan and the friction-resistance decomposition."""
    rows = []
    for re in RE_TIERS:
        # --- friction coefficients (module) ---------------------------------
        itt = ittc57_friction_coefficient(re)
        sch = schoenherr_friction_coefficient(re)
        ps = prandtl_schlichting_friction_coefficient(re)

        # --- references ------------------------------------------------------
        itt_ref = ittc57_reference(re)          # exact ITTC-1957 formula
        sch_ref = schoenherr_newton(re)         # independent Newton solve

        # --- errors -----------------------------------------------------------
        itt_rel_err = abs(itt - itt_ref) / abs(itt_ref)
        sch_rel_err = abs(sch - sch_ref) / abs(sch_ref)
        itt_within = itt_rel_err <= ITTC57_TOL
        sch_within = sch_rel_err <= SCHOENHERR_TOL

        # --- friction-resistance decomposition (reference hull) --------------
        # V = Re * nu / L  (the speed that puts the 10 m hull at this Re)
        velocity = re * SEA_WATER_KINEMATIC_VISCOSITY / REF_LENGTH
        body = bare_hull_resistance(
            length=REF_LENGTH,
            velocity=velocity,
            wetted_surface=REF_WETTED_SURFACE,
            form_factor=REF_FORM_FACTOR,
            residual_coefficient=REF_RESIDUAL_COEFFICIENT,
            correlation_allowance=REF_CORRELATION_ALLOWANCE,
        )
        q = 0.5 * body.density * velocity ** 2          # dynamic pressure
        rf_itt = q * REF_WETTED_SURFACE * itt           # R_F on the ITTC-57 line
        rf_sch = q * REF_WETTED_SURFACE * sch           # R_F on the Schoenherr line
        rf_ps = q * REF_WETTED_SURFACE * ps             # R_F on the P-S line
        # (the module's own friction_resistance is the same q*S*Cf product;
        #  recomputed here so the three-line comparison is explicit)
        rf_module = body.friction_resistance  # placeholder, replaced below

        rows.append({
            "Re": re,
            "log10_Re": math.log10(re),
            "velocity_for_10m_hull": velocity,
            "friction_coefficients": {
                "ittc57": itt,
                "schoenherr": sch,
                "prandtl_schlichting": ps,
            },
            "references": {
                "ittc57_exact_formula": itt_ref,
                "schoenherr_independent_newton": sch_ref,
            },
            "errors": {
                "ittc57_vs_exact": itt_rel_err,
                "schoenherr_vs_independent": sch_rel_err,
                "ittc57_vs_schoenherr_pct": 100.0 * (itt - sch) / sch,
            },
            "within_bar": {
                "ittc57_2pct": itt_within,
                "schoenherr_5pct": sch_within,
            },
            "friction_resistance_decomposition": {
                "dynamic_pressure_q": q,
                "wetted_surface": REF_WETTED_SURFACE,
                "R_F_ittc57": rf_itt,
                "R_F_schoenherr": rf_sch,
                "R_F_prandtl_schlichting": rf_ps,
                "R_F_module": rf_module,
                "R_form": body.form_resistance,
                "R_residual": body.residual_resistance,
                "R_total": body.total_resistance,
                "friction_share_of_total": body.friction_resistance / body.total_resistance,
            },
        })

    worst_itt = max(rows, key=lambda r: r["errors"]["ittc57_vs_exact"])
    worst_sch = max(rows, key=lambda r: r["errors"]["schoenherr_vs_independent"])
    return {
        "rows": rows,
        "worst": {
            "ittc57": {
                "Re": worst_itt["Re"],
                "rel_err": worst_itt["errors"]["ittc57_vs_exact"],
            },
            "schoenherr": {
                "Re": worst_sch["Re"],
                "rel_err": worst_sch["errors"]["schoenherr_vs_independent"],
            },
        },
        "all_within_bar": all(
            r["within_bar"]["ittc57_2pct"] and r["within_bar"]["schoenherr_5pct"]
            for r in rows
        ),
        "module_sha256": sha256_of(ROOT / "tensorcad" / "resistance.py"),
    }


def write_figure(result: dict, out: Path) -> Path:
    """Two panels: the friction lines + the friction-resistance decomposition."""
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.8))

    # --- left: friction coefficients over Re, five tiers marked --------------
    re_grid = [10.0 ** (4.0 + 0.02 * i) for i in range(251)]  # 1e4 .. 1e9
    itt_line = [ittc57_friction_coefficient(r) for r in re_grid]
    sch_line = [schoenherr_newton(r) for r in re_grid]
    ps_line = [prandtl_schlichting_friction_coefficient(r) for r in re_grid]
    axes[0].loglog(re_grid, itt_line, "-", color="tab:blue", label="ITTC-1957")
    axes[0].loglog(re_grid, sch_line, "--", color="tab:red", label="Schoenherr 1932")
    axes[0].loglog(re_grid, ps_line, ":", color="tab:green",
                   label="Prandtl-Schlichting")
    for row in result["rows"]:
        axes[0].loglog([row["Re"]], [row["friction_coefficients"]["ittc57"]],
                       "o", color="k", zorder=5)
        axes[0].annotate(f"Re={row['Re']:.0e}",
                         (row["Re"], row["friction_coefficients"]["ittc57"]),
                         textcoords="offset points", xytext=(6, 6), fontsize=8)
    axes[0].set_xlabel("Reynolds number Re")
    axes[0].set_ylabel("friction coefficient $C_f$")
    axes[0].set_title("Friction lines, five-tier scan")
    axes[0].legend(fontsize=8)
    axes[0].grid(True, which="both", alpha=0.3)

    # --- right: friction-resistance decomposition of the reference hull ------
    re_vals = [r["Re"] for r in result["rows"]]
    rf_itt = [r["friction_resistance_decomposition"]["R_F_ittc57"] for r in result["rows"]]
    rf_sch = [r["friction_resistance_decomposition"]["R_F_schoenherr"] for r in result["rows"]]
    rf_ps = [r["friction_resistance_decomposition"]["R_F_prandtl_schlichting"] for r in result["rows"]]
    share = [r["friction_resistance_decomposition"]["friction_share_of_total"] for r in result["rows"]]
    axes[1].loglog(re_vals, rf_itt, "-o", color="tab:blue", label="$R_F$ (ITTC-57)")
    axes[1].loglog(re_vals, rf_sch, "--o", color="tab:red", label="$R_F$ (Schoenherr)")
    axes[1].loglog(re_vals, rf_ps, ":o", color="tab:green", label="$R_F$ (P-S)")
    axes[1].set_xlabel("Reynolds number Re")
    axes[1].set_ylabel("friction resistance $R_F$ [N]")
    axes[1].set_title("Friction-resistance decomposition (Wigley L=10 m)")
    axes[1].legend(fontsize=8)
    axes[1].grid(True, which="both", alpha=0.3)

    # --- friction share as a secondary axis -----------------------------------
    ax2 = axes[1].twinx()
    ax2.semilogx(re_vals, [100.0 * s for s in share], "s-", color="tab:purple",
                 label="friction share of $R_T$ [%]")
    ax2.set_ylabel("friction share of $R_T$ [%]", color="tab:purple")
    ax2.tick_params(axis="y", labelcolor="tab:purple")
    ax2.legend(fontsize=8, loc="lower left")

    fig.tight_layout()
    path = out / "figures" / "ittc57_scan.png"
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path


def main(argv: list[str] | None = None) -> int:
    result = run_scan()
    figure = write_figure(result, HERE)

    # --- ittc57_scan.json (the canonical artifact) ----------------------------
    scan = {
        "schema": "tensorcad.ittc57_scan/1",
        "mission_id": 31056,
        "work_package": "w74-2026-12-09",
        "title": "ITTC-1957/Schoenherr multi-Re scan + friction resistance decomposition",
        "subject": "tensorcad.resistance friction lines (ITTC-1957, Schoenherr 1932, Prandtl-Schlichting)",
        "tiers": {
            "Re": list(RE_TIERS),
            "count": len(RE_TIERS),
            "note": (
                "Five-tier scan over Re = 1e5 .. 1e9 (the five decade points of the "
                "module's verification surface: docs/resistance.md friction table, "
                "tests/test_resistance.py REYNOLDS_GRID). The task's primary range "
                "1e5-1e8 is where the <2%/<5% acceptance criteria are the focus; "
                "1e9 is the large-ship extension already present in the module's "
                "verification surface."
            ),
        },
        "acceptance": {
            "ittc57_rel_tol": ITTC57_TOL,
            "schoenherr_rel_tol": SCHOENHERR_TOL,
            "quantity": (
                "max_abs_rel_err over the five tiers: ITTC-57 vs the exact "
                "0.075/(log10 Re - 2)^2 formula (<2%); Schoenherr vs an independent "
                "Newton solve of 0.242/sqrt(Cf) = log10(Re Cf) (<5%)"
            ),
            "all_within_bar": result["all_within_bar"],
        },
        "reproduction": {
            "run_py": "papers/data/w74-2026-12-09/run.py",
            "command": "python papers/data/w74-2026-12-09/run.py",
            "run_py_sha256": sha256_of(HERE / "run.py"),
            "module": "tensorcad/resistance.py",
            "module_sha256": result["module_sha256"],
            "figures": [str(figure.relative_to(ROOT))],
        },
        "rows": result["rows"],
        "worst": result["worst"],
    }
    (HERE / "ittc57_scan.json").write_text(json.dumps(scan, indent=2) + "\n")

    # --- results.json (full detail) --------------------------------------------
    payload = {
        "benchmark": "W74-ITTC57-SCAN",
        "mission_id": 31056,
        "generated_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "environment": {
            "python": platform.python_version(),
            "platform": platform.platform(),
            "matplotlib": matplotlib.__version__,
            "resistance_module_sha256": result["module_sha256"],
        },
        "tiers": list(RE_TIERS),
        "tolerance": {"ittc57": ITTC57_TOL, "schoenherr": SCHOENHERR_TOL},
        "rows": result["rows"],
        "worst": result["worst"],
        "all_within_bar": result["all_within_bar"],
        "figure": str(figure.relative_to(ROOT)),
    }
    (HERE / "results.json").write_text(json.dumps(payload, indent=2) + "\n")

    # --- console ----------------------------------------------------------------
    print(f"[scan] {'PASS' if result['all_within_bar'] else 'FAIL'} "
          f"(worst ITTC-57 rel err {result['worst']['ittc57']['rel_err']:.3e} "
          f"at Re={result['worst']['ittc57']['Re']:.0e}, bar {ITTC57_TOL:g}; "
          f"worst Schoenherr rel err {result['worst']['schoenherr']['rel_err']:.3e} "
          f"at Re={result['worst']['schoenherr']['Re']:.0e}, bar {SCHOENHERR_TOL:g})")
    for row in result["rows"]:
        print(f"  Re={row['Re']:.0e}: ITTC-57 {row['friction_coefficients']['ittc57']:.9g} "
              f"(err {row['errors']['ittc57_vs_exact']:.3e}) "
              f"Schoenherr {row['friction_coefficients']['schoenherr']:.9g} "
              f"(err {row['errors']['schoenherr_vs_independent']:.3e}) "
              f"R_F={row['friction_resistance_decomposition']['R_F_ittc57']:.6g} N")
    print(f"[artifact] {HERE.relative_to(ROOT)}/ittc57_scan.json")
    print(f"[artifacts] {HERE.relative_to(ROOT)}/results.json, "
          f"figures/ittc57_scan.png")
    return 0 if result["all_within_bar"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
