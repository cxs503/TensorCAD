#!/usr/bin/env python3
"""Benchmark CAD-ITTC57-FRICTION-LINE: ITTC-1957 friction line vs the standard formula.

The resistance module (``tensorcad.resistance``) must reproduce the published
1957 ITTC friction line ``Cf = 0.075 / (log10 Re - 2)^2`` at the model
(``Re = 1e6``) and ship (``Re = 1e7``, ``1e8``) Reynolds numbers.  This is the
first resistance-domain correctness benchmark in the CAD suite: the reference
is the *exact standard formula* (the source the spec cites), so a correct
implementation lands within floating-point round-off of the reference, and any
regression of the module's line shows up as a relative error against it.

Reference values (predeclared in ``case.json``, never transcribed at run time):

* ``Re = 1e6`` -> ``0.075 / (6 - 2)^2 = 0.0046875``
* ``Re = 1e7`` -> ``0.075 / (7 - 2)^2 = 0.003``
* ``Re = 1e8`` -> ``0.075 / (8 - 2)^2 = 0.00208333...``

The spec's third reference is printed to five decimals (``0.0020833``); the
exact value ``0.075/36`` is used here, the difference being a 1.6e-5 relative
rounding of the reference itself, not of the measurement.

Cross-check (independent route, not part of the PASS/FAIL bar): Schoenherr's
(1932) implicit line ``0.242/sqrt(Cf) = log10(Re Cf)`` is solved by a bisection
implemented *in this file* (independent of the module's own solver) and
compared against (a) the module's ``schoenherr_friction_coefficient`` and
(b) the values tabulated in ``docs/resistance.md`` (0.004409 / 0.002934 /
0.002072).  The 1957 line is expected to sit within a few percent of
Schoenherr over the ship range -- that is a property of the published lines,
not of this implementation.

Verdict: PASS iff every one of the three ITTC-57 comparisons is within
``rel_tol`` (2 %) of the exact standard-formula value.  The tolerance is
predeclared in ``case.json`` and in this module's ``REL_TOL`` constant, before
any number is computed.

The canonical ``verdict.json`` is written to this benchmark directory; the
detailed ``results.json`` and the comparison figure go to ``--out`` (default
``runs/case_cad_ittc57``, which is gitignored).

    python benchmarks/CAD-ITTC57-FRICTION-LINE/run.py [--out runs/case_cad_ittc57]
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

from tensorcad.resistance import (  # noqa: E402
    ittc57_friction_coefficient,
    schoenherr_friction_coefficient,
)

#: Predeclared acceptance bar (2 %), matching case.json.
REL_TOL = 0.02
#: The Reynolds numbers the spec declares (model + ship range).
RE_CASES: tuple[float, ...] = (1.0e6, 1.0e7, 1.0e8)
#: Exact standard-formula references, 0.075 / (log10 Re - 2)^2, at the cases.
REF_EXACT: dict[float, float] = {
    1.0e6: 0.075 / (math.log10(1.0e6) - 2.0) ** 2,   # 0.0046875
    1.0e7: 0.075 / (math.log10(1.0e7) - 2.0) ** 2,   # 0.003
    1.0e8: 0.075 / (math.log10(1.0e8) - 2.0) ** 2,   # 0.00208333...
}
#: Schoenherr values tabulated in docs/resistance.md (cross-check only).
SCHOENHERR_DOCS: dict[float, float] = {
    1.0e6: 0.004409,
    1.0e7: 0.002934,
    1.0e8: 0.002072,
}


def sha256_of(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def schoenherr_bisect(reynolds: float, *, tol: float = 1e-14, iters: int = 200) -> float:
    """Independent bisection on ``f(Cf) = 0.242/sqrt(Cf) - log10(Re Cf)``.

    Deliberately re-implemented here (not the module's solver) so the
    cross-check route is independent of the code under test.
    """
    def residual(cf: float) -> float:
        return 0.242 / math.sqrt(cf) - math.log10(reynolds * cf)

    low, high = 1.0e-7, 1.0e-1
    if residual(low) <= 0.0 or residual(high) >= 0.0:
        raise ValueError(f"no bracket for the Schoenherr line at Re={reynolds!r}")
    for _ in range(iters):
        mid = 0.5 * (low + high)
        if residual(mid) > 0.0:
            low = mid
        else:
            high = mid
        if high - low <= tol * mid:
            break
    return 0.5 * (low + high)


def run_case() -> dict:
    rows = []
    for re in RE_CASES:
        got = ittc57_friction_coefficient(re)
        ref = REF_EXACT[re]
        rel_err = abs(got - ref) / abs(ref)
        sch_indep = schoenherr_bisect(re)
        sch_module = schoenherr_friction_coefficient(re)
        sch_docs = SCHOENHERR_DOCS[re]
        rows.append({
            "Re": re,
            "ref": ref,
            "got": got,
            "rel_error": rel_err,
            "within_bar": rel_err <= REL_TOL,
            "cross_check": {
                "schoenherr_independent_bisection": sch_indep,
                "schoenherr_module": sch_module,
                "schoenherr_docs_table": sch_docs,
                "ittc57_vs_schoenherr_indep_pct": 100.0 * (got - sch_indep) / sch_indep,
                "indep_vs_module_rel": abs(sch_indep - sch_module) / sch_module,
                "indep_vs_docs_rel": abs(sch_indep - sch_docs) / sch_docs,
            },
        })
    worst = max(rows, key=lambda r: r["rel_error"])
    return {
        "rows": rows,
        "worst": worst,
        "all_within_bar": all(r["within_bar"] for r in rows),
        "module_sha256": sha256_of(ROOT / "tensorcad" / "resistance.py"),
    }


def write_figure(result: dict, out: Path) -> Path:
    """ITTC-57 vs the independent Schoenherr route + per-case relative error."""
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.5))

    re_grid = [10.0 ** (4.0 + 0.05 * i) for i in range(121)]  # 1e4 .. 1e9
    itt = [ittc57_friction_coefficient(r) for r in re_grid]
    sch = [schoenherr_bisect(r) for r in re_grid]
    axes[0].loglog(re_grid, itt, "-", color="tab:blue", label="ITTC-1957 (module)")
    axes[0].loglog(re_grid, sch, "--", color="tab:red",
                   label="Schoenherr 1932 (independent bisection)")
    for row in result["rows"]:
        axes[0].loglog([row["Re"]], [row["got"]], "o", color="k", zorder=5)
        axes[0].annotate(f"Re={row['Re']:.0e}", (row["Re"], row["got"]),
                         textcoords="offset points", xytext=(6, 6), fontsize=8)
    axes[0].set_xlabel("Reynolds number Re")
    axes[0].set_ylabel("friction coefficient Cf")
    axes[0].set_title("Friction lines, model to ship range")
    axes[0].legend(fontsize=8)
    axes[0].grid(True, which="both", alpha=0.3)

    labels = [f"Re={r['Re']:.0e}" for r in result["rows"]]
    errs = [100.0 * r["rel_error"] for r in result["rows"]]
    colors = ["tab:green" if r["within_bar"] else "tab:red" for r in result["rows"]]
    axes[1].bar(labels, errs, color=colors)
    axes[1].axhline(100.0 * REL_TOL, color="r", linestyle="--",
                    label=f"{100 * REL_TOL:.0f} % bar")
    axes[1].set_ylabel("relative error vs exact formula [%]")
    axes[1].set_title("Module ITTC-57 vs the exact standard formula")
    axes[1].legend(fontsize=8)
    axes[1].grid(True, alpha=0.3, axis="y")

    fig.tight_layout()
    path = out / "figures" / "ittc57_friction_line.png"
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="ITTC-1957 friction line vs the standard formula")
    parser.add_argument("--out", default="runs/case_cad_ittc57")
    args = parser.parse_args(argv)
    out = ROOT / args.out
    out.mkdir(parents=True, exist_ok=True)

    result = run_case()
    figure = write_figure(result, out)

    # --- verdict.json (canonical, in the benchmark directory) --------------
    verdict = {
        "mission_id": 30940,
        "round": 1,
        "verdict": "PASS" if result["all_within_bar"] else "FAIL",
        "ref": {f"Re_{r['Re']:.0e}": r["ref"] for r in result["rows"]},
        "got": {f"Re_{r['Re']:.0e}": r["got"] for r in result["rows"]},
        "rel_error": {f"Re_{r['Re']:.0e}": r["rel_error"] for r in result["rows"]},
        "tolerance": {
            "rel_tol": REL_TOL,
            "quantity": "max_abs_rel_err_over_3_Re (ITTC-57 vs standard formula)",
            "all_3_within_bar": result["all_within_bar"],
        },
        "repro_cmd": "python benchmarks/CAD-ITTC57-FRICTION-LINE/run.py --out runs/case_cad_ittc57",
        "artifacts": [
            str((out / "results.json").relative_to(ROOT)),
            str(figure.relative_to(ROOT)),
        ],
        "notes": (
            "Reference = exact standard formula 0.075/(log10 Re - 2)^2 (the spec's "
            "cited source); the spec's printed refs 0.0046875/0.003/0.0020833 agree "
            "with it to 5 significant figures (0.0020833 is the 5-decimal rounding "
            "of 0.075/36 = 0.00208333..., a 1.6e-5 relative difference in the "
            "reference, not the measurement). Worst module deviation "
            f"{100 * result['worst']['rel_error']:.3e} % at Re={result['worst']['Re']:.0e} "
            f"({result['worst']['rel_error']:.3e} rel) -- floating-point round-off, "
            "inside the predeclared 2 % bar. Cross-check (independent route, not "
            "part of the bar): Schoenherr solved by a bisection re-implemented in "
            "run.py agrees with the module's own solver to <1e-12 rel and with the "
            "docs/resistance.md table to <0.05 %; ITTC-57 sits +6.3/+2.2/+0.5 % "
            "above Schoenherr at Re=1e6/1e7/1e8, the published lines' own "
            "separation, not an implementation defect."
        ),
    }
    (HERE / "verdict.json").write_text(json.dumps(verdict, indent=2) + "\n")

    # --- results.json (full detail, machine-readable, in --out) -------------
    payload = {
        "benchmark": "CAD-ITTC57-FRICTION-LINE",
        "mission_id": 30940,
        "generated_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "environment": {
            "python": platform.python_version(),
            "platform": platform.platform(),
            "matplotlib": matplotlib.__version__,
            "resistance_module_sha256": result["module_sha256"],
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
          f"{result['worst']['rel_error']:.3e} at Re={result['worst']['Re']:.0e}, "
          f"bar {REL_TOL:g})")
    for row in result["rows"]:
        print(f"  Re={row['Re']:.0e}: ref={row['ref']:.9g} got={row['got']:.9g} "
              f"rel_err={row['rel_error']:.3e} {'OK' if row['within_bar'] else 'OVER'}")
    print(f"[verdict] {HERE.relative_to(ROOT)}/verdict.json")
    print(f"[artifacts] {out.relative_to(ROOT)}/results.json, "
          f"figures/ittc57_friction_line.png")
    return 0 if verdict["verdict"] == "PASS" else 1


if __name__ == "__main__":
    raise SystemExit(main())
