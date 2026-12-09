#!/usr/bin/env python3
"""Benchmark runner for CAD-BONJEAN-CONSERVATION.

Bonjean sectional-area integral vs analytic displacement: conservation across
two independent integration paths.

    python benchmarks/CAD-BONJEAN-CONSERVATION/run.py --out runs/case_cad_bonjean

For each station grid nx in {11, 21, 41, 81} (nz = 41) the runner:

  1. lofts the parametric hull (L=10, B=2, T=0.8, half-breadth
     (B/2) sin(pi x/L)^0.7 sqrt(zeta/draft));
  2. builds the Bonjean table on the mesh's own station planes and integrates
     the station areas along x with Simpson (odd, uniform grid) and with the
     trapezoid rule (exact for the piecewise-linear body);
  3. computes the surface-flux displacement from compute_hydrostatics
     (tetrahedron sum, never builds a section);
  4. compares all three against the analytic closed-form volume.

Gates (predeclared, from case.json + docs/bonjean.md Result 3):

  * displacement_rel_err_vs_analytic (Simpson, finest rung nx=81) <= 0.02
  * conservation identity: max over grids |trapezoid/flux - 1| <= 1e-12
    (docs report 1.1e-16; 1e-12 is the gate, far below any discretisation error)

Writes ``results.json`` and ``convergence.png`` into the output directory and
``verdict.json`` into the benchmark directory (the committed artifact).
Prints the verdict and exits non-zero when a gate breaks.
"""
from __future__ import annotations

import argparse
import datetime
import json
import math
import platform
import subprocess
import sys
import time
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent.parent
sys.path.insert(0, str(REPO_ROOT))

from tensorcad import HullParameters, analytic_volume, bonjean_table, compute_hydrostatics, generate_hull
from tensorcad.bonjean import analytic_section_area

BENCHMARK_DIR = Path(__file__).resolve().parent
MISSION_ID = "m30939"
ROUND = 1

#: How far the declared reference may sit from the closed form before the case
#: is called inconsistent (declared value is rounded to 6 decimals).
REF_CONSISTENCY_TOL = 1e-5
#: Predeclared gate for the conservation identity (docs measure 1.1e-16).
IDENTITY_GATE = 1e-12


def git_commit() -> str:
    try:
        return subprocess.run(
            ["git", "rev-parse", "HEAD"], cwd=REPO_ROOT, capture_output=True, text=True, timeout=10
        ).stdout.strip()
    except Exception:
        return "unknown"


def main() -> int:
    started = time.time()
    case = json.loads((BENCHMARK_DIR / "case.json").read_text())
    grids = case["params"]["grids"]
    nx_list = list(grids["nx"])
    nz = int(grids["nz"])
    rel_tol = float(case["tolerance"]["rel_tol"])
    declared_ref = float(case["params"]["analytic_volume_m3"])

    L, B, T = 10.0, 2.0, 0.8
    waterline = 0.0  # design waterline: keel at -T, deck at 0

    # ------------------------------------------------- step 0: ref check ----
    analytic = analytic_volume(L, B, T)
    # independent re-derivation: closed form via the beta function
    from math import gamma, pi

    p = 0.7
    I_beta = gamma((p + 1.0) / 2.0) * gamma(0.5) / (pi * gamma((p + 1.0) / 2.0 + 0.5))
    analytic_beta = (2.0 / 3.0) * B * T * L * I_beta
    # and a plain composite Simpson quadrature of the same integral
    N = 200000
    h = 1.0 / N
    s = math.sin(0.0) ** p + math.sin(math.pi) ** p
    for k in range(1, N):
        s += (4.0 if k % 2 else 2.0) * math.sin(math.pi * k / N) ** p
    analytic_quad = (2.0 / 3.0) * B * T * L * s * h / 3.0
    ref_ok = (
        abs(declared_ref - analytic) <= REF_CONSISTENCY_TOL
        and abs(analytic_beta - analytic) <= 1e-9
        and abs(analytic_quad - analytic) <= 1e-6
    )
    ref_check = {
        "declared_m3": declared_ref,
        "tensorcad_analytic_volume_m3": analytic,
        "closed_form_beta_m3": analytic_beta,
        "simpson_200k_m3": analytic_quad,
        "consistent": bool(ref_ok),
    }

    # ------------------------------------------------------- the ladder -----
    rows = []
    for nx in nx_list:
        mesh = generate_hull(HullParameters(length=L, beam=B, draft=T, nx=nx, nz=nz)).mesh
        station_grid = tuple(L * index / (nx - 1) for index in range(nx))
        table = bonjean_table(mesh, stations=station_grid, waterline_count=3)
        simpson = table.integrated_volume(waterline, method="simpson")
        trapezoid = table.integrated_volume(waterline, method="trapezoid")
        flux = compute_hydrostatics(mesh, waterline).displacement_volume
        rows.append(
            {
                "nx": nx,
                "nz": nz,
                "simpson_m3": simpson,
                "trapezoid_m3": trapezoid,
                "surface_flux_m3": flux,
                "analytic_m3": analytic,
                "simpson_rel_err": simpson / analytic - 1.0,
                "trapezoid_rel_err": trapezoid / analytic - 1.0,
                "flux_rel_err": flux / analytic - 1.0,
                "identity_rel": trapezoid / flux - 1.0,
            }
        )

    identity_max = max(abs(r["identity_rel"]) for r in rows)
    finest = rows[-1]
    gate_disp = abs(finest["simpson_rel_err"]) <= rel_tol
    gate_ident = identity_max <= IDENTITY_GATE
    verdict = "PASS" if (ref_ok and gate_disp and gate_ident) else "FAIL"

    # ------------------------------------------------------------- results --
    out_dir = Path(sys.argv[sys.argv.index("--out") + 1]) if "--out" in sys.argv else REPO_ROOT / "runs" / "case_cad_bonjean"
    out_dir.mkdir(parents=True, exist_ok=True)

    results = {
        "benchmark": "CAD-BONJEAN-CONSERVATION",
        "mission_id": MISSION_ID,
        "round": ROUND,
        "generated_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "git_commit": git_commit(),
        "python": platform.python_version(),
        "wall_seconds": time.time() - started,
        "params": case["params"],
        "ref_check": ref_check,
        "ladder": rows,
        "identity_max_rel": identity_max,
        "gates": {
            "ref_consistent": bool(ref_ok),
            "displacement_rel_err_finest_simpson": abs(finest["simpson_rel_err"]),
            "displacement_rel_tol": rel_tol,
            "displacement_gate": bool(gate_disp),
            "identity_max_rel": identity_max,
            "identity_gate": IDENTITY_GATE,
            "identity_gate_holds": bool(gate_ident),
        },
        "verdict": verdict,
    }
    (out_dir / "results.json").write_text(json.dumps(results, indent=2, sort_keys=True))

    # ------------------------------------------------------------- figure ---
    try:
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        fig, (left, right) = plt.subplots(1, 2, figsize=(11.0, 4.4))
        left.plot([r["nx"] for r in rows], [abs(r["simpson_rel_err"]) * 100 for r in rows], "s-", label="Simpson over stations")
        left.plot([r["nx"] for r in rows], [abs(r["trapezoid_rel_err"]) * 100 for r in rows], "^-", label="trapezoid over stations")
        left.plot([r["nx"] for r in rows], [abs(r["flux_rel_err"]) * 100 for r in rows], "o-", label="surface flux")
        left.axhline(rel_tol * 100, color="r", ls=":", lw=1.0, label=f"gate {rel_tol * 100:.0f} %")
        left.set_xscale("log")
        left.set_yscale("log")
        left.set_xlabel("station count nx (nz = 41)")
        left.set_ylabel("|relative error vs analytic| [%]")
        left.set_title("Displacement vs analytic closed form")
        left.grid(alpha=0.3, which="both")
        left.legend(fontsize=8)

        right.plot([r["nx"] for r in rows], [abs(r["identity_rel"]) for r in rows], "D-", ms=5)
        right.axhline(IDENTITY_GATE, color="r", ls=":", lw=1.0, label=f"gate {IDENTITY_GATE:.0e}")
        right.set_xscale("log")
        right.set_yscale("log")
        right.set_xlabel("station count nx (nz = 41)")
        right.set_ylabel("|trapezoid/flux - 1| [relative]")
        right.set_title("Conservation identity (sections vs surface flux)")
        right.grid(alpha=0.3, which="both")
        right.legend(fontsize=8)
        fig.tight_layout()
        fig.savefig(out_dir / "convergence.png", dpi=140)
        plt.close(fig)
    except Exception as exc:  # figure is not a gate
        print(f"figure skipped: {exc}", file=sys.stderr)

    # ------------------------------------------------------------- verdict --
    verdict_doc = {
        "mission_id": MISSION_ID,
        "round": ROUND,
        "verdict": verdict,
        "ref": {
            "analytic_displacement_volume_m3": declared_ref,
            "conservation_identity_relative": 1.1e-16,
        },
        "got": {
            f"nx{r['nx']}": {
                "simpson_m3": r["simpson_m3"],
                "trapezoid_m3": r["trapezoid_m3"],
                "surface_flux_m3": r["surface_flux_m3"],
            }
            for r in rows
        },
        "rel_error": {
            f"nx{r['nx']}": {
                "simpson_vs_analytic": r["simpson_rel_err"],
                "trapezoid_vs_analytic": r["trapezoid_rel_err"],
                "flux_vs_analytic": r["flux_rel_err"],
                "identity_trapezoid_vs_flux": r["identity_rel"],
            }
            for r in rows
        },
        "tolerance": {
            "rel_tol": rel_tol,
            "quantity": "displacement_rel_err_vs_analytic (Bonjean Simpson integral, finest rung)",
            "identity_gate": IDENTITY_GATE,
        },
        "repro_cmd": "python benchmarks/CAD-BONJEAN-CONSERVATION/run.py --out runs/case_cad_bonjean",
        "artifacts": [
            "benchmarks/CAD-BONJEAN-CONSERVATION/case.json",
            "benchmarks/CAD-BONJEAN-CONSERVATION/run.py",
            "runs/case_cad_bonjean/results.json",
            "runs/case_cad_bonjean/convergence.png",
        ],
        "notes": (
            f"ref verified 3 ways (declared {declared_ref} vs tensorcad analytic_volume "
            f"{analytic:.15g} vs beta closed form {analytic_beta:.15g} vs Simpson-200k "
            f"{analytic_quad:.15g}); finest rung (nx=81, nz=41) Simpson rel err "
            f"{finest['simpson_rel_err']:.3e} <= {rel_tol}; conservation identity max "
            f"|trapezoid/flux - 1| = {identity_max:.3e} <= {IDENTITY_GATE:.0e} at every grid; "
            f"wall {time.time() - started:.1f} s on {platform.processor() or 'local CPU'}."
        ),
    }
    (BENCHMARK_DIR / "verdict.json").write_text(json.dumps(verdict_doc, indent=2, sort_keys=True))

    print(json.dumps({"verdict": verdict, "gates": results["gates"], "ref_check": ref_check}, indent=2))
    return 0 if verdict == "PASS" else 1


if __name__ == "__main__":
    raise SystemExit(main())
