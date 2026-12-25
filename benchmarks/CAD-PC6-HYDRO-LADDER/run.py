#!/usr/bin/env python3
"""Benchmark runner for CAD-PC6-HYDRO-LADDER.

Runs the 3-rung resolution ladder on the parametric PC6 ice-class hull (raked
stem, flared topsides, transom stern) and compares the mesh-integrated
hydrostatics against the analytic closed form.

    python benchmarks/CAD-PC6-HYDRO-LADDER/run.py --out runs/case_cad_pc6_hydro_ladder

Writes ``result.json`` (TensorBench benchmark-result schema v1.0.0) and
``results.json`` (per-rung detail) into the output directory, and the
``verdict.json`` into the benchmark directory (the committed artifact).  Prints
the verdict and exits non-zero when a gate breaks.

Gate (predeclared in case.json): max abs rel error over
{displacement_volume, waterplane_area, block_coefficient} at the finest rung
(193x37) must be <= 1e-3, and the three gated quantities must converge
monotonically as the grid is refined.  The prismatic coefficient is reported but
excluded from the gate (documented midship-section sensitivity, ~7e-3 stall).
"""
from __future__ import annotations

import argparse
import datetime
import json
import math
import os
import platform
import subprocess
import sys
import time
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent.parent

# Add the repo root to the path so we can import tensorcad
sys.path.insert(0, str(REPO_ROOT))

import tensorcad.pc6 as pc6
from tensorcad.hydrostatics import compute_hydrostatics

#: How far the declared reference may sit from the closed form before the case
#: is called inconsistent. The declared values are the exact analytic form
#: (evaluated in code), so 1e-12 is the right scale for a round-trip check.
REF_CONSISTENCY_TOL = 1e-12

#: The benchmark's own identity (matches the case code).
BENCHMARK_ID = "tensorbench.geometry.pc6_hydro_ladder"
BENCHMARK_VERSION = "1.0.0"
WORKLOAD_ID = "pc6_hydro_ladder"
WORKLOAD_VERSION = "1.0.0"
SCHEMA_VERSION = "1.0.0"

#: Gated quantities (the predeclared acceptance set).
GATED = ("displacement_volume", "waterplane_area", "block_coefficient")
#: Reported-but-not-gated quantities (documented limitation).
REPORTED = ("prismatic_coefficient", "midship_coefficient")


def _relative(got: float, ref: float) -> float:
    """|got - ref| / |ref|."""
    if ref == 0.0:
        return float("inf") if got != 0.0 else 0.0
    return abs(got - ref) / abs(ref)


def _git_revision() -> str:
    """Best-effort repo revision for the implementation block (never fatal)."""
    try:
        out = subprocess.run(
            ["git", "rev-parse", "HEAD"],
            cwd=str(REPO_ROOT), capture_output=True, text=True, timeout=5,
        )
        if out.returncode == 0:
            return out.stdout.strip()
    except Exception:
        pass
    return "unknown"


def _git_dirty():
    try:
        out = subprocess.run(
            ["git", "status", "--porcelain"],
            cwd=str(REPO_ROOT), capture_output=True, text=True, timeout=5,
        )
        return bool(out.stdout.strip())
    except Exception:
        return None


def _artifact_path(path: Path) -> str:
    """Repo-root-relative path when possible, so verdict.json is machine-independent."""
    try:
        return str(Path(path).resolve().relative_to(REPO_ROOT))
    except ValueError:
        return str(path)


def _build_parameters(case: dict) -> pc6.PC6Parameters:
    """Map the case parameter table onto the PC6 parameter dataclass."""
    p = case["params"]
    return pc6.PC6Parameters(
        length=p["L_m"],
        beam=p["B_m"],
        draft=p["T_m"],
        stem_rake=p["stem_rake_m"],
        transom_ratio=p["transom_ratio"],
        bilge_ratio=p["bilge_ratio"],
        bilge_height=p["bilge_height"],
        flare=p["flare"],
        aft_exponent=p["aft_exponent"],
        fore_exponent=p["fore_exponent"],
        midship_fraction=p["midship_fraction"],
    )


def _measure(hydro, B: float, T: float) -> dict:
    """Extract the measured values for every gated and reported quantity."""
    return {
        "displacement_volume": hydro.displacement_volume,
        "waterplane_area": hydro.waterplane_area,
        "block_coefficient": hydro.block_coefficient,
        "prismatic_coefficient": hydro.prismatic_coefficient,
        "midship_coefficient": (
            hydro.maximum_section_area / (B * T)
            if hydro.maximum_section_area and math.isfinite(hydro.maximum_section_area)
            else float("nan")
        ),
    }


def run_benchmark(out_dir: str) -> dict:
    """Run the benchmark and write results."""
    case_path = Path(__file__).parent / "case.json"
    with open(case_path) as f:
        case = json.load(f)

    p = case["params"]
    ladders = p["ladders"]
    tolerance = case["tolerance"]["rel_tol"]
    B, L, T = p["B_m"], p["L_m"], p["T_m"]

    base = _build_parameters(case)
    base.require_valid()

    # Independent closed form: the reference the mesh is judged against.
    closed_form = pc6.analytic_form(base)
    closed = {
        "displacement_volume": closed_form.volume,
        "waterplane_area": closed_form.waterplane_area,
        "block_coefficient": closed_form.block_coefficient,
        "prismatic_coefficient": closed_form.prismatic_coefficient,
        "midship_coefficient": closed_form.midship_coefficient,
    }

    # The reference the case declares is the reference the benchmark compares
    # against; the closed form computed above is only used to prove that the
    # declared values are the ones this hull form actually has. A declared
    # reference that disagrees with the closed form is a FAIL, not a warning.
    declared = case.get("ref") or {}
    ref = {key: float(entry["value"]) for key, entry in declared.items()}
    reference_consistent = True
    reference_mismatch = {}
    for key, value in ref.items():
        closed_value = closed.get(key)
        if closed_value is None or abs(value - closed_value) > REF_CONSISTENCY_TOL * abs(closed_value):
            reference_consistent = False
            reference_mismatch[key] = {"declared": value, "closed_form": closed_value}

    started_at = datetime.datetime.now(datetime.timezone.utc).isoformat()
    t0 = time.monotonic()

    results = []
    all_pass = True
    unmeasured = []

    for rung_index, (ns, nl) in enumerate(ladders):
        trial = pc6.PC6Parameters(
            length=L, beam=B, draft=T,
            stem_rake=base.stem_rake,
            transom_ratio=base.transom_ratio,
            bilge_ratio=base.bilge_ratio,
            bilge_height=base.bilge_height,
            flare=base.flare,
            aft_exponent=base.aft_exponent,
            fore_exponent=base.fore_exponent,
            midship_fraction=base.midship_fraction,
            longitudinal_stations=ns,
            vertical_levels=nl,
        )
        mesh = pc6.build_mesh(trial)
        hydro = compute_hydrostatics(mesh)

        measured = _measure(hydro, B, T)
        # Relative errors for every quantity we have a closed form for (gated +
        # reported), so the ladder table is complete and zero-hand-copy.
        rel_errors = {}
        for key in closed:
            got = measured[key]
            if got is not None and math.isfinite(got):
                rel_errors[key] = _relative(got, closed[key])
            else:
                rel_errors[key] = None
                unmeasured.append(f"{key}@{ns}x{nl}")

        results.append({
            "rung": rung_index + 1,
            "grid": f"{ns}x{nl}",
            "longitudinal_stations": ns,
            "vertical_levels": nl,
            "triangles": len(mesh.faces),
            "measured": measured,
            "relative_error": rel_errors,
        })

    # ---- gate: finest rung inside tolerance + monotone convergence ----
    finest = results[-1]
    for key in GATED:
        err = finest["relative_error"].get(key)
        if err is None:
            all_pass = False
            print(f"FAIL: finest rung {finest['grid']}, {key} unmeasured")
        elif err > tolerance:
            all_pass = False
            print(f"FAIL: finest rung {finest['grid']}, {key} rel_error={err:.6f} > {tolerance}")

    # Monotone convergence of the gated quantities (errors must not increase).
    monotonic = True
    for key in GATED:
        errors = [r["relative_error"][key] for r in results if r["relative_error"][key] is not None]
        if len(errors) >= 2:
            for i in range(len(errors) - 1):
                if errors[i] < errors[i + 1]:
                    monotonic = False
                    print(f"FAIL: Monotonicity violated for {key}: {errors[i]:.3e} -> {errors[i + 1]:.3e}")

    if unmeasured:
        all_pass = False
    if not reference_consistent:
        all_pass = False
        print(f"FAIL: declared reference disagrees with the closed form: {reference_mismatch}")

    verdict = "PASS" if (all_pass and monotonic) else "FAIL"

    # Finest-rung max abs rel error over the gated set (the acceptance quantity).
    max_rel_err_finest = max(
        (e for e in (finest["relative_error"].get(k) for k in GATED) if e is not None),
        default=None,
    )
    # Reported-but-not-gated: prismatic coefficient stall (documented limitation).
    cp_finest = finest["relative_error"].get("prismatic_coefficient")
    cm_finest = finest["relative_error"].get("midship_coefficient")

    ended_at = datetime.datetime.now(datetime.timezone.utc).isoformat()
    duration_seconds = time.monotonic() - t0

    out_path = Path(out_dir)
    out_path.mkdir(parents=True, exist_ok=True)

    # ---- verdict.json (committed artifact: written into the benchmark dir) ----
    verdict_data = {
        "mission_id": "m35127",
        "round": 1,
        "verdict": verdict,
        "ref": ref,
        "got": {r["grid"]: r["measured"] for r in results},
        "rel_error": {r["grid"]: r["relative_error"] for r in results},
        "tolerance": {"rel_tol": tolerance, "quantity": case["tolerance"]["quantity"]},
        "monotonicity": monotonic,
        "max_abs_rel_error_at_193x37": max_rel_err_finest,
        "prismatic_coefficient_at_193x37": cp_finest,
        "midship_coefficient_at_193x37": cm_finest,
        "reference_source": "case.json (declared) == tensorcad.pc6.analytic_form (closed form)",
        "reference_consistency": {
            "consistent": reference_consistent,
            "tolerance_rel": REF_CONSISTENCY_TOL,
            "mismatch": reference_mismatch,
        },
        "unmeasured": unmeasured,
        "repro_cmd": f"python {Path(__file__).name} --out {out_dir}",
        "artifacts": [
            _artifact_path(out_path / "result.json"),
            _artifact_path(out_path / "results.json"),
            _artifact_path(Path(__file__).parent / "verdict.json"),
        ],
        "notes": (
            f"Verdict: {verdict}. Gated quantities {{V, Awp, Cb}} at 193x37: "
            f"max abs rel error {max_rel_err_finest:.3e} (tolerance {tolerance:g}); "
            f"monotone convergence {'PASS' if monotonic else 'FAIL'}. "
            f"Prismatic coefficient (reported, not gated) at 193x37: "
            f"{cp_finest:.3e} - documented midship-section sensitivity."
        ),
    }

    # ---- result.json (TensorBench benchmark-result schema v1.0.0) ----
    metric_entries = []
    for key in ["displacement_volume", "waterplane_area", "block_coefficient",
                "prismatic_coefficient", "midship_coefficient"]:
        units = {
            "displacement_volume": "m^3",
            "waterplane_area": "m^2",
            "block_coefficient": "dimensionless",
            "prismatic_coefficient": "dimensionless",
            "midship_coefficient": "dimensionless",
        }
        samples = [r["measured"][key] for r in results if r["measured"][key] is not None]
        metric_entries.append({
            "name": key,
            "value": samples[-1] if samples else None,
            "unit": units[key],
            "kind": "measured",
            "aggregation": "ladder_finest_rung",
            "better": "target",
            "method": "mesh integration via tensorcad.hydrostatics.compute_hydrostatics on tensorcad.pc6.build_mesh",
            "samples": samples,
        })
    if max_rel_err_finest is not None:
        metric_entries.append({
            "name": "max_abs_rel_error_at_193x37",
            "value": max_rel_err_finest,
            "unit": "dimensionless",
            "kind": "derived",
            "aggregation": "single_run",
            "better": "lower",
            "method": "max over |got-ref|/|ref| of {displacement_volume, waterplane_area, block_coefficient} at the finest rung",
        })

    acceptance_criteria = [
        {
            "criterion_id": "max_rel_err_193x37",
            "metric": "max_abs_rel_error_at_193x37",
            "comparator": "<=",
            "threshold": tolerance,
            "unit": "dimensionless",
        },
        {
            "criterion_id": "monotone_convergence",
            "metric": "monotonicity",
            "comparator": "==",
            "threshold": True,
            "unit": "bool",
        },
    ]

    result_data = {
        "schema_version": SCHEMA_VERSION,
        "benchmark_id": BENCHMARK_ID,
        "benchmark_version": BENCHMARK_VERSION,
        "workload_id": WORKLOAD_ID,
        "workload_version": WORKLOAD_VERSION,
        "case": {
            "code": case["code"],
            "title": case["title"],
            "physics": case["physics"],
        },
        "environment": {
            "python": platform.python_version(),
            "platform": platform.platform(),
            "git_revision": _git_revision(),
            "git_dirty": _git_dirty(),
        },
        "parameters": {
            "L_m": L, "B_m": B, "T_m": T,
            "stem_rake_m": base.stem_rake,
            "transom_ratio": base.transom_ratio,
            "bilge_ratio": base.bilge_ratio,
            "bilge_height": base.bilge_height,
            "flare": base.flare,
            "aft_exponent": base.aft_exponent,
            "fore_exponent": base.fore_exponent,
            "midship_fraction": base.midship_fraction,
            "ladders": ladders,
        },
        "metrics": metric_entries,
        "acceptance_criteria": acceptance_criteria,
        "verdict": verdict,
        "started_at": started_at,
        "ended_at": ended_at,
        "duration_seconds": duration_seconds,
    }

    # ---- results.json (per-rung detail, zero-hand-copy) ----
    results_data = {
        "schema_version": SCHEMA_VERSION,
        "benchmark_id": BENCHMARK_ID,
        "case": {"code": case["code"], "title": case["title"]},
        "reference": {
            "source": "tensorcad.pc6.analytic_form (closed form, evaluated in code)",
            "values": ref,
            "consistency": {
                "consistent": reference_consistent,
                "tolerance_rel": REF_CONSISTENCY_TOL,
                "mismatch": reference_mismatch,
            },
        },
        "rungs": results,
        "verdict": verdict,
        "duration_seconds": duration_seconds,
    }

    with open(out_path / "result.json", "w") as f:
        json.dump(result_data, f, indent=2)
    with open(out_path / "results.json", "w") as f:
        json.dump(results_data, f, indent=2)
    with open(Path(__file__).parent / "verdict.json", "w") as f:
        json.dump(verdict_data, f, indent=2)

    # ---- console summary ----
    print(f"\n=== CAD-PC6-HYDRO-LADDER ===")
    print(f"verdict: {verdict}")
    print(f"reference (analytic closed form):")
    for key, value in ref.items():
        print(f"  {key:24s} = {value:.12f}")
    print(f"rungs:")
    for r in results:
        errs = ", ".join(f"{k}={v:.3e}" for k, v in r["relative_error"].items() if v is not None)
        print(f"  {r['grid']:8s} ({r['triangles']:6d} tris)  {errs}")
    print(f"max abs rel error (gated) at 193x37: {max_rel_err_finest:.3e} (tol {tolerance:g})")
    print(f"prismatic coefficient at 193x37 (reported, not gated): {cp_finest:.3e}")
    print(f"monotone convergence: {'PASS' if monotonic else 'FAIL'}")
    print(f"duration: {duration_seconds:.2f} s")

    return verdict_data


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", default="runs/case_cad_pc6_hydro_ladder",
                        help="output directory for result.json / results.json")
    args = parser.parse_args()
    verdict = run_benchmark(args.out)
    return 0 if verdict["verdict"] == "PASS" else 1


if __name__ == "__main__":
    sys.exit(main())
