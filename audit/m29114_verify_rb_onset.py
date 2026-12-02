#!/usr/bin/env python3
"""Board-audit verification for m17167 / CASE-LBM-RB-ONSET-RA1708 (audit m29114).

Re-derives every number used in the audit report from artefacts + DB rows
(zero hand-copy).  Outputs:

  * ``audit/m29114_audit_facts.json`` -- machine-readable fact sheet
  * ``audit/figures/fig1_neutral_curve.png``
  * ``audit/figures/fig2_order_convergence.png``
  * ``audit/figures/fig3_error_budget.png``

Run from the repository root::

    python3 audit/m29114_verify_rb_onset.py
"""
from __future__ import annotations

import json
import math
import pathlib
import re
import subprocess
import sys

ROOT = pathlib.Path(__file__).resolve().parents[1]
ART = ROOT / "artifacts" / "rb_onset"
OUT = ROOT / "audit"
FIG = OUT / "figures"
ECO = pathlib.Path("/root/tensor-ecosystem")
ANCHOR = "CASE-LBM-RB-ONSET-RA1708"

# Published reference values (transcribed from Chandrasekhar 1961 ch. II; see
# tensorcad/rb_onset.py::CHANDRASEKHAR_1961).  Kept here *independently* of the
# artefacts so the comparison is not a tautology of the delivered JSON.
REF_RA_RIGID = 1707.762          # Ra_c, rigid-rigid, isothermal plates
REF_A_RIGID = 3.11632            # a_c, rigid-rigid
REF_RA_FREE = 27.0 * math.pi**4 / 4.0   # Ra_c, free-free (exact closed form)
REF_A_FREE = math.pi / math.sqrt(2.0)    # a_c, free-free (exact)
TOL = 0.02                        # case-pool tolerance (<2 %) per feature_ledger


def psql(sql: str) -> str:
    res = subprocess.run(
        ["psql", "-U", "postgres", "-d", "tensorplatform", "-tA", "-c", sql],
        capture_output=True, text=True,
    )
    return res.stdout.strip()


def rel(got: float, ref: float) -> float:
    return (got - ref) / ref


def main() -> int:
    FIG.mkdir(parents=True, exist_ok=True)
    checks = json.loads((ART / "checks.json").read_text())
    curves = json.loads((ART / "neutral_curves.json").read_text())

    # ---------------------------------------------------------------- facts --
    rigid = checks["rigid_rigid_onset"]
    free = checks["free_free_onset"]
    svd = checks["singular_value_crosscheck"]
    conv = checks["order_convergence"]
    exact = checks["free_free_exact_curve"]
    mode = checks["critical_mode"]

    rows = []
    for name, got, ref, tol in (
        ("Ra_c rigid-rigid vs Chandrasekhar 1707.762", rigid["rayleigh_critical"], REF_RA_RIGID, TOL),
        ("a_c rigid-rigid vs 3.11632", rigid["wavenumber_critical"], REF_A_RIGID, TOL),
        ("Ra_c free-free vs 27pi^4/4", free["rayleigh_critical"], REF_RA_FREE, TOL),
        ("a_c free-free vs pi/sqrt(2)", free["wavenumber_critical"], REF_A_FREE, TOL),
        ("Ra_c SVD cross-route vs 1707.762", svd["smallest_positive_rayleigh"], REF_RA_RIGID, TOL),
    ):
        r = rel(got, ref)
        rows.append({"metric": name, "got": got, "ref": ref,
                     "rel_error": r, "abs_rel_pct": abs(r) * 100.0,
                     "tolerance_rel": tol, "within_tol": abs(r) <= tol,
                     "within_3pct": abs(r) <= 0.03})
    worst_exact = max(abs(v["relative_error"]) for v in exact["points"].values())

    # ------------------------------------------------------------- registry --
    bench_rows = psql(
        f"SELECT count(*) FROM tensor_benchmark_cases WHERE anchor_slug='{ANCHOR}'")
    bench_like = psql(
        "SELECT count(*) FROM tensor_benchmark_cases WHERE anchor_slug ILIKE '%RB-ONSET%' "
        "OR case_name ILIKE '%Rayleigh%' OR case_name ILIKE '%Benard%'")
    ledger = psql(
        f"SELECT status || ' | ' || domain || ' | ' || coalesce(acceptance,'') "
        f"FROM feature_ledger WHERE slug='{ANCHOR}'")
    mission = psql(
        "SELECT status || ' | ' || coalesce(claimed_by,'') || ' | ' || "
        "coalesce(result->>'headline','') FROM tensor_dev_missions WHERE id=17167")
    report_row = psql(
        "SELECT id || ' | ' || status || ' | qa=' || qa_status || ' | figs=' || "
        "jsonb_array_length(figures) || ' | md_len=' || length(markdown) "
        "FROM tensor_reports WHERE mission_id=17167")

    # ---------------------------------------------------------- integration --
    greps = {}
    for repo in ("TensorCAD", "TensorLBM"):
        out = subprocess.run(
            ["grep", "-rn", "--include=*.py", "-e", "rb_onset", "-e", "rb_cell",
             str(ECO / repo)], capture_output=True, text=True).stdout
        hits = [ln for ln in out.splitlines()
                if "tensorcad/rb_onset.py" not in ln
                and "tests/test_rb_onset.py" not in ln
                and "examples/rb_onset/run_example.py" not in ln
                and "/benchmarks/case_pool/rayleigh_benard_onset/" not in ln]
        greps[repo] = hits
    init_hits = subprocess.run(
        ["grep", "-n", "rb_onset", str(ROOT / "tensorcad" / "__init__.py")],
        capture_output=True, text=True).stdout.strip()

    # -------------------------- cross-implementation (TensorLBM case pool) ---
    pool = pathlib.Path(
        "/root/tensor-ecosystem/TensorLBM/benchmarks/case_pool/rayleigh_benard_onset/"
        "artifacts/summary.json")
    cross = {}
    if pool.exists():
        s = json.loads(pool.read_text())
        cross = {
            "source": str(pool),
            "route_c_ra_c_richardson": s.get("route_c", {}).get("Ra_c_richardson"),
            "route_c_finest_grid_ra_c": (s.get("route_c", {}).get("grids") or [{}])[-1].get("Ra_c"),
            "route_a_ra_c": (s.get("route_a") or [{}])[0].get("Ra_c"),
            "route_a_ra_c_uncertainty_pct": (s.get("route_a") or [{}])[0].get("Ra_c_uncertainty_pct"),
            "ref_used_by_tensorlbm": s.get("ref", {}).get("Ra_c"),
            "a_ref_used_by_tensorlbm": s.get("ref", {}).get("a_c"),
        }
        if cross.get("route_c_ra_c_richardson"):
            cross["cross_impl_rel_gap"] = rel(
                cross["route_c_ra_c_richardson"], rigid["rayleigh_critical"])

    # ---------------------------------------------- delivery-layer inventory --
    tracked = subprocess.run(
        ["git", "ls-files", "artifacts/rb_onset"], cwd=ROOT,
        capture_output=True, text=True).stdout.split()
    merged = subprocess.run(
        ["git", "show", "--name-only", "--format=", "055e38b0"], cwd=ROOT,
        capture_output=True, text=True).stdout.split()

    facts = {
        "audit_mission": 29114,
        "audited_mission": 17167,
        "anchor": ANCHOR,
        "tolerance_rel": TOL,
        "comparisons": rows,
        "worst_exact_curve_rel": worst_exact,
        "singular_value_crosscheck": svd,
        "free_free_exact_curve": exact,
        "order_convergence": conv,
        "critical_mode": mode,
        "registry": {
            "tensor_benchmark_cases_rows_for_anchor": int(bench_rows or 0),
            "tensor_benchmark_cases_rows_fuzzy_match": int(bench_like or 0),
            "feature_ledger_row": ledger,
            "mission_row": mission[:400],
            "report_row": report_row,
        },
        "integration": {
            "tensorcad_init_exports_rb_onset": bool(init_hits),
            "tensorcad_init_hits": init_hits,
            "grep_hits_outside_own_files": greps,
        },
        "cross_implementation_tensorlbm": cross,
        "delivery": {
            "artifacts_tracked_in_git": tracked,
            "files_in_main_merge_commit_055e38b0": merged,
            "artifacts_present_in_main": bool(tracked),
        },
    }
    (OUT / "m29114_audit_facts.json").write_text(
        json.dumps(facts, ensure_ascii=False, indent=2, sort_keys=True))
    print(json.dumps(facts["comparisons"], indent=2))
    print("worst exact-curve rel:", worst_exact)
    print("bench rows for anchor:", bench_rows, "| fuzzy:", bench_like)
    print("init exports rb_onset:", bool(init_hits))
    print("cross impl:", json.dumps(cross, ensure_ascii=False))
    print("artifacts tracked in git:", tracked)

    # ------------------------------------------------------------- figures --
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except Exception as exc:  # pragma: no cover - figures are best effort
        print("matplotlib unavailable:", exc)
        return 0

    # fig 1: neutral curves Ra(a) + published reference
    fig, ax = plt.subplots(figsize=(7.2, 4.4), dpi=140)
    for key, label, ref_ra, ref_a in (
        ("rigid_rigid", "rigid-rigid (measured)", REF_RA_RIGID, REF_A_RIGID),
        ("free_free", "free-free (measured)", REF_RA_FREE, REF_A_FREE),
    ):
        scan = curves[key]["wavenumber_scan"]
        ax.plot([p[0] for p in scan], [p[1] for p in scan], "o-", label=label, ms=3.5)
        ax.plot([ref_a], [ref_ra], "s", ms=8, mfc="none",
                color="crimson" if key == "rigid_rigid" else "darkgreen")
        ax.annotate(f"ref {ref_ra:.4f} @ a={ref_a:.5f}",
                    (ref_a, ref_ra), textcoords="offset points", xytext=(6, 8),
                    fontsize=8, color="crimson" if key == "rigid_rigid" else "darkgreen")
    ax.set_xlabel("wavenumber a")
    ax.set_ylabel("marginal Rayleigh number Ra(a)")
    ax.set_title("RB onset: neutral curves from artifacts/rb_onset/neutral_curves.json\n"
                 "markers = published reference values (audit m29114)")
    ax.grid(alpha=0.3)
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(FIG / "fig1_neutral_curve.png")
    plt.close(fig)

    # fig 2: order convergence (semilog) with the 2 % acceptance band
    fig, ax = plt.subplots(figsize=(7.2, 4.4), dpi=140)
    tab = conv["table"]
    orders = [r["order"] for r in tab]
    rigid_err = [abs(r["rigid_relative_error"]) for r in tab]
    free_err = [abs(r["free_relative_error"]) for r in tab]
    ax.semilogy(orders, rigid_err, "o-", label="rigid-rigid |rel err| vs 1707.762")
    ax.semilogy(orders, free_err, "s-", label="free-free |rel err| vs 27pi^4/4")
    ax.axhline(TOL, color="crimson", ls="--", lw=1, label="case-pool tolerance 2 %")
    ax.axhline(0.03, color="darkorange", ls=":", lw=1, label="stretch target 3 %")
    ax.set_xlabel("Chebyshev order n")
    ax.set_ylabel("|relative error| of Ra_c")
    ax.set_title("Spectral convergence of Ra_c (audit m29114, from checks.json)")
    ax.grid(alpha=0.3, which="both")
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(FIG / "fig2_order_convergence.png")
    plt.close(fig)

    # fig 3: error budget per judged metric
    fig, ax = plt.subplots(figsize=(8.0, 4.6), dpi=140)
    labels = [r["metric"].replace(" vs ", "\nvs ") for r in rows]
    vals = [max(r["abs_rel_pct"], 1e-12) for r in rows]
    ax.bar(range(len(vals)), vals, color=["#3b6ea5", "#6fa8dc", "#3b6ea5", "#6fa8dc", "#8f6fa8"])
    ax.set_yscale("log")
    ax.axhline(TOL * 100, color="crimson", ls="--", lw=1, label="tolerance 2 %")
    ax.axhline(0.03 * 100, color="darkorange", ls=":", lw=1, label="3 % line")
    for i, v in enumerate(vals):
        ax.text(i, v * 1.35, f"{v:.2e}%", ha="center", fontsize=8)
    ax.set_xticks(range(len(labels)))
    ax.set_xticklabels(labels, fontsize=7)
    ax.set_ylabel("|relative error| [%] (log)")
    ax.set_title("Error budget: every judged metric vs its reference (audit m29114)")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.3, which="both", axis="y")
    fig.tight_layout()
    fig.savefig(FIG / "fig3_error_budget.png")
    plt.close(fig)
    print("figures written to", FIG)
    return 0


if __name__ == "__main__":
    sys.exit(main())
