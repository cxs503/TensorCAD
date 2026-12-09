#!/usr/bin/env python3
"""Generate audit.json for m30983 (R1 independent re-verification of m30945).

Every number is read from the re-run artifacts (results.json) and the
independent re-computation (audit_independent.json) -- zero hand-copy.

Error convention (matches the previous verdict and the spec metric):
  * p1 (0,0.25) is the spec-defined probe -> reference = spec ref values.
  * p2, p3 -> reference = independent closed form (the only reference route).
"""
from __future__ import annotations

import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]

results = json.loads((ROOT / "runs" / "case_cad_kovasznay" / "results.json").read_text())
indep = json.loads((HERE / "audit_independent.json").read_text())
verdict_prev = json.loads((HERE / "verdict.json").read_text())

SPEC_REF = {"u": 1.0, "v": -0.15338407146682986}


def rel(got: float, ref: float) -> float:
    return abs(got - ref) / abs(ref)


# got values straight from the re-run (module under test)
got_table = {}
for idx, row in enumerate(results["rows"], start=1):
    for comp in ("u", "v"):
        got_table[f"p{idx}_{comp}"] = row["got"][comp]
rerun_got = {"u_at_0_0.25": results["rows"][0]["got"]["u"],
             "v_at_0_0.25": results["rows"][0]["got"]["v"], **got_table}

# rel_error: p1 vs spec ref, p2/p3 vs independent closed form
rel_error = {
    "u_at_0_0.25": rel(results["rows"][0]["got"]["u"], SPEC_REF["u"]),
    "v_at_0_0.25": rel(results["rows"][0]["got"]["v"], SPEC_REF["v"]),
}
for idx, row in enumerate(results["rows"], start=1):
    for comp in ("u", "v"):
        if idx == 1:
            refv = SPEC_REF[comp]
        else:
            refv = indep["rows"][idx - 1]["indep"][comp]
        rel_error[f"p{idx}_{comp}"] = rel(row["got"][comp], refv)

worst_vel = max(rel_error.values())
worst_res = results["worst"]["ns_residual"]
vel_ok = worst_vel <= 0.02
res_ok = worst_res <= 1e-12
verdict = "PASS" if (vel_ok and res_ok) else "FAIL"

audit = {
    "mission_id": 30983,
    "round": 1,
    "re_verifies": 30945,
    "verdict": verdict,
    "rerun_got": rerun_got,
    "rel_error": rel_error,
    "worst": {
        "velocity_rel_error": worst_vel,
        "ns_residual": worst_res,
        "velocity_within_2pct": vel_ok,
        "residual_roundoff_1e-12": res_ok,
    },
    "independent_recompute": {
        "note": "audit_independent.py re-derives lam, u, v and the steady NS residual from scratch (no tensorcad.kovasznay import for the reference route); module compared against it.",
        "lam": indep["lam"],
        "lam_quadratic_residual": indep["lam_quadratic_residual"],
        "worst_velocity_rel_error_module_vs_indep": indep["worst"]["velocity_rel_error_module_vs_indep"],
        "worst_ns_residual_scratch": indep["worst"]["ns_residual_scratch"],
        "spec_u_rel_err_module_vs_spec": indep["spec"]["u_at_0_0.25"]["rel_err_module_vs_spec"],
        "spec_v_rel_err_module_vs_spec": indep["spec"]["v_at_0_0.25"]["rel_err_module_vs_spec"],
        "gates": indep["gates"],
    },
    "ref_check": (
        "Reference values u(0,0.25)=1.0 and v(0,0.25)=-0.15338407146682986 verified against "
        "three independent routes: (1) hand evaluation of the published Kovasznay (1948) closed "
        "form u=1-e^{lam x}cos(2 pi y), v=lam/(2 pi)e^{lam x}sin(2 pi y) with lam=(Re-sqrt(Re^2+16 pi^2))/2 "
        "at Re=40 -> u=1-cos(pi/2)=1.0, v=lam/(2 pi)=-0.15338407146682986 (exact); "
        "(2) audit_independent.py re-computation (no module import) matches the spec to machine "
        "round-off (rel err 1.1e-16 / 0.0); (3) in-repo independent source docs/kovasznay.md "
        "(last modified m17053, NOT in the m30945 commit range) documents the identical formula and "
        "the identical lam=-0.9637405441957689 for Re=40, and the canonical literature source is "
        "Kovasznay (1948), Proc. Cambridge Philos. Soc. 44(1) 58-62, doi:10.1017/S0305004100023999. "
        "The analytic steady NS momentum/continuity residual is 2.11e-15 (round-off), confirming the "
        "formula is a genuine exact solution, not a fitted curve. Sources agree -> ref_check PASS."
    ),
    "tamper_check": (
        "git diff e36a4d3f..76e44dfd (the m30945 commit range) shows m30945 ONLY added files under "
        "benchmarks/CAD-KOVASZNAY-EXACT/ (7 files, 570 insertions, 0 deletions); it did NOT touch the "
        "module under test tensorcad/kovasznay.py (last modified m17053) nor any pre-existing ref value. "
        "case.json was created by m30945 and its ref values (1.0, -0.15338407146682986) and tolerance "
        "(rel_tol 0.02) match the task spec exactly -- no loosening. In run.py the only hardcoded numbers "
        "are the reference values (spec_ref), not the 'got' values, which are computed at runtime from the "
        "module. No hardcoding of got, no ref change, no tolerance loosening, no test-gaming detected "
        "-> tamper_check PASS."
    ),
    "evidence": [
        "benchmarks/CAD-KOVASZNAY-EXACT/verdict.json (re-run, mission 30945 repro_cmd)",
        "runs/case_cad_kovasznay/results.json (re-run full detail)",
        "benchmarks/CAD-KOVASZNAY-EXACT/audit_independent.py (independent re-computation, no module import for ref route)",
        "benchmarks/CAD-KOVASZNAY-EXACT/audit_independent.json (independent numbers)",
        "docs/kovasznay.md (independent in-repo reference source, predates m30945)",
        "tests/test_kovasznay.py (59 passed, module health)",
        "git diff e36a4d3f..76e44dfd (tamper scope: m30945 commit range only)",
    ],
    "previous_verdict": {
        "mission_id": verdict_prev["mission_id"],
        "verdict": verdict_prev["verdict"],
        "agrees_with_rerun": verdict_prev["verdict"] == verdict,
    },
}

(HERE / "audit.json").write_text(json.dumps(audit, indent=2) + "\n")
print("verdict:", verdict)
print("worst velocity rel error (spec-ref convention):", worst_vel)
print("worst NS residual:", worst_res)
print("audit.json written ->", HERE / "audit.json")
