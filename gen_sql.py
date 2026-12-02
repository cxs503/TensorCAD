#!/usr/bin/env python3
"""Generate properly-escaped SQL for the board-audit verdict (no DB driver needed)."""
import json

evidence = {
    "impl_files": [
        "ABSENT for anchor FEAT-LBM-VERIFY-BENCH in m17023 (no LBM MCMP benchmark tooling delivered by m17023)",
        "m17023 ACTUAL delivery (DIFFERENT anchor, elliptic_section/TensorCAD): tensorcad/elliptic_section.py"
    ],
    "entry": "ABSENT for anchor in m17023; m17023 actual entry (different anchor): examples/elliptic_section/run_example.py",
    "run_artifacts": "ABSENT for anchor in m17023; m17023 actual artifacts (different anchor): artifacts/elliptic_section/results.json, artifacts/elliptic_section/report.md, artifacts/elliptic_section/plot.png",
    "tests": "ABSENT for anchor in m17023; m17023 actual tests (different anchor): tests/test_elliptic_section.py (24 passed, re-run 2026-12-02 in m29077 worktree)",
    "integration_callers": [],
    "benchmark": "0 rows in tensor_benchmark_cases WHERE anchor_slug='FEAT-LBM-VERIFY-BENCH' (psql as postgres, 2026-12-02) => no ref-vs-got comparison possible for the anchor; acceptance triple (run_artifacts/benchmark-ref-vs-got/repro_cmd) NOT satisfied for the anchor",
    "repro_cmd": "ABSENT for anchor in m17023; m17023 actual repro (different anchor): python examples/elliptic_section/run_example.py",
    "external_anchor": "FEAT-LBM-VERIFY-BENCH (feature_ledger id=46, domain=lbm, status=in_progress). Acceptance: Young-Laplace>=3sigma err<5% or honest-FAIL+root cause; spurious current baseline table (grid x sigma); pytest fixation; consumption chain mapping >=5 oss_solutions id->tooling code. ACTUAL anchor delivery = m8636 (TensorLBM, PR#1520 merged, tests/benchmarks/test_mcmp_verify_bench.py 24+3 passed, benchmarks/mcmp_verify_bench.py). m17023 RE-ANCHORED to elliptic_section (TensorCAD, PR#371 merged) per its own result headline (anchor belongs to TensorLBM but m17023 worktree was TensorCAD, 归仓错).",
    "discrepancy": "m17023 is registered under anchor FEAT-LBM-VERIFY-BENCH but did NOT deliver it; it re-anchored to elliptic_section (TensorCAD). The anchor was actually delivered by m8636 (TensorLBM). Grading m17023 against THIS anchor => L0 (documentation only; no LBM MCMP code/benchmark/results in m17023). m17023 real delivery (elliptic_section, a genuine L4-level TensorCAD feature) belongs to a DIFFERENT anchor and must be graded under its own slug, not this one. Do NOT close FEAT-LBM-VERIFY-BENCH on the strength of m17023."
}

def sq(s):
    return "'" + s.replace("'", "''") + "'"

ev_json = json.dumps(evidence, ensure_ascii=False)
sql = (
    "INSERT INTO tensor_maturity_verdicts (repo, scope, mission_id, level, evidence, verdict_by)\n"
    f"VALUES ({sq('TensorCAD')}, {sq('m17023 FEAT-LBM-VERIFY-BENCH')}, 29077, 0, {sq(ev_json)}, {sq('board-audit')})\n"
    "RETURNING id, repo, scope, mission_id, level, verdict_by, gate_state;\n"
)
open("/root/tp-agent/work/m29077/verdict.sql", "w").write(sql)
print("SQL written, len=", len(sql))
print(sql[:400])
