#!/usr/bin/env python3
"""board-audit verdict for m17023 / FEAT-LBM-VERIFY-BENCH (task m29077).

Finding: m17023 (TensorCAD) was dispatched under anchor FEAT-LBM-VERIFY-BENCH
but RE-ANCHORED to elliptic_section (a different anchor) because the anchor
belongs to TensorLBM while m17023's worktree was TensorCAD. The anchor was
actually delivered by m8636 (TensorLBM, PR#1520). 0 benchmark cases are
registered for the anchor. => Grading m17023 against the anchor = L0.
"""
import json, psycopg2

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
    "external_anchor": "FEAT-LBM-VERIFY-BENCH (feature_ledger id=46, domain=lbm, status=in_progress). Acceptance: Young-Laplace>=3sigma err<5% or honest-FAIL+root cause; spurious current baseline table (grid x sigma); pytest fixation; consumption chain mapping >=5 oss_solutions id->tooling code. ACTUAL anchor delivery = m8636 (TensorLBM, PR#1520 merged, tests/benchmarks/test_mcmp_verify_bench.py 24+3 passed, benchmarks/mcmp_verify_bench.py). m17023 RE-ANCHORED to elliptic_section (TensorCAD, PR#371 merged) per its own result headline ('锚点核对后改做次优项...归仓错').",
    "discrepancy": "m17023 is registered under anchor FEAT-LBM-VERIFY-BENCH but did NOT deliver it; it re-anchored to elliptic_section (TensorCAD). The anchor was actually delivered by m8636 (TensorLBM). Grading m17023 against THIS anchor => L0 (documentation only; no LBM MCMP code/benchmark/results in m17023). m17023's real delivery (elliptic_section, a genuine L4-level TensorCAD feature) belongs to a DIFFERENT anchor and must be graded under its own slug, not this one. Do NOT close FEAT-LBM-VERIFY-BENCH on the strength of m17023."
}

sql = """
INSERT INTO tensor_maturity_verdicts (repo, scope, mission_id, level, evidence, verdict_by)
VALUES (%s, %s, %s, %s, %s, %s)
RETURNING id, repo, scope, mission_id, level, verdict_by, gate_state
"""
params = (
    "TensorCAD",
    "m17023 FEAT-LBM-VERIFY-BENCH",
    29077,
    0,
    json.dumps(evidence, ensure_ascii=False),
    "board-audit",
)

conn = psycopg2.connect(dbname="tensorplatform", user="postgres", host="/var/run/postgresql")
try:
    with conn:
        with conn.cursor() as cur:
            cur.execute(sql, params)
            row = cur.fetchone()
    print("INSERTED verdict:", row)
    # read back full evidence to confirm
    with conn.cursor() as cur:
        cur.execute("SELECT level, evidence->>'discrepancy' FROM tensor_maturity_verdicts WHERE repo=%s AND scope=%s AND verdict_by=%s",
                    ("TensorCAD", "m17023 FEAT-LBM-VERIFY-BENCH", "board-audit"))
        print("READBACK:", cur.fetchone())
finally:
    conn.close()
