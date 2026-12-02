#!/usr/bin/env python3
"""board-audit verdict for m18943 / GAP-CAD-T1-IGES-PIPE (task m29554) — psql path.

Finding: m18943 (TensorCAD, round-2 of GAP-CAD-T1-IGES-PIPE after m18855
honest-FAIL) was auto-approved 'succeeded' (TP_AUTO_APPROVE_DEV_ACCEPTANCE)
but delivered NOTHING: head_commit=null, changed_files=[], no report
(tensor_reports=0), no benchmark (tensor_benchmark_cases=0), no oss_solutions
row, worktree pruned. Its headline ('entity 142 parameter-space curve
detection and UV-loop passthrough') was never committed by m18943; the same
fix was later committed by m22574 (32af7f0e) / m22381 (702b2a73) on
2026-11-15/16. => L0 (no substantive delivery).
"""
import json, subprocess

evidence = json.load(open("/root/tp-agent/work/m29554/artifacts/audit_m18943_evidence.json"))

def sq(s):
    return "'" + str(s).replace("'", "''") + "'"

ev_json = json.dumps(evidence, ensure_ascii=False)
sql = (
    "INSERT INTO tensor_maturity_verdicts (repo, scope, mission_id, level, evidence, verdict_by)\n"
    f"VALUES ({sq('TensorCAD')}, {sq('m18943 GAP-CAD-T1-IGES-PIPE')}, 29554, 0, {sq(ev_json)}, {sq('board-audit')})\n"
    "RETURNING id, repo, scope, mission_id, level, verdict_by, gate_state;\n"
)
open("/root/tp-agent/work/m29554/verdict_m18943.sql", "w").write(sql)

r = subprocess.run(["psql", "-U", "postgres", "-d", "tensorplatform",
                    "-h", "/var/run/postgresql", "-c", sql],
                    capture_output=True, text=True)
print("STDOUT:", r.stdout)
print("STDERR:", r.stderr[:500] if r.stderr else "")
print("RC:", r.returncode)

# read back
rb = subprocess.run(["psql", "-U", "postgres", "-d", "tensorplatform",
                     "-h", "/var/run/postgresql", "-tA", "-c",
                     "SELECT id, level, gate_state, evidence->>'discrepancy' FROM tensor_maturity_verdicts "
                     "WHERE repo='TensorCAD' AND scope='m18943 GAP-CAD-T1-IGES-PIPE' AND verdict_by='board-audit';"],
                    capture_output=True, text=True)
print("READBACK:", rb.stdout)
