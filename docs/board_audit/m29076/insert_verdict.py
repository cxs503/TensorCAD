#!/usr/bin/env python3
"""m29076 交差审计落表：m17058 FEAT-TK-KNOWLEDGE-ENGINE (TensorCAD)。

evidence 全部为本单实测指针（branch 提交号 / 文件:行号 / 实跑 rc / SQL 结果），零推断。
判级 L2：真代码 输入→计算→输出 + 41 测试全绿 + demo 可复现；不达 L3（无集成调用者+未合并）、
不达 L4（tensor_benchmark_cases 无案号 + 无平台报告 + 工作树 pruned）。

Run: python3 docs/board_audit/m29076/insert_verdict.py [--dry-run]
"""
from __future__ import annotations

import argparse
import json
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
EVIDENCE = ROOT / "docs/board_audit/m29076/audit_evidence.json"
REPO = "TensorCAD"
SCOPE = "m17058 FEAT-TK-KNOWLEDGE-ENGINE"
MISSION = 29076          # this board-audit task
LEVEL = 2                # independent functional implementation
BY = "board-audit"


def psql(sql: str) -> str:
    r = subprocess.run(["runuser", "-u", "postgres", "--", "psql", "-d", "tensorplatform",
                        "-tA", "-v", "ON_ERROR_STOP=1", "-c", sql],
                       capture_output=True, text=True)
    if r.returncode:
        raise SystemExit(f"psql failed: {r.stderr.strip()}")
    return r.stdout.strip()


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dry-run", action="store_true")
    a = ap.parse_args()
    ev = json.loads(EVIDENCE.read_text())
    ev_text = json.dumps(ev, ensure_ascii=False).replace("'", "''")
    sql = (
        "INSERT INTO tensor_maturity_verdicts (repo, scope, mission_id, level, evidence, verdict_by) "
        f"VALUES ('{REPO}', '{SCOPE}', {MISSION}, {LEVEL}, '{ev_text}'::jsonb, '{BY}') "
        "ON CONFLICT (repo, scope, verdict_by) DO UPDATE SET "
        f"mission_id={MISSION}, level={LEVEL}, evidence='{ev_text}'::jsonb, gate_state='pending', "
        "gate_note=NULL, gate_level=NULL, created_at=now() RETURNING id, repo, scope, level, "
        "gate_state, gate_level;"
    )
    if a.dry_run:
        print(sql[:600], "...")
        return 0
    print(psql(sql))
    print(psql("select id, repo, scope, mission_id, level, verdict_by, gate_state, "
               "jsonb_object_keys(evidence) from tensor_maturity_verdicts "
               f"where repo='{REPO}' and scope='{SCOPE}' and verdict_by='{BY}';"))
    return 0


if __name__ == "__main__":
    main()
