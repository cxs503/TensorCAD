#!/usr/bin/env python3
"""m29076 交差审计：发布平台报告（tensor_reports）。"""
from __future__ import annotations

import json
import os
import urllib.request
from pathlib import Path

API_BASE = os.environ.get("TENSOR_API_BASE", "http://127.0.0.1:8010/api/v1")
USER = os.environ.get("TENSOR_AGENT_USER", "eco_admin")
PASS = os.environ.get("TENSOR_AGENT_PASS", "")
HERE = Path(__file__).resolve().parent


def login() -> str:
    data = json.dumps({"username": USER, "password": PASS}).encode()
    req = urllib.request.Request(f"{API_BASE}/auth/login", data=data,
                                 headers={"Content-Type": "application/json"})
    with urllib.request.urlopen(req, timeout=15) as resp:
        return json.loads(resp.read())["access_token"]


def main() -> None:
    md = (HERE / "audit_report.md").read_text(encoding="utf-8")
    payload = {
        "title": "m17058 交差审计：TensorCAD Knowledge Engine（FEAT-TK-KNOWLEDGE-ENGINE）—— 判级 L2",
        "summary": "三件套核验：41/41 测试实跑通过、xref 独立复算逐位一致（agreement_ratio=1.0 / rel_error=2.61e-10）、"
                    "repro_cmd 可执行；但交付物在未合并分支（agent/m17058 @ 88adf9bf，未入 main/未推远端）、"
                    "tensor_benchmark_cases 无本锚点案号、tensor_reports 无报告、工作树已 pruned → 判 L2（不达 L3/L4），"
                    "F1-F5 为返修项。",
        "scenario_key": "FEAT-TK-KNOWLEDGE-ENGINE",
        "mission_id": 29076,
        "tags": ["board-audit", "TensorCAD", "knowledge-engine", "maturity-verdict", "L2"],
        "markdown": md,
        "figures": [],
    }
    tok = login()
    req = urllib.request.Request(API_BASE.rstrip("/") + "/tensor/reports",
                                 data=json.dumps(payload).encode(), method="POST")
    req.add_header("Content-Type", "application/json")
    req.add_header("Authorization", "Bearer " + tok)
    with urllib.request.urlopen(req, timeout=120) as r:
        print("REPORT:", r.status, r.read().decode()[:400])


if __name__ == "__main__":
    main()
