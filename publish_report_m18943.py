#!/usr/bin/env python3
"""Publish paper-level board-audit report for m29554 (m18943 / GAP-CAD-T1-IGES-PIPE)."""
import json, os, urllib.request

BASE = os.environ["TENSOR_API_BASE"]
U = os.environ["TENSOR_AGENT_USER"]
P = os.environ["TENSOR_AGENT_PASS"]

# login
req = urllib.request.Request(BASE + "/auth/login",
    data=json.dumps({"username": U, "password": P}).encode(),
    headers={"Content-Type": "application/json"}, method="POST")
tok = json.load(urllib.request.urlopen(req))["access_token"]

md = open("/root/tp-agent/work/m29554/docs/board_audit_m18943.md").read()

summary = ("m18943 登记于锚点 GAP-CAD-T1-IGES-PIPE（TensorCAD），status=succeeded 但为 "
           "TP_AUTO_APPROVE_DEV_ACCEPTANCE 自动批准（fail_stage=budget_exhausted+forced_finish）。"
           "取证：head_commit=null、changed_files=[]、tensor_reports=0 行、tensor_benchmark_cases=0 行、"
           "oss_solutions=0 行、工作树已回收。其 headline 声称的 'entity 142/BPTR' 修复实由 "
           "m22574（32af7f0e）/m22381（702b2a73）于 2026-11-15/16 提交，非 m18943 之功。"
           "锚点真实交付（管道 CLI+库函数+15 测试绿）在 main，由一串其他 mission 完成。"
           "verdict id=1101 level=0 已落表，maturity_gate 将按判据方案复核（gate_level<=1 → 自动开返修）。")

report = {
    "title": "交差审计 m18943（GAP-CAD-T1-IGES-PIPE）：auto-approve 'succeeded' 实为零交付 → 判级 L0",
    "summary": summary,
    "scenario_key": "board_audit_m18943_gap_cad_t1_iges_pipe",
    "mission_id": 29554,
    "tags": ["board-audit", "GAP-CAD-T1-IGES-PIPE", "m18943", "maturity-verdict", "TensorCAD"],
    "markdown": md,
    "figures": [],
}

data = json.dumps(report).encode()
req = urllib.request.Request(BASE + "/tensor/reports", data=data,
    headers={"Content-Type": "application/json", "Authorization": f"Bearer {tok}"})
try:
    with urllib.request.urlopen(req) as resp:
        result = json.loads(resp.read())
        print("Report posted:", result)
except urllib.error.HTTPError as e:
    print("HTTP", e.code, e.read().decode()[:800])
