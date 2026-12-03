#!/usr/bin/env python3
"""Publish paper-level board-audit report for m29699 (m29686 / GAP-CAD-B2-MESH-FORMAT-MATRIX)."""
import json
import os
import urllib.request

BASE = os.environ["TENSOR_API_BASE"]
U = os.environ["TENSOR_AGENT_USER"]
P = os.environ["TENSOR_AGENT_PASS"]

req = urllib.request.Request(
    BASE + "/auth/login",
    data=json.dumps({"username": U, "password": P}).encode(),
    headers={"Content-Type": "application/json"}, method="POST")
tok = json.load(urllib.request.urlopen(req))["access_token"]
print("logged in:", tok[:16] + "...")

report = json.load(open("/tmp/report_m29699.json"))
req = urllib.request.Request(
    BASE + "/tensor/reports",
    data=json.dumps(report).encode(),
    headers={"Content-Type": "application/json",
             "Authorization": f"Bearer {tok}"}, method="POST")
with urllib.request.urlopen(req) as resp:
    body = json.loads(resp.read())
print("posted:", json.dumps(body, ensure_ascii=False)[:400])
