#!/usr/bin/env python3
"""Post the m31790 report (CAD-GAUSS-BONNET-TOPO round-2 verification)."""
import json
import os
import urllib.request
import urllib.error

API_BASE = os.environ.get("TENSOR_API_BASE", "http://127.0.0.1:8010/api/v1")
USER = os.environ.get("TENSOR_AGENT_USER", "eco_admin")
PASS = os.environ.get("TENSOR_AGENT_PASS", "")

with open("/tmp/report_m31790.json") as f:
    payload = json.load(f)


def _login():
    req = urllib.request.Request(
        f"{API_BASE}/auth/login",
        data=json.dumps({"username": USER, "password": PASS}).encode(),
        headers={"Content-Type": "application/json"},
        method="POST",
    )
    with urllib.request.urlopen(req) as resp:
        return json.loads(resp.read())["access_token"]


token = _login()
req = urllib.request.Request(
    f"{API_BASE}/tensor/reports",
    data=json.dumps(payload).encode(),
    headers={"Content-Type": "application/json", "Authorization": f"Bearer {token}"},
    method="POST",
)
try:
    with urllib.request.urlopen(req) as resp:
        print("POST /tensor/reports ->", resp.status, resp.read()[:300])
except urllib.error.HTTPError as e:
    print("HTTPError", e.code, e.read()[:300])
