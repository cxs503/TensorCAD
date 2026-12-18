#!/usr/bin/env python3
"""Publish the m33237 report and persist the API receipt."""
import json
import os
import urllib.request
from pathlib import Path

base = os.environ["TENSOR_API_BASE"].rstrip("/")
user = os.environ["TENSOR_AGENT_USER"]
pw = os.environ["TENSOR_AGENT_PASS"]


def post(path, payload, token=None):
    headers = {"Content-Type": "application/json"}
    if token:
        headers["Authorization"] = "Bearer " + token
    req = urllib.request.Request(base + path, data=json.dumps(payload).encode(), headers=headers, method="POST")
    with urllib.request.urlopen(req, timeout=60) as r:
        return json.load(r)


login = post("/auth/login", {"username": user, "password": pw})
token = login.get("access_token") or login.get("token") or ""
if not token:
    raise RuntimeError("login did not return an access token")
report = json.loads(Path("/tmp/report.json").read_text())
receipt = post("/tensor/reports", report, token)
Path("docs/m33237/report_post_response.json").write_text(json.dumps(receipt, ensure_ascii=False, indent=2) + "\n")
print(json.dumps(receipt, ensure_ascii=False, indent=2))
