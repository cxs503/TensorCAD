#!/usr/bin/env python3
"""Login + post the m31577 R1 report (receipt = proof)."""
import json
import os
import urllib.request

base = os.environ["TENSOR_API_BASE"]
user = os.environ["TENSOR_AGENT_USER"]
pw = os.environ["TENSOR_AGENT_PASS"]

req = urllib.request.Request(
    base + "/auth/login",
    data=json.dumps({"username": user, "password": pw}).encode(),
    headers={"Content-Type": "application/json"},
    method="POST",
)
with urllib.request.urlopen(req, timeout=30) as r:
    d = json.load(r)
    token = d.get("access_token") or d.get("token", "")
print("login ok, token_len", len(token))

body = open("/tmp/report.json", "rb").read()
req2 = urllib.request.Request(
    base + "/tensor/reports",
    data=body,
    headers={
        "Authorization": "Bearer " + token,
        "Content-Type": "application/json",
    },
    method="POST",
)
try:
    with urllib.request.urlopen(req2, timeout=60) as r:
        out = r.read().decode()
        print("POST status", r.status)
        print(out[:500])
except urllib.error.HTTPError as e:
    print("HTTPError", e.code)
    print(e.read().decode()[:500])
