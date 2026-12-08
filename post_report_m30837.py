#!/usr/bin/env python3
"""Post the m30837 audit report to the platform (login + POST /tensor/reports)."""
import json
import os
import urllib.request

base = os.environ["TENSOR_API_BASE"].rstrip("/")
login = {
    "username": os.environ["TENSOR_AGENT_USER"],
    "password": os.environ["TENSOR_AGENT_PASS"],
}
req = urllib.request.Request(
    base + "/auth/login",
    data=json.dumps(login).encode(),
    headers={"Content-Type": "application/json"},
    method="POST",
)
with urllib.request.urlopen(req) as r:
    token = json.load(r)["access_token"]
if not token:
    raise SystemExit("login failed")

payload = open("/tmp/report.json", "rb").read()
req = urllib.request.Request(
    base + "/tensor/reports",
    data=payload,
    headers={
        "Authorization": "Bearer " + token,
        "Content-Type": "application/json",
    },
    method="POST",
)
with urllib.request.urlopen(req) as r:
    body = r.read().decode()
print("HTTP", r.status)
print(body[:800])
