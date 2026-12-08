#!/usr/bin/env python3
"""Login + POST m30721 audit report (credentials from env, never echoed)."""
import json
import os
import urllib.request

base = os.environ["TENSOR_API_BASE"].rstrip("/")
login = urllib.request.Request(
    base + "/auth/login",
    data=json.dumps({
        "username": os.environ["TENSOR_AGENT_USER"],
        "password": os.environ["TENSOR_AGENT_PASS"],
    }).encode(),
    headers={"Content-Type": "application/json"},
    method="POST",
)
with urllib.request.urlopen(login, timeout=30) as resp:
    token = json.load(resp)["access_token"]

body = open("/tmp/report_m30721.json", "rb").read()
post = urllib.request.Request(
    base + "/tensor/reports",
    data=body,
    headers={
        "Authorization": "Bearer " + token,
        "Content-Type": "application/json",
    },
    method="POST",
)
with urllib.request.urlopen(post, timeout=60) as resp:
    out = resp.read().decode()
print("HTTP", resp.status)
print(out[:500])
