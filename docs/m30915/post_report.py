#!/usr/bin/env python3
"""Post m30915 audit report to the tensor API (login + POST, no secrets in output)."""
import json
import os
import urllib.request

base = os.environ["TENSOR_API_BASE"]
user = os.environ["TENSOR_AGENT_USER"]
pw = os.environ["TENSOR_AGENT_PASS"]


def post(path, payload, token=None):
    req = urllib.request.Request(
        base + path,
        data=json.dumps(payload).encode(),
        headers={"Content-Type": "application/json"},
        method="POST",
    )
    if token:
        req.add_header("Authorization", "Bearer " + token)
    with urllib.request.urlopen(req, timeout=120) as r:
        return r.status, r.read().decode()


st, body = post("/auth/login", {"username": user, "password": pw})
tok = json.loads(body)["access_token"]
rep = json.load(open("/tmp/report_m30915.json"))
st2, body2 = post("/tensor/reports", rep, tok)
print("login:", st, "report:", st2, body2[:300])
