#!/usr/bin/env python3
import json
import urllib.request
import urllib.error
import os

api_base = os.environ.get("TENSOR_API_BASE", "http://127.0.0.1:8010/api/v1")
user = os.environ.get("TENSOR_AGENT_USER", "eco_admin")
passwd = os.environ.get("TENSOR_AGENT_PASS", "EcoTest!2026pass")

# Login
login_url = f"{api_base}/tensor/login"
login_data = json.dumps({"username": user, "password": passwd}).encode()
req = urllib.request.Request(login_url, data=login_data, headers={"Content-Type": "application/json"}, method="POST")
try:
    with urllib.request.urlopen(req) as resp:
        token = json.loads(resp.read())["token"]
        print(token)
except urllib.error.HTTPError as e:
    print(f"Login failed: {e.code} {e.read()}", flush=True)
