#!/usr/bin/env python3
import json
import requests

# Login
resp = requests.post("http://127.0.0.1:8010/api/v1/auth/login", json={
    "username": "eco_admin",
    "password": "EcoTest!2026pass"
})
token = resp.json()["access_token"]
print(f"Token obtained: {token[:50]}...")

# Submit report
with open("/root/tp-agent/work/m33327/report_m33327.json", "r") as f:
    report = json.load(f)

resp = requests.post(
    "http://127.0.0.1:8010/api/v1/tensor/reports",
    headers={"Authorization": f"Bearer {token}", "Content-Type": "application/json"},
    json=report
)
print(f"Status: {resp.status_code}")
print(f"Response: {resp.text[:500]}")
