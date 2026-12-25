#!/usr/bin/env python3
import json
import requests

API_BASE = "http://127.0.0.1:8010/api/v1"
USER = "eco_admin"
PASS = "EcoTest!2026pass"

# Login
resp = requests.post(f"{API_BASE}/auth/login", json={"username": USER, "password": PASS})
token = resp.json()["access_token"]

# Post report
with open("/root/tp-agent/work/m35145/runs/report.json") as f:
    report = json.load(f)

resp = requests.post(
    f"{API_BASE}/tensor/reports",
    headers={"Authorization": f"Bearer {token}", "Content-Type": "application/json"},
    json=report
)
print(f"Status: {resp.status_code}")
print(f"Response: {resp.text}")
