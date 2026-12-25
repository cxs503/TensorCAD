#!/usr/bin/env python3
import json
import os
import requests

API_BASE = os.environ.get("TENSOR_API_BASE", "http://127.0.0.1:8010/api/v1")
USER = os.environ.get("TENSOR_AGENT_USER", "eco_admin")
PASS = os.environ.get("TENSOR_AGENT_PASS", "EcoTest!2026pass")

# Login
login_url = f"{API_BASE}/login"
resp = requests.post(login_url, json={"username": USER, "password": PASS})
if resp.status_code != 200:
    print(f"Login failed: {resp.text}")
    exit(1)
token = resp.json().get("access_token")
if not token:
    print("No token in response")
    exit(1)

# Read report
with open("docs/m35158/report.md", "r") as f:
    markdown = f.read()

# Create payload
payload = {
    "title": "Benchmark Audit: CAD-ICECHANNEL-VOLUME-CONSERVATION (R3)",
    "summary": "Independent verification of ice-channel corridor volume conservation. Mesh volume conserves with plan volume to 3.21e-13 (tol 1e-06). PASS.",
    "scenario_key": "CAD-ICECHANNEL-VOLUME-CONSERVATION",
    "mission_id": 35158,
    "tags": ["benchmark", "CAD", "volume-conservation", "R3"],
    "markdown": markdown,
    "figures": []
}

# Publish report
report_url = f"{API_BASE}/tensor/reports"
headers = {"Authorization": f"Bearer {token}", "Content-Type": "application/json"}
resp = requests.post(report_url, json=payload, headers=headers)
if resp.status_code != 200:
    print(f"Report publish failed: {resp.text}")
    exit(1)
print(f"Report published successfully: {resp.json()}")
