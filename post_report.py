#!/usr/bin/env python3
"""Post report to Tensor API."""
import json
import os
import urllib.request
import urllib.error

API_BASE = os.environ.get("TENSOR_API_BASE", "http://127.0.0.1:8010/api/v1")
USER = os.environ.get("TENSOR_AGENT_USER", "eco_admin")
PASS = os.environ.get("TENSOR_AGENT_PASS", "EcoTest!2026pass")

# Login
login_url = f"{API_BASE}/auth/login"
login_data = json.dumps({"username": USER, "password": PASS}).encode('utf-8')
req = urllib.request.Request(login_url, data=login_data, headers={'Content-Type': 'application/json'})
try:
    with urllib.request.urlopen(req) as response:
        token = json.loads(response.read())['access_token']
except Exception as e:
    print(f"Login failed: {e}")
    exit(1)

# Post report
report_url = f"{API_BASE}/tensor/reports"
with open('/tmp/report.json') as f:
    report_data = f.read()

req = urllib.request.Request(report_url, data=report_data.encode('utf-8'), 
                             headers={'Authorization': f'Bearer {token}', 'Content-Type': 'application/json'})
try:
    with urllib.request.urlopen(req) as response:
        print(f"Report posted successfully: {response.read().decode('utf-8')}")
except urllib.error.HTTPError as e:
    print(f"Report post failed: {e.code} {e.read().decode('utf-8')}")
