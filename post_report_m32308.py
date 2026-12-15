#!/usr/bin/env python3
"""Post report for m32308."""
import json
import os
import sys
import urllib.request
import urllib.error

# Load report
with open('/tmp/report_m32308.json') as f:
    report = json.load(f)

# Get token
user = os.environ.get('TENSOR_AGENT_USER', 'eco_admin')
pass_ = os.environ.get('TENSOR_AGENT_PASS', '')
api_base = os.environ.get('TENSOR_API_BASE', 'http://127.0.0.1:8010/api/v1')

# Login
login_data = json.dumps({"user": user, "pass": pass_}).encode('utf-8')
login_req = urllib.request.Request(
    f"{api_base}/tensor/login",
    data=login_data,
    headers={"Content-Type": "application/json"}
)
try:
    with urllib.request.urlopen(login_req) as resp:
        token = json.loads(resp.read())['token']
except Exception as e:
    print(f"Login failed: {e}", file=sys.stderr)
    sys.exit(1)

# Post report
report_data = json.dumps(report).encode('utf-8')
report_req = urllib.request.Request(
    f"{api_base}/tensor/reports",
    data=report_data,
    headers={
        "Content-Type": "application/json",
        "Authorization": f"Bearer {token}"
    }
)
try:
    with urllib.request.urlopen(report_req) as resp:
        result = json.loads(resp.read())
        print(f"Report posted successfully: {result}")
except urllib.error.HTTPError as e:
    print(f"Report posting failed: {e.code} {e.read().decode()}", file=sys.stderr)
    sys.exit(1)
