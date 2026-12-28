#!/usr/bin/env python3
import json, urllib.request, os

# Get token
token_url = 'http://127.0.0.1:8010/api/v1/auth/login'
token_data = json.dumps({'username': 'eco_admin', 'password': 'EcoTest!2026pass'}).encode()
req = urllib.request.Request(token_url, data=token_data, headers={'Content-Type': 'application/json'})
with urllib.request.urlopen(req) as resp:
    token = json.loads(resp.read())['access_token']

# Read report
with open('report_m35819.json', 'r') as f:
    report = json.load(f)

# Submit report
report_url = 'http://127.0.0.1:8010/api/v1/tensor/reports'
report_data = json.dumps(report).encode()
req = urllib.request.Request(report_url, data=report_data, headers={
    'Content-Type': 'application/json',
    'Authorization': f'Bearer {token}'
})
try:
    with urllib.request.urlopen(req) as resp:
        result = json.loads(resp.read())
        print('Report submitted:', result)
except urllib.error.HTTPError as e:
    print('Error:', e.code, e.read().decode())
