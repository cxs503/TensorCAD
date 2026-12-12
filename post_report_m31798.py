import requests
import json
import base64
import os

api_base = os.environ.get('TENSOR_API_BASE', 'http://127.0.0.1:8010/api/v1')
user = 'eco_admin'
pass_ = 'EcoTest!2026pass'

# Login
login_url = f"{api_base}/auth/login"
resp = requests.post(login_url, json={"username": user, "password": pass_})
token = resp.json().get('access_token')
if not token:
    print(f"Login failed: {resp.text}")
    exit(1)

# Prepare report
report = {
    "title": "Benchmark Audit: CAD-GAUSS-BONNET-TOPO (m31798)",
    "summary": "Independent verification of Discrete Gauss-Bonnet theorem on Sphere and Torus. Results PASS with round-off level errors.",
    "scenario_key": "CAD-GAUSS-BONNET-TOPO",
    "mission_id": 31798,
    "tags": ["benchmark", "audit", "TensorCAD"],
    "markdown": open("docs/m31798/report.md").read(),
    "figures": []
}

# Add figure if exists
fig_path = "docs/m31798/convergence.png"
if os.path.exists(fig_path):
    with open(fig_path, "rb") as f:
        fig_b64 = base64.b64encode(f.read()).decode('utf-8')
        report["figures"].append({
            "name": "convergence.png",
            "caption": "Gauss-Bonnet convergence across resolutions",
            "png_base64": fig_b64
        })

# Post report
report_url = f"{api_base}/tensor/reports"
headers = {"Authorization": f"Bearer {token}", "Content-Type": "application/json"}
resp = requests.post(report_url, json=report, headers=headers)
print(f"Report posted: {resp.status_code}")
if resp.status_code != 200:
    print(resp.text)
