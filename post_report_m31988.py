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
    "title": "Independent Review R1: CAD-S60-TRANSOM-VOLUME (m31963) — PASS",
    "summary": "Independent rerun reproduces m31963 verdict bit-for-bit (321x81 V=6.264737, rel_err 0.56% < 2% tol); reference 6.3 m^3 = L*B*T*Cb verified from 4 independent sources; no tampering (only 3 benchmark files added); mesh volume is genuine divergence-theorem integration with monotonic convergence.",
    "scenario_key": "CAD-S60-TRANSOM-VOLUME",
    "mission_id": 31988,
    "tags": ["benchmark", "audit", "TensorCAD", "series60", "transom", "independent-review"],
    "markdown": open("docs/m31988/report.md").read(),
    "figures": []
}

# Add figure
fig_path = "benchmarks/CAD-S60-TRANSOM-VOLUME/audit_convergence.png"
if os.path.exists(fig_path):
    with open(fig_path, "rb") as f:
        fig_b64 = base64.b64encode(f.read()).decode('utf-8')
        report["figures"].append({
            "name": "audit_convergence.png",
            "caption": "Series 60 Cb=0.70 transom_ratio=0.15: mesh volume (divergence theorem) vs analytic closed form 6.3 m^3 across 3-rung grid ladder; relative error decreases monotonically (0.0232->0.0114->0.0056), finest rung 0.56% < 2% tolerance.",
            "png_base64": fig_b64
        })

# Post report
report_url = f"{api_base}/tensor/reports"
headers = {"Authorization": f"Bearer {token}", "Content-Type": "application/json"}
resp = requests.post(report_url, json=report, headers=headers)
print(f"Report posted: {resp.status_code}")
if resp.status_code != 200:
    print(resp.text)
else:
    print(resp.json())
