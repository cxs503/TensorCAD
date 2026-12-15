#!/usr/bin/env python3
"""Submit R2 benchmark report for m32320 (CAD-GIRDER-CIRCLE-CONVERGENCE)."""
import json
import urllib.request
import urllib.error
import os
import base64

api_base = os.environ.get("TENSOR_API_BASE", "http://127.0.0.1:8010/api/v1")
user = os.environ.get("TENSOR_AGENT_USER", "eco_admin")
passwd = os.environ.get("TENSOR_AGENT_PASS", "EcoTest!2026pass")

# Login
login_url = f"{api_base}/auth/login"
login_data = json.dumps({"username": user, "password": passwd}).encode()
req = urllib.request.Request(login_url, data=login_data, headers={"Content-Type": "application/json"}, method="POST")
with urllib.request.urlopen(req) as resp:
    token = json.loads(resp.read())["access_token"]
print("login ok")

# Read report
with open("benchmarks/CAD-GIRDER-CIRCLE-CONVERGENCE/report.md") as f:
    report_md = f.read()

# Read plot (R2)
plot_path = "runs/case_cad_girder_circle_convergence_r2/convergence_plot.png"
with open(plot_path, "rb") as f:
    plot_b64 = base64.b64encode(f.read()).decode()

# Build report payload (API schema: mission_id int, tags list, markdown top-level, figures list)
report = {
    "title": "Benchmark R2: CAD-GIRDER-CIRCLE-CONVERGENCE - PASS (m32320)",
    "summary": "PASS. TensorCAD 船体梁剖面模块计算的内接多边形惯性矩以 1/n^2 律收敛至解析值 I=pi*r^4/4=4*pi，1024 边形相对误差 1.255e-05（<2% 容差），收敛系数 13.159398 与解析 4*pi^2/3=13.159473 相对误差 5.6e-06。",
    "scenario_key": "CAD-GIRDER-CIRCLE-CONVERGENCE",
    "mission_id": 32320,
    "tags": ["benchmark", "TensorCAD", "girder", "convergence", "second-moment", "R2"],
    "markdown": report_md,
    "figures": [
        {
            "name": "convergence_plot",
            "caption": "Convergence of second moment (log-log, 1/n^2 law) and convergence coefficient C -> 4*pi^2/3",
            "png_base64": plot_b64
        }
    ]
}

# Submit
submit_url = f"{api_base}/tensor/reports"
submit_data = json.dumps(report).encode()
req = urllib.request.Request(submit_url, data=submit_data, headers={"Content-Type": "application/json", "Authorization": f"Bearer {token}"}, method="POST")
try:
    with urllib.request.urlopen(req) as resp:
        result = json.loads(resp.read())
        print(f"Report submitted: {result}")
except urllib.error.HTTPError as e:
    print(f"Submit failed: {e.code} {e.read()}")
