#!/usr/bin/env python3
"""Build + POST the m30815 benchmark report (credentials from env, never echoed)."""
import base64
import json
import os
import urllib.request

base = os.environ["TENSOR_API_BASE"].rstrip("/")

# -- login ---------------------------------------------------------------
login = urllib.request.Request(
    base + "/auth/login",
    data=json.dumps({
        "username": os.environ["TENSOR_AGENT_USER"],
        "password": os.environ["TENSOR_AGENT_PASS"],
    }).encode(),
    headers={"Content-Type": "application/json"},
    method="POST",
)
with urllib.request.urlopen(login, timeout=30) as resp:
    token = json.load(resp)["access_token"]

# -- figure (convergence.png, base64) -------------------------------------
fig_path = "/root/tp-agent/work/m30815/benchmarks/CAD-WIGLEY-WP-INERTIA-LADDER/convergence.png"
with open(fig_path, "rb") as fh:
    fig_b64 = base64.b64encode(fh.read()).decode("utf-8")

# -- report ---------------------------------------------------------------
report = {
    "title": "CAD-WIGLEY-WP-INERTIA-LADDER：Wigley 船体水线面惯性矩（I_T=4LB³/105, I_L=BL³/30）对精确有理闭式的三档分辨率单调收敛验证（PASS）",
    "summary": "TensorCAD 在经典 Wigley 船型（n=m=2, L=10 m, B=1.5 m, T=0.6 m）上验证网格积分横向/纵向水线面惯性矩对精确有理闭式（I_T=4·L·B³/105=1.2857142857142856 m⁴, I_L=B·L³/30=50.0 m⁴）的三档分辨率单调收敛：abs(rel_err) 3.645e-4→9.114e-5→2.279e-5（I_T）与 2.604e-4→6.510e-5→1.628e-5（I_L）逐档严格递减，最细档 (321×81) 相对误差 ~2e-5 远低于 2% 容差，观测收敛阶 ~4。参考值经三路独立核验（手推闭式 Beta 积分 + 独立复合 Simpson 求积 + 声明值）一致到 1e-15；二阶矩量（水线面惯性）为既有水静力阶梯（体积/面积/VCB）之上的高阶量，并直接决定初稳性半径 BM=I/∇（最细档 BM_T=0.321437 m vs 闭式 0.321429 m，rel err 2.6e-5）。复用 generate_wigley + compute_hydrostatics 现有能力，不另起炉灶。",
    "scenario_key": "BENCH-CAD-WIGLEY-WP-INERTIA-LADDER",
    "mission_id": "30815",
    "tags": ["TensorCAD", "Wigley", "waterplane-inertia", "second-moment", "BM", "benchmark", "convergence"],
    "markdown": open("/root/tp-agent/work/m30815/docs/m30815/CAD-WIGLEY-WP-INERTIA-LADDER_report.md").read(),
    "figures": [
        {
            "name": "convergence.png",
            "caption": "CAD-WIGLEY-WP-INERTIA-LADDER：Wigley 水线面惯性矩 |rel_err| vs 站数（log-log），I_T（蓝）与 I_L（红）三档实测点沿 ~O(h⁴) 斜率下降，最细档 2.28e-5 远低于 2% 容差线；右图为网格积分值 vs 精确闭式（I_T=1.285714… m⁴, I_L=50.0 m⁴）逐档逼近。",
            "png_base64": fig_b64,
        }
    ],
}

with open("/root/tp-agent/work/m30815/report_m30815.json", "w") as f:
    json.dump(report, f)

# -- POST ----------------------------------------------------------------
body = json.dumps(report).encode()
post = urllib.request.Request(
    base + "/tensor/reports",
    data=body,
    headers={
        "Authorization": "Bearer " + token,
        "Content-Type": "application/json",
    },
    method="POST",
)
with urllib.request.urlopen(post, timeout=60) as resp:
    out = resp.read().decode()
print("POST /tensor/reports ->", resp.status)
print(out[:500])
