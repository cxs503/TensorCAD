#!/usr/bin/env python3
"""Build + POST the m30761 benchmark report (credentials from env, never echoed)."""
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
fig_path = "/root/tp-agent/work/m30761/runs/case_cad_s60_bulb_ladder/convergence.png"
with open(fig_path, "rb") as fh:
    fig_b64 = base64.b64encode(fh.read()).decode("utf-8")

# -- report ---------------------------------------------------------------
report = {
    "title": "CAD-S60-BULB-VOLUME-LADDER：Series 60 球鼻艏（半椭球）网格体积 vs 闭式 (2/3)πab² —— 三档分辨率单调收敛验证（PASS）",
    "summary": "TensorCAD 在 Series 60 球鼻艏（半椭球，a=1.0 m, b=0.3 m，全浸没）上验证网格积分排水体积对闭式 (2/3)πab²=0.18849555921538758 m³ 的三档分辨率单调收敛：abs(rel_err) 1.5424%→0.3904%→0.0991% 逐档严格递减，最细档 (96×64, 12096 面) 相对误差 0.0991% 远低于 2% 容差，观测收敛阶 1.96（≈二阶）。参考值经四路独立复算（直接闭式/bulb_volume/series60_bulb/半椭球=全椭球之半）最大散布 1.5e-16；复用 build_bulb_mesh + check_closed_body 现有能力，水密/拓扑审计全绿。",
    "scenario_key": "BENCH-CAD-S60-BULB-VOLUME-LADDER",
    "mission_id": "30761",
    "tags": ["TensorCAD", "Series60", "bulb", "half-spheroid", "volume", "benchmark", "convergence"],
    "markdown": open("/root/tp-agent/work/m30761/docs/m30761/CAD-S60-BULB-VOLUME-LADDER_report.md").read(),
    "figures": [
        {
            "name": "convergence.png",
            "caption": "CAD-S60-BULB-VOLUME-LADDER：半椭球球鼻艏网格体积 |rel_err| vs 平均边长 h（log-log），三档实测点沿 O(h²) 参考斜率下降，最细档 0.0991% 远低于 2% 容差线。",
            "png_base64": fig_b64,
        }
    ],
}

with open(os.path.join(os.path.dirname(fig_path), "report_m30761.json"), "w") as f:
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
print("HTTP", resp.status)
print(out[:500])
