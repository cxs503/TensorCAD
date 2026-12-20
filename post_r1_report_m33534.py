#!/usr/bin/env python3
"""Build and post the R1 independent-review report for CAD-SHELL-VOLUME-LADDER (m33534)."""
import base64
import json
import os
import urllib.request

api_base = os.environ.get("TENSOR_API_BASE", "http://127.0.0.1:8010/api/v1")
user = os.environ.get("TENSOR_AGENT_USER", "eco_admin")
passwd = os.environ.get("TENSOR_AGENT_PASS", "EcoTest!2026pass")

# login
req = urllib.request.Request(
    f"{api_base}/auth/login",
    data=json.dumps({"username": user, "password": passwd}).encode(),
    headers={"Content-Type": "application/json"},
    method="POST",
)
token = json.loads(urllib.request.urlopen(req).read())["access_token"]

png = open("runs/CAD-SHELL-VOLUME-LADDER/convergence.png", "rb").read()
png_b64 = base64.b64encode(png).decode()

markdown = """# R1 独立复核：CAD-SHELL-VOLUME-LADDER（Hollow shell material volume）

## ① 问题与参考值出处
**案例**：空心壳体材料体积——外减内体积。两个解析参考：
- **盒控制（精确）**：`V = 1^3 - (1-2*0.1)^3 = 0.488 m^3`（单位立方体，壁厚 0.1 m）。
- **球阶梯（二阶收敛）**：`V = (4*pi/3)*(1^3 - 0.8^3) = 2.0441296199357586 m^3`（R=1 m，t=0.2 m），三档网格 [12,6]/[24,12]/[48,24]。

**参考值独立复核**：本审计用闭式直接重算——盒 `1-0.8^3=0.488`（独立求值 0.4879999999999999，|差|=1.1e-16）；球 `(4*pi/3)*0.488=2.0441296199357586`（独立求值 2.044129619935758，|差|=4.4e-16）。两者与 case.json 一致到 1e-12。**仓内独立来源**：`docs/shelling.md`（GAP-CAD-011 验收判据文档）同表列出盒值 `0.488 = 1 - 0.8^3` 与球阶梯（12x6: 1.905196/2.044130/6.797%，24x12: 2.008892/2.044130/1.724%，48x24: 2.035288/2.044130/0.433%）——来源对得上。

## ② 方法与实现
- **接力**：`git merge --no-edit agent/m33527`（fast-forward，仅新增 3 文件）。
- **重跑**：`python benchmarks/CAD-SHELL-VOLUME-LADDER/run.py --out runs/CAD-SHELL-VOLUME-LADDER`（本地 3.6 s，配置零改动）。
- **方法**：`tensorcad.shell` 的面偏移——每三角面平面 `n·x=d` 内移 `d→d-t`，顶点用角加权最小二乘解 3x3 法方程；材料体积=外减内（散度定理）。
- **独立复核**：① 参考值闭式重算；② 对同一网格用独立四面体（散度定理）体积法重算外/内体积；③ 收敛性（单调+二阶比>3）与门限（max rel err ≤ 0.01）逐项核对；④ 造假检查 `git diff origin/main...HEAD`。

## ③ 参数表
| 参数 | 值 |
|---|---|
| box_edge / box_thickness | 1.0 m / 0.1 m |
| sphere_radius / sphere_thickness | 1.0 m / 0.2 m |
| 球网格（经×纬） | [12,6] / [24,12] / [48,24] |
| rel_tol | 0.01（max over box+最细球） |
| 门限 | 单调 + 二阶比>3 + 水密/边流形 |

## ④ 对照表（ref vs got + 误差）
| 量 | 解析 ref [m^3] | 重跑 got [m^3] | 相对误差 | 判定 |
|---|---|---|---|---|
| 盒材料体积 | 0.488 | 0.4880000000000154 | 3.19e-14 | ✅ 精确（舍入） |
| 球 rung1 (12x6) | 2.0441296199357586 | 1.9051959178631706 | 6.80e-02 | 粗档 |
| 球 rung2 (24x12) | 2.0441296199357586 | 2.008892286080449 | 1.72e-02 | 中档 |
| 球 rung3 (48x24) | 2.0441296199357586 | 2.035288247621593 | 4.33e-03 | ✅ <1% |
| **max（盒+最细球）** | — | — | **4.33e-03** | ✅ ≤ 0.01 |

独立四面体重算：外 4.158971436340973 vs 4.158971436341031（~6e-14）、内 2.12368318871943 vs 2.123683188719438（~8e-15）、材料 2.0352882476215433 vs 2.035288247621593（~5e-14）——全部到舍入级。

## ⑤ 收敛性与敏感性（≥2 点）
1. **单调性**：球误差 6.80e-02 → 1.72e-02 → 4.33e-03 严格递减。
2. **二阶收敛**：细化比 3.9428、3.9855（均>3，h→0 趋 4），观测阶 1.98、1.99——O(h^2)。内表面是真实面偏移（非缩放球），材料体积亏缺是几何效应，非数值假象。
3. **门限裕度**：最细档 4.33e-03 对 0.01 有 2.3 倍裕度；盒控制 3e-14 为纯舍入。

## ⑥ 失败模式与工件
- **失败模式**：若内表面用「缩放球」替代面偏移会得到错误体积（2.0296 vs 2.0353）——本审计已排除该混淆；参考值若转录错位会在 run.py 内 1e-12 检查处直接抛错。
- **工件**：`runs/CAD-SHELL-VOLUME-LADDER/{results.json,convergence.png}`、`benchmarks/CAD-SHELL-VOLUME-LADDER/{case.json,run.py,verdict.json,audit.json}`。
- **生态摩擦**：无（fast-forward 干净，重跑零配置改动，数字与上轮逐位一致）。

## 误差判定
关键量（盒+最细球材料体积）最大相对误差 **4.33e-03 < 1%**（且 <3%），参考值来源独立可查（docs/shelling.md + 闭式重算），无造假迹象。**Verdict: PASS**。
"""

report = {
    "title": "R1 独立复核 PASS：CAD-SHELL-VOLUME-LADDER 空心壳体材料体积（盒精确 3e-14，球 O(h^2) 阶梯，最细 4.3e-03<1%）",
    "summary": "独立复核 m33527 的 PASS 声明：fast-forward 接力后按 repro_cmd 重跑，数字与上轮逐位一致；参考值闭式重算+docs/shelling.md 双源核对；独立四面体体积法复现到舍入级；git diff 仅新增 3 文件无篡改。Verdict: PASS。",
    "scenario_key": "benchmark-independent-review",
    "mission_id": "33534",
    "tags": ["TensorCAD", "benchmark", "independent-review", "shell-volume", "R1"],
    "markdown": markdown,
    "figures": [
        {
            "name": "convergence.png",
            "caption": "球壳材料体积三档阶梯收敛：误差 6.80e-02→1.72e-02→4.33e-03 单调递减，观测阶 1.98/1.99（O(h^2)），最细档低于 1% 门限。",
            "png_base64": png_b64,
        }
    ],
}

req = urllib.request.Request(
    f"{api_base}/tensor/reports",
    data=json.dumps(report).encode(),
    headers={
        "Content-Type": "application/json",
        "Authorization": f"Bearer {token}",
    },
    method="POST",
)
try:
    resp = urllib.request.urlopen(req)
    print("POST /tensor/reports ->", resp.status, resp.read()[:300])
except urllib.error.HTTPError as e:
    print("POST failed:", e.code, e.read()[:500])
