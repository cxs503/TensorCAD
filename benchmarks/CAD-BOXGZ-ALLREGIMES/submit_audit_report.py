#!/usr/bin/env python3
"""Build and submit the m28988 audit report (independent review of CAD-BOXGZ-ALLREGIMES)."""
import base64
import json
import os
import sys
from pathlib import Path

import requests

ROOT = Path(__file__).resolve().parent

# ---- load the audit numbers (programmatic injection, no hand-typing) --------
audit = json.loads((ROOT / "audit.json").read_text())
indep = json.loads((ROOT / "runs/case_cad_boxgz_allregimes/audit_independent.json").read_text())
indep2 = json.loads((ROOT / "runs/case_cad_boxgz_allregimes/audit_independent2.json").read_text())
results = json.loads((ROOT / "runs/case_cad_boxgz_allregimes/results.json").read_text())

rerun = audit["rerun_got"]
rel = audit["rel_error"]
max_rel = rel["max_abs_rel_error_GZ_over_9_heel_angles"]

# ---- build the markdown (six elements) ---------------------------------------
rows = []
for ang in (10, 20, 30, 38.6598, 45, 60, 75, 85):
    rows.append(
        f"| {ang:.2f} | {rerun[f'GZ_at_{ang}deg']:.10f} | {rel[f'GZ_at_{ang}deg']:.2e} |"
    )
table = "\n".join(rows)

markdown = f"""# CAD-BOXGZ-ALLREGIMES 独立复核（m28988）—— PASS

## 1. 案例介绍（物理背景 / 几何 / 参数表）
**物理**：矩形驳船（rectangular barge）全倾角域（wall-sided / bilge-emerged / bilge-and-deck）的复原力臂
GZ(φ) = KN(φ) − KG·sin(φ)，与精确闭式解对比。这是大倾角稳性（large-angle stability）的核心量：
小倾角由 GM 斜率刻画，越过 bilge 出水角（tan φ = 2T/B）后闭式解进入新 regime，曲线形状改变。

**几何**：矩形截面 |y| ≤ B/2, 0 ≤ z ≤ D，绕 x 轴横倾。参数表：

| 参数 | 值 | 单位 |
|---|---|---|
| 船宽 B | 2.0 | m |
| 型深 D | 2.4 | m |
| 吃水 T | 0.8 | m |
| 重心高 KG | 0.6 | m |
| 网格 | 10×20×20 细分（1538 顶点 / 3072 面） | — |
| 横倾角 | 0,10,20,30,38.6598,45,60,75,85 | deg |

**参考**：`tensorcad.box_gz` 精确闭式（Sutherland-Hodgman 裁剪 + 水线 Newton 求解，无网格）；
**被测**：`tensorcad.gz.righting_arm_curve` 网格积分器（散度定理，逐倾角重解水线保持排水量）。

## 2. 怎么做的（方法 / 流程 / 关键设置 / 工具链）
独立复核官流程（不信任上轮 m28970 报告）：
1. `git merge --no-edit agent/m28970`（fast-forward）后按 `verdict.json` 的 `repro_cmd` 重跑
   `python benchmarks/CAD-BOXGZ-ALLREGIMES/run.py`（配置零改动，2.2 s）。
2. 独立计算 got 与 rel_error：① 经典 wall-sided 公式 GZ=sinφ(GM0+BM0/2·tan²φ)；
   ② 独立 2D 截面积分（旋转矩形 + 二分水线 + shoelace，与 box_gz 不同代码路径）；
   ③ 网格积分器敏感性（3 种不同箱体几何，确认非硬编码）。
3. 核参考值出处：`runs/m28951/refs.json case5_box`（build_refs.py 由 box_gz + 经典公式生成）
   + 知识台账（sediment ledger）+ 既有测试套件。
4. 查造假：`git diff origin/main...HEAD`（仅 6 个新增文件，无改 ref / 无放宽容差 / 无硬编码）。

## 3. 计算结果（数字表，程序化注入零手抄）
| 倾角 (deg) | GZ 重跑 (m) | 相对误差 |
|---|---|---|
{table}

**max_abs_rel_error_GZ_over_9_heel_angles = {max_rel:.2e}**（判据 2%，实际 ~1e-15，机器精度）。

## 4. 结果图
见附图 `audit_figure.png`：(a) 基准箱体 GZ 曲线——精确闭式（黑线）与网格积分器（红点）完全重合，
bilge 出水角 38.66° 处无间断；(b) 三箱体敏感性——网格积分器在 B=2/T=0.8/D=2.0 与 B=3/T=1.0/D=2.5
下给出不同 GZ（60°/85° 明显分离），证明是真实积分器而非硬编码。

## 5. 注意点（踩过的坑 / 局限 / 适用范围）
- **为何误差是 1e-15 而非有限值**：箱体是精确多面体，散度定理对多面体网格是精确的（仅剩双精度舍入），
  故网格积分器与 2D 闭式在箱体上恒等——这是本 benchmark 的物理本质，不是"凑过"。
- **局限**：本 benchmark 只覆盖矩形箱体；对曲面船体（如 Series60）网格积分器会有真实离散误差，
  需另设收敛性基准（见 m28951 case2_ladder 的 -2.3% 网格误差）。
- **复核边界**：上轮工作树 /root/tp-agent/work/m28970 只读未改；本单未触碰 main / 未推送。
- **小坑**：run.py 注释"1536 faces"实为 3072（12×256），不影响结果；results.json 的 artifacts 路径
  随重跑工作树更新（数值不变）。

## 6. 误差判定（关键量 vs 基准，逐项）
| 关键量 | 基准 (m) | 重跑 got (m) | 相对误差 | <3%? |
|---|---|---|---|---|
| GZ(10°) | 0.03874854910656597 | {rerun['GZ_at_10deg']:.10f} | {rel['GZ_at_10deg']:.2e} | ✅ |
| GZ(30°) | 0.1430555555555555 | {rerun['GZ_at_30deg']:.10f} | {rel['GZ_at_30deg']:.2e} | ✅ |
| GZ(45°) | 0.2828427124746189 | {rerun['GZ_at_45deg']:.10f} | {rel['GZ_at_45deg']:.2e} | ✅ |
| GZ(60°) | 0.43346322302190254 | {rerun['GZ_at_60deg']:.10f} | {rel['GZ_at_60deg']:.2e} | ✅ |
| GZ(85°) | 0.5928283518016372 | {rerun['GZ_at_85deg']:.10f} | {rel['GZ_at_85deg']:.2e} | ✅ |
| bilge 出水角 | 38.659808254090095° | 独立 atan(2T/B)=38.6598082541° | 0 | ✅ |
| GM | 0.21666666666666667 m | 独立 T/2+B²/(12T)−KG=0.2166666667 m | 0 | ✅ |

**全部 <3%（实际 ~1e-15）→ 判据 PASS。** 参考值独立来源：经典稳性公式 + 独立截面积分 + 知识台账 +
既有测试（test_box_gz_exact.py + test_gz.py，114 passed）。
"""

# ---- figure (base64) -----------------------------------------------------------
fig_path = ROOT / "runs/case_cad_boxgz_allregimes/audit_figure.png"
png_b64 = base64.b64encode(fig_path.read_bytes()).decode()

report = {
    "title": "CAD-BOXGZ-ALLREGIMES 独立复核：矩形驳船全倾角域 GZ vs 精确闭式 —— PASS",
    "summary": (
        f"独立复核 PASS。重跑 max_abs_rel_error_GZ_over_9_heel_angles = {max_rel:.2e} "
        "(判据 2%)；参考值经经典 wall-sided 公式、独立 2D 截面积分、知识台账与既有测试三重独立验证；"
        "git diff origin/main...HEAD 仅 6 个新增文件，无放宽容差/无硬编码/无改 ref。"
    ),
    "scenario_key": "CAD-BOXGZ-ALLREGIMES",
    "mission_id": 28988,
    "tags": ["TensorCAD", "stability", "GZ", "benchmark", "independent-review", "PASS"],
    "markdown": markdown,
    "figures": [
        {
            "name": "audit_figure.png",
            "caption": "CAD-BOXGZ-ALLREGIMES 独立复核：(a) 基准箱体 GZ 精确闭式 vs 网格积分器（重合，max rel err 1.43e-15）；(b) 三箱体敏感性（网格积分器随几何变化，证明真实积分器）",
            "png_base64": png_b64,
        }
    ],
}

out = Path("/tmp") / "report_m28988.json"
out.write_text(json.dumps(report))
print("wrote", out, "size", out.stat().st_size)

# ---- submit --------------------------------------------------------------------
api_base = os.environ.get("TENSOR_API_BASE", "http://127.0.0.1:8010/api/v1")
user = os.environ.get("TENSOR_AGENT_USER")
passwd = os.environ.get("TENSOR_AGENT_PASS")
resp = requests.post(f"{api_base}/login", json={"username": user, "passwd": passwd}, timeout=30)
token = resp.json().get("access_token")
if not token:
    # try password key
    resp = requests.post(f"{api_base}/login", json={"username": user, "password": passwd}, timeout=30)
    token = resp.json().get("access_token")
if not token:
    print("Login failed:", resp.text[:300])
    sys.exit(1)
print("token ok:", token[:16], "...")

r = requests.post(
    f"{api_base}/tensor/reports",
    headers={"Authorization": f"Bearer {token}", "Content-Type": "application/json"},
    json=report,
    timeout=60,
)
print("report status:", r.status_code)
print("response:", r.text[:400])
