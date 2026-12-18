#!/usr/bin/env python3
"""Build + publish the m33005 paper-level report. All numbers injected from
verdict.json / results.json (zero hand-copy)."""
import base64
import json
import os
import urllib.request
from pathlib import Path

REPO = Path("/root/tp-agent/work/m33005")
BENCH = REPO / "benchmarks" / "CAD-SINE-SPINDLE-VOLUME-LADDER"
OUT = REPO / "runs" / "case_cad_sine_spindle_volume_ladder"

v = json.loads((BENCH / "verdict.json").read_text())
png = (OUT / "convergence.png").read_bytes()
png_b64 = base64.b64encode(png).decode()

d = v["diagnostic_snapped_tip"]
ref = v["ref"]["volume"]
tol = v["tolerance"]["rel_tol"]
raw = v["got"]["raw_case_as_specified"]

diag_got = d["got"]
diag_rel = d["rel_error"]

md = f"""# FAIL — CAD-SINE-SPINDLE-VOLUME-LADDER R1: 正弦纺锤回转体网格体积对标 pi，案例按规格无法建网（浮点 sin(pi) 船尾极点未塌缩），积分机制经诊断验证健康

**mission**: m33005 · round 1 · 仓 TensorCAD · 分支 agent/m33005

## ① 案例介绍（物理背景 / 几何 / 参数）

回转体（sine spindle）半径轮廓为超越函数 `r(x) = R·sin(πx/L)`，`L=2.0 m`，`R=1.0 m`。
两端 `r(0)=r(L)=0`（数学上），中部 `r(L/2)=R`。网格积分体积必须随
`[stations, segments]` 阶梯 `(16,32)→(32,64)→(64,128)` 单调收敛到闭式解：

    V = π·∫₀ᴸ R²sin²(πx/L)dx = π·R²·L/2 = π ≈ 3.141592653589793 m³

正弦轮廓非代数，故方位向内接多边形亏量在多项式半径案例未覆盖的曲面上度量。
容差：最细档 |rel_err| ≤ {tol}；单调性：|rel_err| 逐档递减（内接回转体，误差全负）。

| 参数 | 值 |
|---|---|
| L | 2.0 m |
| R | 1.0 m |
| ladder (stations, segments) | (16,32), (32,64), (64,128) |
| rel_tol（最细档体积） | {tol} |
| 参考值 V | π（闭式，代码内求值，非手抄） |

**参考值核对（流程 0）**：闭式 `π·R²·L/2` 代码内求值 = {ref!r}，与 case.json 注入值
一致到 0.0e+00；独立复合 Simpson 四路复算（2^20 面板，`π·r(x)²` 被积函数，与闭式
零共享代码）一致到 {v['ref']['provenance']['max_pairwise_rel_diff']:.1e}；无三角形
meridian 四路（200001 样本）一致到 {d['sectional_crosscheck']['rel_error']:.1e}。参考值无误。

## ② 方法与实现

复用 TensorCAD 现有能力（不另起炉灶）：`tensorcad.volume_xval.solid_of_revolution`
（余弦聚簇站位 × 方位段，极点靠顶点精确坐标去重塌缩）+ `volume_divergence`
（散度定理体积）+ `topology_report`（水密/流形审计）+ `volume_revolution_sectional`
（无三角形 meridian 四路交叉验证）。一键复现：

    python benchmarks/CAD-SINE-SPINDLE-VOLUME-LADDER/run.py --out runs/case_cad_sine_spindle_volume_ladder

## ③ 计算结果

**按规格（原始 r(x)=R·sin(πx/L)）：三档全部建网失败** —— `solid_of_revolution`
抛 `VolumeXvalError`（非水密）：

| 档 | 结果 |
|---|---|
| 16x32 | {raw['16x32']} |
| 32x64 | {raw['32x64']} |
| 64x128 | {raw['64x128']} |

**失败定位（diagnose_boundary.py）**：全部边界边位于 x=L（船尾）；`r(L)=sin(π)=
1.2246467991473532e-16 ≠ 0`（浮点），船尾端环半径非零 → 极点不塌缩 → 实体开口
（28/54/102 条边界边）。船首 `r(0)=0.0` 精确为零，塌缩正常。

**诊断变体（船尾 r<1e-12 m 吸附为 0；仅去除浮点伪影，体积变化 O(1e-32)）**：

| 档 (stations×segments) | 网格体积 m³ | rel_err | \\|rel_err\\| |
|---|---|---|---|
| 16x32 | {diag_got['16x32']['volume']:.10f} | {diag_rel['16x32']['volume']:+.6e} | {abs(diag_rel['16x32']['volume']):.6e} |
| 32x64 | {diag_got['32x64']['volume']:.10f} | {diag_rel['32x64']['volume']:+.6e} | {abs(diag_rel['32x64']['volume']):.6e} |
| 64x128 | {diag_got['64x128']['volume']:.10f} | {diag_rel['64x128']['volume']:+.6e} | {abs(diag_rel['64x128']['volume']):.6e} |

诊断变体：水密 ✓ 全档；误差全负 ✓；单调递减 ✓；观测收敛阶 {d['observed_order_volume']:.2f}
（二阶预期）；最细档 {d['finest_abs_rel_error']:.3e} ≤ {tol} ✓；无三角形四路交叉
{d['sectional_crosscheck']['rel_error']:+.1e} ✓。

## ④ 结果图

收敛曲线（诊断变体，|rel_err| vs 1/stations，含 O(h²) 参考斜率与容差线）：

![convergence](convergence.png)

无场量云图：按规格案例未产生任何网格（建网阶段失败），无场可画；诊断变体为
体积标量收敛问题，无空间场量。

## ⑤ 注意点（坑 / 局限 / 适用范围）

1. **求解器极点处理对浮点近零半径不鲁棒**：`solid_of_revolution` 的极点塌缩依赖
   顶点精确坐标去重，仅当端点半径**精确**为 0.0 时成立；`sin(π)` 的浮点值
   1.22e-16 使船尾环保持开口。docstring 声称 "r→0 端点自封闭、无扇面无接缝"
   对正弦类轮廓不成立。
2. 诊断吸附阈值 1e-12 m 比 O(1) 体尺寸低 12 个量级，只吞浮点伪影，不改几何。
3. 本单不修求解器（纪律）；FAIL 定位到 mesh_construction，积分机制健康。
4. 生态摩擦：任何"端点半径=超越函数在端点的浮点值"的回转体（sin、Gaussian 尾等）
   都会触发同一缺陷，影响面大于本案例。

## ⑥ 误差判定（关键量 vs 基准，逐项）

| 量 | 基准 | 按规格 got | 误差 | <3%? |
|---|---|---|---|---|
| 体积（最细档） | π | 无法建网（VolumeXvalError） | 不可测 | 否（不可测） |

**显式回答**：按规格案例体积误差**不可测**（建网失败），故不满足 <3%（也不满足
案例容差 2%）→ **FAIL**。诊断变体最细档误差 1.29e-3（0.129%）<3% ✓，证明积分
机制本身达标；FAIL 完全归因于 `solid_of_revolution` 极点处理缺陷。

**下一步建议（求解器侧，非本单）**：`solid_of_revolution` 建网前将
`r < eps·max(radii)`（如 eps=1e-12）的端点半径吸附为 0，或对端点环显式封顶；
修复后本案例预期直接 PASS（诊断数据已给出预期值）。

## 工件

- `benchmarks/CAD-SINE-SPINDLE-VOLUME-LADDER/`：case.json / run.py / verdict.json / README.md / diagnose_*.py
- `runs/case_cad_sine_spindle_volume_ladder/`：results.json / convergence.png
"""

report = {
    "title": "FAIL CAD-SINE-SPINDLE-VOLUME-LADDER R1: 正弦纺锤回转体体积对标 pi — 按规格建网失败（浮点 sin(pi) 船尾极点未塌缩），积分机制诊断健康",
    "summary": "FAIL：按规格 r(x)=R*sin(pi*x/L) 三档全部 VolumeXvalError（船尾 r(L)=sin(pi)=1.22e-16 非零，极点不塌缩，28/54/102 边界边全在 x=L）；诊断变体（r<1e-12 吸附 0）水密/全负/单调/O(h^2)/最细档 1.29e-3<=0.02，积分机制健康。FAIL 归因 solid_of_revolution 极点处理缺陷，非积分错误。",
    "scenario_key": "benchmark-validation",
    "mission_id": 33005,
    "tags": ["TensorCAD", "benchmark", "volume", "body-of-revolution", "honest-fail", "pole-handling"],
    "markdown": md,
    "figures": [
        {
            "name": "convergence.png",
            "caption": "诊断变体（船尾吸附）体积相对误差收敛：|rel_err| vs 1/stations，O(h^2) 参考斜率与 0.02 容差线；按规格案例无数据（建网失败）",
            "png_base64": png_b64,
        }
    ],
}

payload = json.dumps(report).encode()
print(f"payload size = {len(payload)} bytes")
assert len(payload) < 250_000, "payload too large (KNOWN_TRAPS: >250KB silent fail)"

base = os.environ["TENSOR_API_BASE"].rstrip("/")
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
    token = json.loads(resp.read())["access_token"]

post = urllib.request.Request(
    base + "/tensor/reports",
    data=payload,
    headers={
        "Authorization": f"Bearer {token}",
        "Content-Type": "application/json",
    },
    method="POST",
)
with urllib.request.urlopen(post, timeout=60) as resp:
    body = json.loads(resp.read())
    print("REPORT POSTED:", json.dumps(body, ensure_ascii=False)[:500])
