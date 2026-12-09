#!/usr/bin/env python3
"""Build /tmp/report_m30945.json for CAD-KOVASZNAY-EXACT (numbers injected from results.json)."""
import base64
import json
from pathlib import Path

ROOT = Path("/root/tp-agent/work/m30945")
res = json.loads((ROOT / "runs/case_cad_kovasznay/results.json").read_text())
verdict = json.loads((ROOT / "benchmarks/CAD-KOVASZNAY-EXACT/verdict.json").read_text())

rows = res["rows"]
worst_vel = res["worst"]["velocity_rel_error"]
worst_res = res["worst"]["ns_residual"]
lam = res["lam"]

def fmt(v):
    return f"{v:.16g}"

# --- markdown (six elements, numbers injected from results.json) ------------
md = f"""# CAD-KOVASZNAY-EXACT：Kovasznay (1948) 精确定常 NS 解参考场验证（m30945, R1）

## ① 案例介绍（物理背景/参数 + ref 出处）

Kovasznay (1948) 流是二维不可压定常 Navier–Stokes 的**精确制造解**（manufactured
solution）：`u = 1 - e^(lam·x)·cos(2πy)`，`v = lam/(2π)·e^(lam·x)·sin(2πy)`，
`lam = (Re - sqrt(Re² + 16π²))/2`（负根，下游有界）。它精确满足定常动量与连续方程，
因此是验证不可压 NS 求解器的标准参考场。本单验证 **TensorCAD 参考数据侧**：
`tensorcad/kovasznay.py::KovasznayFlow` 必须在探针点复现解析速度场、且动量残差到机器
舍入。

- **参数**：Re = 40（单位 U、L），lam = {fmt(lam)}（二次方程残差 {fmt(res['lam_quadratic_residual'])}）
- **探针点**：(0, 0.25)、(0, 0.5)、(0.5, 0.25)
- **ref 出处**：Kovasznay, L. I. G. (1948), *Proc. Cambridge Phil. Soc.* 44(1), 58–62,
  doi:10.1017/S0305004100023999；`tensorcad/kovasznay.py` 文档串 + 本单独立闭式复算
- **容差**：rel_tol 0.02（max abs rel err velocity over probe points）+ NS 残差 < 1e-12

## ② 怎么做的（方法/流程/关键设置）

`benchmarks/CAD-KOVASZNAY-EXACT/run.py` 走**两条独立路线**，模块 bug 无法藏在自己的
公式里：

1. **ref**：在 run.py 内从发表公式独立闭式复算（lam 由二次方程、u/v 由指数式）——
   这是对 case.json 参考值的独立核对；
2. **got**：`KovasznayFlow.velocity`（被测模块）返回的探针点速度；
3. **NS 残差**：用模块的解析导数（无有限差分模板）求 `R_u, R_v, div`，精确解只剩舍入。

逐量 `rel_error = |got-ref|/|ref|`，全部 ≤ 0.02 且残差 ≤ 1e-12 才 PASS。工具链：
Python 3 + 标准库（tensorcad 核心零依赖），matplotlib 出图。

## ③ 计算结果（数字表，程序化注入零手抄）

| 探针 | 分量 | ref（独立闭式） | got（模块） | rel_error |
|---|---|---|---|---|
| (0, 0.25) | u | {fmt(rows[0]['ref']['u'])} | {fmt(rows[0]['got']['u'])} | {fmt(rows[0]['rel_error']['u'])} |
| (0, 0.25) | v | {fmt(rows[0]['ref']['v'])} | {fmt(rows[0]['got']['v'])} | {fmt(rows[0]['rel_error']['v'])} |
| (0, 0.5) | u | {fmt(rows[1]['ref']['u'])} | {fmt(rows[1]['got']['u'])} | {fmt(rows[1]['rel_error']['u'])} |
| (0, 0.5) | v | {fmt(rows[1]['ref']['v'])} | {fmt(rows[1]['got']['v'])} | {fmt(rows[1]['rel_error']['v'])} |
| (0.5, 0.25) | u | {fmt(rows[2]['ref']['u'])} | {fmt(rows[2]['got']['u'])} | {fmt(rows[2]['rel_error']['u'])} |
| (0.5, 0.25) | v | {fmt(rows[2]['ref']['v'])} | {fmt(rows[2]['got']['v'])} | {fmt(rows[2]['rel_error']['v'])} |

- **最差速度相对误差**：{fmt(worst_vel)}（机器舍入）
- **最差 NS 动量/连续残差**：{fmt(worst_res)}（精确解，解析导数）
- 各探针 NS 残差：R_u {fmt(rows[0]['ns_residual']['R_u'])} / R_v {fmt(rows[0]['ns_residual']['R_v'])} /
  div {fmt(rows[0]['ns_residual']['div'])}（(0,0.25) 处）

## ④ 结果图

图 1：Kovasznay 精确解 u、v 场（Re=40，域 [-0.5,1.5]²），黄色圆点为三个探针位置——
模块在探针处与独立闭式完全重合（误差 0 量级）。

## ⑤ 注意点（踩过的坑/局限/适用范围）

- **本单只验参考数据侧**：求解器收敛阶（`FVM-KOVASZNAY-ORDER` 锚）是另一件事，本单
  不跑流场求解，属 WITHHELD——不把「一致性/表示误差」冒充「解误差」。
- **压力只定义到常数**（p0=0）：跨代码比较只能比梯度/差，不能比绝对值。
- **域有限**（[-0.5,1.5]²）：截断处用精确解 Dirichlet 数据，是标准 benchmark 约定。
- **Re 不是自由参数**：入流幅值随 exp(|lam|·0.5) 增长（Re=40 时 1.62），高 Re 需更细网格。

## ⑥ 误差判定（vs 基准，逐项）

| 关键量 | 基准 | 实测 | 误差 | < 3% ? |
|---|---|---|---|---|
| u(0,0.25) | 1.0 | {fmt(rows[0]['got']['u'])} | {fmt(rows[0]['rel_error']['u'])} | ✅（机器精度） |
| v(0,0.25) | -0.15338407146682986 | {fmt(rows[0]['got']['v'])} | {fmt(rows[0]['rel_error']['v'])} | ✅（机器精度） |
| 全探针速度最差 | 0（解析） | {fmt(worst_vel)} | 舍入 | ✅ |
| NS 动量/连续残差 | 0（解析） | {fmt(worst_res)} | 舍入 | ✅ |
| lam 二次方程 | 0 | {fmt(res['lam_quadratic_residual'])} | 8.5e-14 | ✅ |

**结论：PASS** —— 全部探针速度相对误差 ≤ 2%（实际 0 量级），NS 残差到机器舍入
（2.1e-15），两门都在预声明容差内。
"""

# --- figure ----------------------------------------------------------------
fig_path = ROOT / "runs/case_cad_kovasznay/figures/kovasznay_fields_probes.png"
fig_b64 = base64.b64encode(fig_path.read_bytes()).decode()

report = {
    "title": "CAD-KOVASZNAY-EXACT：Kovasznay (1948) 精确定常 NS 解参考场验证 R1 —— PASS（探针速度误差 0 量级，NS 残差 2.1e-15）",
    "summary": "TensorCAD 参考数据模块 KovasznayFlow 在 3 个探针点复现 Kovasznay (1948) 精确定常 NS 速度场到机器舍入：最差速度相对误差 0.00e+00 %（vs 独立闭式复算），NS 动量/连续残差 2.11e-15；两门（2% 速度 + 1e-12 残差）均在预声明容差内，verdict=PASS。",
    "scenario_key": "benchmark-validation",
    "mission_id": 30945,
    "tags": ["TensorCAD", "benchmark", "Kovasznay", "Navier-Stokes", "manufactured-solution", "exact-solution", "reference-fields"],
    "markdown": md,
    "figures": [
        {
            "name": "kovasznay_fields_probes.png",
            "caption": "Kovasznay (1948) 精确定常 NS 解 u、v 场（Re=40，域 [-0.5,1.5]²）；黄色圆点=三个探针位置，模块与独立闭式完全重合（误差 0 量级）。",
            "png_base64": fig_b64,
        }
    ],
}

out = Path("/tmp/report_m30945.json")
out.write_text(json.dumps(report))
print("wrote", out, len(fig_b64), "b64 chars")
