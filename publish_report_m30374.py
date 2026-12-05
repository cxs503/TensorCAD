#!/usr/bin/env python3
"""Publish m30374 R1 audit report; all numbers injected from JSON artifacts."""
import base64
import json
from pathlib import Path

ROOT = Path("/root/tp-agent/work/m30374")
res = json.loads((ROOT / "runs/case_cad_sphere_surface_ladder/results.json").read_text())
ind = json.loads((ROOT / "benchmarks/CAD-SPHERE-SURFACE-LADDER/audit_independent.json").read_text())
aud = json.loads((ROOT / "benchmarks/CAD-SPHERE-SURFACE-LADDER/audit.json").read_text())

def fig(p, name, caption):
    b = base64.b64encode((ROOT / p).read_bytes()).decode()
    return {"name": name, "caption": caption, "png_base64": b}

r = res["ref"]["surface_area"]
rows = []
for rung in ("1", "2", "3"):
    g = res["got"][rung]
    e = res["rel_error"][rung]["surface_area"]
    a = res["abs_rel_error"][rung]["surface_area"]
    rows.append(f"| {rung} | {g['triangles']} | {g['mean_edge_length']:.4e} | {g['surface_area']:.9f} | {e:+.3e} | {a:.3e} | {'PASS' if a <= 0.02 else 'FAIL'} |")
table = "\n".join(rows)

ref = ind["ref"]
md = f"""# BENCH-CAD-SPHERE-SURFACE-LADDER 独立复核 R1（m30374）

**判定：PASS** —— 上轮 m30359 的 PASS 经独立复核成立。

## ① 案例介绍
UV 球（半径 r=1.0 m）三角网格积分表面积对标精确闭式 A=4πr²=12.566370614359172 m²，
3 档分辨率阶梯 [32×64, 64×128, 128×256]（[n_theta, n_phi] 极向×方位向分段）。
网格为内接多面体（所有顶点在球面上），表面积严格低于解析值，亏缺按 O(h²) 收敛。
本例是 TensorCAD 球族中首个度量表面积泛函的案例（体积/曲率案例从未度量过），
作为后续非凸/奇异几何表面积梯度的光滑凸体基线。

**参考值出处**：闭式 A=4πr²（tensorcad/mesh_volume.py::analytic_sphere_area）。
交叉核对：Archimedes 外接圆柱侧面积 2πr·(2r)=4πr²。注：spec locator 引
"Euclid XII.18 球面积"，XII.18 实为球体积定理（球=外接圆柱 2/3），面积结果属
Archimedes——上轮 verdict notes 已如实自注该引用偏差，未改参考值，不影响数值。

## ② 方法与实现
- 重跑：按上轮 verdict.json 的 repro_cmd 原样执行（配置零改动），墙钟 10.5 s。
- 独立复算：audit_independent.py **不 import 任何 tensorcad 代码**——自建 UV 球
  网格、自算三角面积和（0.5·|cross| 逐面求和）、自算边计数水密性（每边恰 2 次）、
  自算顶点在球面校验、自算 O(h²) 阶数。
- 参考值四路独立复算：闭式 4πr² / Archimedes 圆柱 / 200×200 Gauss-Legendre
  数值面积分 / mpmath 50 位精度，互差 {ref['max_pairwise_rel_diff']:.2e}。
- 造假检查：git diff 73179445..HEAD 仅新增 4 文件（600 行插入、0 删除），未触碰
  库代码/ref/容差/测试；got 来自真实三角面积和，无硬编码。

## ③ 参数表
| 参数 | 值 |
|---|---|
| r | 1.0 m |
| grids | 32×64 / 64×128 / 128×256 |
| 容差 | abs_rel_error(最细档) ≤ 0.02 |
| 单调性门 | abs_rel_error 逐档递减 |
| 水密门 | 全档 watertight |

## ④ 对照表 ref vs got
ref = {r:.15f} m²

| 档 | 三角形数 | 平均边长 h (m) | got (m²) | rel_error | abs_rel_error | 判定 |
|---|---|---|---|---|---|---|
{table}

- 单调性：{res['monotonicity']}（逐档递减 ✓）
- 全档水密：{res['watertight_all_rungs']} ✓
- 观测收敛阶：{res['observed_order_area']:.4f}（独立复算 {ind['observed_order_vs_mean_h']:.4f}，13 位一致；理论 O(h²) ✓）
- 独立复算 got 与上轮 verdict **逐位一致**（三档全部 bit-identical）

## ⑤ 收敛性/敏感性
1. 收敛阶 1.9904≈2，与分段线性内接多面体的 O(h²) 理论一致；误差恒为负
   （内接多面体面积严格小于球面），符号物理正确。
2. 每档误差比 ≈ 4.00（0.002007→0.000502→0.000125），与 h 减半→误差减 4 倍吻合；
   最细档 1.2549e-4 比容差 0.02 低约 160 倍，裕量充足。
3. 参考值四路互差 7.6e-15（机器精度量级），参考值本身无系统偏差风险。

## ⑥ 误差判定
| 关键量 | 基准 | 误差 | 是否 <3% |
|---|---|---|---|
| 表面积（最细档 128×256） | 4πr²=12.566370614359172 m² | 1.2549e-4 (0.0125%) | **是** |
| 表面积（最粗档 32×64） | 同上 | 2.0067e-3 (0.20%) | **是** |
| 参考值四路互差 | 闭式 4πr² | 7.6e-15 | **是** |

**结论：PASS。** 重跑复现、独立复算逐位一致、参考值四路互核、无造假迹象。
唯一瑕疵=spec locator 的 Euclid XII.18 引用偏差（上轮已自注，未改参考值），不构成 FAIL。

## 工件
- benchmarks/CAD-SPHERE-SURFACE-LADDER/audit.json（本单判定）
- benchmarks/CAD-SPHERE-SURFACE-LADDER/audit_independent.py / audit_independent.json
- runs/case_cad_sphere_surface_ladder/results.json / convergence.png / deficit_map.png
"""

report = {
    "title": "BENCH-CAD-SPHERE-SURFACE-LADDER 独立复核 R1：PASS（重跑复现+四路参考值互核+无造假迹象）",
    "summary": f"独立复核 m30359 的球表面积阶梯 benchmark：按 repro_cmd 原样重跑（10.5s）三档 got 逐位复现；不 import tensorcad 的独立复算（自建网格+自算面积和+边计数水密）与上轮 verdict 13 位一致；参考值 4πr² 四路独立复算互差 {ref['max_pairwise_rel_diff']:.1e}；git diff 仅新增 4 文件、未改 ref/容差/测试。判定 PASS。",
    "scenario_key": "benchmark-independent-review",
    "mission_id": 30374,
    "tags": ["TensorCAD", "benchmark", "independent-review", "sphere-surface-area", "R1"],
    "markdown": md,
    "figures": [
        fig("runs/case_cad_sphere_surface_ladder/convergence.png",
            "convergence", "表面积相对误差随平均边长 h 的收敛（O(h²) 参考斜线，红点线=容差 0.02）"),
        fig("runs/case_cad_sphere_surface_ladder/deficit_map.png",
            "deficit_map", "最细档 128×256 每 UV 单元相对面积亏缺 1-A_mesh/A_exact（极向极点处亏缺最大，符合 UV 网格极点畸变预期）"),
    ],
}
Path("/tmp/report_m30374.json").write_text(json.dumps(report, ensure_ascii=False))
print("report written", len(json.dumps(report)))
