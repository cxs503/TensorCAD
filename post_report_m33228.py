#!/usr/bin/env python3
"""Build + publish the m33228 paper-level report. All numbers injected from
verdict.json / results.json (zero hand-copy)."""
import base64
import json
import os
import urllib.request
from pathlib import Path

REPO = Path("/root/tp-agent/work/m33228")
BENCH = REPO / "benchmarks" / "CAD-CONICAL-SHELL-AREA"
OUT = REPO / "runs" / "case_cad_conical_shell_area"

v = json.loads((BENCH / "verdict.json").read_text())
png = (OUT / "convergence.png").read_bytes()
png_b64 = base64.b64encode(png).decode()

ref = v["ref"]["lateral_surface_area"]
ref_int = v["ref"]["lateral_surface_area_via_integral"]
ref_cd = v["ref"]["lateral_surface_area_via_cone_difference"]
spec_ref = v["ref"]["spec_design_value"]
spec_err = v["ref"]["spec_design_value_rel_error"]
slant = v["ref"]["slant_height"]
ref_vol = v["ref"]["volume"]
tol = v["tolerance"]["rel_tol"]
got = v["got"]
rel = v["rel_error"]
rows = v["convergence_ladder"]
orders = v["observed_order_vs_2x_refinement"]
verdict = v["verdict"]

ladder_tbl = "\n".join(
    f"| ({r['n_radial']}, {r['n_axial']}) | {r['triangles']} | {r['lateral_area']:.9f} | {r['rel_error']:+.3e} | {'PASS' if abs(r['rel_error']) <= tol else 'FAIL'} |"
    for r in rows
)

md = f"""# {verdict} — CAD-CONICAL-SHELL-AREA R1: 圆台（conical frustum）网格积分侧面积对标 pi*(R+r)*s — 主档相对误差 {abs(rel['lateral_surface_area']):.2e} ≤ {tol}，参考值经三路独立复算修正（设计值偏差 {spec_err:.4%}）

**mission**: m33228 · round 1 · 仓 TensorCAD · 分支 agent/m33228 · 锚点 BENCH-CAD-CONICAL-SHELL-AREA

## ① 案例介绍（物理背景 / 几何 / 参数）

圆台（截锥）是回转体的基本 Regime：母线为直线（可展曲面），两端为不同半径的
圆盘。网格积分侧面积必须收敛到闭式

    A = pi*(R+r)*s,  s = sqrt(h^2 + (R-r)^2)

本案例度量三角剖分在**双分辨率**（周向 n_radial × 轴向 n_axial）下对可展曲面的
面积积分精度，并顺带用散度定理体积做交叉体检。

| 参数 | 值 |
|---|---|
| R（下底半径） | 1.0 m |
| r（上底半径） | 0.5 m |
| h（高） | 1.0 m |
| s（母线长） | {slant:.15g} m |
| grid (n_radial, n_axial) | (65, 33) |
| rel_tol（侧面积） | {tol} |
| 参考值 A | {ref:.15g} m²（闭式，代码内求值） |

**参考值核对（流程 0）**：规格设计值 {spec_ref} 经三路独立复算判定**有误**
（偏差 {spec_err:.4%}；规格中的母线长 {slant:.15g} 本身正确）：
① 闭式 pi*(R+r)*s = {ref:.15g}；② 200 万点曲面积分
int 2πρ(z)√(1+ρ′²)dz = {ref_int:.15g}；③ 大锥减小锥（顶点外推）=
{ref_cd:.15g}。三路互差 <1e-12，与 MathWorld "Circular Conical Frustum" 闭式一致。
**按任务规则 0，以核对值 {ref:.15g} 为门限参考**（原值→核对值已写入 verdict.notes）。

## ② 方法与实现

复用 TensorCAD 现有能力，不另起炉灶：

- 建网：`tensorcad.mesh_xval.TriMesh` + 与 `tensorcad.mesh_xval.cylinder` 完全同构的
  圆台建网（n_axial 层环 × n_radial 顶点，环半径随 z 从 R 线性插值到 r，
  四边形剖 2 三角，端面自中心顶点三角化，外法向）；
- 面积：`tensorcad.mesh_volume.triangle_area`（叉积面积和）；
- 侧面积选择：几何判据（端面三角三顶点共 z=const 平面，侧面不是），非索引约定；
- 体积交叉体检：`TriMesh.volume()`（散度定理）vs 闭式 V = πh/3·(R²+Rr+r²)；
- 收敛性：(33,17)→(65,33)→(129,65) 双分辨率同步加倍阶梯，观测收敛阶。

一键复现：

    python benchmarks/CAD-CONICAL-SHELL-AREA/run.py --out runs/case_cad_conical_shell_area

## ③ 计算结果（程序化注入零手抄）

**主档（规格 grid 65×33）**：

| 量 | got | ref | rel_error | 门限 | 判定 |
|---|---|---|---|---|---|
| 侧面积 m² | {got['lateral_surface_area']:.9f} | {ref:.9f} | {rel['lateral_surface_area']:+.3e} | ≤{tol} | {'PASS' if abs(rel['lateral_surface_area']) <= tol else 'FAIL'} |
| 总体积 m³（交叉体检） | {got['volume']:.9f} | {ref_vol:.9f} | {rel['volume']:+.3e} | —（非门限） | 信息项 |

网格：{got['triangles']} 三角（侧面 {got['side_triangles']}），墙钟 {got['wall_time_s']:.2f} s。

**收敛阶梯（双分辨率同步加倍）**：

| 档 (n_radial, n_axial) | 三角数 | 侧面积 m² | rel_error | 门限判定 |
|---|---|---|---|---|
{ladder_tbl}

观测收敛阶：{orders[0]:.2f}、{orders[1]:.2f}（理论 O(h²)=2，内接凸体多面体面积亏量全负，
与理论一致）。

## ④ 结果图

左：圆台网格（蓝=侧面，橙=端面，65×33 档）；右：侧面积相对误差随 n_radial 的
收敛曲线（灰虚线 O(h²) 参考斜率，红点线容差 {tol}）。
纯几何标量案例，无场量云图（无 PDE 场可画），以几何渲染+收敛曲线替代。

## ⑤ 注意点（坑 / 局限 / 适用范围）

1. **规格参考值有误**（{spec_ref} → {ref:.15g}，偏差 {spec_err:.4%}）：设计单把
   pi*(R+r)*s 的数值抄错（母线长抄对了）。若按原设计值做门限，本案例会给出
   +0.0915% 的"虚假误差"——仍在 2% 容差内不翻案，但已按规则 0 修正并留痕。
2. 侧面积选择用几何判据（端面共 z 平面）而非索引约定，对建网顺序改动免疫。
3. 网格为凸体内接多面体，面积亏量恒负；本结论适用于"顶点在曲面上"的三角剖分，
   不覆盖外插/中点剖分（误差符号与量级不同）。
4. 轴向 33 档比周向 65 档更细（轴向段 0.030 m < 周向弧 0.048–0.097 m），
   误差由周向弦化主导；若只加轴向分辨率，收敛会提前饱和。

## ⑥ 误差判定（逐项，显式回答是否 <3%）

| 关键量 | 基准 | rel_error | <3%? |
|---|---|---|---|
| 侧面积（门限量） | {ref:.15g}（闭式，三路复算） | {rel['lateral_surface_area']:+.3e}（{abs(rel['lateral_surface_area'])*100:.4f}%） | **是**（且 ≤ 规格容差 {tol}） |
| 体积（交叉体检） | {ref_vol:.15g}（闭式） | {rel['volume']:+.3e}（{abs(rel['volume'])*100:.4f}%） | **是** |

**结论：{verdict}。** 主档侧面积相对误差 {abs(rel['lateral_surface_area'])*100:.4f}%
≤ 容差 {tol}（亦 <3%），收敛阶 {orders[0]:.2f}/{orders[1]:.2f} ≈ 2 与理论一致，
参考值经三路独立复算修正后留痕。工件：benchmarks/CAD-CONICAL-SHELL-AREA/
（case.json + run.py + verdict.json）、runs/case_cad_conical_shell_area/
（results.json + convergence.png）。
"""

payload = {
    "title": f"{verdict} CAD-CONICAL-SHELL-AREA R1: 圆台网格积分侧面积对标 pi*(R+r)*s（参考值三路复算修正）",
    "summary": f"{verdict}: 主档(65x33)侧面积 {got['lateral_surface_area']:.9f} vs 核对参考 {ref:.9f} m^2, rel_err {rel['lateral_surface_area']:+.3e} <= {tol}; 收敛阶 {orders[0]:.2f}/{orders[1]:.2f}~O(h^2); 规格设计参考值偏差 {spec_err:.4%} 已按规则0修正留痕。",
    "scenario_key": "CAD-CONICAL-SHELL-AREA",
    "mission_id": 33228,
    "tags": ["TensorCAD", "benchmark", "geometry", "surface-area", "frustum", verdict],
    "markdown": md,
    "figures": [{
        "name": "convergence.png",
        "caption": "左：圆台网格（蓝=侧面，橙=端面）；右：侧面积相对误差收敛（O(h^2) 参考斜率 + 容差线）",
        "png_base64": png_b64,
    }],
}

out_json = REPO / "report_m33228.json"
out_json.write_text(json.dumps(payload, ensure_ascii=False))
print("report json bytes:", out_json.stat().st_size)

tok = json.loads(Path("/tmp/tok.json").read_text())["access_token"]
base = os.environ["TENSOR_API_BASE"]
req = urllib.request.Request(
    base + "/tensor/reports",
    data=json.dumps(payload, ensure_ascii=False).encode(),
    headers={"Authorization": "Bearer " + tok, "Content-Type": "application/json"},
    method="POST",
)
with urllib.request.urlopen(req, timeout=60) as r:
    body = r.read().decode()
    print("POST status:", r.status)
    print(body[:400])
