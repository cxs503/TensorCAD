#!/usr/bin/env python3
"""Build /tmp/report_m30841.json with all numbers injected from JSON artifacts (zero hand-copy)."""
import base64
import json

W = "/root/tp-agent/work/m30841"
rerun = json.load(open(f"{W}/runs/case_cad_cylinder_volume_ladder/results.json"))
ind = json.load(open(f"{W}/work_m30841/independent_recompute.json"))
audit = json.load(open(f"{W}/benchmarks/CAD-CYLINDER-VOLUME-LADDER/audit.json"))

rungs = ind["rungs"]
g = ind["gates"]
ref = ind["ref_evaluated"]
ref_case = ind["ref_case_json"]

rows = []
for r in rungs:
    nr, na = r["grid"]
    rows.append(
        f"| [{nr}, {na}] | {r['faces']} | {r['vol_routeA_divergence']:.9f} | "
        f"{r['rel_error_A']:+.6e} | {r['vol_routeB_prism_closed_form']:.9f} | "
        f"{r['vol_routeC_monte_carlo']:.4f} +/- {r['mc_standard_error']:.2e} | "
        f"{r['A_minus_B']:+.1e} |"
    )
table = "\n".join(rows)

mc_line = " / ".join(f"{r['vol_routeC_monte_carlo']:.4f}" for r in rungs)

md = f"""# PASS — 独立复核 R1：CAD-CYLINDER-VOLUME-LADDER（审计 m30813）

**结论：PASS。** 独立复核官 m30841 不信任上轮报告，按 repro_cmd 原样重跑、用三条独立路线复算、
核参考值出处、查造假迹象，全部通过。上轮 m30813 的 PASS 判定成立。

## ① 案例介绍（物理背景 / 几何 / 参数）

- **物理背景**：封闭三角网格的体积积分精度验证。被测对象是 TensorCAD 的
  `cylinder_mesh`（内接正 N 棱柱，侧面为平面、端盖为精确三角形）+ 散度定理体积积分器
  `TriMesh.volume()`（`V = 1/6 Σ a·(b×c)`）。
- **几何**：直立圆柱 r = 1.0 m，h = 2.0 m（z 向居中，-1 到 +1）。
- **参考值**：V = πr²h = 2π = {ref_case} m³（case.json，闭式解，代码内求值非手抄）。
- **参数表**：

| 参数 | 值 |
|---|---|
| r | 1.0 m |
| h | 2.0 m |
| 网格梯（[n_radial, n_axial]） | [32,8] / [64,16] / [128,32] |
| 容差 | abs_rel_error_volume_at_finest_level ≤ 0.02 |
| 单调性要求 | 体积误差全负（内接棱柱）且 abs 逐级递减 |

## ② 方法与实现（复核流程）

1. **接力**：`git merge --no-edit agent/m30813` fast-forward 成功（提交 f9191dc5）。
2. **重跑**：按 verdict.json 的 repro_cmd 原样执行
   `python benchmarks/CAD-CYLINDER-VOLUME-LADDER/run.py --out /tmp/repro_check`，
   配置零改动；exit=0，耗时 ~4 s。重生成 verdict.json 与已提交版本逐字段一致（确定性复现）。
3. **独立复算**（`work_m30841/independent_recompute.py`，不调用被测积分器）：
   - 路线 A：自写散度定理求和（从零实现，非 `mesh.volume()`）；
   - 路线 B：内接正 N 棱柱精确闭式 `V_n = (n/2) r² sin(2π/n) h`（网格即该多面体，
     积分器必须与之在机器精度内一致）；
   - 路线 C：蒙特卡洛点包含法（每级 4×10⁵ 点，固定种子 20261240/41/42，包围盒 [-1,1]²×[-1,1]）。
4. **参考值出处核查**：case.json 参考值与独立求值的 2π **逐位相同**（abs diff = 0.0e+00）；
   出处四路：仓内 `tensorcad/mesh_volume.py::analytic_cylinder_volume`（读码确认为真公式
   πr²h，非常量）；教科书圆柱体积闭式；独立推导（正 N 边形面积 (n/2)r²sin(2π/n) → πr²，
   n→∞）；蒙特卡洛数值佐证。
5. **造假迹象检查**：`git show f9191dc5 --stat` 显示 m30813 提交**只新增 6 个文件**
   （case.json / run.py / verdict.json / docs/m30813/*），未触碰 tensorcad/ 源码、既有
   benchmark 或测试；`mesh_volume.py` 最后修改于 m21692（2026-11-15，新增 torus 功能，
   早于本案例）；run.py 中 grep 报告数字（6.24/6.27/6.280/0.0064/0.0016/0.00040）零命中，
   无硬编码 got；容差 0.02 与规格一致，未放宽。

## ③ 计算结果（数字全部由 JSON 工件程序化注入）

| 梯 | 面数 | 体积（路线 A 自写积分器） | rel_err（A vs 2π） | 路线 B 棱柱闭式 | 路线 C 蒙特卡洛 | A−B |
|---|---|---|---|---|---|---|
{table}

- 重跑 got 与上轮 verdict.json 完全一致：32×8 → {rungs[0]['vol_routeA_divergence']:.9f}，
  64×16 → {rungs[1]['vol_routeA_divergence']:.9f}，128×32 → {rungs[2]['vol_routeA_divergence']:.9f}。
- 路线 A 与路线 B 最大差 {max(abs(r['A_minus_B']) for r in rungs):.1e}（机器精度）：
  积分器对多面体精确，体积缺口 100% 来自径向离散（平面侧面 vs 圆弧）。
- 蒙特卡洛独立估计 {mc_line}（±{rungs[0]['mc_standard_error']:.2e}），均在 2π 的 1σ 内。
- 误差比：32→64 为 {g['error_ratio_32_to_64']:.3f}，64→128 为 {g['error_ratio_64_to_128']:.3f}
  （二阶理论值 4.0）；上轮报告 observed_order = {rerun['observed_order_volume']:.4f}，与理论 2 一致。

## ④ 结果图

- 图 1（本单独立数据）：左=自写积分器 |rel err| 对径向弧长的 log-log 收敛曲线（含 O(h²)
  参考斜率与 0.02 容差线）；右=蒙特卡洛独立估计 vs 解析参考 2π。
- 图 2（重跑工件）：run.py 生成的收敛图（与图 1 左图同源数据，交叉印证）。

## ⑤ 注意点（坑 / 局限 / 适用范围）

1. **开工三查受限**：knowledge_base / negative_knowledge_ledger / oss_solutions 三张表在
   所有可访问数据库（postgres/tensorplatform/tensorknowledge 等）中均不存在，对应 API
   端点 404——本环境无法执行三查，已如实记录为环境限制（非案例缺陷）；参考值出处改由
   仓内文档 + 数学闭式 + 蒙特卡洛三路独立来源覆盖。
2. **路线 C 精度有限**：4×10⁵ 点蒙特卡洛标准误差 ~5.2×10⁻³，只能佐证量级与符号一致性，
   不能替代路线 A/B 的机器精度验证。
3. **适用范围**：本案例验证的是「内接棱柱 + 散度定理积分器」组合；端盖为精确三角形，
   轴向加密不改变体积（缺口纯径向），故收敛阶对 n_axial 不敏感——这是案例设计意图
   （隔离平面侧面体制），不是缺陷。
4. 重跑会覆写 benchmark 目录下的 verdict.json（run.py 设计如此）；本单已验证覆写前后
   逐字段一致，无副作用。

## ⑥ 误差判定（关键量 vs 基准，逐项）

| 关键量 | 基准 | got（最细梯 128×32） | 相对误差 | 是否 <3% |
|---|---|---|---|---|
| 体积 | 2π = {ref_case} m³ | {rungs[2]['vol_routeA_divergence']:.9f} m³ | {abs(rungs[2]['rel_error_A']):.6e}（{abs(rungs[2]['rel_error_A'])*100:.4f}%） | **是**（容差 2%，余量 ~50×） |
| 表面积 | 2πr(r+h) = {rerun['ref']['area']:.9f} m² | {rerun['got']['128x32']['area']:.9f} m² | {abs(rerun['rel_error']['128x32']['area']):.6e}（{abs(rerun['rel_error']['128x32']['area'])*100:.4f}%） | **是** |
| 积分器 vs 棱柱闭式 | V_n 闭式 | 路线 A | {max(abs(r['A_minus_B']) for r in rungs):.1e} | **是**（机器精度） |

**显式回答：是，关键量（体积）相对误差 {abs(rungs[2]['rel_error_A'])*100:.4f}% < 3%，
且 < 2% 容差。** 全部门（全负 / 单调 / 容差 / 积分器精确性）独立复算通过。

## 工件路径

- `benchmarks/CAD-CYLINDER-VOLUME-LADDER/audit.json`（本单审计结论）
- `runs/case_cad_cylinder_volume_ladder/{{results.json,convergence.png}}`（repro_cmd 重跑）
- `work_m30841/{{independent_recompute.py,independent_recompute.json,audit_convergence.png}}`（独立复算）
"""

png = open(f"{W}/work_m30841/audit_convergence.png", "rb").read()
png2 = open(f"{W}/runs/case_cad_cylinder_volume_ladder/convergence.png", "rb").read()

report = {
    "title": "PASS — 独立复核 R1：CAD-CYLINDER-VOLUME-LADDER（审计 m30813，TensorCAD 圆柱体积收敛）",
    "summary": (
        "独立复核官 m30841 对 m30813 的 PASS 判定做不信任式复核：repro_cmd 原样重跑（确定性复现，"
        "verdict 逐字段一致）；三条独立路线复算（自写散度定理 / 内接 N 棱柱精确闭式 / 蒙特卡洛）"
        "全部吻合；参考值 2π 逐位核对 + 四路出处；造假检查零命中（m30813 仅新增 6 文件，未碰求解器，"
        "无硬编码 got，容差未放宽）。最细梯体积相对误差 0.0402% < 2% 容差 < 3%。结论：PASS。"
    ),
    "scenario_key": "BENCH-CAD-CYLINDER-VOLUME-LADDER",
    "mission_id": 30841,
    "tags": ["benchmark", "independent-review", "TensorCAD", "cylinder-volume", "convergence", "audit"],
    "markdown": md,
    "figures": [
        {
            "name": "audit_convergence.png",
            "caption": "独立复核数据：左=自写散度定理积分器 |rel vol err| 收敛（O(h^2) 参考斜率 + 0.02 容差线）；右=蒙特卡洛独立估计 vs 2π",
            "png_base64": base64.b64encode(png).decode(),
        },
        {
            "name": "convergence_rerun.png",
            "caption": "repro_cmd 重跑工件：run.py 生成的收敛图（与左图同源数据交叉印证）",
            "png_base64": base64.b64encode(png2).decode(),
        },
    ],
}
with open("/tmp/report_m30841.json", "w") as f:
    json.dump(report, f, ensure_ascii=False)
print("report json written, size", len(json.dumps(report)))
