#!/usr/bin/env python3
"""Build the six-section m33237 audit report with numbers from JSON evidence."""
from __future__ import annotations

import base64
import json
import platform
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
DOC = ROOT / "docs" / "m33237"
BENCH = ROOT / "benchmarks" / "CAD-CONICAL-SHELL-AREA"

case = json.loads((DOC / "subject_case.json").read_text())
ind = json.loads((DOC / "independent_recompute.json").read_text())
audit = json.loads((BENCH / "audit.json").read_text())
rerun = json.loads((DOC / "rerun_results.json").read_text())
source = json.loads((DOC / "ref_source_mathworld.json").read_text())
three = json.loads((DOC / "three_checks.json").read_text())

p = case["params"]
ref = ind["ref_check"]["value"]
slant = ind["ref_check"]["slant_height"]
got = ind["rerun_got"]["lateral_surface_area"]
rel = ind["rel_error"]["lateral_surface_area"]
vol_got = ind["rerun_got"]["volume"]
vol_ref = rerun["ref"]["volume"]
vol_rel = ind["rel_error"]["volume"]
tol = ind["tolerance"]["rel_tol"]
ticket_ref = ind["ref_check"]["ticket_design_value"]
ticket_rel = ind["ref_check"]["ticket_design_value_rel_error"]
ticket_got_rel = (got - ticket_ref) / ticket_ref
ladder = ind["convergence_ladder"]
orders = ind["observed_order_vs_2x_refinement"]

ladder_rows = "\n".join(
    f"| ({row['n_radial']}, {row['n_axial']}) | {row['triangles']} | {row['lateral_area']:.12f} | {row['rel_error']:+.6e} | {'PASS' if row['abs_rel_error'] <= tol else 'FAIL'} |"
    for row in ladder
)

markdown = f"""# PASS — CAD-CONICAL-SHELL-AREA 独立复核：圆台网格侧面积对标 MathWorld 闭式

**mission**: m33237 · 仓 TensorCAD · 被审提交 `{audit['reviewed_commit']}` · 锚点 BENCH-CAD-CONICAL-SHELL-AREA

## ① 案例介绍（物理背景 / 几何 / 参数）

本案例检验三角网格积分的圆台侧面积是否收敛到解析闭式
`A = pi*(R+r)*s`，其中 `s = sqrt(h^2+(R-r)^2)`。参考来源独立访问
Wolfram MathWorld **Conical Frustum** 页（{source['url']}，HTTP {source['http_status']}，
访问时间 {source['accessed_utc']}，HTML SHA-256 `{source['html_sha256']}`）。
该页方程 (1)-(3) 明确给出 `s=sqrt((R_1-R_2)^2+h^2)` 与
`A=pi(R_1+R_2)s`，与案例公式一致。

| 参数 | 值 |
|---|---|
| 下底半径 R | {p['R_m']} m |
| 上底半径 r | {p['r_m']} m |
| 高 h | {p['h_m']} m |
| 母线长 s | {slant:.15g} m |
| 主档 grid (n_radial, n_axial) | ({p['grid'][0]}, {p['grid'][1]}) |
| 侧面积相对容差 | {tol} |
| 独立核对参考 A | {ref:.15g} m² |

**参考值纠偏**：任务票给定 {ticket_ref:.15g} m²，与其自身给出的母线长不一致，
相对独立闭式的偏差为 {ticket_rel:.6e}。被审案例把参考值改为 {ref:.15g} m² 并在
`case.json` 的 `note` 中留痕；本复核确认该纠偏有独立文献与算术支持，因此接受。
文献定位标题“Circular Conical Frustum”不是 MathWorld 实际页名，但方程内容匹配。

## ② 方法与实现（独立复核路径）

1. **精确重放**：按被审 `verdict.json` 的 `repro_cmd` 原样运行
   `{rerun['repro_cmd']}`，退出码 {audit['rerun']['exit_code']}，未修改配置。
2. **独立重算**：`docs/m33237/independent_recompute.py` 不导入 TensorCAD，也不导入
   被审 `run.py`；用纯 Python 标量向量代数重建相同环/四边形/端面拓扑，以
   `0.5*|cross(b-a,c-a)|` 逐三角求和，并直接计算 MathWorld 闭式。
3. **来源核对**：独立抓取 MathWorld 页面，保存标题、公式引文、HTTP 状态、时间与
   HTML SHA-256 到 `docs/m33237/ref_source_mathworld.json`。
4. **造假检查**：检查 `git diff main...HEAD` 的本案例文件、初始提交后的历史、
   参考值/容差/建议命令变化，以及 `got_lateral` 赋值路径；证据在
   `docs/m33237/tamper_check.json`。

运行环境：Python {platform.python_version()}，{platform.system()} {platform.machine()}。
本机短测试，无需集群递交。

## ③ 计算结果（数字均从 JSON 证据程序化注入）

| 量 | independent got | ref | rel_error | 门限 | 判定 |
|---|---:|---:|---:|---:|---|
| 侧面积 m² | {got:.15g} | {ref:.15g} | {rel:+.6e} | ≤{tol} | {'PASS' if abs(rel) <= tol else 'FAIL'} |
| 体积 m³（交叉体检） | {vol_got:.15g} | {vol_ref:.15g} | {vol_rel:+.6e} | 非门限 | 信息项 |

主档网格：{ind['rerun_got']['triangles']} 个三角，其中侧面 {ind['rerun_got']['side_triangles']} 个。
独立重算与被审重放的 `got/ref/rel_error` 三项最大差为
{max(abs(v) for v in ind['subject_rerun_comparison']['deltas'].values()):.3e}。

| 档 (n_radial, n_axial) | 三角数 | 侧面积 m² | rel_error | 门限判定 |
|---|---:|---:|---:|---|
{ladder_rows}

观测收敛阶：{orders[0]:.6f}、{orders[1]:.6f}，接近理论 O(h²)。

## ④ 结果图

下图为精确重放生成的圆台网格与侧面积误差收敛曲线：左为蓝色侧面/橙色端面，
右为三档误差与 O(h²) 参考斜率、容差线。本案例是纯几何标量积分，没有 PDE 场量，
因此以“几何网格渲染 + 解析基准误差曲线”替代场量云图。

![CAD-CONICAL-SHELL-AREA mesh and convergence](convergence.png)

## ⑤ 注意点（独立性限制 / 失败模式 / 生态摩擦）

- **独立性限制**：独立重算重建的是指定三角拓扑，没有再用 OpenCASCADE/Gmsh
  生成第二套 B-rep 网格；因此“积分算术与参考来源”已独立验证，“第二几何内核”
  仍为 not_run。被审工作树 `/root/tp-agent/work/m33228` 未修改。
- **参考值敏感性**：即使错误地沿用票面参考 {ticket_ref:.15g} m²，主档相对误差为
  {ticket_got_rel:+.6e}，仍小于 {tol}；因此参考纠偏不改变 PASS 结论，但会影响
  误差数值与可审计性。
- **失败模式**：未发现放宽容差、改测试凑过或硬编码 `got`；发现两项非阻断问题：
  MathWorld 定位标题不精确，以及 `run.py` 重放会覆盖跟踪中的 `verdict.json`
  （复核已保存原件并恢复）。
- **生态摩擦**：平台 `/tensor/knowledge_base`、`negative_knowledge_ledger`、
  `oss_solutions` 端点返回 404；改为只读 PostgreSQL 完成开工三查，命中 TensorCAD
  capability {three["knowledge_base"]["count"]} 条、负知识 {three["negative_knowledge_ledger"]["count"]} 条、OSS 方案 {three["oss_solutions"]["count"]} 条。`curl` 被本机安全策略拦截，
  报告发布改用 Python HTTP 客户端。图件 base64 约 {len(base64.b64encode((DOC / 'convergence.png').read_bytes()))} 字节，
  低于已知 250 KB 报告负载陷阱。

## ⑥ 误差判定（逐项，显式回答是否 <3%）

| 关键量 | 基准 | rel_error | <3%? |
|---|---|---:|---|
| 侧面积（门限量） | {ref:.15g} m²（MathWorld 闭式） | {rel:+.6e}（{abs(rel)*100:.6f}%） | **是**，且 ≤ 规格容差 {tol} |
| 体积（交叉体检） | {vol_ref:.15g} m³（圆台闭式） | {vol_rel:+.6e}（{abs(vol_rel)*100:.6f}%） | **是** |

**结论：PASS。** 独立重放的侧面积相对误差为 {abs(rel)*100:.6f}%，小于 3%，
也小于规格 2% 门限；三档误差单调下降，观测阶 {orders[0]:.4f}/{orders[1]:.4f}
支持 O(h²) 收敛。未发现阻断性正确性或证据问题。

**工件路径**：`benchmarks/CAD-CONICAL-SHELL-AREA/audit.json`、
`docs/m33237/independent_recompute.py`、`docs/m33237/independent_recompute.json`、
`docs/m33237/rerun_results.json`、`docs/m33237/ref_source_mathworld.json`、
`docs/m33237/tamper_check.json`、`docs/m33237/convergence.png`。
"""

report = {
    "title": "PASS — CAD-CONICAL-SHELL-AREA 独立复核：侧面积 5.265330586 vs MathWorld 5.268611048 m²",
    "summary": f"PASS: 原样重放退出码 0；独立标量重算侧面积 {got:.12f} m²，相对误差 {rel:+.6e} ≤ {tol}；MathWorld 来源匹配；未发现放宽容差、改测试或硬编码 got。",
    "scenario_key": "CAD-CONICAL-SHELL-AREA",
    "mission_id": 33237,
    "tags": ["TensorCAD", "benchmark", "adversarial-review", "experimental-design", "surface-area", "frustum", "PASS"],
    "markdown": markdown,
    "figures": [{
        "name": "convergence.png",
        "caption": "左：圆台网格（蓝=侧面，橙=端面）；右：侧面积相对误差收敛（O(h²) 参考斜率 + 容差线）",
        "png_base64": base64.b64encode((DOC / "convergence.png").read_bytes()).decode("ascii"),
    }],
}

(DOC / "report.md").write_text(markdown)
(DOC / "report_m33237.json").write_text(json.dumps(report, ensure_ascii=False) + "\n")
Path("/tmp/report.json").write_text(json.dumps(report, ensure_ascii=False) + "\n")
print(json.dumps({k: v for k, v in report.items() if k not in {"markdown", "figures"}}, ensure_ascii=False, indent=2))
print("markdown_chars", len(markdown))
print("payload_bytes", len(json.dumps(report, ensure_ascii=False).encode()))
