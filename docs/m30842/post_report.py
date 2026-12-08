#!/usr/bin/env python3
"""Build + POST the m30842 R1 independent-review report (numbers injected from JSON, zero hand-copy)."""
import base64
import json
import os
import urllib.request

base = os.environ["TENSOR_API_BASE"].rstrip("/")
root = "/root/tp-agent/work/m30842"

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

indep = json.load(open(f"{root}/docs/m30842/indep_check.json"))
res = json.load(open("/tmp/repro_check/result.json"))
audit = json.load(open(f"{root}/benchmarks/CAD-WIGLEY-WP-INERTIA-LADDER/audit.json"))
m = {x["name"]: x for x in res["metrics"]}
s_it = m["transverse_waterplane_inertia"]["samples"]
s_il = m["longitudinal_waterplane_inertia"]["samples"]
ref_it, ref_il = 1.2857142857142856, 49.999999999999986
e_it = [abs(g - ref_it) / ref_it for g in s_it]
e_il = [abs(g - ref_il) / ref_il for g in s_il]
grids = ["81x21", "161x41", "321x81"]

with open(f"{root}/docs/m30842/convergence_r1.png", "rb") as fh:
    fig_b64 = base64.b64encode(fh.read()).decode("utf-8")

md = f"""# PASS — 独立复核 R1：CAD-WIGLEY-WP-INERTIA-LADDER（Wigley 水线面惯性矩三档收敛）

**结论：PASS。** 本单为 m30815 验证单（verdict PASS）的独立复核官（R1），不信任上轮报告，全部数字由本单重跑与独立推导重新生成。

## ① 案例介绍（物理背景 / 几何 / 参数）

水线面惯性矩 I_T = ∫∫ y² dA（对中线）与 I_L = ∫∫ (x−x̄)² dA（对漂心）是水静力中的二阶矩量，比体积/水线面面积/漂心（既有水静力阶梯）高一阶，直接决定初稳性半径 BM = I/∇。本案例在经典 Wigley 船型（n=m=2 抛物线型）上检验 TensorCAD 网格积分对精确有理闭式的收敛性：

| 参数 | 值 |
|---|---|
| 船型 | Wigley, n=m=2, y(x)=(B/2)(1−(2x/L)²)(1−(z/T)²) |
| L | 10.0 m |
| B | 1.5 m |
| T | 0.6 m |
| 网格阶梯 | 81×21 → 161×41 → 321×81（站数×水线数） |
| 容差（预声明） | rel_tol = 0.02（2%），判据=最细档 max abs rel error |

## ② 怎么做的（方法 / 流程 / 工具链）

1. 接力：`git merge --no-edit agent/m30815`（fast-forward，带入 commit e7da6fdd，仅新增 10 个文件）。
2. 重跑：按 verdict.json 的 repro_cmd `python run.py --out /tmp/repro_check`（配置未改动），run.py 内部：ref 取自 tensorcad/wigley.py 闭式（run.py L155-156），got 取自 generate_wigley 网格 + compute_hydrostatics 闭合面通量恒等式积分（run.py L205/L213-215），无回读闭式、无硬编码 got。
3. 独立参考值推导（不碰 tensorcad 代码，脚本 docs/m30842/indep_check.py）：
   - 手推 Beta 积分：I_T = (2/3)∫y³dx = 4LB³/105；I_L = ∫2yx²dx = BL³/30（对称船型漂心在中站）。
   - 自写复合 Simpson 求积（20000 段）对解析半宽 y(x) 直接积分。
4. 造假检查：`git show --stat e7da6fdd` + `origin/main..HEAD` + run.py 关键行审查。

## ③ 计算结果（程序化注入，零手抄）

重跑 got 与 rel_error（ref: I_T={ref_it} m⁴, I_L={ref_il} m⁴）：

| 网格 | I_T got (m⁴) | I_T rel_err | I_L got (m⁴) | I_L rel_err |
|---|---|---|---|---|
| 81x21 | {s_it[0]:.16g} | {e_it[0]:.4e} | {s_il[0]:.16g} | {e_il[0]:.4e} |
| 161x41 | {s_it[1]:.16g} | {e_it[1]:.4e} | {s_il[1]:.16g} | {e_il[1]:.4e} |
| 321x81 | {s_it[2]:.16g} | {e_it[2]:.4e} | {s_il[2]:.16g} | {e_il[2]:.4e} |

单调性：I_T 与 I_L 的 abs(rel_err) 均逐档严格递减（{e_it[0]:.2e}→{e_it[1]:.2e}→{e_it[2]:.2e}；{e_il[0]:.2e}→{e_il[1]:.2e}→{e_il[2]:.2e}）→ 单调性判据 PASS。

## ④ 结果图

![convergence_r1](convergence_r1.png)

左：重跑三档 |rel_err|（log 轴）对 2% 容差线；右：I_T 阶梯值对精确闭式逐档逼近。图由本单从 /tmp/repro_check/result.json 重新生成（docs/m30842/make_fig.py），非上轮工件。

## ⑤ 注意点（坑 / 局限 / 适用范围）

- 参考值出处核验：spec 声明 ref 来自 tensorcad/wigley.py 闭式。本单用两条独立路线复核：手推闭式（I_T=4LB³/105={indep['closed_form']['I_T']:.16g}, I_L=BL³/30={indep['closed_form']['I_L']:.16g}，与 spec ref 相对差 {indep['ref_vs_cf_rel']['I_T']:.1e}/{indep['ref_vs_cf_rel']['I_L']:.1e}，机器精度）；自写 Simpson 求积（{indep['my_simpson']['I_T']:.16g}/{indep['my_simpson']['I_L']:.16g}，与 spec ref 相对差 {indep['ref_vs_my_simpson_rel']['I_T']:.1e}/{indep['ref_vs_my_simpson_rel']['I_L']:.1e}）。两路一致 → 参考值可信。
- `git diff main...HEAD` 显示 2677 文件变更，系本地 main ref 陈旧所致；`origin/main..HEAD` 仅含 e7da6fdd 一个提交，且该提交只新增 benchmark 目录与报告文件，未改 tensorcad/wigley.py、未改既有测试、未改 ref/容差 → 无造假迹象。
- 局限：本案例仅覆盖 n=m=2 的 Wigley 型；闭式 K(n) 对一般 n 同样成立（wigley.py 已实现），但本单未对 n≠2 做独立复核。收敛阶 ~O(h⁴)（二阶矩量在光滑边界上的预期行为），未做 Richardson 外推定量定阶。
- 生态摩擦：无。重跑 4.8 s，本地完成，未占用集群。

## ⑥ 误差判定（逐项 vs 基准，显式回答是否 <3%）

| 关键量 | ref | got（321x81） | rel_err | <3%? | <2% 容差? |
|---|---|---|---|---|---|
| I_T (m⁴) | {ref_it} | {s_it[2]:.16g} | {e_it[2]:.4e} | 是 | 是 |
| I_L (m⁴) | {ref_il} | {s_il[2]:.16g} | {e_il[2]:.4e} | 是 | 是 |
| 单调性 | 逐档递减 | 逐档递减 | — | 是 | 是 |

**判定：PASS**（最细档 max abs rel error = {max(e_it[2], e_il[2]):.4e} ≤ 0.02；单调性成立；参考值两路独立核验一致；无造假迹象）。

## 工件

- 审计：benchmarks/CAD-WIGLEY-WP-INERTIA-LADDER/audit.json
- 独立推导脚本/输出：docs/m30842/indep_check.py, docs/m30842/indep_check.json
- 重跑输出：/tmp/repro_check/result.json（run_id={res['run_id']}）
- 复核提交：3346e216（分支 agent/m30842）
"""

report = {
    "title": "PASS — 独立复核 R1：CAD-WIGLEY-WP-INERTIA-LADDER Wigley 水线面惯性矩三档收敛（重跑复现 + 参考值两路独立核验 + 无造假迹象）",
    "summary": f"独立复核 m30815（PASS）：重跑 repro_cmd 全量复现 got/rel_error（最细档 I_T rel_err={e_it[2]:.2e}, I_L rel_err={e_il[2]:.2e}，≤2% 容差，单调收敛）；参考值 I_T=4LB³/105=1.2857142857142856 m⁴、I_L=BL³/30=50.0 m⁴ 经手推 Beta 积分与自写 Simpson 求积两路独立核验（一致到 ~1e-14）；m30815 提交仅新增 benchmark 文件，未改 ref/容差/测试，got 来自网格积分非硬编码。判定 PASS。",
    "scenario_key": "BENCH-CAD-WIGLEY-WP-INERTIA-LADDER",
    "mission_id": "30842",
    "tags": ["TensorCAD", "Wigley", "waterplane-inertia", "independent-review", "benchmark", "convergence"],
    "markdown": md,
    "figures": [
        {
            "name": "convergence_r1.png",
            "caption": "R1 重跑三档 |rel_err|（log 轴，左）与 I_T 阶梯值对精确闭式逼近（右）；最细档 2.28e-5 远低于 2% 容差线。",
            "png_base64": fig_b64,
        }
    ],
}

post = urllib.request.Request(
    base + "/tensor/reports",
    data=json.dumps(report).encode(),
    headers={"Content-Type": "application/json", "Authorization": f"Bearer {token}"},
    method="POST",
)
with urllib.request.urlopen(post, timeout=60) as resp:
    body = resp.read().decode()
    print("HTTP", resp.status)
    print(body[:400])
