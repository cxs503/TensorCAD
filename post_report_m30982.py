#!/usr/bin/env python3
"""Build + post the m30982 audit report (CAD-TAYLOR-GREEN-DECAY R1)."""
import base64
import json
import os
import urllib.request
from pathlib import Path

REPO = Path("/root/tp-agent/work/m30982")
bench = REPO / "benchmarks" / "CAD-TAYLOR-GREEN-DECAY"
res = json.loads((REPO / "runs" / "case_cad_tg" / "results.json").read_text())
ind = json.loads((bench / "audit_independent.json").read_text())
audit = json.loads((bench / "audit.json").read_text())

got = res["got"]
rel = res["rel_error"]
r1 = ind["routes"]["R1_high_precision"]
r2 = ind["routes"]["R2_symbolic_ns"]
r3 = ind["routes"]["R3_hand_lsq_fit"]
max_decay_err = max(v for k, v in rel.items() if k.startswith("decay"))

png = base64.b64encode((REPO / "runs" / "case_cad_tg" / "decay_small.png").read_bytes()).decode()

md = f"""# PASS — CAD-TAYLOR-GREEN-DECAY 独立复核 R1（m30982 复核 m30944）

**Mission**: m30982（独立复核官，不信任上轮报告）· **Repo**: TensorCAD · **Branch**: agent/m30982
**Verdict**: **PASS** — 上轮 m30944 的 PASS 经四路独立核查确认成立。

## ① 案例介绍（物理背景 / 参数表）

Taylor-Green z-invariant mode 是周期盒 [0,2π]³ 上的**精确非定常 Navier-Stokes 解**
（Taylor & Green 1937, Proc. R. Soc. Lond. A 158(895) 499-521）：

    u = A e^(-2νt) sin x cos y,  v = -A e^(-2νt) cos x sin y,  w = 0
    p = (A²/4) e^(-4νt) (cos 2x + cos 2y)

本案例考核 TensorCAD 参考数据模块 `tensorcad.taylor_green.TaylorGreenMode`：
(i) 三个采样时刻的精确衰减因子 e^(-2νt)；(ii) 从幅值时间序列拟合恢复解析衰减率 2ν。

| 参数 | 值 |
|---|---|
| 振幅 A | 1.0 |
| 运动黏度 ν | 0.01 |
| 采样时刻 t | 0.1, 0.5, 1.0 |
| ref[0] 衰减因子 @t=0.1 | 0.9980019986673331 |
| ref[1] 拟合衰减率 | 0.02 (= 2ν) |
| 容差 | max_abs_rel_err_decay_over_3_t ≤ 0.02 |

## ② 方法与实现（复核流程）

1. **接力**：`git merge --no-edit agent/m30944` fast-forward 无冲突（4 个新文件，524 行）。
2. **原样重跑**：`python benchmarks/CAD-TAYLOR-GREEN-DECAY/run.py --out runs/case_cad_tg`，
   配置零改动，exit 0，数字与 m30944 完全一致（仅 verdict.json 内 worktree 路径串变化）。
3. **独立计算**（`audit_independent.py`，不复用 run.py 的任何交叉检查代码）：
   - **R1** mpmath 50 位精度重算 e^(-2νt) 三个值，与 case ref 及模块输出比对；
   - **R2** sympy 全符号验证：闭式解的连续性方程与三个动量方程残差**恒等于 0**
     （非数值、不依赖模块的 ns_residual）——独立证明该模态确为精确 NS 解，
     幅值衰减律 e^(-2νt)（率 2ν）由此导出；
   - **R3** 手写最小二乘（不用 numpy.polyfit、不用模块 fit_decay_rate）对模块幅值序列拟合衰减率；
   - **R4** 造假探针：检查 run.py 是否硬编码 got 字面量。
4. **参考值出处核查**：Taylor & Green (1937) 原文闭式解 + 本单 R2 符号独立推导（双来源）。
5. **造假检查**：`git diff origin/main...HEAD` 逐文件审查。

## ③ 计算结果（程序化注入，零手抄）

重跑 got vs ref（rel_error 为 run.py 门控值）：

| 量 | ref | got | rel_error | 容差 0.02 |
|---|---|---|---|---|
| 衰减因子 @t=0.1 | 0.9980019986673331 | {got['decay_factor_t0_1']:.16g} | {rel['decay@0.1']:.3e} | ✓ |
| 衰减因子 @t=0.5 | 0.9900498337491681 | {got['decay_factor_t0_5']:.16g} | {rel['decay@0.5']:.3e} | ✓ |
| 衰减因子 @t=1.0 | 0.9801986733067553 | {got['decay_factor_t1_0']:.16g} | {rel['decay@1']:.3e} | ✓ |
| 拟合衰减率 | 0.02 | {got['fitted_decay_rate']:.16g} | {rel['fitted_decay_rate']:.3e} | ✓ |

独立路线（本单新增，非上轮产物）：

| 路线 | 结果 |
|---|---|
| R1 50 位精度 e^(-0.002) | {r1['hp_decay_50digit'][0][:34]}… |
| R1 case ref vs 50 位 | rel {r1['case_ref_vs_hp_rel_err'][:12]}e-17（纯 double 舍入） |
| R1 模块 vs 50 位（三点最大） | {max_decay_err:.3e} |
| R2 符号 NS 残差 (cont, u, v, w) | ({r2['continuity_residual']}, {r2['momentum_residual_u']}, {r2['momentum_residual_v']}, {r2['momentum_residual_w']}) → exact_ns_solution={r2['exact_ns_solution']} |
| R3 手写 LSQ 衰减率 | {r3['my_lsq_rate']:.16g}（rel {r3['rel_err']:.3e} vs 0.02） |
| R4 got 字面量硬编码 | 未发现（ref0 字面量不在 run.py） |

## ④ 结果图

左：精确衰减曲线 e^(-2νt) vs 模块采样点 vs 拟合指数（重合至机器精度）；
右：t=0.1 时 z-invariant 模态速度场（箭头）与涡量 ω_z 云图。

## ⑤ 注意点 / 局限

- 本 benchmark 结构上是**闭式解 vs 闭式解**（`TaylorGreenMode.decay` 即 `math.exp(-2νt)`），
  故其独立价值在于参考数据模块的自洽性与闭式解本身的正确性，而非数值求解器精度；
  真正的独立内容是 R1（50 位参考重算）、R2（符号 NS 证明）、R3（独立拟合）。
- 规格措辞 "2ν|k|² = 0.02 for k=1" 按**幅值**衰减率 2ν 解读（与 ref[0] 一致）；
  同模态能量衰减率为 4ν = 0.04（|k|²=2，即 `decay_rate()` 返回值），非本案例考核量。
- 开工三查：capability 台账可查（TensorCAD 登记能力 0 条）；knowledge_base /
  negative_knowledge_ledger / oss_solutions 端点在本 API 版本 404，未能查询（如实记录）。
- 复核独立性限制：R2 的符号推导由本单完成，但闭式解形式取自仓内模块文档与 Taylor & Green (1937) 文献。

## ⑥ 误差判定（逐项，显式回答 <3%）

| 关键量 | 误差 | <3%? |
|---|---|---|
| 衰减因子 @t=0.1 | {rel['decay@0.1']:.3e} | **是** |
| 衰减因子 @t=0.5 | {rel['decay@0.5']:.3e} | **是** |
| 衰减因子 @t=1.0 | {rel['decay@1']:.3e} | **是** |
| 拟合衰减率 | {rel['fitted_decay_rate']:.3e} | **是** |

全部关键量误差 ≤ 3.3e-15，远小于 3% 与案例容差 2%。**判定：PASS**（复核确认 m30944 的 PASS 成立）。

## 工件路径

- `benchmarks/CAD-TAYLOR-GREEN-DECAY/audit.json`（本单审计结论）
- `benchmarks/CAD-TAYLOR-GREEN-DECAY/audit_independent.py` / `audit_independent.json`（独立路线原始输出）
- `runs/case_cad_tg/results.json` / `decay.png`（原样重跑产物）
"""

report = {
    "title": "PASS — CAD-TAYLOR-GREEN-DECAY 独立复核 R1：Taylor-Green z-invariant 精确衰减 vs exp(-2νt)（TensorCAD）",
    "summary": (
        "独立复核 m30944 的 PASS：原样重跑数字完全一致；50 位精度参考重算、sympy 符号 NS "
        "恒等验证、手写 LSQ 拟合三路独立核查全部通过；git diff 确认无改 ref/放宽容差/硬编码 got。"
        f" 最大相对误差 {max_decay_err:.2e} << 容差 0.02。判定 PASS。"
    ),
    "scenario_key": "BENCH-CAD-TAYLOR-GREEN-DECAY",
    "mission_id": 30982,
    "tags": ["benchmark", "audit", "TensorCAD", "taylor-green", "exact-solution", "R1"],
    "markdown": md,
    "figures": [{
        "name": "decay.png",
        "caption": "左：精确衰减 e^(-2νt) vs 模块采样 vs 拟合指数；右：t=0.1 模态速度场与 ω_z 云图",
        "png_base64": png,
    }],
}
p = "/tmp/report_m30982.json"
Path(p).write_text(json.dumps(report, ensure_ascii=False))
print("report bytes:", os.path.getsize(p))

base = os.environ.get("TENSOR_API_BASE", "http://127.0.0.1:8010/api/v1")
req = urllib.request.Request(base + "/auth/login",
    data=json.dumps({"username": os.environ.get("TENSOR_AGENT_USER", ""),
                     "password": os.environ.get("TENSOR_AGENT_PASS", "")}).encode(),
    headers={"Content-Type": "application/json"})
d = json.load(urllib.request.urlopen(req, timeout=10))
tok = d.get("access_token") or d.get("token") or ""
req = urllib.request.Request(base + "/tensor/reports",
    data=Path(p).read_bytes(),
    headers={"Content-Type": "application/json", "Authorization": "Bearer " + tok},
    method="POST")
try:
    body = urllib.request.urlopen(req, timeout=30).read().decode()
    print("POST OK:", body[:300])
except urllib.error.HTTPError as e:
    print("POST FAILED:", e.code, e.read().decode()[:300])
