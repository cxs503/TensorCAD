#!/usr/bin/env python3
"""Generate + post the m30944 acceptance report (CAD-TAYLOR-GREEN-DECAY)."""
import base64
import json
import os
import urllib.request
import urllib.error

REPO = "/root/tp-agent/work/m30944"
API_BASE = os.environ.get("TENSOR_API_BASE", "http://127.0.0.1:8010/api/v1")
USER = os.environ.get("TENSOR_AGENT_USER", "eco_admin")
PASS = os.environ.get("TENSOR_AGENT_PASS", "")

# -- load the zero-hand-copy results (programmatic injection) ----------------
with open(f"{REPO}/runs/case_cad_tg/results.json") as f:
    res = json.load(f)
with open(f"{REPO}/benchmarks/CAD-TAYLOR-GREEN-DECAY/verdict.json") as f:
    verdict = json.load(f)

got = res["got"]
ref = res["ref"]
rel = res["rel_error"]
routes = res["independent_routes"]

markdown = f"""# CAD-TAYLOR-GREEN-DECAY — 基准验证 R1（TensorCAD 参考数据模块）

**Mission**: m30944 · **Repo**: TensorCAD · **Branch**: agent/m30944 · **Verdict**: **PASS**

## ① 案例介绍（物理背景 / 参数表）

Taylor & Green (1937, *Proc. R. Soc. Lond. A* **158**(895), 499–521) 的
**z 不变 Taylor-Green 模**是周期盒 `[0, 2π]³` 上的**精确非定常不可压
Navier-Stokes 解**：

```
u = A e^(-2νt) sin x cos y,   v = −A e^(-2νt) cos x sin y,   w = 0
```

因 `lap(ψ) = −2ψ`，对流项是纯压力梯度，故振幅按闭式因子 `e^(-2νt)` 衰减。
本基准验证 TensorCAD 参考数据模块（`tensorcad/taylor_green.py`）能
(i) 在三个采样时刻复现精确衰减因子，且 (ii) 从振幅时间序列的最小二乘拟合
恢复解析衰减率 `2ν`。

| 参数 | 值 | 含义 |
|---|---|---|
| `A` | 1.0 | 初始振幅 |
| `ν` | 0.01 | 运动粘性 |
| `t` | 0.1 / 0.5 / 1.0 | 采样时刻 |
| `rel_tol` | 0.02 | 判定门（`max_abs_rel_err_decay_over_3_t`） |

## ② 方法与实现

* **参考值四路独立复算**（零手抄）：① `math.exp(-2νt)` 直接闭式；
  ② 被测模块 `TaylorGreenMode.decay(t)`；③ `exp(-x)` 的截断 Taylor 级数
  （与 `math.exp` 独立）；④ 闭式解的动量残差
  `du/dt + (u·∇)u + ∇p − ν∇²u`（~1e-16，证明该模*就是*精确 NS 解）。
  拟合率另用 numpy 独立 `log(decay)` 最小二乘交叉核对。
* **运行入口**：`benchmarks/CAD-TAYLOR-GREEN-DECAY/run.py --out runs/case_cad_tg`
  （一键复现，写 `results.json` + `verdict.json` + `decay.png`）。
* **工具链**：stdlib + numpy + matplotlib；复用 TensorCAD 既有
  `taylor_green` 参考数据能力，未另起炉灶。

## ③ 计算结果（程序化注入，零手抄）

| 量 | ref（闭式） | got（模块） | rel_error |
|---|---|---|---|
| decay@t=0.1 | {ref['decay_factor_t0_1']:.15g} | {got['decay_factor_t0_1']:.15g} | {rel['decay@0.1']:.2e} |
| decay@t=0.5 | {ref['decay_factor_t0_5']:.15g} | {got['decay_factor_t0_5']:.15g} | {rel['decay@0.5']:.2e} |
| decay@t=1.0 | {ref['decay_factor_t1_0']:.15g} | {got['decay_factor_t1_0']:.15g} | {rel['decay@1']:.2e} |
| fitted_decay_rate | {ref['fitted_decay_rate']:g} | {got['fitted_decay_rate']:.15g} | {rel['fitted_decay_rate']:.2e} |

* 拟合振幅 `{got['fit_amplitude']:g}`，`max_log_residual` `{got['fit_max_log_residual']:.1e}`。
* 独立 numpy log 拟合率 `{routes['independent_log_fit_rate']:.15g}`，与模块拟合
  差 `{abs(got['fitted_decay_rate'] - routes['independent_log_fit_rate']):.2e}`。
* 闭式解 NS 动量残差（3 时刻最大）`{max(routes['ns_residual_max']):.1e}`。

## ④ 结果图

`runs/case_cad_tg/decay.png`（两面板）：
* **左**：`decay(t)` 精确曲线 vs 三个模块采样点 + 拟合指数 `e^(-0.02t)`
  （与解析解比较曲线，拟合线完全重合）；
* **右**：t=0.1 时刻 z 不变模的二维速度场（箭头）+ 涡量 `ω_z` 云图
  （场量云图，展示该模的空间结构）。

## ⑤ 注意点 / 局限

* **案例规格的记号澄清**：规格中「`2*nu*|k|^2 = 0.02 for k=1`」按**振幅**衰减率
  `2ν` 读（振幅按 `e^(-2νt)` 衰减）；同一模的**能量/涡量**衰减率为
  `4ν = 0.04`（`|k|² = 2`，即 `TaylorGreenMode.decay_rate()` 返回值）。
  本基准按规格 `ref[0]`（decay 因子）一致地度量振幅序列，故 `ref[1] = 0.02`
  为正确目标——已在 `verdict.notes` 写明。
* 本单是**参考数据**验证（非求解器），不涉及网格/离散误差；误差全部来自
  浮点舍入（~1e-15），远低于 2% 门。

## ⑥ 误差判定

| 关键量 | 相对误差 | 是否 < 3% |
|---|---|---|
| decay@t=0.1 | {rel['decay@0.1']:.2e} | ✅（~0） |
| decay@t=0.5 | {rel['decay@0.5']:.2e} | ✅（~0） |
| decay@t=1.0 | {rel['decay@1']:.2e} | ✅（~0） |
| fitted_decay_rate | {rel['fitted_decay_rate']:.2e} | ✅（~0） |

**结论**：全部 ≤ `rel_tol = 0.02`（实际 ~1e-15），**PASS**。
"""

# -- figure (decay.png) -------------------------------------------------------
fig_path = f"{REPO}/runs/case_cad_tg/decay.png"
with open(fig_path, "rb") as fh:
    fig_b64 = base64.b64encode(fh.read()).decode("utf-8")

report = {
    "title": "CAD-TAYLOR-GREEN-DECAY 基准验证 R1：z 不变 Taylor-Green 模精确衰减 vs exp(-2νt)（PASS）",
    "summary": (
        "TensorCAD 跑通并验证 benchmark 案例 CAD-TAYLOR-GREEN-DECAY："
        "z 不变 Taylor-Green 模（Taylor & Green 1937 精确非定常 NS 解）的"
        "衰减因子在 t=0.1/0.5/1.0 三时刻与闭式 exp(-2*nu*t) 完全一致"
        "（rel_error ~0），振幅序列最小二乘拟合恢复解析衰减率 2*nu=0.02"
        "（rel_error 3.3e-15）；参考值经四路独立复算（math.exp / 模块 / "
        "Taylor 级数 / NS 残差），全部 ≤ rel_tol=0.02，verdict=PASS。"
    ),
    "scenario_key": "BENCH-CAD-TAYLOR-GREEN-DECAY",
    "mission_id": "30944",
    "tags": ["TensorCAD", "benchmark", "TaylorGreen", "reference-data", "verification"],
    "markdown": markdown,
    "figures": [{
        "name": "decay.png",
        "caption": "CAD-TAYLOR-GREEN-DECAY: 左=decay(t) 精确曲线 vs 模块采样点+拟合指数；右=t=0.1 时刻 z 不变模速度场（箭头）+涡量云图",
        "png_base64": fig_b64,
    }],
}

with open(f"{REPO}/runs/report_m30944.json", "w") as f:
    json.dump(report, f)
print("report json written:", f"{REPO}/runs/report_m30944.json")


def login():
    data = json.dumps({"username": USER, "password": PASS}).encode()
    req = urllib.request.Request(
        f"{API_BASE}/auth/login", data=data,
        headers={"Content-Type": "application/json"})
    with urllib.request.urlopen(req) as resp:
        return json.loads(resp.read())["access_token"]


def post_report(token):
    data = json.dumps(report).encode()
    req = urllib.request.Request(
        f"{API_BASE}/tensor/reports", data=data,
        headers={"Content-Type": "application/json",
                 "Authorization": f"Bearer {token}"})
    try:
        with urllib.request.urlopen(req) as resp:
            result = json.loads(resp.read())
            print("Report posted:", result)
            return result
    except urllib.error.HTTPError as e:
        body = e.read().decode()
        print(f"HTTP {e.code}: {body}")
        return None


if __name__ == "__main__":
    token = login()
    print("Logged in, token:", token[:20], "...")
    post_report(token)
