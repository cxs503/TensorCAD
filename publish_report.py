#!/usr/bin/env python3
"""Publish paper-level board-audit report for m29077 (m17023 / FEAT-LBM-VERIFY-BENCH)."""
import base64, json, os, urllib.request

BASE = os.environ["TENSOR_API_BASE"]
U = os.environ["TENSOR_AGENT_USER"]
P = os.environ["TENSOR_AGENT_PASS"]

# login
req = urllib.request.Request(BASE + "/auth/login",
    data=json.dumps({"username": U, "password": P}).encode(),
    headers={"Content-Type": "application/json"}, method="POST")
tok = json.load(urllib.request.urlopen(req))["access_token"]

# figure
png = open("/root/tp-agent/work/m29077/artifacts/audit_m17023_figure.png", "rb").read()
b64 = base64.b64encode(png).decode()

md = """## ① 案例介绍（审计对象与锚点定义）

本单为**交差核验单**（非重做）。对象 = **m17023**，登记于锚点 **FEAT-LBM-VERIFY-BENCH**
（TensorLBM MCMP 校准与证伪基准工装），在 **TensorCAD** 仓执行，status=succeeded。

锚点定义（feature_ledger id=46，domain=lbm，status=in_progress）验收判据：
1. Young-Laplace ≥3σ 误差<5%（或 honest-FAIL+根因）；
2. spurious current 基线数字表（网格×σ 二维）；
3. pytest 固化；
4. 消费链映射表 ≥5 条 oss_solutions 条目 id→工装代码。

审计问题：m17023 的交付是否满足上述锚点验收判据？基准裁判 = `tensor_benchmark_cases`
（`anchor_slug='FEAT-LBM-VERIFY-BENCH'`），报告好看不算数。

## ② 怎么做的（取证方法与工具链）

| 取证项 | 来源 | 结果 |
|---|---|---|
| m17023 mission result | API `/tensor/missions/17023` | headline 自述「锚点核对后改做次优项…归仓错」 |
| m17023 报告 | tensor_reports id=16035 | 内容为 elliptic_section 复原力臂验证 |
| m17023 工作树 | /root/tp-agent/work/m17023 | **已回收，不存在** |
| 基准裁判 | psql `tensor_benchmark_cases` | **0 行**（该锚点无注册基准） |
| 锚点定义 | psql `feature_ledger` id=46 | 验收判据如上 |
| 真实锚点交付 | psql m8636（TensorLBM） | PR#1520 merged，tests/benchmarks/ 24+3 passed |
| m17023 实际交付复跑 | m29077 工作树 `pytest tests/test_elliptic_section.py` | **24 passed**（5.21 s） |

流程：读 mission result → 读报告 → 查基准裁判（0 行）→ 查锚点定义 → 查真实交付 m8636 →
在 m29077 工作树复跑 m17023 实际测试 → 判级 → 落表 `tensor_maturity_verdicts`。

## ③ 计算结果（程序化取证，零手抄）

| 检查项 | 数值 | 来源 |
|---|---:|---|
| 锚点基准案例数 | **0** 行 | tensor_benchmark_cases（psql as postgres） |
| m17023 状态 | succeeded | tensor_dev_missions |
| m17023 PR | #371 merged（TensorCAD） | mission result.pr_gate |
| m17023 实际测试（elliptic_section） | **24 passed** | m29077 工作树复跑 |
| m8636（真实锚点交付）PR | #1520 merged（TensorLBM） | m8636 result.pr_gate |
| m8636 测试 | 24 + 3(slow) passed | m8636 result.checks |
| 本单 verdict 级别 | **L0** | tensor_maturity_verdicts id=941 |

## ④ 结果图

本单为**纯审计/文档任务**，无场量云图、无与解析解/文献/基线的比较曲线——审计对象是
台账/mission 记录而非物理计算，故无场量图（理由已写明）。下图为审计摘要图：
左=锚点→mission 映射（谁真正交付了锚点），右=m17023 对锚点的验收三件套状态与判级。

## ⑤ 注意点（坑/局限/适用范围）

- m17023 工作树已回收，取证依赖 API/DB + 在 m29077 工作树复跑其实际测试。
- m17023 的 elliptic_section 工作是**真实**的（24 tests pass，PR#371 merged），但属于
  **另一个锚点**，应在其自身 slug 下判级，不能顶替 FEAT-LBM-VERIFY-BENCH。
- 锚点 FEAT-LBM-VERIFY-BENCH 实际由 **m8636（TensorLBM）** 交付；ledger evidence 字段
  已同时列出 m8636 与 TensorCAD#371。
- 本 verdict（L0）应触发 gate **reopened**（或认定锚点已由 m8636 交付），**不得**凭
  m17023 消账 FEAT-LBM-VERIFY-BENCH。

## ⑥ 误差判定

本单为审计单，无物理意义「关键量 vs 基准误差」。唯一裁判 `tensor_benchmark_cases` 对该
锚点 **0 行**，故 ref-vs-got 误差**不可计算**——这正是审计核心发现：m17023 交付不含
LBM MCMP 代码/基准/结果，锚点验收判据（Young-Laplace、spurious current 等）在 m17023
中**全部 ABSENT**。

**显式回答**：m17023 对锚点 FEAT-LBM-VERIFY-BENCH 的交付 = **honest-FAIL**（非数值误差，
而是交付范围错配：m17023 改锚到 elliptic_section，未交付本锚点）。不粉饰、不顶替。
"""

report = {
    "title": "交差审计 m29077：m17023 未交付锚点 FEAT-LBM-VERIFY-BENCH（改锚 elliptic_section），判 L0",
    "summary": "m17023(TensorCAD) 登记于锚点 FEAT-LBM-VERIFY-BENCH 但改锚到 elliptic_section；锚点基准案例 0 行，验收三件套对锚点全 ABSENT；真实锚点交付=m8636(TensorLBM,PR#1520)。verdict L0 落表(id=941)，不得凭 m17023 消账。",
    "scenario_key": "board-audit::m17023::feat-lbm-verify-bench",
    "mission_id": 29077,
    "tags": ["board-audit", "FEAT-LBM-VERIFY-BENCH", "m17023", "re-anchored", "L0"],
    "markdown": md,
    "figures": [{
        "name": "audit_m17023_figure.png",
        "caption": "审计摘要：左=锚点→mission 映射（m8636/TensorLBM 真实交付 vs m17023/TensorCAD 改锚）；右=m17023 对锚点验收三件套状态与 L0 判级。",
        "png_base64": b64,
    }],
}

body = json.dumps(report).encode()
req = urllib.request.Request(BASE + "/tensor/reports", data=body,
    headers={"Content-Type": "application/json", "Authorization": "Bearer " + tok}, method="POST")
resp = urllib.request.urlopen(req)
out = json.load(resp)
print("REPORT_PUBLISHED id=", out.get("id"), "status=", resp.status)
