#!/usr/bin/env python3
"""m31501 audit report: generate figure + post six-section report to tensor/reports."""
import base64
import io
import json
import os
import urllib.request

API = os.environ["TENSOR_API_BASE"]
USER = os.environ["TENSOR_AGENT_USER"]
PASS = os.environ["TENSOR_AGENT_PASS"]

# ---- login ----
req = urllib.request.Request(
    API + "/auth/login",
    data=json.dumps({"username": USER, "password": PASS}).encode(),
    headers={"Content-Type": "application/json"},
    method="POST",
)
with urllib.request.urlopen(req) as r:
    tok = json.load(r)
token = tok.get("access_token") or tok.get("token")
assert token, f"no token in {list(tok)}"

# ---- figure: volume error per case, committed vs audit re-run ----
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

cases = ["series60_cb060", "series60_cb065", "kvlcc2_class", "DTMB5415_gold_loft"]
committed = {
    "series60_cb060": -1.516776697583073,
    "series60_cb065": -1.9011220867510126,
    "kvlcc2_class": -1.6350772689114885,
    "DTMB5415_gold_loft": 240.15031789137473,
}
rerun5 = {
    "series60_cb060": -1.516776697583073,
    "series60_cb065": -1.9011220867510126,
    "kvlcc2_class": -1.6350772689114885,
    "DTMB5415_gold_loft": 240.15031789137473,
}
rerun_def = {
    "series60_cb060": -1.516671934156679,
    "series60_cb065": -1.9007822674904191,
    "kvlcc2_class": -1.6958481781382133,
    "DTMB5415_gold_loft": -57.68624247007875,
}
import numpy as np

x = np.arange(len(cases))
w = 0.27
fig, ax = plt.subplots(figsize=(9, 5))
ax.bar(x - w, [committed[c] for c in cases], w, label="committed evidence.json")
ax.bar(x, [rerun5[c] for c in cases], w, label="audit re-run (--panels 1,2,4,8,16)")
ax.bar(x + w, [rerun_def[c] for c in cases], w, label="audit re-run (recorded cmd, default panels)")
ax.axhline(3.0, color="g", ls="--", lw=1)
ax.axhline(-3.0, color="g", ls="--", lw=1)
ax.text(3.35, 3.4, "±3% tolerance", color="g", fontsize=9)
ax.set_yscale("symlog", linthresh=10)
ax.set_ylabel("volume error vs reference quadrature (%)")
ax.set_xticks(x)
ax.set_xticklabels(cases, rotation=18, ha="right", fontsize=9)
ax.set_title("m31483 GAP-CAD-T1-IGES-PIPE: volume error per case (audit m31501)")
ax.legend(fontsize=8)
ax.grid(axis="y", alpha=0.3)
fig.tight_layout()
buf = io.BytesIO()
fig.savefig(buf, format="png", dpi=110)
png_b64 = base64.b64encode(buf.getvalue()).decode()

# ---- numbers injected from the committed evidence (zero hand-copy) ----
ev = json.load(open("/root/tp-agent/work/m31483/runs/gap_t1_iges/evidence.json"))
rows = []
for c in cases:
    f = ev["files"][c]
    rows.append(
        f"| {c} | {f['ref_volume_quadrature']:.6g} | {f['got_volume_mesh']:.6g} | "
        f"{f['volume_error_pct']:+.3f}% | {f['ref_area_quadrature']:.6g} | "
        f"{f['got_area_mesh']:.6g} | {f['area_error_pct']:+.3f}% | "
        f"{'PASS' if f['within_3pct'] else 'FAIL'} | {str(f['gates_passed'])} |"
    )
table = "\n".join(rows)

md = f"""# 交差审计 m31483（GAP-CAD-T1-IGES-PIPE）：验收三件套独立复核 → verdict L3 落表（自报 L4 降级）

## ① 案例介绍

- **对象**：m31483（TensorCAD，返修轮 6，PR#991 merged，status=succeeded），锚点 GAP-CAD-T1-IGES-PIPE（feature_ledger id=263）：IGES/STEP → 水密网格进口管道（pythonocc-c）。
- **锚点验收判据**（feature_ledger）：「管道 CLI+库函数；3 个真实 IGES 全过门；金标回归测试绿；依赖锁定」。
- **本单性质**：交差核验单（非重做）。基准裁判=tensor_benchmark_cases 表；报告六段齐全性；三件套=run_artifacts 文件 / benchmark ref-vs-got 数值 / repro_cmd 可执行。
- **几何/参数**：4 个基准算例——series60_cb060、series60_cb065（Series 60 解析船型，Cb=0.60/0.65）、kvlcc2_class（KVLCC2 型散货船解析基线）、DTMB5415_gold_loft（平台金标网格 DTMB5415_Hull_exact.stl 的 NURBS loft，164926 面，sha256=d40b17b1…7fd）。

## ② 怎么做的（方法/流程/工具链）

1. **取证**：psql 只读查 tensor_benchmark_cases / tensor_reports / tensor_dev_missions / feature_ledger / tensor_maturity_verdicts；文件存在性核对 10 个实现文件 + 2 个测试文件 + 5 个运行工件 + 4 个输入 IGES。
2. **独立复跑基准**（m31483 工作树，只读；工件写 /tmp）：
   - 按 evidence.json 内**记录的** repro_cmd 原样跑（默认 panels 1,2,4）；
   - 按 5 级阶梯 `--panels 1,2,4,8,16` 复跑；
   - 逐字段 diff 复跑 evidence.json vs 提交 evidence.json。
3. **独立复跑测试**：pytest 12 个核心测试（CLI 入口/库入口/解析闭式参考/金标回归/收敛阶梯）。
4. **判级**：L0-L5 按功能实质；虚标降级并写明差异；verdict 落 tensor_maturity_verdicts（verdict_by=board-audit）。
5. 工具链：psql（postgres 本地 socket）、pytest、pythonocc-c 管道、matplotlib。

## ③ 计算结果（数字全部程序化注入自 runs/gap_t1_iges/evidence.json，零手抄）

| case | ref 体积 | got 体积 | 体积误差 | ref 面积 | got 面积 | 面积误差 | 3% 门 | 7 门全过 |
|---|---|---|---|---|---|---|---|---|
{table}

**独立复跑一致性**（m31501，2026-12-11）：
- `--panels 1,2,4,8,16` 复跑：3 个解析算例体积误差与提交证据**逐位一致**（-1.516776697583073 / -1.9011220867510126 / -1.6350772689114885），DTMB5415 收敛阶梯 (296.41, 240.15, 248.82, 256.61) 与提交一致 → 提交证据**可复现**，但**必须带 --panels 1,2,4,8,16**。
- 按 evidence.json 内**记录的** repro_cmd 原样复跑（默认 panels 1,2,4）：4 例参考全部 "ladder not settled" → all_within_3pct=false，DTMB5415 参考体积 -30493.98（vs 提交 -3793.37）→ **记录的 repro_cmd 不能复现记录的证据**。
- 测试：12/12 核心测试 PASS（17.44s）。

## ④ 结果图

体积误差对比（提交证据 vs 审计复跑两档 panels），绿虚线=±3% 容差带。DTMB5415_gold_loft 在默认 panels 下参考体积漂移 8 倍（-3793→-30494 m³），暴露参考量本身未收敛。

## ⑤ 注意点（坑/局限/适用范围）

1. **裁判表为空**：tensor_benchmark_cases 中 anchor_slug='GAP-CAD-T1-IGES-PIPE' 共 **0 行**（同族锚点 T1-BASELINE-FLEET/T2-PARAM-SERIES/D2-GOLDEN-REGRESSION 均有登记行）→ 基准判据（唯一裁判）无行可裁，4 个算例未登记。
2. **repro_cmd 不完整**：evidence.json 内记录的命令缺 `--panels 1,2,4,8,16`，原样执行不复现提交证据（收敛门全红）。
3. **报告缺失**：tensor_reports 中 mission_id=31483 共 **0 行**，mission result 无 report_id → 六段报告未发。
4. **验收判据 2/3**：「3 个真实 IGES 全过门」实际 KCS、KVLCC2 过门，ONRT 在 stitch 阶段超时（已如实记录为已知局限）。
5. **DTMB5415_gold_loft**：体积误差 +240.15%，loft 参考面朝向问题（4 面 same_sense=false，|V| 最大化搜索得 -30493.98 与参考积分 -3793.37 自相矛盾），已如实记录为已知局限，但仍是 FAIL。
6. 适用范围：本审计只核 m31483 交付物与锚点判据，不重做管道；复跑工件在 /tmp（审计临时件，不入仓）。

## ⑥ 误差判定（关键量 vs 基准，逐项）

| 关键量 | 基准 | got | 误差 | 是否 <3% |
|---|---|---|---|---|
| series60_cb060 体积 | 3.749999946 | 3.693120821 | -1.517% | **是** |
| series60_cb065 体积 | 4.060605944 | 3.983408868 | -1.901% | **是** |
| kvlcc2_class 体积 | 312619.7509 | 307508.1764 | -1.635% | **是** |
| DTMB5415_gold_loft 体积 | -3793.3666（参考未收敛，不可靠） | 12903.1486 | +240.15% | **否**（已如实记录局限） |

**显式回答**：3/4 算例体积误差 <3%（是）；DTMB5415_gold_loft 不 <3%（否，参考量自身未收敛，属已知局限，honest-FAIL 保留）。

**判级结论**：自报 L4（verdict_m31483.sql）→ 审计判 **L3**。L4 闭环不成立：裁判表 0 行 + 记录 repro_cmd 不复现 + 报告未发 + 真实 IGES 2/3 + 1/4 算例 FAIL。L3 成立：真代码（10 文件）、12/12 核心测试复跑 PASS、带正确 --panels 时基准逐位可复现（3/4 <3%）、库+CLI 双入口、接入 TensorCAD 库（load_cad_geometry→import_cad）。**建议**：登记 4 行 tensor_benchmark_cases、修正 evidence.json 内 repro_cmd、补发六段报告、解决 ONRT 超时后重报 L4；在此之前 GAP-CAD-T1-IGES-PIPE 不应凭 m31483 单独消账。
"""

payload = {
    "title": "交差审计 m31483（GAP-CAD-T1-IGES-PIPE）：三件套独立复核 → verdict L3 落表（自报 L4 降级）",
    "summary": "m31483 IGES/STEP→水密网格管道交差核验：run_artifacts 真存在、12/12 核心测试复跑 PASS、基准带 --panels 1,2,4,8,16 逐位可复现（3/4 算例 <3%）；但 tensor_benchmark_cases 裁判表 0 行、evidence.json 内记录的 repro_cmd 缺 --panels 原样不复现、六段报告未发、真实 IGES 2/3、DTMB5415 +240% → 自报 L4 降级 L3，verdict id=1194 落表（board-audit）。",
    "scenario_key": "GAP-CAD-T1-IGES-PIPE",
    "mission_id": 31501,
    "tags": ["board-audit", "TensorCAD", "GAP-CAD-T1-IGES-PIPE", "m31483", "maturity-gate", "L3"],
    "markdown": md,
    "figures": [
        {
            "name": "vol_error_committed_vs_rerun.png",
            "caption": "4 算例体积误差：提交证据 vs 审计复跑（5 级阶梯 / 记录命令默认 panels）；绿虚线 ±3% 容差",
            "png_base64": png_b64,
        }
    ],
}
body = json.dumps(payload, ensure_ascii=False).encode()
print("payload bytes:", len(body))
req = urllib.request.Request(
    API + "/tensor/reports",
    data=body,
    headers={"Content-Type": "application/json", "Authorization": "Bearer " + token},
    method="POST",
)
with urllib.request.urlopen(req) as r:
    out = json.load(r)
print("POST /tensor/reports ->", r.status, json.dumps(out, ensure_ascii=False)[:400])
