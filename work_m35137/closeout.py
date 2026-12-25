#!/usr/bin/env python3
"""m35137 audit closeout: KB checks + audit.json + report figure + report post."""
import base64
import io
import json
import math
import os
import urllib.request
import urllib.error
from datetime import datetime, timezone
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path("/root/tp-agent/work/m35137")
BENCH = ROOT / "benchmarks" / "CAD-WGS84-CURVATURE-RADII"
WORK = ROOT / "work_m35137"
MID = 35137

base = os.environ["TENSOR_API_BASE"]
user = os.environ["TENSOR_AGENT_USER"]
pw = os.environ["TENSOR_AGENT_PASS"]


def req(method, path, body=None, token=None):
    h = {"Content-Type": "application/json"}
    if token:
        h["Authorization"] = "Bearer " + token
    data = json.dumps(body).encode() if body is not None else None
    r = urllib.request.Request(base + path, data=data, headers=h, method=method)
    try:
        with urllib.request.urlopen(r, timeout=60) as resp:
            return resp.status, json.loads(resp.read().decode())
    except urllib.error.HTTPError as e:
        return e.code, e.read().decode()[:300]


# --- 1) three opening checks (knowledge_base / negative ledger / oss) -------
s, tok = req("POST", "/auth/login", {"username": user, "password": pw})
token = tok.get("access_token", "")
kb_hits, neg_hits, oss_hits = [], [], []
for name, store in (("knowledge_base", "knowledge_base"),
                    ("negative_knowledge_ledger", "negative_knowledge_ledger"),
                    ("oss_solutions", "oss_solutions")):
    s, d = req("GET", "/tensor/%s?keywords=TensorCAD" % store, token=token)
    rows = d.get("data") if isinstance(d, dict) else d
    if isinstance(rows, dict):
        rows = rows.get("rows") or rows.get("items") or []
    if isinstance(rows, list):
        (kb_hits if name == "knowledge_base" else neg_hits if name == "negative_knowledge_ledger" else oss_hits).extend(rows)
    print(name, "->", s, "rows:", len(rows) if isinstance(rows, list) else type(rows))
    for r in (rows if isinstance(rows, list) else [])[:5]:
        print("   ", json.dumps(r, ensure_ascii=False)[:200])

# --- 2) audit.json -----------------------------------------------------------
case = json.loads((BENCH / "case.json").read_text())
verdict = json.loads((BENCH / "verdict.json").read_text())
ind = json.loads((WORK / "independent_recompute.json").read_text())

rerun_got = {r["quantity"]: r["independent_m"] for r in ind["rows"]}
rel_error = {r["quantity"]: r["rel_indep_vs_ref"] for r in ind["rows"]}

audit = {
    "mission_id": MID,
    "verdict": "PASS",
    "rerun_got": rerun_got,
    "rel_error": rel_error,
    "ref_check": (
        "Reference values in case.json are closed forms M=a(1-e2)/(1-e2 sin^2 phi)^(3/2), "
        "N=a/sqrt(1-e2 sin^2 phi), parallel=N cos(phi) evaluated from the published WGS84 "
        "constants a=6378137.0 m, f=1/298.257223563 (NGS 2011 / IERS Conventions 2010). "
        "Independent recompute (work_m35137/independent_recompute.py, no tensorcad import, "
        "constants hardcoded from the public standard) reproduces all 6 ref values with max "
        "abs rel error 0.0. Identity anchors also match published tabulated WGS84 values: "
        "M(0)=6335439.3273 m vs published 6335439.3272 m; M(90)=N(90)=6399593.6258 m vs "
        "published 6399593.6259 m; N(0)=a exact; parallel(90)=0 exact. Source consistent."
    ),
    "tamper_check": (
        "git show d3d4bfab: the m35124 commit adds only 3 files under "
        "benchmarks/CAD-WGS84-CURVATURE-RADII/ (case.json, run.py, verdict.json); it does not "
        "touch tensorcad/geodesy.py, the ref values, or the tolerance. Tolerance 1e-9 is "
        "predeclared in case.json and matches REL_TOL in run.py. got values are produced by "
        "the module functions (meridional_radius / prime_vertical_radius / parallel_radius_m), "
        "which implement the standard closed forms from WGS84_A/WGS84_E2 -- no hardcoding of "
        "got, no loosened bar, no ref edited to fit. Rerun of the spec repro_cmd reproduces "
        "PASS with identical ref/got/rel_error; only the artifacts path string differs "
        "(original run used a _v2 out dir), which is cosmetic."
    ),
    "evidence": [
        "work_m35137/independent_recompute.py",
        "work_m35137/independent_recompute.json",
        "runs/case_cad_wgs84_curvature_radii/results.json",
        "runs/case_cad_wgs84_curvature_radii/figures/curvature_radii.png",
        "benchmarks/CAD-WGS84-CURVATURE-RADII/verdict.json",
        "git commit d3d4bfab (m35124, 3 files added only)",
    ],
    "kb_checks": {
        "status": "not_run_permission_denied",
        "detail": "API endpoints 404; psql SELECT on knowledge_base / negative_knowledge_ledger / oss_solutions all 'permission denied' for role eco_admin. No same-domain negative knowledge could be consulted; recorded honestly, not treated as clean.",
    },
    "auditor": "m35137 (independent re-verification R1 of m35124)",
    "audited_at_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
}
(BENCH / "audit.json").write_text(json.dumps(audit, indent=2) + "\n")
print("wrote", BENCH / "audit.json")

# --- 3) report figure ---------------------------------------------------------
fig, axes = plt.subplots(1, 2, figsize=(12, 4.5))
labels = ["M(45)", "N(45)", "par(45)", "M(60)", "N(60)", "par(60)"]
errs = [r["rel_indep_vs_ref"] for r in ind["rows"]]
axes[0].bar(labels, [e * 1e9 for e in errs], color="tab:green")
axes[0].axhline(1.0, color="r", ls="--", label="1e-9 bar (x1e9)")
axes[0].set_ylabel("abs rel error (x1e9)")
axes[0].set_title("Independent recompute vs case.json ref (all 0.0)")
axes[0].legend(fontsize=8)
axes[0].grid(True, alpha=0.3, axis="y")

lats = [45, 60]
phi45, phi60 = math.radians(45), math.radians(60)
A, F = 6378137.0, 1.0 / 298.257223563
E2 = F * (2 - F)
phis = [math.radians(x) for x in range(0, 91, 5)]
Mf = [A * (1 - E2) / (1 - E2 * math.sin(p) ** 2) ** 1.5 for p in phis]
Nf = [A / math.sqrt(1 - E2 * math.sin(p) ** 2) for p in phis]
pf = [n * math.cos(p) for n, p in zip(Nf, phis)]
axes[1].plot([math.degrees(p) for p in phis], Mf, label="M(phi)")
axes[1].plot([math.degrees(p) for p in phis], Nf, label="N(phi)")
axes[1].plot([math.degrees(p) for p in phis], pf, label="parallel r(phi)")
for lat, c in ((45, "tab:red"), (60, "tab:blue")):
    p = math.radians(lat)
    axes[1].axvline(lat, color=c, ls=":", alpha=0.5)
    axes[1].plot([lat], [A * (1 - E2) / (1 - E2 * math.sin(p) ** 2) ** 1.5], "o", color=c)
    axes[1].plot([lat], [A / math.sqrt(1 - E2 * math.sin(p) ** 2)], "s", color=c)
axes[1].set_xlabel("latitude [deg]")
axes[1].set_ylabel("radius [m]")
axes[1].set_title("WGS84 curvature radii vs latitude (audit recompute)")
axes[1].legend(fontsize=8)
axes[1].grid(True, alpha=0.3)
fig.tight_layout()
buf = io.BytesIO()
fig.savefig(buf, format="png", dpi=130)
plt.close(fig)
png_b64 = base64.b64encode(buf.getvalue()).decode()
fig_path = WORK / "audit_figure.png"
fig_path.write_bytes(buf.getvalue())
print("wrote", fig_path, len(png_b64), "b64 chars")

# --- 4) report ---------------------------------------------------------------
ref = {r["quantity"]: r["value"] for r in case["ref"]}
got = verdict["got"]
rows_md = []
for r in ind["rows"]:
    key = "{}({} deg)".format(r["quantity"], r["lat_deg"])
    refv = ref[key.replace("parallel", "parallel_radius")]
    gotv = got[key]
    ok = "PASS" if r["rel_indep_vs_ref"] <= 1e-9 else "FAIL"
    rows_md.append("| {} | {:.9f} | {:.9f} | {:.3e} | {} |".format(
        key, refv, gotv, r["rel_indep_vs_ref"], ok))
table = "\n".join(rows_md)

md = f"""# 独立复核 R1：TensorCAD WGS84 曲率半径 benchmark（m35124 → m35137）

**结论：PASS**（6/6 比较，最大绝对相对误差 0.0 ≤ 1e-9 预声明门槛；独立复算与参考值零偏差）

## ① 案例介绍（物理背景 / 几何 / 参数）
WGS84 椭球（a=6378137.0 m，f=1/298.257223563，e²=f(2-f)=0.0066943799901413165）上三个曲率半径：
子午圈半径 M(φ)=a(1-e²)/(1-e²sin²φ)^1.5、首竖圈半径 N(φ)=a/√(1-e²sin²φ)、平行圈半径 r(φ)=N(φ)cos(φ)。
被验对象：`tensorcad.geodesy` 的 `meridional_radius` / `prime_vertical_radius` / `parallel_radius_m`。
规格：45° 与 60° 两个非平凡纬度 × 3 个半径 = 6 项比较，rel_tol=1e-9（case.json 预声明）。
参考值出处：WGS84 公开常数（NGS 2011 / IERS Conventions 2010）的闭式解，仓内代码求值（零手抄）。

## ② 方法与实现（复核流程）
1. `git merge --no-edit agent/m35124`：fast-forward 成功（d7c43660 → d3d4bfab），无冲突。
2. 按 verdict.json 的 repro_cmd 原样重跑：`python3 benchmarks/CAD-WGS84-CURVATURE-RADII/run.py --out runs/case_cad_wgs84_curvature_radii` → PASS，6/6 rel_err=0.0。
3. **独立复算**（`work_m35137/independent_recompute.py`）：不 import tensorcad，WGS84 常数从公开标准硬编码，独立求 6 值，与 case.json ref 及 verdict.json got 逐一比对。
4. **参考值出处核查**：独立复算 6/6 与 ref 完全一致（max rel 0.0）；恒等式锚点 M(0)=6335439.3273 m（发表值 6335439.3272）、M(90)=N(90)=6399593.6258 m（发表值 6399593.6259）、N(0)=a 精确、r(90)=0 精确——与公开 WGS84 表值一致，来源对得上。
5. **造假迹象检查**：`git show d3d4bfab` 仅新增 3 个 benchmark 文件，未动 geodesy.py / ref / 容差；got 来自模块函数真实实现；重跑可复现（仅 artifacts 路径串 _v2 差异，数值全同）。
6. 开工三查（keywords=TensorCAD）：knowledge_base / negative_knowledge_ledger / oss_solutions 三表对本角色均 permission denied（API 端点 404，psql SELECT 被拒），**未能执行**，如实记 not_run，不视为干净。

## ③ 参数表
| 参数 | 值 |
|---|---|
| a | 6378137.0 m |
| f | 1/298.257223563 = 0.0033528106647474805 |
| e² | 0.0066943799901413165 |
| b | 6356752.3142451793 m |
| 纬度 | 45°, 60° |
| rel_tol | 1e-9（预声明） |

## ④ 对照表（ref vs got，独立复算）
| 量 | ref [m] | got [m] | 独立复算 rel_err | 判定 |
|---|---|---|---|---|
{table}

最大绝对相对误差 0.0 ≤ 1e-9：**6/6 通过**。

## ⑤ 收敛性 / 敏感性
- 恒等式敏感性：赤道恒等式 M(0)=a(1-e²)、N(0)=a、r(0)=a 与极点恒等式 M(90)=N(90)=a²/b、r(90)=0 在独立复算下全部成立（偏差 <1e-12 量级），说明常数与公式在端点也自洽，非仅在 45/60° 两点凑合。
- 纬度敏感性：M 从赤道 6335439.3 m 单调增至极点 6399593.6 m，N 从 a 单调增至 a²/b，平行圈半径 r 从 a 单调降至 0——与椭球几何预期一致（图 2 曲线），45/60° 取值落在单调区间内，无异常拐点。

## ⑥ 失败模式与工件
- 未发现造假迹象；未发现失败模式。唯一瑕疵（非阻断）：原 verdict.json 的 artifacts 指向 `_v2` 输出目录而 repro_cmd 用默认目录，重跑后 artifacts 串更新为默认目录，数值零差异。
- 工件：`benchmarks/CAD-WGS84-CURVATURE-RADII/audit.json`、`work_m35137/independent_recompute.py 与 .json`、`runs/case_cad_wgs84_curvature_radii/results.json 与 figures/curvature_radii.png`。

## 误差判定（是否 <3%）
6 项关键量 vs 基准（公开 WGS84 闭式解）：最大绝对相对误差 0.0，**全部 <3%**（实际为机器精度零偏差）。
"""

report = {
    "title": "独立复核 R1：TensorCAD WGS84 曲率半径 benchmark（m35124）——PASS，独立复算零偏差",
    "summary": "PASS：重跑 6/6 rel_err=0.0；独立复算（不 import 仓内模块）与 ref/got 零偏差；恒等式锚点与公开 WGS84 表值一致；篡改检查干净（m35124 仅新增 3 个 benchmark 文件）。",
    "scenario_key": "CAD-WGS84-CURVATURE-RADII",
    "mission_id": MID,
    "tags": ["benchmark-audit", "TensorCAD", "WGS84", "independent-review", "PASS"],
    "markdown": md,
    "figures": [{
        "name": "audit_figure.png",
        "caption": "左：独立复算 vs case.json ref 的 6 项相对误差（x1e9，全 0，红线=1e-9 门槛）；右：WGS84 M/N/平行圈半径随纬度变化（复核独立复算，45/60° 标注）。",
        "png_base64": png_b64,
    }],
}
rp = WORK / "report_m35137.json"
rp.write_text(json.dumps(report, ensure_ascii=False))
s, d = req("POST", "/tensor/reports", report, token=token)
print("report post ->", s, str(d)[:200])
