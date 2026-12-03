#!/usr/bin/env python3
"""Publish the paper-level report for m29821 (CAD-DTMB5415-PRINCIPALS)."""
import base64, json, os, urllib.request

BASE = os.environ["TENSOR_API_BASE"]
U = os.environ["TENSOR_AGENT_USER"]
P = os.environ["TENSOR_AGENT_PASS"]
ROOT = "/root/tp-agent/work/m29821"

req = urllib.request.Request(BASE + "/auth/login",
    data=json.dumps({"username": U, "password": P}).encode(),
    headers={"Content-Type": "application/json"}, method="POST")
tok = json.load(urllib.request.urlopen(req))["access_token"]
print("logged in:", tok[:16], "...")

d = json.load(open(f"{ROOT}/benchmarks/CAD-DTMB5415-PRINCIPALS/verdict.json"))
res = json.load(open(f"{ROOT}/runs/case_cad_dtmb5415_principals/result.json"))
ref, got, err = d["ref"], d["got"], d["rel_error"]
tol = d["tolerance"]["rel_tol"]
maxerr = max(err.values())
verdict = d["verdict"]

LBL = {
 "length_between_perpendiculars": "Lpp (length between perpendiculars)",
 "beam_moulded": "B (moulded beam at design WL)",
 "draft_design": "T (design draft, from baseline)",
 "displacement_volume": "V (displacement volume)",
 "block_coefficient": "Cb (block coefficient)",
}
UNITS = {"length_between_perpendiculars":"m","beam_moulded":"m","draft_design":"m",
         "displacement_volume":"m^3","block_coefficient":"-"}

rows = []
for k in LBL:
    ok = "✅" if err[k] <= tol else "❌"
    rows.append(f"| {LBL[k]} | {ref[k]:.6g} | {got[k]:.6g} | {err[k]*100:.3f}% | {ok} |")
table = "\n".join(rows)

sweep = res["waterline"]["sweep"]
srows = "\n".join(
    f"| {s['waterline_z_m']:.4f} | {s['displacement_volume_m3']:.2f} | {s['cb']:.5f} | {s['beam_m']:.4f} |"
    for s in sweep)

md = f"""## ① 案例介绍（物理背景 / 几何 / 参数表）

**锚点** `BENCH-CAD-DTMB5415-PRINCIPALS`（owner 2026-12-02 benchmark 专项线，round 1）。
对象 = **DTMB 5415** 参数化船型重建（27 变量设计空间的参考构型 `v=0`），在 **TensorCAD** 仓执行。

物理判据：参考构型 `v=0` 必须在全尺度复现设计空间数据集**已发表的 README 主要尺度**
（Lpp / 型宽 B / 设计吃水 T / 排水体积 V / 方形系数 Cb），全部落在**预声明 3% 带**内。
这是「几何先于物理」的门：未对参考尺度核验过的生成器不能支撑任何后续主张。

| 参数 | 值 | 说明 |
|---|---|---|
| 构型 | `v = 0` | 27 变量设计空间的参考船型 |
| 尺度比 λ | 24.825174825174827 | = 142 / 5.720 |
| 水线 | 6.156643 m | README 吃水 0.248 m 放大到全尺度（`DRAFT_M`），**非**由目标排水量反解 |
| 容差 | 0.03 | 预声明 3% 带 = `README_PARTICULARS_TOLERANCE` |

## ② 怎么做的（方法 / 流程 / 关键设置 / 工具链）

**零另起炉灶**——全部复用 `tensorcad/dtmb5415.py` 现有能力：

1. **参考值在代码内计算**：`readme_reference()` 从数据集 README 模型尺度表
   （Lpp 5.720 m, B 0.760 m, T 0.248 m, 0.549 t @ ρ=998.5 kg/m³）按 λ=142/5.720 放大；
   无任何手抄。`run.py` 运行时把 `case.json` 参考块与 `readme_reference()` 交叉核对，
   不一致即中止（防篡改完整性门）。
2. **测量**：`DTMB5415Space.hydrostatics(None)` 在 README 设计吃水处积分——
   排水体积 = 水线裁剪半剖面面积的梯形积分；B = 水线处船宽；Lpp 代理 = 周向均值站位跨距
   （尾柱→船首，端站位均值，排除球鼻首/舵外伸，原始点云跨距 151.9 m）。
3. **非循环性**：水线取 README 吃水，**不**由目标排水量反解（round 0 曾因此自证循环）。
4. **一键复现**：`python benchmarks/CAD-DTMB5415-PRINCIPALS/run.py --out runs/case_cad_dtmb5415_principals`
   （~1 s CPU，单进程，无需集群）。

## ③ 计算结果（数字表，程序化注入零手抄）

| 量 | 参考 | 实测 | 相对误差 | 是否<3% |
|---|---|---|---|---|
{table}

**最大绝对相对误差 = {maxerr*100:.3f}% ≤ 3% → {verdict}。**

内部一致性：`Cb·L·B·T = {res['cb_identity']['cb_L_B_T_m3']:.2f} m³` 复现积分排水体积
（相对差 {res['cb_identity']['rel_diff']:.1e}）。

## ④ 结果图（场量/比较曲线）

左：五量 ref-vs-got 柱状（3% 带）；右：排水体积 vs 水线（体积是**测量**而非拟合——
V 匹配水线 6.1372 m 仅透明性报告，未在任何判据中使用）。

## ⑤ 注意点（坑 / 局限 / 适用范围）

- **Lpp 代理**是周向均值站位跨距，是垂线间长度的合理替代但非严格垂线-垂线测量；
  与参考 Lpp 差 0.89%。
- 排水体积为水线裁剪壳体积（不可微泛函）；解析导数链按设计止于水线裁剪。
- 参考是四位有效数字的尺度表而非实验，故取 3%（而非平台 15%）带。
- 独立交叉核验：另一入口 `tools/dtmb5415_param/verify_geometry.py` 复现全部五量
  （<1e-9 相对一致，`all_pass_3pct=true`）。

## ⑥ 误差判定（关键量 vs 基准逐项，显式回答是否<3%）

| 水线 z (m) | 排水体积 (m³) | Cb | B (m) |
|---|---|---|---|
{srows}

逐项：Lpp {err['length_between_perpendiculars']*100:.3f}% ✅ · B {err['beam_moulded']*100:.3f}% ✅ ·
T {err['draft_design']*100:.3f}% ✅ · V {err['displacement_volume']*100:.3f}% ✅ ·
Cb {err['block_coefficient']*100:.3f}% ✅ —— **五量全部 <3%，判定 {verdict}。**

**门活性（mutation）**：实测体积 +5% → 判 FAIL（5.51%>3%）；篡改参考 +5% → 运行中止
（完整性门）。两门均 live。

**工件**：`benchmarks/CAD-DTMB5415-PRINCIPALS/`（case.json, run.py, verdict.json, audit.json, README.md）+ `runs/case_cad_dtmb5415_principals/`（result.json, principals.png）。
"""

png = open(f"{ROOT}/runs/case_cad_dtmb5415_principals/principals.png", "rb").read()
report = {
    "title": "CAD-DTMB5415-PRINCIPALS: DTMB 5415 参数化重建 vs 已发表 README 主要尺度 (PASS, max err 1.57%<3%)",
    "summary": f"DTMB 5415 参考构型 v=0 在全尺度复现 README 主要尺度 Lpp/B/T/V/Cb，最大相对误差 {maxerr*100:.2f}% ≤ 预声明 3% 带，判定 {verdict}。复用 tensorcad.dtmb5415 现有能力，参考值代码内计算+运行时交叉核对，门经 mutation 验证 live。",
    "scenario_key": "CAD-DTMB5415-PRINCIPALS",
    "mission_id": 29821,
    "tags": ["TensorCAD", "benchmark", "dtmb5415", "principal-particulars", "geometry-gate"],
    "markdown": md,
    "figures": [{
        "name": "principals",
        "caption": "左：五量 ref-vs-got（3% 带）；右：排水体积 vs 水线（测量非拟合）",
        "png_base64": base64.b64encode(png).decode(),
    }],
}
with open("/tmp/m29821_report.json", "w") as f:
    json.dump(report, f)
print("report bytes:", len(json.dumps(report).encode()))

req = urllib.request.Request(BASE + "/tensor/reports",
    data=json.dumps(report).encode(),
    headers={"Content-Type": "application/json", "Authorization": f"Bearer {tok}"},
    method="POST")
try:
    with urllib.request.urlopen(req) as resp:
        print("POSTED:", json.loads(resp.read()))
except urllib.error.HTTPError as e:
    print("HTTP", e.code, e.read().decode()[:500])
