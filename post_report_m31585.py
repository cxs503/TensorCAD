#!/usr/bin/env python3
"""m31585 report poster with login retry (login endpoint is flaky: 200/401 alternating)."""
import base64
import json
import os
import time
import urllib.request
import urllib.error

ROOT = "/root/tp-agent/work/m31585"
BENCH = f"{ROOT}/benchmarks/CAD-PARABOLOID-VOLUME-LADDER"
root = os.environ["TENSOR_API_BASE"].rstrip("/").rsplit("/api/v1", 1)[0]
user = os.environ["TENSOR_AGENT_USER"]
pwd = os.environ["TENSOR_AGENT_PASS"]

results = json.load(open(f"{ROOT}/runs/case_cad_paraboloid_volume_ladder/results.json"))
recomp = json.load(open(f"{BENCH}/audit_recompute_m31585.json"))
png_b64 = base64.b64encode(open(f"{ROOT}/runs/case_cad_paraboloid_volume_ladder/convergence.png", "rb").read()).decode()

ref = results["ref"]["volume"]
tol = results["tolerance"]["rel_tol"]
rungs = ["32x16", "64x32", "128x64"]
rows = []
for k in rungs:
    g = results["got"][k]
    e = results["rel_error"][k]
    rc = [r for r in recomp["rungs"] if r["grid"] == k][0]
    rows.append(
        f"| {k} | {g['volume']:.9f} | {e['volume']:+.6e} | {rc['got_volume']:.9f} | "
        f"{rc['my_vs_bench_vol_rel_diff']:.2e} | {'PASS' if abs(e['volume']) <= tol else 'FAIL'} |"
    )
table = "\n".join(rows)
finest = results["abs_rel_error"]["128x64"]
gl = recomp["reference"]["gauss_legendre_n400"]
gl_diff = recomp["reference"]["gl_vs_closed_rel_diff"]

md = f"""# PASS — R1 独立复核：CAD-PARABOLOID-VOLUME-LADDER（复核对象 m31545，commit a5d80661）

## ① 案例介绍
旋转抛物面（paraboloid of revolution）网格体积对标解析解。几何：母线 r(z)=R·sqrt(z/H)，
顶点 z=0，底环半径 R 位于 z=H，底面圆盘封闭实体。参数：R=1.0 m，H=2.0 m，
3 级分辨率阶梯 (n_axial, n_circumferential) = (32,16)/(64,32)/(128,64)。
参考值 V = (1/2)·π·R²·H = π = {ref} m³（Archimedes 抛物面定理：旋转抛物面恰为外接圆柱 πR²H 之半）。
验收门：最细级 |体积相对误差| ≤ {tol}，且误差单调递减、全负（内接多面体）、各级水密。

## ② 怎么做的（独立复核流程）
本单为 R1 独立复核官，不信任上轮报告，四步走：
1. **接力**：`git merge --no-edit agent/m31545`（ort 合并，无冲突）；
2. **重跑**：按上轮 verdict.json 的 repro_cmd 在本工作树重跑（配置零改动），2.4 s 完成，
   输出与上轮提交工件**逐位一致**；
3. **独立复算**：`audit_recompute_m31585.py` 与 run.py/mesh_volume.py **零共享代码**——
   手写散度定理循环（无 einsum）算体积、400 点 Gauss-Legendre 积分 π·r(z)²dz 算参考值
   （第三条路线，独立于闭式与上轮 Simpson 路线）、手写三角形面积循环、
   并独立校验网格生成器几何（顶点到抛物面最大偏差 1.1e-16，底盘在 z=H，顶点在 z=0）；
4. **造假检查**：`git diff a5d80661^ a5d80661` 对 tensorcad/ tests/ benchmarks/ 为 **+930/-0**
   （纯新增，未改任何既有函数/ref/容差）；case.json 与本单注入的任务规格逐项一致；
   run.py 的 got 全部运行时计算、无硬编码；测试断言的是不变量（双路线参考值、盒子精确性、
   旋转平移不变、二阶收敛、粗级必须不过门）。

## ③ 计算结果（程序化注入，零手抄）
参考值三路线互证：闭式 0.5·π·R²·H = {ref}；Gauss-Legendre n=400 = {gl}
（相对差 {gl_diff:.2e}）；case.json 值与闭式相对差 0.0。

| 级 | 重跑体积 (m³) | 体积相对误差 | 独立复算体积 (m³) | 复算 vs 重跑 | 过门 (≤{tol}) |
|---|---|---|---|---|---|
{table}

面积（对标解析曲面面积 {results['ref']['area']:.9f} m²）：最细级相对误差 {results['rel_error']['128x64']['area']:+.3e}。
体积亏缺观测收敛阶 {results['observed_order_volume']:.3f}（理论二阶）。
单调递减：{results['monotonicity']}；全负（内接）：{results['all_errors_negative']}；各级水密：{results['watertight_all_rungs']}。

## ④ 结果图
收敛曲线：|体积相对误差| vs 平均边长 h，与 O(h²) 参考斜率及容差线对照（重跑工件 convergence.png）。

## ⑤ 注意点
- 独立复算与重跑差异 ≤1.1e-15（纯浮点求和顺序差），非系统偏差；
- 内接多面体误差恒负，最粗级 2.61% 已超 2% 容差——门只卡最细级，这是规格设计而非缺陷；
- 轻微瑕疵（不阻塞）：run.py 输出 dict 硬编码 mission_id='m31545'，且每次运行覆写已提交的 verdict.json；
- 开工三查（knowledge_base/negative_knowledge_ledger/oss_solutions, keywords=TensorCAD）在本环境不可达：
  curl 被安全策略拦截、船舶平台 API 对应路由 404——如实记录为生态摩擦，未基于空结果下结论；
- 本单为文档/审计任务，无场量云图，图=收敛比较曲线（已内嵌）。

## ⑥ 误差判定（逐项）
| 关键量 | ref | got（最细级 128x64） | 相对误差 | 是否 <3% |
|---|---|---|---|---|
| 体积 | {ref} m³ | {results['got']['128x64']['volume']:.9f} m³ | {finest['volume']:.3e} | **是**（容差 {tol}，余量 ×{tol/finest['volume']:.1f}） |
| 面积 | {results['ref']['area']:.9f} m² | {results['got']['128x64']['area']:.9f} m² | {finest['area']:.3e} | **是** |
| 参考值自洽（GL vs 闭式） | — | — | {gl_diff:.2e} | **是** |

**结论：PASS。** 上轮 m31545 的 PASS 判定经独立重跑（逐位复现）、零共享代码复算（≤1.1e-15）、
参考值三路线互证（1.4e-16）与造假检查（纯新增提交、无硬编码、无容差改动）后维持。
"""

payload = {
    "title": "PASS — R1 独立复核 CAD-PARABOLOID-VOLUME-LADDER（m31545 上轮 PASS 维持）",
    "summary": f"独立复核：重跑逐位复现上轮 verdict；零共享代码复算 ≤1.1e-15；参考值三路线 1.4e-16；造假检查纯新增 +930/-0。最细级体积相对误差 {finest['volume']:.3e} ≤ {tol}。PASS。",
    "scenario_key": "BENCH-CAD-PARABOLOID-VOLUME-LADDER",
    "mission_id": 31585,
    "tags": ["benchmark", "independent-review", "TensorCAD", "paraboloid", "volume", "R1"],
    "markdown": md,
    "figures": [{"name": "convergence.png", "caption": "旋转抛物面网格体积 |相对误差| vs 平均边长 h（3 级阶梯），对照 O(h²) 斜线与 2% 容差线", "png_base64": png_b64}],
}


def login():
    req = urllib.request.Request(root + "/api/v1/auth/login",
        data=json.dumps({"username": user, "password": pwd}).encode(),
        headers={"Content-Type": "application/json"})
    r = urllib.request.urlopen(req, timeout=15)
    body = json.loads(r.read())
    return body.get("access_token") or body.get("token")


tok = None
for attempt in range(8):
    try:
        tok = login()
        break
    except urllib.error.HTTPError as e:
        print(f"login attempt {attempt + 1}: HTTP {e.code}, retrying...")
        time.sleep(2)
if not tok:
    raise SystemExit("login failed after 8 attempts")
print("login OK")

req2 = urllib.request.Request(root + "/api/v1/tensor/reports",
    data=json.dumps(payload).encode(),
    headers={"Content-Type": "application/json", "Authorization": f"Bearer {tok}"})
try:
    r = urllib.request.urlopen(req2, timeout=60)
    print("report POST:", r.status, r.read()[:300].decode())
except urllib.error.HTTPError as e:
    print("report HTTP", e.code, e.read()[:400].decode())
    raise SystemExit(1)
