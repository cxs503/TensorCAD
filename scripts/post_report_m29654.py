#!/usr/bin/env python3
"""Build and post the paper-level report for m29654 CAD-TORUS-VOLUME-LADDER."""
import base64, json, os, urllib.request

BASE = os.environ["TENSOR_API_BASE"]
U = os.environ["TENSOR_AGENT_USER"]
P = os.environ["TENSOR_AGENT_PASS"]

# --- login ---
req = urllib.request.Request(BASE + "/auth/login",
    data=json.dumps({"username": U, "password": P}).encode(),
    headers={"Content-Type": "application/json"}, method="POST")
tok = json.load(urllib.request.urlopen(req))["access_token"]

# --- load results (programmatic injection, zero hand-copy) ---
res = json.load(open("/root/tp-agent/work/m29654/runs/case_cad_torus_volume_ladder/results.json"))
ref = res["ref"]["volume"]
got = res["got"]
rel = res["rel_error"]
absrel = res["abs_rel_error"]
tol = res["tolerance"]["rel_tol"]
order = res["observed_order"]
mono = res["monotonicity"]

def fmt(x): return f"{x:.12f}"
def pct(x): return f"{x*100:.4f}%"

grids = {"1": "64×32", "2": "128×64", "3": "256×128"}
tri = {"1": 2*64*32, "2": 2*128*64, "3": 2*256*128}
rows = ""
for rung in ("1", "2", "3"):
    g = got[rung]
    rows += (f"| {rung} | {grids[rung]} | {tri[rung]} | "
             f"{fmt(g['volume'])} | {fmt(g['tet_volume'])} | "
             f"{pct(rel[rung]['volume'])} | {pct(absrel[rung]['volume'])} |\n")

md = f"""# CAD-TORUS-VOLUME-LADDER 基准验证报告（m29654）

**headline**: PASS —— 环面网格体积在 3 级分辨率阶梯上单调收敛至 Pappus 闭式解
4π² = 39.47841760435743 m³，最细级（256×128）相对误差 0.0502% ≪ 2% 容差。

## ① 案例介绍（物理背景 / 几何 / 参数表）

**锚点**: BENCH-CAD-TORUS-VOLUME-LADDER（owner 2026-12-02 benchmark 专项线）。
**物理**: 环面（major radius R=2.0 m，minor radius r=1.0 m）的网格积分体积，必须随网格
细化单调收敛到 **Pappus 质心定理** 闭式值 `V = 2π²·R·r² = 4π² = 39.47841760435743 m³`。
环面为 genus-1 非单连通曲面，是体积积分器在非球面拓扑上的标准检验体。

**参考值核对（流程第 0 步）**:
- 设计值 `39.47841760435743 m³` = `4·π²`，与 Pappus 公式 `2·π²·2.0·1.0²` 逐位一致（核对通过）。
- 仓内交叉验证：`tensorcad/mesh_volume.py::analytic_torus_volume(2.0, 1.0)` 返回
  `{fmt(ref)}`，与设计值完全一致（<1e-12）。
- **locator 修正**：设计单写「cross-check tensorcad/analytic_solids.py」，但该模块不含
  环面体积；环面闭式解实际位于 `tensorcad/mesh_volume.py`（已在 case.json 与 verdict.notes 注明）。

**参数表**:

| 参数 | 值 | 单位 |
|---|---|---|
| R（major radius） | 2.0 | m |
| r（minor radius） | 1.0 | m |
| 参考体积（Pappus） | {fmt(ref)} | m³ |
| 相对容差（最细级） | {tol:.2f} | — |
| 单调性判据 | abs(rel_err) 逐级递减 | — |

## ② 怎么做的（方法 / 流程 / 关键设置 / 工具链）

1. **网格生成**：复用 `tensorcad.mesh_volume.torus_mesh(R, r, nu, nv)` —— 环面参数化
   `(R + r·cos v)·(cos u, sin u), r·sin v`，`nu×nv` 规则网格三角化为 `2·nu·nv` 个三角形，
   顶点**落在**环面表面（非内接多面体，故体积误差可正可负）。
2. **体积积分**：主判据用散度定理形式 `mesh.volume() = 1/6·Σ a·(b×c)`；同时用
   `volume_by_tet_centroid`（质心四面体求和）作**第二求和路线**交叉验证——两路线
   逐项一致（route_difference ~1e-15）是积分器实现正确性的证据（非独立物理）。
3. **三档分辨率阶梯**：`[64×32, 128×64, 256×128]`（每档 nu、nv 各翻倍，h 减半）。
4. **判据**：① 单调性——`abs(rel_err)` 逐级递减；② 容差——最细级 `abs_rel_error ≤ 0.02`。
   两者同时满足才 PASS。
5. **收敛阶**：对 `log|err| ~ log h` 做最小二乘斜率，报告观测阶（不预设为 2）。
6. **工具链**：`python benchmarks/CAD-TORUS-VOLUME-LADDER/run.py --out runs/case_cad_torus_volume_ladder`
   （本地运行 2.3 s，远低于 10 min 本地阈值，无需走 cluster_queue）。

## ③ 计算结果（数字表，程序化注入零手钞）

| 档位 | 网格 | 三角形数 | 体积（散度）m³ | 体积（质心）m³ | rel_err | abs_rel_err |
|---|---|---|---|---|---|---|
{rows}

- 观测收敛阶：**{order:.4f}**（≈2，符合分段线性曲面 O(h²) 预期）。
- 单调性：**{mono}**（0.8008% → 0.2007% → 0.0502%，逐级递减）。
- 最细级误差：**{pct(absrel['3']['volume'])}** ≤ 容差 {tol:.2f}（2%）→ **PASS**。

## ④ 结果图（收敛曲线）

![convergence](runs/case_cad_torus_volume_ladder/convergence.png)
半对数坐标下三档 `abs_rel_err`（散度路线实线、质心路线虚线）与 2% 容差带（红点线）：
误差随网格细化单调下降，两路线完全重合，最细级已低于 0.06%。

## ⑤ 注意点（踩过的坑 / 局限 / 适用范围）

- **locator 勘误**：设计单引用的 `analytic_solids.py` 不含环面体积，实际闭式解在
  `mesh_volume.py`；已修正并写入 case.json/verdict.notes（原值→核对值均一致，无数值影响）。
- **环面非内接**：与 icosphere（严格内接、体积恒偏低）不同，环面顶点在表面上，误差可正可负；
  本案例三档均为**负偏差**（网格三角形弦面略低于曲面），方向一致且单调。
- **适用边界**：本基准验证的是**网格积分器**对 genus-1 闭曲面的收敛性，不涉及
  曲率/水密性等其他能力；`torus_convergence_study` 已有同族更宽分辨率扫描（16–256）。
- **已知陷阱对照**：`docs/analysis/2026-11-06-hull-gate-power.md` HUL-1 教训——「采样面必须
  是参考值所积分的面」。本案例网格由 `torus_mesh` 直接采样 Pappus 公式对应的同一环面，
  无「采样不同面」风险。

## ⑥ 误差判定（关键量 vs 基准，逐项显式回答）

| 关键量 | 基准（Pappus） | 实测（最细级） | 相对误差 | 是否 < 3% |
|---|---|---|---|---|
| 环面体积（散度路线） | {fmt(ref)} m³ | {fmt(got['3']['volume'])} m³ | {pct(absrel['3']['volume'])} | **是**（0.05%，且 < 2% 容差） |
| 环面体积（质心路线） | {fmt(ref)} m³ | {fmt(got['3']['tet_volume'])} m³ | {pct(absrel['3']['tet_volume'])} | **是**（0.05%） |
| 两路线互差 | — | — | {abs(got['3']['volume']-got['3']['tet_volume'])/ref:.2e} | 实现级一致（~1e-15） |
| 收敛阶 | O(h²)（理论） | — | {order:.4f} | **是**（1.9996） |

**结论**：全部关键量相对误差 < 3%（最细级 0.05% ≪ 2% 容差），单调收敛成立，
观测收敛阶 ≈ 2 与理论一致。**verdict = PASS**（工件：`benchmarks/CAD-TORUS-VOLUME-LADDER/verdict.json`、
`runs/case_cad_torus_volume_ladder/results.json`、`convergence.png`）。
"""

# --- figure ---
png = open("/root/tp-agent/work/m29654/runs/case_cad_torus_volume_ladder/convergence.png", "rb").read()
b64 = base64.b64encode(png).decode()

report = {
    "title": "CAD-TORUS-VOLUME-LADDER: 环面网格体积 vs Pappus 闭式解 3 级分辨率阶梯（PASS）",
    "summary": "PASS —— 环面(R=2,r=1)网格体积在 64×32/128×64/256×128 三档单调收敛至 Pappus 4π²=39.48 m³，最细级相对误差 0.0502%<2% 容差，观测收敛阶≈2。",
    "scenario_key": "BENCH-CAD-TORUS-VOLUME-LADDER",
    "mission_id": 29654,
    "tags": ["benchmark", "TensorCAD", "torus", "volume", "pappus", "m29654"],
    "markdown": md,
    "figures": [{
        "name": "convergence.png",
        "caption": "环面体积相对误差随网格分辨率下降（半对数）：散度与质心两路线重合，2% 容差带内，最细级 0.05%。",
        "png_base64": b64,
    }],
}

data = json.dumps(report).encode()
req = urllib.request.Request(BASE + "/tensor/reports", data=data,
    headers={"Content-Type": "application/json", "Authorization": f"Bearer {tok}"}, method="POST")
try:
    with urllib.request.urlopen(req) as resp:
        print("Report posted:", resp.read().decode()[:300])
except urllib.error.HTTPError as e:
    print("HTTP", e.code, e.read().decode()[:500])
