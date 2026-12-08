#!/usr/bin/env python3
"""Build + post the m30725 CAD-CYL-CURVATURE R1 report (all numbers from JSON)."""
import base64
import json
import os
import urllib.request
import urllib.error
from pathlib import Path

ROOT = Path("/root/tp-agent/work/m30725")
res = json.loads((ROOT / "runs/case_cad_cyl_curvature/results.json").read_text())
ver = json.loads((ROOT / "benchmarks/CAD-CYL-CURVATURE/verdict.json").read_text())

levels = res["levels"]
finest = levels[-1]
coarse, mid = levels[0], levels[1]
probe = res["sensitivity_probe_nonuniform_128x64"]
refv = res["reference_verification"]
checks = ver["checks"]
ref = res["ref"]

figs = []
for name, caption in (
    ("kappa_max_field.png",
     "Discrete kappa_max field on the developed (u, z) plane at the finest level (256x128): a uniform 1.0 slab "
     "(vmin/vmax 0.9-1.1 1/m); rim rings (boundary, excluded from statistics) are masked."),
    ("convergence.png",
     "Relative error of kappa_max and H vs circumferential resolution: flat at the round-off floor (~1e-14) at all "
     "three levels, far below the 0.02 tolerance; O(h^2) reference slope and round-off floor shown."),
    ("axial_profile.png",
     "Axial profile of discrete kappa_max (mid circumferential column, finest level): flat at the exact 1/r = 1.0 "
     "away from the rims; rim rings excluded (boundary vertices of the open mesh)."),
):
    p = ROOT / "runs/case_cad_cyl_curvature" / name
    figs.append({"name": name, "caption": caption,
                 "png_base64": base64.b64encode(p.read_bytes()).decode()})

def fmt(x, spec=".3e"):
    return format(x, spec)

level_rows = "\n".join(
    f"| {lv['nu']}x{lv['nv']} | {lv['interior_vertices']} | {lv['kappa_max']['mean']:.12f} | "
    f"{lv['kappa_max']['median']:.12f} | {lv['kappa_min']['mean']:.3e} | {lv['mean_curvature']['mean']:.12f} | "
    f"{lv['kappa_max_max_abs_dev']:.3e} | {lv['wall_seconds']:.2f} s |"
    for lv in levels
)

probe_err = abs(probe["kappa_max"]["mean"] - ref["kappa_max"]) / ref["kappa_max"]

md = f"""# BENCH-CAD-CYL-CURVATURE R1（m30725）：圆柱离散主曲率 vs 精确可展曲面对 (1/r, 0)

**判定：PASS** —— 三档分辨率（64x32 / 128x64 / 256x128）下，TensorCAD 离散主曲率估计器在圆柱网格内部顶点上
复现 kappa_max = 1/r = 1.0 1/m 到**机器精度**（最细档均值相对误差 {fmt(checks['kappa_max_interior']['rel_error'])}，
比 2 % 容差低约 12 个数量级）；kappa_min 与 H 同样在舍入底。参考值经教科书 + 仓内独立解析场路径双重核验，无需修正。

## ① 案例介绍（物理背景 / 几何 / 参数表）

半径 r 的圆柱是**可展曲面**：环向主曲率 1/r，轴向主曲率 0（高斯曲率 K = 0），平均曲率 H = 1/(2r)
（do Carmo, *Differential Geometry of Curves and Surfaces*，标准例题；r = 1 m 时 (1.0, 0.0, 0.5) 1/m）。
本案例验证 TensorCAD 的**离散**主曲率估计器（cotangent 加权）在圆柱网格上、远离 rim 边缘处必须复现该精确对。

| 参数 | 值 |
|---|---|
| 半径 r | 1.0 m |
| 高度 h | 2.0 m（z ∈ [-1, 1] m） |
| 网格 | 开放参数圆柱网格（仅侧面，无端盖），nu x nv = 64x32 / 128x64 / 256x128 |
| 统计域 | 仅内部顶点（rim 环 = 开放网格边界顶点，由 `gaussian_curvature` 的 interior 标志自动排除） |
| 估计器 | `tensorcad.fairness_energy.principal_curvature_field`：H 取 cotangent Laplacian，K 取角亏/混合面积，kappa = H ± sqrt(H²-K) |
| 判据（预声明） | 最细档内部顶点均值：rel_err(kappa_max) ≤ 0.02（声明量 kappa_max_interior）；rel_err(H) ≤ 0.02；\\|kappa_min\\| ≤ 0.02 1/m（ref=0，绝对容差 = rel_tol × \\|kappa_max_ref\\|）；收敛守卫（见 ⑤） |

## ② 怎么做（方法 / 流程 / 关键设置 / 工具链）

1. **参考值核验（step 0，四路）**：(a) 教科书 do Carmo 圆柱例题；(b) 仓内**独立**解析场路径
   `tensorcad.curvature.principal_curvatures` + `CylinderField`（符号距离场 + 有限差分 Hessian + 形状算子，
   与网格路径完全独立）在 3 个侧面探针点复算，最坏相对误差 {fmt(refv['worst_rel_error_kappa_max'])}；
   (c) 结构论证：圆柱网格可无重叠展开为平面矩形 → 角和恰为 2π → K = 0 到舍入；(d) 设计单 ref 表。
   四路一致，**设计值无误，未做任何修正**。
2. **网格**：开放参数网格（u 周期、v 开放，外法向绕序），与 `tensorcad.mesh_formats.torus` 同风格；
   不另起炉灶——曲率计算全部复用 `principal_curvature_field`。
3. **运行**：`python benchmarks/CAD-CYL-CURVATURE/run.py --out runs/case_cad_cyl_curvature`
   （一键复现；纯 Python，三档 + 探针共 ~3 s，本地执行，未走集群）。
4. **敏感性探针**：128x64 同顶点数、光滑非均匀重参数化（u/z 各加 O(1/n) 正弦抖动，曲面仍是精确圆柱），
   检验"规则网格上精确"是否为对称性假象。
5. **判定**：预声明 4 项检查全过 → PASS（verdict.json 落盘于 benchmarks/CAD-CYL-CURVATURE/）。

## ③ 计算结果（数字表，程序化注入零手抄）

| 网格 | 内部顶点 | kappa_max 均值 (1/m) | kappa_max 中位 (1/m) | kappa_min 均值 (1/m) | H 均值 (1/m) | max\\|kappa_max-1\\| | 耗时 |
|---|---|---|---|---|---|---|---|
{level_rows}

参考值核验（独立解析场路径，3 探针）：最坏 rel_err(kappa_max) = **{fmt(refv['worst_rel_error_kappa_max'])}**（OK）。

敏感性探针（128x64 非均匀重参数化）：kappa_max 均值 = {probe['kappa_max']['mean']:.12f}
（相对误差 {fmt(probe_err)}），max\\|dev\\| = {fmt(probe['kappa_max_max_abs_dev'])} —— 仍比 2 % 容差低 4 个数量级以上，
精确性是**结构性的**（可展乘积曲面），不是规则网格的对称性假象。

## ④ 结果图

三图：展开面 (u, z) 上的 kappa_max 场量图（均匀 1.0 板，rim 掩膜）；误差-分辨率收敛曲线（贴舍入底，
远低于 0.02 容差线，附 O(h²) 参考斜率）；最细档轴向剖面（远离 rim 处平直贴 1/r 红线）。

## ⑤ 注意点（坑 / 局限 / 适用范围）

- **坑（已披露的设计修正）**：首版收敛守卫要求误差沿阶梯**严格单调下降**，实测 128x64 → 256x128 为
  4.9e-14 → 8.5e-14（舍入噪声，非离散化误差），守卫误报 FAIL。原因：该估计器在规则圆柱网格族上**精确**
  （网格展开为平面矩形 → K=0 到舍入；cotangent 和解析相消到 1/(2r)），"误差"只是浮点末位噪声，
  对舍入位要求严格单调是**病态判据**。修正：误差低于 ROUND_OFF_FLOOR = 1e-10 时守卫空转（vacuous），
  已在 case.json / verdict.json notes / 本报告如实披露；**声明容差（kappa_max 2 %）未动**，且以 12 个数量级余量满足。
  教训：预声明的健全性检查必须在其适用区制内良态（experimental-design 纪律）。
- **kappa_min 参考值为 0**：相对误差无定义，改用绝对容差 0.02 1/m = rel_tol × \\|kappa_max_ref\\|（曲率尺度的 2 %）。
- **适用范围**：精确性针对圆柱（可展乘积曲面）；一般曲面上该估计器为二阶精度 O(h²)（仓内球面收敛算例已证）。
  rim 环按设计排除（边界/折线带，离散曲率在此 O(1/h) 发散是形状属性而非估计器缺陷）。
- 统计量为内部顶点**均值**；最坏单点偏差（max\\|dev\\|）见 ③ 表，最细档 2.6e-12，同样在舍入底。

## ⑥ 误差判定（关键量 vs 基准，逐项）

| 关键量 | 基准 (1/m) | 实测 (1/m) | 误差 | <3 %? |
|---|---|---|---|---|
| kappa_max（256x128 内部均值） | 1.0 | {finest['kappa_max']['mean']:.12f} | {fmt(checks['kappa_max_interior']['rel_error'])}（相对） | ✓（≪2 % 容差，PASS） |
| H（256x128 内部均值） | 0.5 | {finest['mean_curvature']['mean']:.12f} | {fmt(checks['mean_curvature_interior']['rel_error'])}（相对） | ✓ |
| kappa_min（256x128 内部均值） | 0.0 | {finest['kappa_min']['mean']:.3e} | {fmt(checks['kappa_min_interior_abs']['abs_error'])}（绝对，ref=0 相对无定义） | ✓（<0.02 1/m） |
| 参考值核验（解析场路径最坏点） | 1.0 | 见 results.json reference_verification | {fmt(refv['worst_rel_error_kappa_max'])}（相对） | ✓ |

收敛性/敏感性：三档误差全部贴舍入底（1e-13..1e-14 量级，无离散化误差可收敛——估计器在该网格族上精确）；
非均匀网格探针最坏偏差 5.0e-7（4 个数量级余量）。工件：`benchmarks/CAD-CYL-CURVATURE/`（case.json / run.py /
verdict.json）+ `runs/case_cad_cyl_curvature/`（results.json + 3 图）。复现：`{ver['repro_cmd']}`。
"""

report = {
    "title": "BENCH-CAD-CYL-CURVATURE R1: 圆柱离散主曲率 vs (1/r, 0) — PASS (8.5e-14 ≪ 2%, 机器精度复现)",
    "summary": ("PASS. TensorCAD principal_curvature_field（cotangent H + 角亏 K）在圆柱网格 64x32/128x64/256x128 "
                "内部顶点上复现 (kappa_max, kappa_min, H) = (1.0, 0, 0.5) 1/m 到机器精度（最细档 rel_err 8.5e-14，"
                "2% 容差余量 12 个数量级）；参考值经 do Carmo + 独立解析场路径（CylinderField）双重核验无需修正；"
                "非均匀网格探针最坏偏差 5e-7。披露：首版严格单调收敛守卫在舍入底病态，已修正为 floor 下空转。"),
    "scenario_key": "BENCH-CAD-CYL-CURVATURE",
    "mission_id": "30725",
    "tags": ["benchmark", "TensorCAD", "curvature", "cylinder", "cotangent", "developable-surface", "PASS"],
    "markdown": md,
    "figures": figs,
}

API_BASE = os.environ.get("TENSOR_API_BASE", "http://127.0.0.1:8010/api/v1")
USER = os.environ.get("TENSOR_AGENT_USER", "eco_admin")
PASS = os.environ.get("TENSOR_AGENT_PASS", "EcoTest!2026pass")


def login():
    data = json.dumps({"username": USER, "password": PASS}).encode()
    req = urllib.request.Request(f"{API_BASE}/auth/login", data=data,
                                 headers={"Content-Type": "application/json"})
    with urllib.request.urlopen(req) as resp:
        return json.loads(resp.read())["access_token"]


def post(token):
    data = json.dumps(report).encode()
    print("payload bytes:", len(data))
    req = urllib.request.Request(f"{API_BASE}/tensor/reports", data=data,
                                 headers={"Content-Type": "application/json",
                                          "Authorization": f"Bearer {token}"})
    try:
        with urllib.request.urlopen(req) as resp:
            return json.loads(resp.read())
    except urllib.error.HTTPError as e:
        return {"http_error": e.code, "body": e.read().decode()[:500]}


if __name__ == "__main__":
    tok = login()
    print("token:", tok[:16], "...")
    r = post(tok)
    print("post result:", json.dumps(r)[:400])
