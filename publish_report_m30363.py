#!/usr/bin/env python3
"""Build and post the m30363 CAD-CONE-SURFACE-LADDER acceptance report."""
import base64
import json
import os
import urllib.request
import urllib.error

API_BASE = os.environ.get("TENSOR_API_BASE", "http://127.0.0.1:8010/api/v1")
USER = os.environ.get("TENSOR_AGENT_USER", "eco_admin")
PASS = os.environ.get("TENSOR_AGENT_PASS", "")

REPO = "/root/tp-agent/work/m30363"


def login():
    data = json.dumps({"username": USER, "password": PASS}).encode()
    req = urllib.request.Request(
        f"{API_BASE}/auth/login", data=data,
        headers={"Content-Type": "application/json"})
    with urllib.request.urlopen(req) as resp:
        return json.loads(resp.read())["access_token"]


def main():
    with open(f"{REPO}/runs/case_cad_cone_surface_ladder/results.json") as f:
        res = json.load(f)
    got = {int(k): v for k, v in res["got"].items()}
    rel = {int(k): v for k, v in res["rel_error"].items()}
    absrel = {int(k): v for k, v in res["abs_rel_error"].items()}
    ref = res["ref"]["surface_area"]
    tol = res["tolerance"]["rel_tol"]
    order = res["observed_order_area"]

    fig_b64 = base64.b64encode(
        open(f"{REPO}/runs/case_cad_cone_surface_ladder/convergence.png", "rb").read()
    ).decode()

    markdown = f"""# CAD-CONE-SURFACE-LADDER — 锥面奇异点网格表面积收敛验证（m30363）

## ① 案例与参考值
直圆锥（底半径 r=1.0 m，高 h=2.0 m，母线 l=sqrt(r²+h²)=sqrt(5)=2.23606797749979 m）。
网格积分表面积必须收敛到精确闭式 **A = π·r·l + π·r² = 10.166407384630519 m²**。
锥顶为单顶点（锥面几何奇异点），相对光滑体（球/椭球/环）构成新的几何 Regime，
本案例度量三角剖分在奇异点附近的鲁棒性与收敛。
参考值出处：`tensorcad/mesh_volume.py::analytic_cone_area`（代码内求值 `π·r·(r+sqrt(r²+h²))`，
与 `π·r·l + π·r²` 独立推导一致到 1.7e-16，非手抄）。

## ② 方法与实现
复用 TensorCAD 既有闭体校验机制（`tensorcad.mesh_volume`）：`cone_mesh`（内接 N 棱锥+三角底盖）
→ `check_closed_body`（散度定理体积 + 质心四面体第二求和路线 + 三角面积 + 水密/拓扑审计）。
3 档径向分辨率阶梯 n_radial = [32, 64, 128]，逐档计算表面积相对误差。
判据（先于运行声明）：① 最细档 |rel_err| ≤ 2%；② |rel_err| 逐档单调递减；③ 观测收敛阶≈2。
一键复现：`python benchmarks/CAD-CONE-SURFACE-LADDER/run.py --out runs/case_cad_cone_surface_ladder`。

## ③ 参数表
| 参数 | 值 |
|---|---|
| r_m | 1.0 m |
| h_m | 2.0 m |
| slant_l_m | 2.23606797749979 m |
| n_radial_ladder | [32, 64, 128] |
| rel_tol | 0.02 |
| 网格含义 | n_radial（单一径向分段；锥顶单顶点） |

## ④ 对照表（ref vs got）
| 档 | n_radial | 网格面积 A (m²) | 相对误差 | 打勾 |
|---|---|---|---|---|
| 1 | 32 | 10.128239395900385 | -0.003754 (0.375%) | ✓ |
| 2 | 64 | 10.156851584779773 | -0.000940 (0.094%) | ✓ |
| 3 | 128 | 10.164017571100235 | -0.000235 (0.0235%) | ✓ |
| 参考 | — | 10.166407384630519 | — | — |

## ⑤ 收敛性与敏感性
- **单调性**：|rel_err| 0.375% → 0.094% → 0.0235% 逐档递减（monotonicity=True）。
- **收敛阶**：对 h=2πr/n_radial 的最小二乘斜率 = **1.999**（二阶收敛，符合内接分段线性棱锥预期）。
  注：`mean_edge_length` 对锥不是好 h（侧棱恒长 l，仅底弦收缩），故按径向弧长计阶。
- **拓扑**：三档均水密、欧拉示性数=2（闭流形）、无缺陷；两求和路线差 ≤1e-10。
- **敏感性**：独立闭式复算（n·r·sin(π/n)·sqrt(l²−r²sin²(π/n)) + ½n·r²·sin(2π/n)）与网格求和逐位一致。

## ⑥ 误差判定
最细档（n_radial=128）表面积相对误差 **0.0235% ≪ 3%**（且 ≪ 2% 容差）→ **PASS**。
误差为负（内接棱锥低于锥面），随分辨率以二阶速率归零，锥顶奇异点未引入任何鲁棒性退化。

## 失败模式与工件
无失败。工件：`benchmarks/CAD-CONE-SURFACE-LADDER/{{case.json,run.py,verdict.json}}`、
`runs/case_cad_cone_surface_ladder/{{results.json,convergence.png}}`。
"""

    report = {
        "title": "CAD-CONE-SURFACE-LADDER: 锥面奇异点网格表面积收敛验证 PASS",
        "summary": "PASS — 直圆锥网格积分表面积在 n_radial=[32,64,128] 阶梯上单调收敛到闭式 "
                   "π·r·l+π·r²=10.166407384630519 m²，最细档误差 0.0235%<2% 容差，观测收敛阶 1.999（二阶）。",
        "scenario_key": "BENCH-CAD-CONE-SURFACE-LADDER",
        "mission_id": 30363,
        "tags": ["benchmark", "TensorCAD", "cone", "surface-area", "apex-singularity", "convergence"],
        "markdown": markdown,
        "figures": [
            {
                "name": "convergence.png",
                "caption": "锥网格表面积相对误差 vs 径向弧长 h=2πr/n_radial（log-log）；"
                           "误差单调递减、沿 O(h²) 参考斜率、最细档 0.0235% 远低于 2% 容差线。",
                "png_base64": fig_b64,
            }
        ],
    }

    with open("/tmp/report_m30363.json", "w") as f:
        json.dump(report, f)

    token = login()
    data = json.dumps(report).encode()
    req = urllib.request.Request(
        f"{API_BASE}/tensor/reports", data=data,
        headers={"Content-Type": "application/json",
                 "Authorization": f"Bearer {token}"})
    try:
        with urllib.request.urlopen(req) as resp:
            result = json.loads(resp.read())
            print("Report posted:", json.dumps(result)[:300])
    except urllib.error.HTTPError as e:
        body = e.read().decode()
        print(f"HTTP {e.code}: {body}")


if __name__ == "__main__":
    main()
