#!/usr/bin/env python3
"""Post m29845 CAD-ELLIPSOID-VOLUME-LADDER benchmark report."""
import base64, json, os, urllib.request

BASE = os.environ["TENSOR_API_BASE"]
U = os.environ["TENSOR_AGENT_USER"]
P = os.environ["TENSOR_AGENT_PASS"]

req = urllib.request.Request(BASE + "/auth/login",
    data=json.dumps({"username": U, "password": P}).encode(),
    headers={"Content-Type": "application/json"}, method="POST")
tok = json.load(urllib.request.urlopen(req))["access_token"]

png = open("/root/tp-agent/work/m29845/runs/case_cad_ellipsoid_volume_ladder/convergence.png", "rb").read()
b64 = base64.b64encode(png).decode()

md = """## ① 案例介绍（物理背景 / 几何 / 参数表）

**CAD-ELLIPSOID-VOLUME-LADDER**（锚点 BENCH-CAD-ELLIPSOID-VOLUME-LADDER）：三轴椭球
（半轴 a=1.5, b=1.0, c=0.7）的网格积分体积必须单调收敛到解析值 **V=(4/3)πabc = 1.4π =
4.39822971502571 m³**。网格由单位 icosphere 按 (a,b,c) 缩放生成（内接多面体），非均匀曲率
（a≠b≠c）暴露了球对称所掩盖的斜三角形亏量。6 级细分阶梯：level 0..5（面数 20·4^level）。

| 参数 | 值 |
|---|---|
| 半轴 (a,b,c) | 1.5, 1.0, 0.7 |
| 细分等级 | 0,1,2,3,4,5 |
| 面数（最细级） | 20480 |
| 解析体积 | 4.39822971502571 m³ |
| 容差 rel_tol | 0.02（最细级体积 |rel_err|） |

## ② 怎么做的（方法 / 工具链）

复用 TensorCAD 既有闭体机制（`tensorcad.mesh_volume.ellipsoid_convergence_study`）：
散度定理体积 + 质心四面体第二求和路线 + 三角面积（对 Gauss-Legendre 收敛的椭球面积）+ 水密/拓扑审计。
解析参考在代码内求值（`4/3·π·a·b·c`），与 case.json 注入值一致到 0.0e+00（零手抄）。
一键复现：`python benchmarks/CAD-ELLIPSOID-VOLUME-LADDER/run.py --out runs/case_cad_ellipsoid_volume_ladder`。

## ③ 计算结果（数字表，程序化注入）

| level | 面数 | 体积 got (m³) | 体积 rel_err | |rel_err| | 面积 rel_err |
|---|---|---|---|---|---|
| 0 | 20 | 2.662958 | -0.394539 | 0.394539 | -0.238941 |
| 1 | 80 | 3.841648 | -0.126547 | 0.126547 | -0.071805 |
| 2 | 320 | 4.249397 | -0.033839 | 0.033839 | -0.018846 |
| 3 | 1280 | 4.360378 | -0.008606 | 0.008606 | -0.004770 |
| 4 | 5120 | 4.388726 | -0.002161 | 0.002161 | -0.001196 |
| 5 | 20480 | 4.395851 | -0.000541 | **0.000541** | -0.000299 |

## ④ 结果图

收敛曲线（|体积相对误差| vs 平均边长 h，log-log）：见附图。误差沿 O(h²) 参考斜率下降，
最细级已远低于 0.02 容差线。

## ⑤ 注意点（局限 / 适用范围）

- 内接多面体 ⇒ 体积误差恒为负（mesh 在椭球内），这是物理事实而非缺陷；单调性判据按此定义。
- 两条求和路线（散度定理 vs 质心四面体）在最细级一致到 ~1e-15 相对（route_diff≈0），
  证明误差来自**曲面离散**而非**积分器**——与模块设计意图一致。
- 观测收敛阶 1.985（期望 2 阶），与分段线性内接多面体理论一致。

## ⑥ 误差判定（关键量 vs 基准，逐项）

- 最细级体积 |rel_err| = **0.000541（0.054%）** ≤ 0.02 容差 → **✓ 通过（<3% 远达标）**
- 最细级面积 |rel_err| = 0.000299（0.030%）→ ✓
- 单调性：|err| 逐级递减（0.395→0.127→0.034→0.0086→0.0022→0.0005）→ ✓
- 全部误差为负（内接）→ ✓
- **verdict: PASS**（round 1, mission m29845）
"""

report = {
    "title": "m29845 CAD-ELLIPSOID-VOLUME-LADDER: 三轴椭球体积阶梯收敛验证 PASS",
    "summary": "TensorCAD 三轴椭球网格体积 vs 解析 (4/3)πabc：6 级 icosphere 细分阶梯单调收敛，最细级 |rel_err|=0.054%（容差 2%），观测收敛阶 1.985，verdict=PASS。",
    "scenario_key": "BENCH-CAD-ELLIPSOID-VOLUME-LADDER",
    "mission_id": "29845",
    "tags": ["benchmark", "TensorCAD", "ellipsoid", "volume", "convergence", "PASS"],
    "markdown": md,
    "figures": [
        {
            "name": "convergence.png",
            "caption": "CAD-ELLIPSOID-VOLUME-LADDER: 三轴椭球体积 |rel_err| vs 平均边长 h（log-log），沿 O(h²) 参考斜率收敛，最细级 0.054% 远低于 2% 容差线。",
            "png_base64": b64,
        }
    ],
}

data = json.dumps(report).encode()
req = urllib.request.Request(BASE + "/tensor/reports", data=data,
    headers={"Content-Type": "application/json", "Authorization": f"Bearer {tok}"})
try:
    with urllib.request.urlopen(req) as resp:
        print("Report posted:", json.loads(resp.read()))
except urllib.error.HTTPError as e:
    print("HTTP", e.code, e.read().decode()[:500])
