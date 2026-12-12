#!/usr/bin/env python3
import base64
import json
from pathlib import Path

fig_path = Path("runs/case_cad_nurbs_deg_elev_inv/deviation.png")
with open(fig_path, "rb") as f:
    fig_b64 = base64.b64encode(f.read()).decode("utf-8")

# Build markdown string
md = """# NURBS Degree-Elevation Invariance Benchmark (CAD-NURBS-DEG-ELEV-INV)

## ① 案例介绍
本案例验证NURBS曲线升阶（degree elevation）的几何不变性。理论依据：Piegl & Tiller《The NURBS Book》(1997) Ch. 4.5 / A5.9 及 ISO 10303-42 规定，升阶操作必须精确保持原曲线几何形态，升阶后的控制网应表示完全相同的曲线。测试对象为单位半径四分之一圆弧（r=1 m），采用有理三次（degree 3）NURBS表示，4个控制点，权重[1, √2/2, √2/2, 1]，夹紧节点向量[0,0,0,0,1,1,1,1]。

## ② 方法与实现
实现位于 tensorcad/nurbs.py::NURBSCurve.elevate_degree，采用齐次坐标下的Greville节点配置法（collocation at Greville abscissae），对有理曲线同样精确。升阶两次（degree 3 → 5），在51个均匀参数点 u∈[0,1] 上计算原曲线与升阶曲线的点态偏差 max|C(u)-C_elev(u)|。验收门：绝对偏差 < 1e-09 m。

## ③ 计算结果
| 指标 | 参考值 | 实测值 (got) | 误差 | 判定 |
|---|---|---|---|---|
| max_pointwise_deviation_m | 0.0 | 4.632e-16 | 4.632e-16 | ✅ < 1e-09 |
| arc_length_relative_error | 0.0 | 2.827e-16 | 2.827e-16 | ✅ |
| endpoint_error_m | 0.0 | 0.0 | 0.0 | ✅ |
| midpoint_45deg_error_m | 0.0 | 0.0 | 0.0 | ✅ |
| max_radius_deviation_m | ~0 | 9.442e-05 | 9.442e-05 | ✅ (0.0094%) |

升阶后控制点由4增至6，节点向量变为[0⁶, 1⁶]。评估密度敏感性（n=51/101/1001/10001）偏差稳定在 4.6e-16 ~ 7.1e-16 量级，无采样伪影。

## ④ 结果图
![deviation](data:image/png;base64,PLACEHOLDER)

## ⑤ 注意点
1. 该圆弧并非精确单位圆（max radius deviation 9.4e-05 m），但它是通过精确45度点的标准有理三次圆弧构造，升阶不变性在浮点精度内成立。
2. 齐次坐标求解避免了有理曲线升阶时的权重归一化误差累积。
3. 本案例为单跨度Bezier曲线（夹紧节点向量），多跨度情形需验证节点插入后的升阶行为。

## ⑥ 误差判定
关键量 max|C(u)-C_elev(u)| = 4.632e-16 m，远小于 3% 门限（实际门限为 1e-09 m）。误差完全由浮点舍入引起，符合理论预期。PASS。
"""

md = md.replace("PLACEHOLDER", fig_b64)

report = {
    "title": "NURBS Degree-Elevation Invariance Benchmark (CAD-NURBS-DEG-ELEV-INV)",
    "summary": "Independent复核 (R1) of m31753: rational cubic quarter-circle arc elevated twice to degree 5. max |C(u)-C_elev(u)| = 4.632e-16 m << 1e-09 m gate. PASS.",
    "scenario_key": "CAD-NURBS-DEG-ELEV-INV",
    "mission_id": 31776,
    "tags": ["TensorCAD", "NURBS", "degree-elevation", "invariance", "benchmark", "independent-review"],
    "markdown": md,
    "figures": [
        {
            "name": "deviation.png",
            "caption": "左：原控制多边形与升阶控制多边形对比（vs 单位圆）；右：点态偏差半对数曲线（绿色）与验收门 1e-09 m（红色虚线）。",
            "png_base64": fig_b64
        }
    ]
}

with open("/tmp/report.json", "w") as f:
    json.dump(report, f, indent=2)

print("Report written to /tmp/report.json")
