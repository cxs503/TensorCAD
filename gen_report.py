#!/usr/bin/env python3
import json
import base64
from pathlib import Path

fig_path = Path('runs/case_cad_ellipse_arc_length/figures/cad_ellipse_arc_length.png')
b64 = base64.b64encode(fig_path.read_bytes()).decode('utf-8')

report = {
  "title": "独立复核 R1: CAD-ELLIPSE-ARC-LENGTH (m35766)",
  "summary": "独立复核 TensorCAD benchmark CAD-ELLIPSE-ARC-LENGTH。上轮报告 PASS，本单重跑验证：NURBS 椭圆周长 vs 第二类完全椭圆积分 4aE(e)。参考值 5.105399772679625 m 经 scipy/mpmath 独立验证无误。重跑结果与上轮一致（worst rel err 3.833e-09 < 1e-4 容差），PASS。无篡改迹象。",
  "scenario_key": "CAD-ELLIPSE-ARC-LENGTH",
  "mission_id": 35766,
  "tags": ["benchmark", "independent-review", "TensorCAD", "NURBS", "ellipse-perimeter"],
  "markdown": "## ① 案例介绍\n\n**物理背景**：椭圆周长 L = 4aE(e)，其中 a=1.0 m, b=0.6 m, 偏心率 e=sqrt(1-(b/a)^2)=0.8，E(e) 为第二类完全椭圆积分。\n\n**几何构造**：通过仿射变换（x 缩放 a, y 缩放 b）对单位圆 NURBS 曲线进行精确映射，利用 NURBS 仿射不变性（Piegl & Tiller 4.2.2）获得精确有理二次椭圆曲线。\n\n**参数表**：\n| 参数 | 值 |\n|---|---|\n| a (m) | 1.0 |\n| b (m) | 0.6 |\n| e | 0.8 |\n| 阶数阶梯 | [8, 16, 24, 32] |\n| 容差 (rel) | 1e-4 |\n\n## ② 方法与实现\n\n**测量路线 A**：tensorcad.nurbs.NURBSCurve.arc_length(order) 作用于仿射缩放后的圆曲线。\n**交叉验证 B**：tensorcad.dg_handoff.ellipse_perimeter(a, b, order)（独立三角参数化）。\n**交叉验证 C**：dg_handoff.curve_geometry_report 周长输出。\n\n**参考值来源**：4*a*E(e) 通过 mpmath (50 digits)、scipy.special.ellipe、直接定义积分、仓库内 ellipse_perimeter(order=48) 四路独立复算，均与声明值 5.105399772679625 一致（相对误差 < 1e-16）。\n\n## ③ 计算结果\n\n| 阶数 | NURBS 周长 (m) | 相对误差 | 状态 |\n|---|---|---|---|\n| 8 | 5.10539975310861 | 3.833e-09 | PASS |\n| 16 | 5.10539977267963 | 3.479e-16 | PASS |\n| 24 | 5.10539977267963 | 1.740e-16 | PASS |\n| 32 | 5.10539977267963 | 0.0 | PASS |\n\n## ④ 结果图\n\n![NURBS 椭圆构造与收敛阶梯](runs/case_cad_ellipse_arc_length/figures/cad_ellipse_arc_length.png)\n\n上图 (a) 展示精确 NURBS 椭圆与控制多边形；(b) 展示三条路线的相对误差随 Gauss-Legendre 阶数的超指数收敛（阶数 16 即达到双精度舍入饱和 ~1e-16）。\n\n## ⑤ 注意点\n\n- 收敛性：被积函数解析，Gauss-Legendre 求积呈现超指数收敛，阶数 8 已达 3.8e-9，阶数 16 进入舍入误差平台。\n- 几何完整性：隐式残差 max|x^2/a^2+y^2/b^2-1| = 6.66e-16，闭合间隙 0.0，构造精确。\n- 路线一致性：路线 A 与 B 在所有阶数下相对偏差 <= 3.5e-16，验证实现一致性。\n\n## ⑥ 误差判定\n\n| 关键量 | 基准值 | 实测值 (worst) | 相对误差 | <3%? |\n|---|---|---|---|---|\n| 椭圆周长 | 5.105399772679625 m | 5.10539975310861 m (order 8) | 3.833e-09 | ✅ 是 |\n\n**复核结论**：独立重跑结果与上轮完全一致，参考值出处可靠，无篡改迹象，**PASS**。",
  "figures": [
    {
      "name": "cad_ellipse_arc_length.png",
      "caption": "NURBS ellipse construction and perimeter convergence ladder",
      "png_base64": b64
    }
  ]
}

with open('/tmp/report.json', 'w') as f:
    json.dump(report, f)
print('Report written to /tmp/report.json')
