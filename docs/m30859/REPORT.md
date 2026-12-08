# CAD-ELLIPSOID-SURFACE-LADDER — 求解器修正 R1（m30859）

## ① 问题与参考值出处

**案例**：三轴椭球（a=1.5, b=1.0, c=0.7）网格积分表面积 vs 收敛 quadrature 精确值，
6 级 icosphere 细分阶梯（levels 0..5）。

**上轮（m30808）未达标**：上轮仅新增 `case.json` + `run.py`，run.py 为独立重实现——
不读 case.json、不计算观测阶、不检查水密性、不独立复算参考值，verdict.json 写入
`runs/`（非提交物）且格式不完整（缺 `observed_order`/`watertight`/参考溯源）。即
"自证式" benchmark：参考值与网格同源，无法证明收敛是真实的。

**参考值出处**：`tensorcad/analytic_solids.py::ellipsoid_surface_area([1.5,1.0,0.7])`
= **13.984244729192397 m²**。三轴椭球表面积无初等闭式（椭圆积分），由收敛的
张量 Gauss-Legendre quadrature 求值（默认阶 64→128，相对容差 1e-11），非手抄。

**本轮独立四路复算**（共享零代码）：
| 路线 | 值 | 与主值相对差 |
|---|---|---|
| analytic_solids 收敛 quadrature | 13.984244729192397 | — |
| 独立 GL 阶 128（不同节点/权重装配） | 13.984244729192397 | 0.0 |
| 独立 GL 阶 256 | 13.984244729192520 | 8.8e-15 |
| mpmath 50 位 GL 阶 128 | 13.984244729192563 | 1.2e-14 |
| 扁球闭式交叉（a=b=1.5, c=1.0） | 22.25018434298534 | 1.5e-14（vs 期望） |

四路最大两两相对差 **1.2e-14**，远低于 1e-12 门限。

## ② 方法与实现

**修正**（最小改动、可解释）：
1. **重写 `benchmarks/CAD-ELLIPSOID-SURFACE-LADDER/run.py`**：镜像同仓
   `CAD-ELLIPSOID-VOLUME-LADDER` 的验证单结构——读 case.json（机器注入唯一事实源）、
   复用 `tensorcad.mesh_volume.ellipsoid_convergence_study`（散度定理体积 + 三角形面积和 +
   水密性/拓扑审计）、计算全部门（all_negative / monotonic / pass_tol / watertight /
   observed_order）、verdict.json 写入 benchmark 目录（提交物）。
2. **新增独立参考复算**：`_verify_reference()` 四路（analytic_solids / 独立 GL /
   mpmath 50 位 / 扁球闭式交叉），任一路超 1e-12 即拒绝运行（`RuntimeError`）。
3. **新增回归单元测试**（`tests/test_mesh_volume.py`）：
   - `test_ellipsoid_surface_area_converges_at_second_order`：表面积二阶收敛（修前
     无此测试；上轮 run.py 不产生该验证）。
   - `test_ellipsoid_surface_ladder_verdict_is_independently_verified`：验证单必须携带
     独立参考证明（≥3 路线、spread≤1e-12、mission_id=m30859、observed_order≈2、
     watertight）。**对上轮 run.py 必失败**（缺字段/错 mission_id），对本轮通过。

**工具链**：numpy 三角形面积和（`triangle_area`）、`observed_order`（log|err| vs log h
最小二乘斜率）、`audit_watertightness`（开边/非流形/重复面/绕向）。

## ③ 参数表

| 参数 | 值 |
|---|---|
| 半轴 (a, b, c) | (1.5, 1.0, 0.7) m |
| 细分等级 | 0..5（面数 = 20·4^level） |
| 参考值 | 13.984244729192397 m²（收敛 quadrature） |
| 容差 | 相对误差 ≤ 0.02（最细级） |
| 单调性 | abs(rel_err) 逐级递减 |
| 内接多面体 | 全部误差为负 |
| 参考复算门限 | 四路两两相对差 ≤ 1e-12 |

## ④ 对照表（ref vs got + 误差）

| level | 面数 | 顶点 | h (m) | A_mesh (m²) | A 相对误差 | 判定 |
|---|---|---|---|---|---|---|
| 0 | 20 | 12 | 1.1539 | 10.6428307491 | -0.23894133 | ✗（粗） |
| 1 | 80 | 42 | 0.6392 | 12.9801039082 | -0.07180515 | ✗（粗） |
| 2 | 320 | 162 | 0.3286 | 13.7207004885 | -0.01884580 | ✓ |
| 3 | 1280 | 642 | 0.1655 | 13.9175357357 | -0.00477030 | ✓ |
| 4 | 5120 | 2562 | 0.0829 | 13.9675153718 | -0.00119630 | ✓ |
| 5 | 20480 | 10242 | 0.0415 | 13.9800591225 | **-0.00029931** | **✓** |

最细级（level 5）相对误差 **0.0299%**，远低于 2% 容差（**<3% 判定：是**）。
参考值四路独立复算一致（spread 1.2e-14）。

## ⑤ 收敛性/敏感性（≥2 点）

1. **观测阶**：`observed_order(area_error)` = **2.007**（理论二阶，分段线性内接多面体）。
   误差比逐级趋近 4（0.2389/0.0718=3.33 → 0.001196/0.000299=4.00），即 h 减半误差减 4 倍。
2. **单调性**：abs(rel_err) 逐级递减（0.2389 → 0.0718 → 0.0188 → 0.00477 → 0.00120 →
   0.000299），全部 6 级严格单调。
3. **水密性**：全部 6 级 `watertight=True`、`topologically_closed=True`、开边=0、χ=2。
4. **参考敏感性**：四路独立复算（含 mpmath 50 位）最大两两相对差 1.2e-14——参考值
   已"停止移动"，非单一 quadrature 的意见。

## ⑥ 失败模式与工件路径

- **上轮失败模式**：自证式 benchmark（参考与网格同源、无独立复算、无观测阶/水密性、
  verdict 缺字段）。本轮的 `test_ellipsoid_surface_ladder_verdict_is_independently_verified`
  对上轮 run.py 必失败（缺 `watertight_all_rungs`/`observed_order_area`/`provenance`、
  mission_id 错），对本轮通过。
- **工件**：
  - `benchmarks/CAD-ELLIPSOID-SURFACE-LADDER/verdict.json`（提交物，PASS）
  - `benchmarks/CAD-ELLIPSOID-SURFACE-LADDER/run.py`（修正后）
  - `tests/test_mesh_volume.py`（新增 2 个回归测试）
  - `runs/case_cad_ellipsoid_surface_ladder/results.json`、`convergence.png`（本地）
- **验证**：`pytest tests/test_mesh_volume.py tests/test_analytic_solids.py` → 66 passed；
  `python benchmarks/CAD-ELLIPSOID-SURFACE-LADDER/run.py --out runs/case_cad_ellipsoid_surface_ladder` → PASS。
