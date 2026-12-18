# CAD-HEXPRISM-VOLUME Benchmark Report

## 1. 案例介绍
物理背景：正六棱柱（6 个侧面 + 2 个正六边形端盖）是可被三角网格精确表示的凸多面体，其散度定理体积应等于闭式解 $V=(3\sqrt{3}/2)\,s^2\,h$。与矩形盒相比，非矩形六重对称截面覆盖了凸多边形端盖扇形三角化（cap fan）路径。

| 参数 | 值 |
|---|---|
| Regular hexagon side s (m) | 1.0 |
| Sides n | 6 |
| Prism height h (m) | 2.0 |
| Circumradius R = s/(2 sin(pi/n)) (m) | 1.000000 |
| Hexagon area A (m^2) | 2.598076211353316 |
| Reference volume V (m^3) | 5.196152422706632 |

参考值出处：闭式解在 run.py 内以代码求值（非手抄），并由三条独立路线复核：(a) 一般正多边形面积公式 A=(n/2)R²sin(2π/n) 与案例参考相对差 3.42e-16；(b) 6 个边长 s 的等边三角形之和 与案例参考相对差 0.00e+00；(c) 对 `regular_polygon_section` 实际顶点做鞋带公式并乘 h，与案例参考相对差 3.42e-16；截面实测边长与 s 的最大相对偏差 6.66e-16。

## 2. 方法与实现
复用 TensorCAD 现有能力，不另起炉灶：
- 截面：`tensorcad.section_gz.regular_polygon_section(n_sides=6, radius=s/(2 sin(pi/6))=1.0)`
- 网格：`tensorcad.section_gz.prism_mesh(section, length=h)` → 12 顶点 / 20 三角面（6 侧面×2 + 2 端盖×(6−2)，实测 12 顶点 / 20 面）；网格构造时自动保证外法向
- 体积主路线：`tensorcad.mesh.total_signed_volume(mesh)`（散度定理 ∑a·(b×c)/6）
- 体积第二路线：`tensorcad.mesh_volume.volume_by_tet_centroid`（以网格质心为顶点的有符号四面体求和）
- 拓扑审计：`tensorcad.geometry_audit.audit_watertightness` + 欧拉示性数 χ=V−E+F

## 3. 计算结果
| 量 | 值 |
|---|---|
| ref (m³) | 5.196152422706632 |
| got (m³) | 5.196152422706635 |
| rel_error | 5.128e-16 |
| tolerance rel_tol | 1e-09 |
| centroid-tet 路线差 | 5.196152422706635（相对差 0.00e+00） |

控制实验（敏感性/不变性）：

| 控制 | 结果 |
|---|---|
| 截面旋转 17° | 相对差 0.00e+00 |
| 截面平移 (Δy=3.7, Δz=12.5) | 相对差 0.00e+00 |
| x0 偏移 5.0 | 相对差 0.00e+00 |
| 输入逆序（CW）重排 | 相对差 0.00e+00 |
| 证伪控制：顶点 0 径向 +1% | 相对六边形 V 变化 3.33e-03；与该扰动多边形自身鞋带面积×h 相对差 0.00e+00 |

网格闭合性：watertight=True，open_edges=0，nonmanifold_edges=0，duplicate_faces=0，winding_conflicts=0，Euler χ=2。

## 4. 结果判定
- 体积相对误差 5.128e-16 ≤ rel_tol 1e-09 → **PASS**
- 分解：网格体积公式本身（散度定理）对闭合多面体是精确恒等式，误差只剩浮点舍入量级（~1e-16）。

## 5. 注意点与局限
- 本案例是**精确可表示多面体**：不存在离散化收敛梯子（无需网格加密即应达机器精度），故收敛性由不变性控制 + 证伪控制替代；若需收敛曲线，可参考曲面族 benchmark（如 CAD-CAPSULE-VOLUME-LADDER、CAD-ELLIPTIC-SECTION-GZ）。
- `regular_polygon_section` 以底顶点落在 z=0 的 keel 约定生成截面，引入 ~1e-16 量级的坐标舍入，不影响体积。
- 结果仅覆盖凸多边形直棱柱的散度定理体积积分器；不覆盖非凸截面、曲面端盖或自相交网格。

## 6. 误差判定
- 体积相对误差 5.128e-16 vs 闭式解：**<3%** → 通过
- 参考值三条独立复算路线与案例 ref 最大相对差 6.66e-16 → 一致

工件路径：`runs/case_cad_hexprism_volume/results.json`, `runs/case_cad_hexprism_volume/geometry.png`, `runs/case_cad_hexprism_volume/error_comparison.png`
