# CAD-ICECHANNEL-VOLUME-CONSERVATION

## 1. 案例介绍 (Case Introduction)

**物理背景**: 冰区航道走廊（Ice-channel corridor）是船舶总体性能中冰区航行模块的关键几何组件。本案例验证航道走廊生成器在三维网格体积与二维平面体积之间的一致性。

**几何描述**: 航道走廊由一条大圆中心线（Great-circle centreline）生成，两侧偏移半宽（width/2）并在地形转弯处进行倒角（mitered）。走廊深度延伸至冰龙骨线（ice keel line）。

**参数表**:
| 参数 | 值 | 单位 |
|------|----|----|
| 路线 | DE_LONG_PEVEK_ROUTE | - |
| 宽度 (Width) | 250.0 | m |
| 深度 (Depth) | 11.0 | m |
| 大圆中心线长度 | ~1061.79 | km |

## 2. 方法与实现 (Method & Implementation)

**验证原理**: 航道走廊是一个封闭的三维实体。其体积可以通过两条**独立**的积分路径计算：

1.  **三维网格路径 (3-D Mesh)**: 使用散度定理（Divergence Theorem）对封闭三角网格进行积分，得到有符号网格体积 $V_{mesh}$（`tensorcad.mesh.total_signed_volume`）。
2.  **二维平面路径 (2-D Plan)**: 平面求积（planar quadrature）——对走廊多边形（左墙 + 反向右墙）用鞋带公式（shoelace formula）求面积，再乘以深度：$V_{plan} = A_{polygon} \times D$。

**守恒不变量**: 两条路径（3-D 散度定理 vs 2-D 平面求积）的体积应当一致到机器精度。这是走廊生成器的守恒不变量。

**第二参考（mitered 面积保持）**: 斜接偏移（mitered offset）的走廊多边形面积等于 `plan_length × width`（到机器精度），因此 `plan_length × width × depth` 是第二个 2-D 闭式参考。两条 2-D 路径（公式 vs 鞋带求积）也必须一致。

**验证控制**:
- **拓扑审计**: 网格必须水密（watertight）、边流形（edge-manifold）、Euler 特征数 2、无自交。
- **不变性控制**: 散度定理体积在刚体运动（平移/旋转）下不变（< 1e-9）。
- **证伪控制**: 移动一个顶点（1% 宽度）必须使体积变化超过容差（> 1e-6），证明测量不是硬编码。

**工具链**:
-   `tensorcad.icechannel.ice_channel`: 生成航道几何（中心线、倒角墙壁）。
-   `tensorcad.icechannel.build_channel_mesh`: 构建结构化四边形条带的三维网格。
-   `tensorcad.mesh.total_signed_volume`: 计算网格的有符号体积（散度定理）。
-   `tensorcad.geometry_audit.audit_watertightness`: 水密性拓扑审计。

## 3. 计算结果 (Results)

| 物理量 | 参考值 (Ref) | 计算值 (Got) | 相对误差 | 判定 |
|--------|-------------|-------------|----------|------|
| 平面体积（公式）($V_{plan}$) | 2,920,607,332.310435 m³ | 2,920,607,332.310435 m³ | - | - |
| 平面体积（鞋带求积） | - | 2,920,607,332.310299 m³ | 4.64e-14 | PASS |
| 网格体积 ($V_{mesh}$) | - | 2,920,607,332.311238 m³ | 3.21e-13 | PASS |

**判定标准**: 相对误差 $\le 1.0 \times 10^{-6}$。
**结果**: 网格体积 vs 平面求积体积的相对误差为 $3.21 \times 10^{-13}$，远小于容差，**PASS**。

**验证控制结果**:
| 控制 | 值 | 判定 |
|------|-----|------|
| 水密性 | open_edges=0, Euler χ=2 | PASS |
| 平移不变性 | 2.72e-12 | PASS (< 1e-9) |
| 旋转不变性 | 3.51e-13 | PASS (< 1e-9) |
| 证伪（1% 顶点扰动） | 2.87e-04 | PASS (> 1e-6) |

## 4. 误差分析 (Error Analysis)

-   **误差来源**: 网格体积的微小误差主要来源于浮点数运算的舍入误差（Floating-point rounding error）。由于网格由结构化四边形构成，且中心线投影是精确的，几何构造本身没有近似。
-   **一致性**: 三条独立路径（2-D 公式、2-D 鞋带求积、3-D 散度定理）的结果高度一致，验证了航道走廊生成器的几何守恒性。
-   **mitered 面积保持**: 鞋带求积面积与 `plan_length × width` 的相对差为 4.64e-14，确认斜接偏移保持面积（到机器精度）。

## 5. 注意点 (Notes & Limitations)

-   **投影精度**: 中心线使用方位等距投影（Azimuthal-equidistant projection）转换到大圆距离平面。该投影在径向保持距离精确，切向有微小膨胀（在 1061 km 尺度上约 0.46%），但走廊宽度（250 m）远小于投影尺度，因此宽度方向的投影误差可忽略（二阶小量 $\sim 1.5 \times 10^{-9}$）。
-   **倒角限制**: 转弯处的倒角长度受 `MAX_MITER_FACTOR` 限制，防止尖锐转弯产生异常尖刺。本案例路线转弯平缓，未触发限制。
-   **适用范围**: 本验证针对默认参数（250 m 宽，11 m 深）和标准路线。极端宽度或深度可能需要额外验证。
-   **平移不变性**: 大平移（> 1e6 m）下浮点消减使体积误差升至 ~1e-7；本验证使用 100-300 m 平移（< 1e-9）。

## 6. 失败模式与工件 (Failure Modes & Artifacts)

-   **失败模式**: 如果中心线自相交或转弯过锐导致走廊自重叠，网格体积可能失效（`ice_channel` 的 `MIN_SEGMENT_KM` 与 `mitre_excursion_m` 守卫拒绝此类输入）。
-   **回归测试**: `tests/test_icechannel_volume_conservation.py`（5 个测试：散度定理 vs 鞋带求积守恒、mitered 面积保持、水密性、刚体不变性、证伪控制）。
-   **工件路径**: `runs/case_cad_icechannel_volume_conservation/results.json`, `verdict.json`；`benchmarks/CAD-ICECHANNEL-VOLUME-CONSERVATION/verdict.json`。
