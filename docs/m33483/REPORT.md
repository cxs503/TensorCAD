# PASS — m33483 独立复核：CAD-FREE-SURFACE-TANK-EXACT 全量复现，最大相对误差 3.884e-15 ≤ 1e-10

**mission**: m33483 · **reviewed**: m33481 / `edb284c4a95275a07c15383f8e3dcc00ce363db7` · **anchor**: BENCH-CAD-FREE-SURFACE-TANK-EXACT

**headline**: PASS 按原 `repro_cmd` 重跑退出 0；独立闭式 + 精确分段多项式积分复算 12 条参考值，TensorCAD got 与重跑 verdict 逐位一致；非体积量最大相对误差 3.884e-15，体积最大绝对误差 4.441e-15 m³。未发现改参考值、放宽容差、改测试或硬编码 got。

## ① 案例介绍（物理背景 / 几何 / 参数表）

矩形棱柱液舱横倾时自由液面保持世界水平，液体重心向下舷游走，GZ 修正为负。本案例覆盖自由液面仍壁到壁的梯形区与舱底出露后的三角区，并检查体积守恒、奇对称、小角斜率及余弦律负对照。

| 参数 | 值 | 说明 |
|---|---:|---|
| 舱长 l | 4 m | 纵轴 |
| 舱宽 b | 2 m | 横剖 |
| 舱高 h | 1 m | 舱容 8 m³ |
| 装液体积 | 2 m³ | 装填率 0.25，正浮液面高 0.25 m |
| 密度比 | 0.85 | rho_liquid/rho |
| 排水体积 | 100 m³ | GZ 折算基准 |
| 横倾角 | 0, 5, 10, 20, 45 deg | 预声明五点 |
| 壁侧窗口 | 14.03624346792648 deg | atan(2h0/b) |

## ② 方法与实现

1. 先 `git merge --no-edit agent/m33481`，核对 `edb284c4` 仅新增 8 个 benchmark/report 文件；求解器与既有测试未改。
2. 原样执行 `python benchmarks/CAD-FREE-SURFACE-TANK-EXACT/run.py --out runs/CAD-FREE-SURFACE-TANK-EXACT`，未改 case 配置。
3. 独立参考不导入 benchmark 的 `independent_reference.py`：壁侧用梯形闭式，三角区由质量守恒 d²tan(phi)/2=V/l 与三角形重心重建；再用自写精确分段多项式条带积分复核。
4. TensorCAD 仅用于产生 got；参考值、got、rel_error 全部由 `docs/m33483/independent_verify.py` 程序化输出。
5. 运行 `tests/test_free_surface.py`，并追加窗口两侧、45° 边界、0–80° 体积扫描和非法输入探针。

## ③ 计算结果（ref vs got + 误差）

| 量 | 单位 | ref | TensorCAD got | rel_error | 容差 | 判定 |
|---|---:|---:|---:|---:|---:|:---:|
| upright_free_surface_inertia | m^4 | 2.666666666666667 | 2.666666666666667 | 0.000e+00 | 1e-10 | ✅ |
| small_angle_free_surface_GM_loss | m | 0.02266666666666666 | 0.02266666666666666 | 0.000e+00 | 1e-10 | ✅ |
| free_surface_width_at_5deg | m | 2.007639675086695 | 2.007639675086695 | 0.000e+00 | 1e-10 | ✅ |
| free_surface_width_at_10deg | m | 2.03085322377149 | 2.03085322377149 | 2.187e-16 | 1e-10 | ✅ |
| free_surface_inertia_at_10deg | m^4 | 2.79199319453498 | 2.791993194534978 | 6.362e-16 | 1e-10 | ✅ |
| GZ_shift_at_10deg | m | -0.003997213244413394 | -0.003997213244413391 | 8.680e-16 | 1e-10 | ✅ |
| free_surface_width_at_20deg | m | 1.763929605659144 | 1.763929605659147 | 1.259e-15 | 1e-10 | ✅ |
| free_surface_inertia_at_20deg | m^4 | 1.829458210952281 | 1.829458210952289 | 3.884e-15 | 1e-10 | ✅ |
| GZ_shift_at_20deg | m | -0.007590907071473382 | -0.007590907071473376 | 7.998e-16 | 1e-10 | ✅ |
| free_surface_width_at_45deg | m | 1.414213562373095 | 1.414213562373095 | 1.570e-16 | 1e-10 | ✅ |
| GZ_shift_at_45deg | m | -0.0105182133701499 | -0.0105182133701499 | 0.000e+00 | 1e-10 | ✅ |
| liquid_volume_all_heels | m^3 | 2 | 2.000000000000004 | 4.441e-15 | 1e-12 abs | ✅ |

### 五角全量对照

| heel deg | 区 | 弦宽 m | 惯性矩 m⁴ | GZ shift m | 体积绝对误差 m³ |
|---:|---|---:|---:|---:|---:|
| 0 | wall-sided | 2 | 2.666666666666667 | -0 | 3.553e-15 |
| 5 | wall-sided | 2.007639675086695 | 2.697342244913257 | -0.001983090785891539 | 2.220e-16 |
| 10 | wall-sided | 2.03085322377149 | 2.791993194534978 | -0.003997213244413391 | 1.332e-15 |
| 20 | triangular | 1.763929605659147 | 1.829458210952289 | -0.007590907071473376 | 4.441e-15 |
| 45 | triangular | 1.414213562373095 | 0.9428090415820636 | -0.0105182133701499 | 1.776e-15 |

### 负对照（盲用壁侧余弦律）

| heel deg | 弦宽相对误差 | 惯性矩相对误差 | 判据 |
|---:|---:|---:|---|
| 20deg | 2.066e-01 | 7.567e-01 | ≥1% ✅ |
| 45deg | 1.000e+00 | 7.000e+00 | ≥1% ✅ |

## ④ 结果图

图 1 给出独立闭式曲线、TensorCAD got 与盲余弦律；图 2 给出全部非体积量误差与 1e-10 容差；图 3 给出五个横倾角的湿剖液体场。API 报告内嵌同名 PNG。

## ⑤ 注意点、失败模式与生态摩擦

- **装填率文字不一致**：ref locator 写 half-full，但机器参数为 2/8=0.25。全部数值与 14.036243468° 窗口自洽于 quarter-full，故未改配置；建议后续只改文字。
- **45° 是边界**：本几何在 45° 三角区顶角恰触舱顶；更替区制不在本案例闭式适用范围。
- **无物理实验**：exact 仅指解析棱柱舱模型精确；非棱柱、纵倾、分层、内部构件未验证。
- **知识库三查受阻**：`knowledge_base`、`negative_knowledge_ledger`、`oss_solutions` 均 HTTP 404；已用仓内 `docs/free_surface.md` 与 `tests/test_free_surface.py` 作为独立来源，但同域台账/OSS 查重仍为 unknown。
- **可复用 harness 非阻塞问题**：`run.py` 的 `reference_values_verified.pass` 被硬编码为 True，且不一致 ref 可被 supersede 后仍 PASS；本单 superseded 为空，故不影响当前判定，但建议后续 fail-closed。
- **体积汇总字段**：`liquid_volume_all_heels` 的 got 取最大体积、rel_error 实为绝对误差；独立的全角 `max_vol_abs_err` 检查弥补了该展示问题。

### 收敛性 / 敏感性

1. 独立闭式 vs 精确分段积分最大相对差 4.127e-15；分辨率饱和，非偶然吻合。
2. 小角探测 0.001°：斜率相对误差 1.515e-10，符合 O(phi²) 余项。
3. 区制边界 14.036243467926°：两闭式弦宽/惯性矩/重心/GZ 差全为 0。
4. 追加角点最大相对误差 7.783e-13；0–80° 每 0.1° 体积扫描最大绝对误差 5.773e-15 m³（44.6°）。
5. 非法输入探针：{"nonfinite_heel_rejected": true, "zero_displacement_rejected": true, "full_tank_rejected": true}。

### 工件路径

- `benchmarks/CAD-FREE-SURFACE-TANK-EXACT/audit.json`：本单审计判定与 severity-ranked findings
- `docs/m33483/independent_verify.py` / `.json`：独立复算脚本与零手抄源
- `docs/m33483/rerun_stdout.txt`、`pytest.txt`、`kb_check.json`：原始回执
- `docs/m33483/audit_free_surface.png`、`audit_errors.png`、`audit_sections.png`：结果图
- `runs/CAD-FREE-SURFACE-TANK-EXACT/`：原命令重跑工件（不入 GitHub）

## ⑥ 误差判定

- 非体积 11 量最大相对误差 **3.884e-15**，体积最大绝对误差 **4.441e-15 m³**；预声明容差分别为 1e-10 与 1e-12 m³，全部通过。
- 是否 <3%：**是**，且低至 float64 舍入量级。
- 独立复算 got/rel_error 与原重跑 verdict **逐位一致**；pytest **20 passed**。
- 最终判定：**PASS / approve with notes**；无 blocking finding，fail_stage=null，failure_reason=null。
