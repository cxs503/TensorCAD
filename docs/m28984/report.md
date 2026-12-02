# 独立复核报告：CAD-S60-MESH-CLOSEDFORM-LADDER（m28984 复核 m28967）

**headline: PASS — Series 60 (Cb=0.70) 网格积分对同源闭式解三级分辨率阶梯复现通过，独立复算与上轮 got 最大相对偏差 1.66e-16（≤1 ulp），最细网格 321×81 位移体积相对误差 0.56% < 2% 容差（亦 < 3% 判据）。**

- 复核单：m28984（独立复核官，不信任上轮报告）
- 被复核单：m28967，分支 agent/m28967，唯一提交 0a8f498f（基于 origin/main 2de4f1e0）
- 复核结论：**PASS**（audit.json: `benchmarks/CAD-S60-MESH-CLOSEDFORM-LADDER/audit.json`）

## ① 问题与参考值出处

**问题**：Series 60 母型船（Cb=0.70, L=10 m, B=1.5 m, T=0.6 m）曲面网格积分得到的排水体积、水线面面积、最大横剖面面积，是否随站点/水线网格加密**单调收敛**到模块解析闭式解，且最细网格（321×81）位移体积相对误差 ≤ 2%。

**参考值出处（三级独立来源核对）**：
1. 任务规格声明 ref 为同源闭式解 `tensorcad.series60.analytic_series60_hydrostatics`（非外部锚点）：V=6.3 m³, Aw=10.725 m², Am=0.8811188811188809 m²；
2. 仓内文档 `docs/series60.md:21`：「Cb=0.70 → Cp=0.715, n=2.509, m=46.7, Cm=0.979」；`docs/series60_bulb_transom.md:51` 表格 Cb=0.70 行：Cp=0.7150, Cm=0.9790；
3. 文献阶梯：Todd (1951) Series 60 五母型 Cp=0.625/0.670/0.715/0.760/0.805（与 `tensorcad/series60.py::_PARENT_FORMS` 一致），Cb=0.70 母型 Cp=0.715 为公开标准值。

**独立验算**（复核官自推，不调用被复核代码）：Cp=0.670+(0.70−0.65)/(0.75−0.65)×(0.760−0.670)=0.715；n=Cp/(1−Cp)=2.508772；m=Cb/(Cp−Cb)=46.666667。
- V = L·B·T·Cp·Cm = 9×0.715×0.979021 = **6.3 m³**（1 ulp 内）
- Aw = L·B·Cp = **10.725 m²**（精确）
- Am = B·T·Cm = **0.8811188811188809 m²**（逐位相同）

与 case.json ref 最大相对偏差 ≤ 1.4e-16。**来源对得上，ref 核对通过。**

*注意点*：Aw 参考值依赖该族文档化的单指数耦合 Cwp=Cp（`docs/series60_fidelity.md` 明确记录其与真实 Series 60 船型的已知偏差）。本基准的契约是「网格积分 vs 同源闭式解」的离散化验证，不是船型物理保真度验证——与任务规格声明一致，不构成缺陷。

## ② 方法与实现（复核路径）

1. **接力**：`git merge --no-edit agent/m28967` → fast-forward 至 0a8f498f，仅新增 benchmarks/CAD-S60-MESH-CLOSEDFORM-LADDER/ 下 4 文件（case.json / run.py / gen_figures.py / verdict.json）。
2. **复跑**：按 verdict.json 的 repro_cmd 原样执行 `python benchmarks/CAD-S60-MESH-CLOSEDFORM-LADDER/run.py --out runs/case_cad_s60_mesh_ladder`（配置零改动），本地运行约 1 分钟（<10 min，不走集群）。
3. **独立复算**（`work/audit_m28984_recompute.py`，刻意不调用 `analytic_series60_hydrostatics` 与 `hull.hydrostatics`）：
   - 体积：自写 numpy 散度定理 Σ(v₀·(v₁×v₂))/6；
   - 水线面：z=0 平面三角形面积自求和；
   - 最大剖面：各站点半宽剖面梯形积分×2 取最大；
   - 闭式解：自推（见①）。
4. **造假检查**：`git show 0a8f498f`（4 文件新增、237 插入、0 删除）+ 复跑逐位比对 + 独立复算交叉验证。
5. **开工三查**：knowledge_base / negative_knowledge_ledger / oss_solutions（keywords=TensorCAD，tensorplatform 库）：KB/NEG 均为 TensorCAD 重开单失败教训（result 未提供 checks.reason 判 failed——本单 finish 已带 checks）；OSS #458 XVAL-GEOM-VOLCROSS 提供多路径体积交叉验证先例，本单独立复算沿用该思路。

## ③ 参数表

| 参数 | 值 |
|---|---|
| Cb | 0.70 |
| L | 10.0 m |
| B | 1.5 m |
| T | 0.6 m |
| 网格阶梯 (nx×nz) | 81×21 → 161×41 → 321×81 |
| 容差 rel_tol | 0.02（判据量：abs_rel_error_displacement_volume_at_321x81） |
| 单调性要求 | abs(rel_err) 逐级下降（displacement_volume 与 maximum_section_area） |
| Cp / n / m（插值） | 0.715 / 2.508772 / 46.666667 |
| 三角形数 | 6,558 / 25,918 / 103,038 |

## ④ 对照表：ref vs got（复跑值）+ 误差

| 级 | 网格 | 量 | ref | got | rel_err | 判定 |
|---|---|---|---|---|---|---|
| 1 | 81×21 | V (m³) | 6.3 | 6.153837231190113 | −2.3200% | ✅单调起点 |
| 1 | 81×21 | Aw (m²) | 10.725 | 10.723039730105940 | −0.0183% | ✅ |
| 1 | 81×21 | Am (m²) | 0.8811188811188809 | 0.8608338753860021 | −2.3022% | ✅ |
| 2 | 161×41 | V | 6.3 | 6.228258730288692 | −1.1388% | ✅较上级降 |
| 2 | 161×41 | Aw | 10.725 | 10.724509979447667 | −0.0046% | ✅ |
| 2 | 161×41 | Am | 0.8811188811188809 | 0.8711249384201883 | −1.1342% | ✅较上级降 |
| 3 | 321×81 | V | 6.3 | 6.264725112797855 | **−0.5599%** | ✅**< 2% 容差，< 3% 判据** |
| 3 | 321×81 | Aw | 10.725 | 10.724877499058560 | −0.0011% | ✅ |
| 3 | 321×81 | Am | 0.8811188811188809 | 0.8761953383636937 | −0.5588% | ✅< 2%（run.py 附加 stricter 检查） |

**误差判定显式回答：最细网格位移体积相对误差 0.56%，是否 < 3%？——是（0.56% < 3%，且 < 2% 规格容差）。**

**独立复算交叉验证**：复跑 got 与复核官独立积分最大相对偏差 **1.66e-16**（≤1 ulp，三网格×三量共 9 项）——got 为真实计算值，非硬编码。

## ⑤ 收敛性 / 敏感性（≥2 点）

1. **体积误差单调下降**：|rel_err(V)| = 2.3200% → 1.1388% → 0.5599%，逐级约减半（相邻比 ≈ 2.04、2.03），呈一阶收敛特征，符合封闭曲面网格积分 O(h) 期望；外推零网格误差约 0.56%/3 ≈ 0.19%，方向合理。
2. **最大剖面面积同步收敛**：|rel_err(Am)| = 2.3022% → 1.1342% → 0.5588%，与体积误差几乎同比率下降（剖面离散主导体积误差），两量收敛比一致（≈2.03）说明误差源同为纵向站点离散。
3. **水线面面积对网格不敏感**：|rel_err(Aw)| = 1.83e-4 → 4.57e-5 → 1.14e-5，三级即达 1e-5 量级——水线环在 z=0 平面内精确离散，误差仅来自环周长离散，比体积误差低 2 个数量级，量纲自洽。
4. **单调性门**：run.py 对 V 与 Am 强制逐级下降，复跑 monotonicity=true，与独立复算一致。

## ⑥ 失败模式与工件路径

**失败模式排查**：
- *造假*：上轮提交 0a8f498f 仅新增 benchmark 4 文件，0 删除——未改 ref、未放宽容差（case.json tolerance=0.02 = 规格 rel_tol）、未改测试/源码凑过；复跑逐位复现 verdict.json；独立复算 ≤1 ulp 吻合——**无造假迹象**。
- *判据口径*：规格容差量仅 displacement_volume@321×81；run.py 额外检查 maximum_section_area@最细网格（更严，非放松），未检查 Aw@容差（规格未要求）——口径合规且偏严。
- *残留风险*：ref 为同源闭式解（规格自declared），本基准只证离散化正确性，不证船型物理保真（见①注意点）；误差为单侧负偏（网格积分系统性低估体积），加密外推可进一步压缩但非本基准契约。

**工件路径**：
- 复核结论：`benchmarks/CAD-S60-MESH-CLOSEDFORM-LADDER/audit.json`
- 复跑产物：`runs/case_cad_s60_mesh_ladder/results.json`、`runs/case_cad_s60_mesh_ladder/convergence.png`
- 独立复算脚本与输出：`work/audit_m28984_recompute.py`、`work/independent_recompute.json`
- 组装脚本：`work/audit_m28984_assemble.py`（audit.json 程序化注入，零手抄）

**生态摩擦**：无重大摩擦。开工三查需在 tensorplatform 库（非 tensorknowledge）查询三表，表结构各异（knowledge_base 有 content 无 summary、oss_solutions 无 title），首次查询报错两次后修正；本地 main 分支落后 origin/main 885 提交，`git diff main...HEAD` 噪声大，造假检查改用 `git show <commit>` 聚焦上轮提交。

## 结论

**PASS**。上轮 m28967 报告的 PASS 判定经独立复现与独立复算双重确认：数值逐位复现、参考值出处三级核对一致、无造假迹象、判据口径合规偏严。建议维持 PASS 判级。
