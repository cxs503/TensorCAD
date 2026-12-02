# VERDICT — m29491 GAP-CAD-C2-SHIPD-REBUILD（board-audit，m29539）

**裁定：L2（独立功能实现）** · verdict id=1093 · gate_state=pending（待本单终态后 maturity_gate 自动裁定；
预演 `maturity_gate.judge(2, evidence, 'TensorCAD', 29539)` → gate_level=L2, why=[] → confirmed=消账）

## 验收三件套核验（本单实测）

| 件 | 核验 | 结果 |
|---|---|---|
| run_artifacts | PR#897（commit 4c83d1e2）docs/m29491/ 16 文件逐一核存在+大小+sha256 | ✅ 全在 main，非空（failure_ledger.json=2B 空账=无失败，符合声明） |
| benchmark ref vs got | `SELECT … FROM tensor_benchmark_cases WHERE anchor_slug='GAP-CAD-C2-SHIPD-REBUILD'` | ❌ **0 行**——基准裁判无注册基准可裁；报告 §④ OOS 6 船型属自审非注册基准 |
| repro_cmd 可执行 | 500 船全量复跑（seed=42, nx=81, nz=21, workers=4）+ 单船复跑 | ✅ rc=0，54.1 s；volume_err mean=2.57107619102104e-06 / max=9.535028475622778e-05 与 evidence.json **逐位一致**（确定性） |

## 判级（L0-L5，级别=功能实质）

- **L1 ✅**：70 tests 本单复跑 `70 passed in 18.68s`（test_shipd_rebuild 23 / population 10 / oos 14 / lcb_pipeline 11 / gate_orientation 12，与 mission result 声明一致）。
- **L2 ✅**：真代码（shipd_rebuild.py 863 行、solver_consumers.py 921 行、shipd_population.py、shipd_oos.py，非占位）+ 入口（cli.py:115 shipd-rebuild 子命令）+ 16 运行工件非空 + 500 船确定性复现。
- **L3 ❌**：集成钩子 `shipd_rebuild_from_bundle`（solver_consumers.py:866，m29491 净增 61 行）全生态 grep **0 调用方**（仓内仅定义行；TensorPlatform backend、TensorLBM、TensorFVM 均无 shipd 引用）=死钩子。solver_consumers 既有调用方（fvm_handoff.py:83 / fvm_manufactured.py:77 / lattice_flow.py:68）调的是 m20453/m22111 时期既有函数，非 m29491 交付。
- **L4 ❌**：基准裁判 0 行（见上）；自审 OOS 5/6——ONRT G6 体积误差 12.57%（>3% 门）、KVLCC2 LCB 3.48% L（>3%）、湿表面 JBC/Series60 偏差 3.45%（>3%）。
- **L5**：不适用（L4 未达）。

## 报告核验

tensor_reports id=26704 六段齐全（①问题+基准出处 ②方法+实现 ③参数表 ④ref vs got 对照表 ⑤收敛/敏感性
⑥失败模式+工件+repro_cmd）；报告数字与 docs/m29491/evidence.json、oos_audit.json 对拍一致，无虚报。
但「报告好看」不改变级别——基准裁判是唯一裁判，该锚点无注册基准。

## 误差判定（<3%?）

| 关键量 | 值 | <3%? |
|---|---|---|
| in-sample volume error max（500 船） | 9.54e-05 | 是 |
| LCB 契约 max abs error | 1.76e-05 L | 是 |
| 排水量 mean rel err | 2.57e-06 | 是 |
| 湿表面 vs Holtrop&Mennen(1982) mean rel err | 3.16% | 否（在 sanity 15% 容差内） |
| OOS ONRT volume error | 12.57% | 否（honest 失败分类） |
| OOS KVLCC2 LCB error | 3.48% L | 否 |
| 注册基准裁判 | 无（0 行） | 不适用（原因：锚点无注册 case） |

## 审计留痕

- 取证脚本：docs/m29539/insert_verdict_m29491.py（含 gate 预演）+ docs/m29539/verdict_precheck.json
- 报告：tensor_reports id=26750（六要素，2 图，103KB）
- 复现工件：/tmp/repro_m29491/（本单 500 船复跑输出，未入库）
- 未跑项：集群 loong64 侧复跑（本机 54 s 已逐位复现，无增量信息）；500 船逐船独立复算（仅复算汇总量）

## 踩坑（供后来者）

1. **evidence 路径契约**：maturity_gate.files_exist 严格全解析——带行号/注释的路径串整体判缺失。
   先例 verdict#248（m15219 审计 m15050，claimed L2）因此被降 L1 重开。evidence 用纯路径，注释入 findings。
2. **runs/ 与 artifacts/ 不上 GitHub**：被审单报告引用的 runs/m29491/* 在 main 上不存在（门禁滤除），
   核验须以 docs/m29491/* 副本 + repro_cmd 重跑为准。
