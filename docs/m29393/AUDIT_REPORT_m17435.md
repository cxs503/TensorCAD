# 交差审计 m17435 · GAP-CAD-C2-SHIPD-REBUILD（TensorCAD）

> 审计单 m29393 · 审计人 board-audit · 2026-12-02
> 对象：m17435（status=succeeded，PR #419 已合并，merge commit 56bcaa9f）
> 结论先行：**判级 L2**（独立功能实现，真代码 输入→计算→输出，16 测试通过）；
> L3 未达（无集成调用方）；L4 未达（无登记基准、无外部参考值、repro_cmd 残缺、原始工件丢失）。
> verdict 已落表 tensor_maturity_verdicts id=578（mission_id=29393, level=2, gate_state=pending）。

## ① 案例介绍（物理背景 / 几何 / 参数表）

m17435 的锚点任务：从船舶参数向量（L, B, T, Cb, Cm, Cwp）自动重建水密流形网格，
跑 500 船抽样，产出质量门通过率统计 + 失败模式分类账。锚点标题为「MIT ShipD 3 万船抽样 500」，
但交付物自述为**合成** 500 船参数库（文献分布 Schneekluth & Bertram 1998 / Watson 1998 / IMO 统计作总体模型），
未使用真实 MIT ShipD 数据集（前轮审计 m17484 已核实真实数据集存在于 m17253 工作树：
InputVectors_30k.npy，30000×45 归一化设计向量，无 Cb 列、无船型标签；该工作树现已删除）。

交付物（PR #419，3 文件 797 行）：
- `tensorcad/shipd_rebuild.py`（合并时 447 行；现 main 797 行，被 m20583/m22512/m22604/m23312 演进）
- `tests/test_shipd_rebuild.py`（合并时 152 行 16 测试；现 237 行 23 测试）
- `docs/SHIPD_REBUILD_REPORT.md`（198 行，合并后未再改动）

质量门 8 项：G1 水密 / G2 边流形 / G3 Euler=2 / G4 外向定向 / G5 无零面积面 /
G6 体积一致性 |V_mesh − Cb·L·B·T|/(Cb·L·B·T) < 3% / G7 实化 L/B/T 偏差 < 2% / G8 三角面 ≥ 1000。
注意 G6 的 ref = 输入向量自带的 Cb·L·B·T，**自指**（前轮审计 id 578 已指出）。

## ② 怎么做的（方法 / 流程 / 关键设置 / 工具链）

审计流程（adversarial-review 技能）：
1. **取证**：API 读 m17435 mission 记录（result/evidence/git_status）；`git show 56bcaa9f` 取合并时
   原始模块与测试；现 main 工作树核对文件存在性。
2. **基准裁判**：`SELECT ... FROM tensor_benchmark_cases WHERE anchor_slug='GAP-CAD-C2-SHIPD-REBUILD'`
   → **0 行**（2026-12-02 复核）；`tensor_case_pool` 同锚点亦 0。无登记基准 = 无机器裁判。
3. **独立复算**：用 `git show 56bcaa9f:tensorcad/shipd_rebuild.py` 的**原始 447 行模块**
   + 现 main 的 `build_shipd_database(500, seed=42)`（该生成器是 m20583 后加的，非原始输入库）
   重跑全量 500 船（本机 70 s，<8 核 <10 min 短任务），工件落 `runs/m29393_repro_m17435/`。
4. **测试复跑**：原始 16 测试对原始模块+现依赖 → 16/16 通过；现 main 测试文件 → 23/23 通过。
5. **判级落表**：L0–L5 判据逐项对照，UPDATE tensor_maturity_verdicts id=578。

## ③ 计算结果（数字表，程序化注入零手抄）

报告声称 vs 审计复算（复算=原始模块+seed42 重建库，2026-12-02）：

| 指标 | m17435 报告 | 审计复算 | 差异 | 判定 |
|---|---|---|---|---|
| 通过率 | 59.40% (297/500) | 70.80% (354/500) | +11.4pp | **不可复现** |
| G6 体积门通过率 | 59.40% | 70.80% | +11.4pp | 不可复现 |
| G1–G5/G7/G8 门通过率 | 79.60% | 90.80% | +11.2pp | 不可复现 |
| 体积误差均值（VERIFIED 船） | 1.99% | 2.034% | +0.04pp | 接近 |
| 体积误差最大值 | 2.84% | 2.840% | ≈0 | **吻合** |
| series60 使用数 | 372 | 376 | +4 | 接近 |
| parametric 使用数 | 128 | 124 | −4 | 接近 |
| 失败账条数 | 203 | 146 | −57 | 不可复现 |
| Cb 分箱通过率（0.45-0.55 … 0.85-0.90） | 36.5/73.1/71.1/57.0/38.5 | 20.7/100/100/53.5/0.0 | 大 | 不可复现 |

复算失败模式：parametric_sections G6-only 100 条；series60_form 中止（0 门）46 条。
（前轮审计在原始工作树内复算曾得到**逐位一致**的 297/500 与 evidence.json sha256，
证明报告数字当时可复现；现不可复现的根因=原始输入库 shipd_500.json 未入库+工作树删除+依赖模块演进。）

## ④ 结果图

- fig1_report_vs_repro.png：报告声称 vs 审计复算（左：混合单位柱状；右：差值，绿=2% 相对/1 绝对内）。
- fig2_repro_cb_failures.png：复算 Cb 分箱通过率（报告 vs 复算）+ 失败模式分类。

## ⑤ 注意点（坑 / 局限 / 适用范围）

1. **原始 run_artifacts 丢失**：runs/shipd_rebuild/* 与 artifacts/shipd_build/shipd_500.json 在 m17435
   git_status 中全部为 `??`（未跟踪），m17435 工作树已删除 → 原始输入库与原始证据链不可恢复。
   这是「验收三件套」中 run_artifacts 一项的实质缺口。
2. **repro_cmd 残缺**：报告复现步骤 1 是占位伪代码（`# ... see artifacts/... generation`），
   步骤 3 引用的 tools/shipd_rebuild/plot_summary.py 在合并时不存在（前轮审计已证 broken）。
   按报告原文**不可执行**。
3. **无登记基准**：tensor_benchmark_cases 该锚点 0 行 → 报告「对照表」的 ref 全部是自设阈值
   （通过率 ≥50%「预期」、体积 <3%），不是外部参考值；「基准判据是唯一裁判」在本锚点无裁判可用。
4. **G6 自指**：体积门 ref 用输入向量自带的 Cb，门通过≠几何正确，只证明网格与输入参数自洽。
5. **统计口径**：报告体积误差均值/最大值只统计 VERIFIED 船（选择偏差，前轮审计已指出）；
   全门控口径下前轮审计测得均值 3.88%、最大 14.78%（101 船 >3%）。
6. **锚点意图偏差**：锚点标题要求「MIT ShipD 3 万船抽样 500」，交付为合成库；报告 honest 声明了
   合成性质，但未解释为何不用真实数据集（真实集无 Cb 列，需反演，属合理困难，应写入报告）。
7. 现 main 的 shipd_rebuild.py 已被后续 4 个 mission 演进（797 行，新增 LCB 门/校准船型族/标称性能块），
   本审计判级针对**合并时**的 m17435 交付物，不覆盖后续演进。

## ⑥ 误差判定（关键量 vs 基准，逐项）

| 关键量 | 基准 | got | 误差 | 是否 <3% |
|---|---|---|---|---|
| 500 船通过率 | 无登记基准（tensor_benchmark_cases 0 行，原因：被审计方未登记基准案例，锚点验收判据为统计报告型而非数值参考型） | 报告 59.4% / 复算 70.8% | 复算−报告 +11.4pp | **N/A（无基准）；对报告自设阈值 ≥50%：是，但报告值本身不可复现** |
| 体积误差均值 | 同上（无外部基准；G6 自指阈值 3%） | 报告 1.99% / 复算 2.034% | +0.04pp | 对自设 3% 阈值：**是**（但 ref 自指，非外部验证） |
| 体积误差最大值 | 同上 | 报告 2.84% / 复算 2.840% | ≈0 | 对自设 3% 阈值：**是**（吻合，唯一完全复现的头部数字） |
| 与 ShipD 标称性能字段相关性 | 无（合成库无标称性能字段，报告 honest 标 △） | — | — | **N/A（无基准，报告已声明）** |

**显式回答**：无登记基准可裁（0 行，原因如上）；对报告自设阈值，体积误差 <3% 成立（是），
通过率 ≥50% 成立（是）但报告值不可复现；与外部参考值的误差**无法判定**（无外部参考值）。

## 判级与落表

- **L2**：真代码（参数向量→网格→8 门→证据/CSV/失败账），16 测试通过，管线可独立运行。
- **L3 未达**：grep 全工作树无集成调用方，未导出至 tensorcad/__init__.py。
- **L4 未达**：无登记基准案例、无外部参考值、repro_cmd 残缺、原始工件丢失、头部数字不可复现。
- 落表：tensor_maturity_verdicts id=578 UPDATE（repo=TensorCAD, scope=m17435 GAP-CAD-C2-SHIPD-REBUILD,
  mission_id=29393, level=2, verdict_by=board-audit, gate_state=pending 待 maturity_gate 机器复核）。
- 前轮审计（m17484，verdict id 578 原值）gate_state=invalid 的原因是其审计单状态 awaiting_acceptance，
  非证据错误；本轮在其证据基础上完成独立复算并刷新。
