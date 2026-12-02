# m17058 交差审计：TensorCAD Knowledge Engine（FEAT-TK-KNOWLEDGE-ENGINE）—— 判级 L2

**审计单**：m29076（board-audit）｜**被审对象**：m17058（FEAT-TK-KNOWLEDGE-ENGINE·Knowledge Engine：TensorKnowledge 四契约之上的知识引擎，TensorCAD，已 succeeded）
**审计日期**：2026-12-02 ｜ **裁定**：**L2**（独立功能实现）｜ **gate_state**：pending（待平台门机器复核）

---

## 1. 案例介绍（物理/背景）

m17058 声称交付 **TensorKnowledge 知识引擎**：在 TensorCAD 四契约（Geometry Field / PC6 Geometry / High-Order Elements / Design Loop）之上实现「选型/映射/原型」三线能力——契约注册表、决策矩阵、跨契约 xref 一致性断言、可复现性账本。锚点 `FEAT-TK-KNOWLEDGE-ENGINE`（feature_ledger id=44）的验收判据为：①选型评估+实测 demo（m8618）；②四契约映射规格（m8619）；③原型查询可复现+xref 断言（m8620）——均指向 **TensorKnowledge 仓**（不钉模）。

## 2. 怎么做的（方法/流程/工具链）

本审计单为**交差核验**（非重做），按三件套逐项取证：

1. **读 mission result**：`tensor_dev_missions` id=17058 → result 自证 `pytest 41 passed / demo xref PASS / import OK`，但 `head_commit=null`、`server_quality_audit.gate_valid=false`（TP_AUTO_APPROVE_DEV_ACCEPTANCE 自动放行）。
2. **定位交付物**：`/root/tp-agent/work/m17058` 已 pruned（不存在）；`git worktree` 显示 branch `agent/m17058` @ `88adf9bf`（四契约知识引擎，7 文件 2199 行）。以 `/tmp/m17058_audit` 重建 worktree 实跑。
3. **三件套核验**：run_artifacts（`knowledge_demo.json` 重新生成）／benchmark ref vs got（xref 数值独立复算）／repro_cmd（`run_demo.py` 实跑）。
4. **基准裁判**：`SELECT * FROM tensor_benchmark_cases WHERE anchor_slug='FEAT-TK-KNOWLEDGE-ENGINE'` → **0 行**（无案号，L4 无法机器裁定）。
5. **集成面**：`grep 'from tensorcad.knowledge import'` 在 main 仅命中 m17057 版 sediment 工具（`tools/knowledge_export.py:27` / `tools/sediment_guard.py:25`），与 m17058 四契约版 API 不同 → **无集成调用者**。

## 3. 计算结果（数字表，程序化注入）

| 核验项 | 结果 | 证据 |
|---|---|---|
| 测试 | **41/41 PASS**（2.11s，rc=0） | `pytest tests/test_knowledge.py -q`（/tmp/m17058_audit 实跑） |
| xref：PC6→Geometry Field | **PASS**，agreement_ratio=**1.0**，max_disagreement=**0.00e+00**，24 采样点 | `run_demo.py` 实跑输出 |
| xref：Geometry Field→High-Order | **PASS**，expected_area=**12.566370614359172**，computed=**12.566370611074776**，rel_error=**2.61e-10** < 1e-6 | `run_demo.py` 实跑输出 |
| demo 工件 | `knowledge_demo.json` 重新生成，sha256=**fd752e4f**（前 16 位） | `run_demo.py` 实跑 |
| 基准案号 | **0 行**（`tensor_benchmark_cases` 无 FEAT-TK-KNOWLEDGE-ENGINE） | SQL 实查 |
| 平台报告 | **0 行**（`tensor_reports` 无 mission_id=17058） | SQL 实查 |
| 集成调用者 | **0 命中**（四契约版无外部调用） | grep 实查 |
| 远端分支 | **不存在**（`git ls-remote origin` 无 m17058） | git 实查 |

## 4. 结果图

本单为**后端/目录类模块审计**（知识引擎是契约注册+查询+xref 断言层，非几何计算），无场量云图可生成——与 m17058 报告 §4「No figures generated (backend/catalogue module)」一致。判级不依赖图。

## 5. 注意点（踩过的坑/局限）

- **F1（关键）**：交付物在 **未合并分支** `agent/m17058` @ `88adf9bf`——未入 main（origin/main 的 `tensorcad/knowledge.py` 是 **m17057 版** sediment 治理，非本四契约版）、未推远端。mission 的 `succeeded` 是 **auto-approve 幽灵状态**（`head_commit=null`、`gate_valid=false`），工作树清理即失。
- **F2**：`tensor_benchmark_cases` 无本锚点案号 → 基准裁判缺席，L4 无法被机器裁定。
- **F3**：无平台报告（`tensor_reports` 0 行）；六段报告仅存 branch 内 `docs/knowledge_engine_report.md`。
- **F4**：工作树 `/root/tp-agent/work/m17058` 已 pruned，交付物仅存于 git 分支。
- **F5**：feature_ledger 锚点仍 `in_progress`，其验收判据（m8618/m8619/m8620）指向 **TensorKnowledge 仓**，与 m17058 的 TensorCAD 交付不匹配——本单未满足总账验收。
- **局限**：xref 仅 2 对内置（PC6↔Field、Field↔High-Order），决策矩阵分数为启发式（0-1 区间），不替代工程判断。

## 6. 误差判定

| 关键量 | 基准（ref） | 实测（got） | 误差 | 是否 <3% |
|---|---|---|---|---|
| PC6↔Field 一致性 | 1.0（agreement_ratio） | 1.0 | 0.00e+00 | ✅（精确一致） |
| Field↔High-Order 面积 | 12.566370614359172（球面解析） | 12.566370611074776 | 2.61e-10（相对） | ✅（<1e-6 容差） |
| 测试通过率 | 41/41 | 41/41 | 0 | ✅ |

**显式回答**：所有自指判据均 <3%（实际 <1e-6 或精确一致）。但**基准案号缺席**（`tensor_benchmark_cases` 0 行）——本单无平台级机器裁判可对标，故 L4 不达；误差判定仅在工作树内成立。

---

**裁定**：**L2**（独立功能实现：真代码 输入→计算→输出 + 41 不变量断言全绿 + demo 可复现）。不达 L3（无集成调用者+未合并）、不达 L4（无基准案号+无平台报告+工作树 pruned）。**返修项**：F1 合并入 main / F2 注册基准案号 / F3 发布平台报告 / F5 对齐总账验收判据。
