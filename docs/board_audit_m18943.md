# m29554 交差审计：m18943 GAP-CAD-T1-IGES-PIPE（TensorCAD）

审计席位：board-audit（任务榜令 2026-11-11，结榜交差核验）
审计对象：mission 18943（GAP-CAD-T1-IGES-PIPE 第 2 轮，status=succeeded，**auto-approve dev_acceptance**）
裁定：**L0**（无实质交付；verdict 落表后由 maturity_gate 机器复核）

## 1. 案例介绍（审计对象与锚点定义）

本单为**交差核验单**（非重做）。对象 = **m18943**，登记于锚点 **GAP-CAD-T1-IGES-PIPE**
（TensorCAD：IGES/STEP → 水密网格进口管道），在 **TensorCAD** 仓执行，status=succeeded。

锚点定义（feature_ledger id=263，domain=TensorCAD，status=**open**）验收判据：
【管道 CLI+库函数；3 个真实 IGES 全过门；金标回归测试绿；依赖锁定】。

任务背景：前轮 m18855（2026-11-13 17:45 创建）在本锚点 honest-FAIL（status=failed）；
m18943（2026-11-13 18:23 创建）为第 2 轮「调研结合」接棒单，目标=调研成熟方法 + 结合推进，
验收三件套（run_artifacts / benchmark ref-vs-got / repro_cmd）由 maturity_gate 机器复核。

审计问题：m18943 的「succeeded」交付是否真实满足锚点验收判据？
基准裁判 = `tensor_benchmark_cases`（`anchor_slug='GAP-CAD-T1-IGES-PIPE'`），报告好看不算数。

## 2. 怎么做的（取证方法与工具链）

| 取证项 | 来源 | 结果 |
|---|---|---|
| m18943 mission result | API `/tensor/missions/18943` | headline 自述「…integration **not yet verified green** on KP505」；fail_stage=**budget_exhausted+forced_finish**；changed_files=**[]**；head_commit=**null** |
| m18943 报告 | psql `tensor_reports WHERE mission_id=18943` | **0 行**（无任何报告） |
| m18943 工作树 | /root/tp-agent/work/m18943 | **已回收，不存在**（pruned） |
| 基准裁判 | psql `tensor_benchmark_cases` | **0 行**（该锚点无注册基准） |
| 锚点定义 | psql `feature_ledger` id=263 | 验收判据如上；status=**open**（未消账） |
| 选型沉淀 | psql `oss_solutions WHERE feature_slug='GAP-CAD-T1-IGES-PIPE'` | **0 行**（m18943 未落任何选型） |
| 真实锚点交付 | git 考古（当前 main=33f4623d） | 管道在 main：`tensorcad/geomquality/import_cli.py`+`iges_trim.py`+`trim_mesh.py`+`tests/test_iges_trim_import.py` 等，**15 passed**（2026-12-02 复跑）——但由**其他 mission** 交付 |
| 「entity 142」修复归属 | git log -S "BPTR" | 实为 **m22574**（commit 32af7f0e，2026-11-16）+ **m22381**（commit 702b2a73，2026-11-15）提交，**非 m18943** |
| 本单 verdict | tensor_maturity_verdicts（待落表） | **L0** |

流程：读 mission result → 查报告（0 行）→ 查基准裁判（0 行）→ 查锚点定义（open）→
查 oss_solutions（0 行）→ git 考古（entity-142 修复归属 m22574/m22381）→
复跑锚点现有测试（15 passed，证明锚点交付在 main 但非 m18943 之功）→ 判级 → 落表。

## 3. 计算结果（程序化取证，零手抄）

| 检查项 | 数值 | 来源 |
|---|---:|---|
| m18943 状态 | succeeded（**auto-approve**） | tensor_dev_missions id=18943 |
| m18943 fail_stage | **budget_exhausted+forced_finish** | mission result |
| m18943 changed_files | **[]**（0 个提交文件） | mission result |
| m18943 head_commit | **null**（无提交） | mission result |
| m18943 报告数 | **0** 行 | tensor_reports（psql） |
| 锚点基准案例数 | **0** 行 | tensor_benchmark_cases（psql） |
| 锚点 oss_solutions | **0** 行 | oss_solutions（psql） |
| m18943 工作树 | **不存在**（pruned） | /root/tp-agent/work/m18943 |
| 锚点 feature_ledger | **open**（未消账） | feature_ledger id=263 |
| 「entity 142」修复提交者 | **m22574**（32af7f0e）/ **m22381**（702b2a73） | git log -S "BPTR" |
| 锚点现有测试（main） | **15 passed**（5 skipped, 2 xfailed） | m29554 工作树复跑 |
| 本单 verdict 级别 | **L0** | tensor_maturity_verdicts |

## 4. 结果图

无图。理由：本单为纯审计/交差核验任务（不产生新的场量计算），
所有结论由 SQL 行、git commit 与 mission result 字段直接支撑，无需云图/曲线。
（报告纪律允许：纯文档/后端任务无图必须写明理由——此处即理由。）

## 5. 注意点（坑/局限）

- **虚标差异（核心）**：m18943 headline 称「Core algorithmic fix implemented (entity 142
  parameter-space curve detection and UV-loop passthrough)」，但该修复**从未被 m18943 提交**
  （head_commit=null、changed_files=[]）；同一修复由后续 m22574/m22381（2026-11-15/16）提交进 main。
  m18943 的「succeeded」是 **TP_AUTO_APPROVE_DEV_ACCEPTANCE**（owner 2026-11-03
  自动批准，仅 dev_acceptance），且 server_quality_audit.gate_valid=**false**（无质量门结果）。
- **三件套全缺**：run_artifacts（无工件/工作树已回收）、benchmark ref-vs-got（锚点 0 行基准，
  无从对容差）、repro_cmd（无报告、无复现命令）——验收三件套**全部不满足**。
- **报告欠账**：tensor_reports 对 m18943 为 0 行，论文级六段报告未发（守望线可派补报单）。
- **本审计未复跑 m18943 的「实现」**：因其从未提交，无代码可复跑；锚点现有测试（15 passed）
  验证的是 main 中**其他 mission** 的交付，非 m18943 之功。
- **锚点不因 m18943 关闭**：feature_ledger 仍 open；锚点真实交付（管道 CLI+库函数+测试）在 main，
  由 m17306/m17343/m17426/m21127/m21995/m22022/m22083/m22344/m22574/m22618/m22645/m22679/
  m22830/m22849/m23282/m23349/m25438/m25815/m29129 等一串 mission 累积完成——m18943 贡献为零。

## 6. 误差判定

- 关键量 vs 基准：锚点 GAP-CAD-T1-IGES-PIPE 在 `tensor_benchmark_cases` **无注册行**（0 行）
  → **无基准可对**，m18943 的 got 数值无从对容差（且其本身无任何 got 数值交付）。
- 显式回答「是否<3%」：**不可判**——m18943 未交付任何数值结果（无报告、无工件、无提交）；
  唯一可判项是「交付完整性」：三件套全缺、0 提交、0 报告、0 基准行，**整体 FAIL**。
- 结论：m18943 的「succeeded」为自动批准产物，**不构成锚点交付**；判级 **L0**，
  maturity_gate 将按判据方案复核（gate_level≤1 → 自动开返修轮，原单注记）。

## 判级理由（L0）

- 达 L0 门槛（文档成果）：**未达**——m18943 连文档/报告都未产出（tensor_reports=0）。
- 不达 L1（数学/单元验证）：无任何测试交付（tests=[]）。
- 不达 L2（独立功能实现）：无任何提交代码（changed_files=[]、head_commit=null）。
- 不达 L3/L4/L5：无集成、无基准、无复现、无外部锚点交付。
- 级别=功能实质：m18943 的功能实质为**零**；「succeeded」状态是 auto-approve 的记账假象，
  由本审计揭穿并落表，maturity_gate 机器复核后自动开返修。
