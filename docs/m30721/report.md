# CAD-S60-GATEPOWER-MUTANTS — 独立复核 R1（m30721 复核 m30660）

**Mission**: m30721 · **Role**: independent_reviewer_R1 · **Audited**: m30660 · **Verdict**: **PASS** · **Anchor**: BENCH-CAD-S60-GATEPOWER-MUTANTS（GAP-CAD-T2-PARAM-SERIES）

## 1. 问题与参考值出处

**问题**：上轮验证单 m30660 报告 Series 60 gate-power 突变测试（21 个单缺陷突变体 S60-1..S60-21 的闭式声明守卫击杀率）为 PASS（21/21，kill rate 1.0）。本单为独立复核官，不信任上轮报告，独立重跑、独立复算、独立核参考值、查造假。

**参考值**（case.json 钉值）：
- `mutant_kill_rate = 1.0`（无量纲），来源 `tools/hull_gate_power/mutate.py`（突变体定义即参考；突变体被其指派守卫测试击杀，`run_pytest()` returncode != 0）；
- 预声明门（GAP 台账）：`kill rate >= 0.80`（rel_tol 0.20 对 ref 1.0 编码同一门）。

**独立出处核验**（三路独立，非引用上轮）：
1. `tensor_bench_cases` 注册表 id=190（anchor_slug `GAP-CAD-T2-PARAM-SERIES`）：ref 1.0、rel_tol 0.2、门 "kill rate >= 0.80" —— 与 case.json 逐字一致；
2. `feature_ledger` id=265（slug `GAP-CAD-T2-PARAM-SERIES`，owner-2026-11-13 几何缺口攻关令）：验收判据 "gate-power 突变测试沿用 ≥80%"；
3. 仓内独立文档 `docs/series60_gate_power.md`（Round 2 m23207）与 `docs/series60_gate_power_record.md`：同一 21/21 Series-60 击杀率（100%）对 80% 门，逐突变体击杀测试一致。

## 2. 方法与实现（独立复核路径）

1. **接力**：`git merge --no-edit agent/m30660`（fast-forward；m30660 分支自身提交 `1f375f2c` 仅加 6 个 benchmark 文件，无 harness/test/source 改动）。
2. **重跑**：按 `verdict.json` 的 `repro_cmd` 原样递交计算门（job `cj8714`，node n315，rc=0，~11.8 min）：`python3 benchmarks/CAD-S60-GATEPOWER-MUTANTS/run.py --out runs/case_cad_s60_gatepower`。配置未动。
3. **独立复算**：从重生成的 `verdict.json` 逐突变体表独立算 `kill_rate = n_killed/n_ok = 21/21 = 1.0`；独立验证 (a) 21 个 S60 突变体 `old` 串在源码中均唯一出现（可注入）、`new` 未预存；(b) 未突变守卫测试集全绿（56+7+52 passed）→ 击杀可归因；(c) 跑后树 0 个 `# mutant` 残留标记、四个 tensorcad 源文件 sha256 与跑前逐字节一致。
4. **核参考值**：三路独立出处（§1）+ 注册表/台账/文档交叉引用。
5. **查造假**：`git diff` m30660 分支自身贡献（`1f375f2c` vs 父 `b1be6929`）= 仅 6 文件（benchmark 目录 + post_report_m30660.py，849 插入 0 删除）；无 mutate.py/test/tensorcad 改动、无容差/参考值改动、无 got 硬编码（run.py 从 harness 真实逐突变体记录算 kill_rate）。

## 3. 参数表

| 参数 | 值 | 说明 |
|---|---|---|
| n_mutants | 21 | S60-1..S60-21（单缺陷、精确串注入） |
| 注入文件 | tensorcad/series60.py, series60_cli.py | 生成器 + 产品入口 |
| 守卫测试 | 逐突变体指派（tools/hull_gate_power/mutate.py） | test_series60_bulb_transom / _series60 / _cli / _family_conformance |
| 击杀判据 | pytest returncode != 0 | run_pytest() |
| 参考 kill rate | 1.0 | 每突变体必杀 |
| 门（预声明） | kill rate >= 0.80 | rel_tol 0.20 |
| 排除链 | HUL-*/ANA-*（legacy） | 独立审计，不混入本率 |

## 4. 对照表（ref vs got + 误差打勾叉）

| 量 | 参考 | got（重跑） | \|rel_err\| | 勾 |
|---|---|---|---|---|
| mutant_kill_rate | 1.0 | 1.0（21/21） | 0.00% | ✅（<3% 且 ≥0.80 门） |

逐突变体：21/21 `KILLED`（exit=1），击杀测试与 m30660 原记录逐条一致；无幸存者。未突变基线全绿：gen 65p / ana 112p / series 56p / cli 7p。

## 5. 收敛性/敏感性（至少两点）

1. **确定性**：重跑 `verdict.json` 与 m30660 原版**逐字节一致**（ref/got/rel_error/verdict/per_mutant 全同）——结果对运行环境（本地 vs 集群节点）不敏感。
2. **击杀可归因性**：未突变守卫集全绿（56+7+52 passed）+ 突变体 `old` 串唯一 → 每个击杀由注入缺陷引起，非测试本身已红；跑后树无残留标记、源文件 sha256 复原 → 无串扰/无污染。
3. **门对集合增长不变**：门是比率（≥0.80），对 S60 集合从 14→21 增长不变；本率只计 S60-*，legacy 链独立。

## 6. 失败模式与工件路径

- 无失败（PASS）。潜在失败模式已排除：突变体 `old` 串不唯一（会 `pattern-not-unique` 跳过）——本单 21/21 均唯一；树残留 `# mutant` 标记（harness 会 abort）——跑后 0 残留；基线红（击杀不可归因）——全绿。
- 工件：`benchmarks/CAD-S60-GATEPOWER-MUTANTS/audit.json`（本单交付）、`verdict.json`（重跑，与 m30660 逐字节一致）、`audit_backup/verdict_m30660_original.json`（比对副本）、`/root/tp-agent/work/m30660/runs/case_cad_s60_gatepower/results.json`（原记录，只读）。

## 生态摩擦

- 计算门递交（cj8714）成功，~11.8 min 于 node n315；fetch tar 不含 `runs/`（gitignore），重跑 `results.json` 不在 fetch 内——但重生成 `verdict.json`（由其派生）与 m30660 逐字节一致，逐突变体证据保全。
- 报告已发（API report id 29129）。
