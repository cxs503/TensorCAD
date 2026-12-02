# 交差审计 m29077 — m17023 / 锚点 FEAT-LBM-VERIFY-BENCH

**verdict_by**: board-audit · **verdict id**: 941 · **level**: L0 · **gate_state**: pending
**报告**: tensor_reports id=26452 · **图**: artifacts/audit_m17023_figure.png

## 结论（一句话）

m17023（TensorCAD）登记于锚点 FEAT-LBM-VERIFY-BENCH，但**未交付该锚点**——它自述
「锚点核对后改做次优项…归仓错」，改锚到 elliptic_section（另一锚点）。锚点基准案例
**0 行**，验收三件套对锚点**全 ABSENT**。真实锚点交付 = **m8636（TensorLBM，PR#1520）**。
判 **L0**，**不得**凭 m17023 消账 FEAT-LBM-VERIFY-BENCH。

## 取证链（零手抄，全部 SQL/API 溯源）

| # | 取证项 | 来源 | 结果 |
|---|---|---|---|
| 1 | m17023 mission result | API `/tensor/missions/17023` | headline 自述改锚（归仓错） |
| 2 | m17023 报告 | tensor_reports id=16035 | 内容=elliptic_section 复原力臂验证 |
| 3 | m17023 工作树 | /root/tp-agent/work/m17023 | 已回收，不存在 |
| 4 | 基准裁判 | psql `tensor_benchmark_cases WHERE anchor_slug='FEAT-LBM-VERIFY-BENCH'` | **0 行** |
| 5 | 锚点定义 | psql `feature_ledger` id=46 | 验收=Young-Laplace/spurious current/pytest/消费链≥5 |
| 6 | 真实锚点交付 | psql m8636（TensorLBM） | PR#1520 merged，tests/benchmarks/ 24+3 passed |
| 7 | m17023 实际交付复跑 | m29077 工作树 `pytest tests/test_elliptic_section.py` | **24 passed**（5.21 s） |
| 8 | 既有 verdict | psql `tensor_maturity_verdicts` | 插入前 0 行（无重复） |

## 验收三件套（对锚点 FEAT-LBM-VERIFY-BENCH）

| 件套 | 状态 | 说明 |
|---|---|---|
| run_artifacts | **ABSENT** | m17023 无 LBM MCMP 工件；其 artifacts/elliptic_section/* 属另一锚点 |
| benchmark ref-vs-got | **N/A** | 锚点 0 基准案例，无法比对 |
| repro_cmd | **ABSENT** | m17023 无锚点 repro；其 elliptic_section repro 属另一锚点 |

## 判级理由（L0）

- 级别=功能实质。m17023 对**本锚点**的功能实质 = 仅文档（改锚说明），无 LBM MCMP
  代码/基准/结果 → **L0**。
- m17023 的 elliptic_section 是真实 L4 级 TensorCAD 功能（24 tests pass，PR#371 merged），
  但属**另一锚点**，应在其自身 slug 下判级，不能顶替本锚点。
- 锚点实际由 m8636（TensorLBM）交付；ledger evidence 已同时列 m8636 与 TensorCAD#371。

## 落表

```sql
INSERT INTO tensor_maturity_verdicts
  (repo, scope, mission_id, level, evidence, verdict_by)
VALUES ('TensorCAD', 'm17023 FEAT-LBM-VERIFY-BENCH', 29077, 0, '<JSON>', 'board-audit');
-- => id=941, gate_state=pending（gate 自动裁定：confirmed=消账 / reopened=返修）
```

evidence 键（真实指针）：impl_files / entry / run_artifacts / tests /
integration_callers / benchmark / repro_cmd / external_anchor / discrepancy。

## 未做 / 局限

- 未重做 m17023（本单=核验，非重做）。
- 未对 m8636（真实锚点交付）单独落 verdict（超出本单 scope；建议另派 m8636 交差核验单）。
- elliptic_section 的独立锚点 slug 未在 feature_ledger 检索到（建议补登记后单独判级）。
