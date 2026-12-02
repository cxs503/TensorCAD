# m29129 交差审计 — m24626 GAP-CAD-T1-IGES-PIPE（判级 L1）

**审计单** m29129 · **被审单** m24626 · **锚点** GAP-CAD-T1-IGES-PIPE · **仓** TensorCAD
**verdict** #962（tensor_maturity_verdicts，verdict_by=board-audit）· **报告** tensor_reports#26494

## 结论

**判级 L1（数学/单元验证）**。功能实质 = 既有 IGES 进口管道墙钟验证（真工件、文档数字与工件
零偏差）+ 一个**未验证**的 audit_mesh 性能修复。不判 L2（修复钉死测试红、未独立验证）；
不判 L4（无注册基准算例、无报告、repro 原样跑红）。

## 三件套核验（基准裁判=唯一裁判）

| 件 | 状态 | 证据 |
|---|---|---|
| run_artifacts | ✅ 真存在 | cj5181(n330,rc=0) wallclock.json：KCS 1.593 s / KVLCC2 17.483 s / ONRT 414.08 s；cj5190(n315,rc=0) onrt_full_report.json：12/132 面被拒、G1/G2 不过、G5 过 |
| benchmark ref vs got | ❌ 缺失 | `SELECT case_name,metric,tolerance FROM tensor_benchmark_cases WHERE anchor_slug='GAP-CAD-T1-IGES-PIPE'` → **0 行**，got 无 ref 可裁 |
| repro_cmd | ⚠️ 部分 | `pytest tests/test_real_iges_wallclock_gate.py -k "not ONRT"` → 2 passed（15 s）；但测试文件 SPECIMENS **含 ONRT**，原样跑必红；measure_wallclock.py 在 work/ 未入仓 |

## 文档数字 vs 工件（零偏差）

| 关键量 | 文档声明 | 工件实测 | 偏差 |
|---|---|---|---|
| KVLCC2 墙钟 | 17.5 s | 17.483 s | +0.10% |
| ONRT 墙钟 | 414.1 s | 414.08 s | +0.005% |
| KCS 墙钟 | 1.6 s | 1.593 s | +0.44% |

## 文档-代码矛盾（2 处）

1. docs §4 称「本单未改任何 tensorcad/ 源码」，但 commit 0f645170 实改
   tensorcad/geomquality/trim_mesh.py:846-860（audit_mesh O(C×E)→O(E)，19 行）。
2. docs §1.3 称 ONRT「不写入断言」，但已提交测试文件的 SPECIMENS 含 ONRT——原样跑必红。

## 测试复跑（本机 x86，资产齐全）

- `pytest tests/test_real_iges_wallclock_gate.py -k "not ONRT"` → **2 passed**（15 s）
- `pytest tests/test_iges_gold_regression.py` → **9 passed**（DTMB5415 金标绿）
- `pytest tests/test_audit_mesh_closed_components.py` → **2 FAILED**（helper `_subdivided_box`
  缺陷：component_count 实测 3801 ≠ 期望 201）→ audit_mesh 修复**未验证**

## 其他缺失

- 被审单 fail_stage=**no_progress+forced_finish**（强制收尾）。
- tensor_reports **无 m24626 报告**（report_owed=t, report_id=NULL）。
- 该锚点 feature_ledger 状态仍 **open**；历史 verdict #520/#539（m17250/m17333）均 reopened。

## gate 裁定路径（机器复核）

maturity_gate SCHEME：L1 仅需 tests（存在）→ gate_level=1；原单 m24626 succeeded →
**自动开返修轮**（承重开线语义）。verdict #962 落表时 gate_state=pending（审计单在飞），
待本审计单终态后下轮 gate 周期裁定。

## 工件指针

- verdict evidence：docs/audit_m29129_m24626/verdict_evidence.json
- 落表 SQL：docs/audit_m29129_m24626/insert_verdict.sql
- 报告 JSON：docs/audit_m29129_m24626/report.json（已发布 tensor_reports#26494）
- 集群工件：/root/tp-agent/cluster/fetch/cj5181_n330.tar.gz · cj5190_n315.tar.gz
