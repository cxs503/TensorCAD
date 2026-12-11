# m31553 — 独立复核 R1：CAD-SPHEROID-SURFACE-LADDER

**裁决：PASS**（独立确认 m31543 的 PASS 成立）

## 复核内容

| 项 | 结果 |
|---|---|
| 接力 | `git merge --no-edit agent/m31543` fast-forward（a31778c8） |
| 重跑 | 按 verdict.json repro_cmd 原样执行，配置零改动；got 与上轮逐位一致（最大相对差 0.0） |
| 独立重算 got | 自写 from-scratch 网格构造 + 叉积面积和 + 散度定理体积，全部 0.0 相对差 |
| 独立核 ref | 四路互不共码：自写闭式（0.0）/ 自写 Gauss-Kronrod（≤2.0e-16）/ 自写 Simpson 200k 段（≤6.7e-15）/ 扁椭球手算 ln 9（0.0）；另核仓内文档 docs/golden/analytic_reference.md |
| 造假检查 | m31543 提交仅新增 3 个 benchmark 文件；无 ref 改动、无容差放宽（0.02 与规格一致）、无测试改动、run.py 无硬编码常数 |
| 回归 | `pytest tests/test_analytic_solids.py` 40 passed |
| 独立检查 | 32/32 通过（independent_check.json） |

## 关键数字

- oblate（a=1.0, c=0.6）：最细级 128×64 面积相对误差 1.104755e-03 ≤ 0.02，单调下降，观测阶 1.9806
- prolate（a=1.0, c=1.6）：最细级 128×64 面积相对误差 7.116180e-04 ≤ 0.02，单调下降，观测阶 1.9797
- 全部关键量误差 <3%（最严 7.1e-4）

## 工件

- `benchmarks/CAD-SPHEROID-SURFACE-LADDER/audit.json` — 本单裁决（任务规格要求位置）
- `benchmarks/CAD-SPHEROID-SURFACE-LADDER/independent_check.py` — 独立实现（不 import tensorcad）
- `benchmarks/CAD-SPHEROID-SURFACE-LADDER/independent_check.json` — 32 项检查明细
- `runs/case_cad_spheroid_surface_ladder/` — 重跑工件（results.json + convergence.png，本地留存）

## 如实记录

- 开工三查（knowledge_base / negative_knowledge_ledger / oss_solutions，keywords=TensorCAD）：本地库为空、无 API 端点，本域无先验知识。
- 复核官自踩坑：独立数值积分被积函数首版写错，用球极限 4πa² 自检暴露后修正（已写入报告 ⑤）。
- 本地 main ref 陈旧，diff 基线锚定 m31543 提交父节点而非分支名。
