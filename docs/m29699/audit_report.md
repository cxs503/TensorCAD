# m29699 交差审计 — m29686 / GAP-CAD-B2-MESH-FORMAT-MATRIX

审计日期 2026-12-03 · verdict_by=board-audit · 报告 id=26921 · verdict id=1140

## 结论

**判级 L4（基准验证：完整算例 + 误差分析 + 可复现）**。验收三件套独立复核全过，
基准判据（tensor_benchmark_cases.id=60，唯一裁判）全绿。非 L5（能力矩阵，
非科研工程成果）。

## 逐项核验（全部独立复算，非采信报告自述）

| # | 核验项 | 方法 | 结果 |
|---|---|---|---|
| 1 | run_artifacts 存在 | ls + 内容逐格检查 | docs/m29686/{result.json,matrix.png,report.md} 存在（m29686 工作树与 main 均在） |
| 2 | repro_cmd 可执行 | 独立复跑到 /tmp/audit_m29686 | exit 0，18/18 green；result.json 与被提交工件逐字段 bit-identical |
| 3 | CLI 入口 | python3 -m tensorcad.cli mesh-matrix --json | all_green=True，18 格，worst vs input 4.5837e-09 |
| 4 | 测试 | pytest 5 文件 | 238 passed, 6 skipped（25.2 s） |
| 5 | 基准 ref vs got | psql tensor_benchmark_cases id=60 + 复跑数值 | worst 4.5837e-09 <= 1e-3 容差；拓扑 18/18 不变，flipped=0，closed=True |
| 6 | 基准登记 | psql | id=60 CASE-CAD-B2-ROUNDTRIP-18 status=passed（2026-11-18） |
| 7 | 锚点 | psql feature_ledger | id=280 GAP-CAD-B2-MESH-FORMAT-MATRIX，domain=TensorCAD，status=open |
| 8 | 报告六要素 | 读 tensor_reports.id=26904 全文 | 齐全（案例/方法/数字/图/注意点/误差判定+复现） |
| 9 | 实现真实性 | 读 tensorcad/mesh_formats.py（1002 行） | 6 写 + 6 读 + compare_meshes(:939) + roundtrip(:993) + sids_violations(:711)，无 stub/硬编码 |
| 10 | 集成调用方 | grep | cli.py:127-129（mesh-matrix 分发）、mesh_import.py:265（TriMesh/weld）、__init__.py:917（子模块暴露） |

## 判级依据

- L2（真代码 输入→计算→输出）：tensorcad/mesh_formats.py 1002 行，6 格式读写器 + 比较器。
- L3（系统集成）：CLI mesh-matrix 入口 + mesh_import 集成 + 包级暴露。
- L4（基准验证）：benchmarks/verified/mesh_format_matrix/run_benchmark.py（241 行，
  闭式参考代码内求值、阈值模块内预声明、gate 破即非零退出）+ 18 格 ref/got 工件
  + 误差分析（float64 bit-exact / STL float32 ~1e-9 / O(h^2) 离散与格式误差分离）
  + 独立复跑 bit-identical。
- 非 L5：能力矩阵交付，非科研工程成果。

## 已知局限（如实记录，非阻塞）

1. ECO 生产树 /root/tensor-ecosystem/TensorCAD 陈旧（2026-11-13，eco_tree_sync
   跳过），不含新增文件——m29686 报告已披露；文件在 main（PR #910）与工作树均在。
   若 gate 以 ECO 树为复核基准，需追平后机器复核全绿（平台侧机制问题）。
2. 报告正文「235 passed」为早期数字，mission result 与独立复跑均为 238 passed
   6 skipped（非阻塞瑕疵）。
3. icosphere2 体积 vs 解析 3.385% 为 O(h^2) 网格离散误差（6 格式 bit-identical，
   非格式误差），不在本能力判据（往返保真 vs 输入）内。

## 落表

INSERT tensor_maturity_verdicts → id=1140（repo=TensorCAD,
scope='m29686 GAP-CAD-B2-MESH-FORMAT-MATRIX', mission_id=29699, level=4,
verdict_by=board-audit, gate_state=pending 待 maturity_gate 自动裁定：
confirmed=消账 / reopened=返修）。证据路径全部为无后缀真实文件（规避 m29648
verdict id=1129 因 :line/:func 后缀被 files_exist 判占位而 reopened 的缺陷），
行号指针单列 line_pointers 键。

## 工件

- docs/m29699/insert_verdict_m29686.py — verdict 证据 JSON + INSERT 参数
- docs/m29699/verdict_m29686.sql — 实际执行的 SQL
- docs/m29699/audit_matrix.png — 审计独立复跑生成的 18 格矩阵图
- docs/m29699/post_report_m29699.py — 报告发布脚本（报告 id=26921）
