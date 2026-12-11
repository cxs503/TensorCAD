# m31501 交差审计记录 — m31483 GAP-CAD-T1-IGES-PIPE（TensorCAD）

审计人：board-audit（m31501）· 2026-12-11 · 性质=交差核验（非重做）

## 结论

**verdict L3**（自报 L4 降级）→ tensor_maturity_verdicts **id=1194**（repo=TensorCAD,
scope='m31483 GAP-CAD-T1-IGES-PIPE', mission_id=31501, level=3, verdict_by=board-audit,
gate_state=pending，待 maturity_gate 机器裁定）。
报告已发：tensor_reports **id=30871**（六段齐全，76 KB，200 OK）。

## 三件套核验

| 件 | 判定 | 证据 |
|---|---|---|
| run_artifacts | ✅ 真存在 | runs/gap_t1_iges/evidence.json + 4×*.report.json；artifacts/gap_t1_iges/inputs/*.iges×4 + provenance.json（sha256 逐件） |
| benchmark ref vs got | ⚠️ 数值真、裁判表空 | 4 算例 ref/got 在 evidence.json；**tensor_benchmark_cases 该锚点 0 行**（同族锚点均有登记行）→ 唯一裁判无行可裁 |
| repro_cmd | ⚠️ 记录命令不复现 | evidence.json 内记录命令缺 `--panels 1,2,4,8,16`；原样跑（默认 1,2,4）→ 4 例参考全 "ladder not settled"、all_within_3pct=false；带 5 级阶梯复跑 → 3 解析算例体积误差**逐位一致**（-1.516776697583073 / -1.9011220867510126 / -1.6350772689114885），DTMB5415 阶梯 (296.41, 240.15, 248.82, 256.61) 一致 |

## 独立复跑（m31483 工作树只读，工件写 /tmp）

- 测试：12/12 核心测试 PASS（17.44s）——CLI 入口×2、库入口、解析闭式参考×3、金标回归、收敛阶梯、驱动回归。
- 基准：`run_benchmark.py --panels 1,2,4,8,16` 复跑与提交证据逐位一致（可复现，条件=正确 panels）。
- 报告：tensor_reports mission_id=31483 **0 行**，mission result 无 report_id → 六段报告未发（m31483 自身欠账）。

## 误差判定（vs 基准，逐项）

| case | 体积误差 | <3% |
|---|---|---|
| series60_cb060 | -1.517% | 是 |
| series60_cb065 | -1.901% | 是 |
| kvlcc2_class | -1.635% | 是 |
| DTMB5415_gold_loft | +240.15%（参考未收敛，4 面 same_sense=false；\|V\| 最大化搜索 -30493.98 与参考积分 -3793.37 自相矛盾） | 否（honest-FAIL 保留，已记录局限） |

## 降级理由（L4→L3）

1. tensor_benchmark_cases 0 行（裁判表空，基准未登记）；
2. 记录的 repro_cmd 原样不复现记录的证据（缺 --panels）；
3. 六段报告未发；
4. 锚点验收「3 个真实 IGES 全过门」仅 2/3（ONRT stitch 超时，已记录）；
5. 1/4 算例 FAIL（DTMB5415 +240%）。

L3 成立依据：真代码 10 文件（iges.py 1219L / iges_pipe_cli.py 242L / geometry.py 216L /
trim_mesh.py 1547L / stitch.py 349L / iges_trim.py 1525L / brep.py 1085L / nurbs.py 1930L /
gold_loft.py 507L / run_benchmark.py 383L）；12/12 核心测试复跑 PASS；带正确 panels
基准逐位可复现（3/4 <3%）；库+CLI 双入口；接入 TensorCAD 库（load_cad_geometry→import_cad）。

## 返修建议（重报 L4 前）

- 登记 4 行 tensor_benchmark_cases（anchor_slug='GAP-CAD-T1-IGES-PIPE'）；
- 修正 evidence.json 内 repro_cmd（补 --panels 1,2,4,8,16）；
- 补发 m31483 六段报告；
- 解决 ONRT stitch 超时（或把验收判据改为 2/3+已知局限并 owner 确认）；
- DTMB5415 loft 面朝向修复或从 3% 门中显式豁免（需 owner 裁决）。

## 工件

- verdict_m31501.sql（实际执行的落表 SQL，dollar-quoted）
- insert_verdict_m31501.py（evidence JSON 源，psycopg2 在 loong64 沙箱为 stub → 改 psql -f）
- post_report_m31501.py（报告生成+发布，figures 内嵌 1 张 png）
- 复跑工件：/tmp/audit_m31501_repro（默认 panels）、/tmp/audit_m31501_repro5（5 级阶梯）——临时件不入仓
