# 交差核验：m29674 / GAP-CAD-T2-PARAM-SERIES（board-audit，任务 m29824）

## 裁定
- **级别**: L4（基准验证：完整算例 + 误差分析 + 可复现）
- **verdict_id**: 1168（tensor_maturity_verdicts）
- **gate**: 待平台门裁（本单在飞时门不裁；finish 后自动 confirmed）

## 一、取证（三件套核验）

### 1. run_artifacts 文件（全部真实存在）
| 工件 | 路径 | 状态 |
|---|---|---|
| gate-power 突变记录 | `/root/tp-agent/work/m29674/artifacts/series60_gate_power/gate_power_series60.json` | 21/21 killed（100%） |
| 锚点验收 JSON | `/root/tp-agent/work/m29674/artifacts/series60_anchor_acceptance/anchor_acceptance.json` | verdict=pass（本审计复跑生成） |
| 五档 Cb 梯度图 | `/root/tp-agent/work/m29674/runs/m19694_series60_family/figures/five_cb_gradient.png` | 存在 |
| 收敛阶梯图 | `/root/tp-agent/work/m29674/runs/m19694_series60_family/figures/convergence_ladder.png` | 存在 |
| 方尾扫描图 | `/root/tp-agent/work/m29674/runs/m19694_series60_family/figures/transom_sweep.png` | 存在 |
| Todd 1951 公开父型表 | `/root/tp-agent/work/m29674/docs/data/series60_published_parents.json` | 存在（sha256 记录） |

### 2. benchmark ref vs got（基准裁判：tensor_benchmark_cases）
| case_id | 判据 | ref | got | 容差 | 判定 |
|---|---|---|---|---|---|
| 126 | 五档 Cb 系数 vs 公开父型表（321x81） | Todd 1951 表 | 最差 **-0.658%** @321x81（Cb=0.70 中横剖面系数） | <3% | **PASS** |
| 127 | 网格积分 vs 解析闭式（81x21→161x41→321x81 单调收敛） | 解析闭式 | 最差 **0.605%** @321x81（单调 2.443%→1.215%→0.605%） | <2% | **PASS** |
| 128 | gate-power 突变测试 | 突变体 | **21/21 = 100%** 杀灭 | ≥80% | **PASS** |

### 3. repro_cmd 可执行（本审计实际复跑）
- `python3 tools/series60_family/round2_evidence.py --out <dir>` → **全部 5 项检查 PASS**（五档 Cb 生成、静水力对照、网格 vs 闭式、第二参数轴、产品入口）
- `python3 tools/series60_family/anchor_acceptance.py` → **verdict=pass**
- `python3 tools/hull_gate_power/mutate.py --only S60-` → 子集 S60-1/S60-2 **KILLED** 验证（全量 21/21 见提交工件）

### 4. 报告六段（tensor_reports id=27078）
①案例介绍（Series 60/Todd 1951 参数表）②方法（生成器+静水力+gate-power）③结果（数字表）④图（runs/ 三图）⑤注意点（Cwp/LCB 为生成目标、Cp 为公开阶梯）⑥误差判定（<3%/<2%/≥80% 显式回答）——**六段齐全**。

## 二、判级依据（L0-L5）
- **L2 独立功能**：`tensorcad/series60.py`（67KB 真实实现：站律 y(ξ,ζ)=(B/2)(1-|2ξ-1|^n)ζ^(1/m)、闭式静水力、球鼻艏/方尾）——输入→计算→输出。
- **L3 系统集成**：`tensorcad/hull.py`（family="series60" 统一入口）+ `tensorcad/series60_cli.py`（CLI）+ 产品入口被 `round2_evidence.py` 实际调用。
- **L4 基准验证**：3 个注册基准算例（126/127/128）全部在容差内 + 收敛阶梯误差分析 + 复现命令可执行。
- **L5 未达**：外部形状锚（Todd 站距偏移表）**WITHHELD**（仓内无此表、无网络）——诚实声明，非缺陷；封顶 L4。

## 三、差异说明（无阻塞）
- 全部 3 个基准算例在容差内；复现可执行；报告六段齐全。
- 唯一限制：外部形状锚（站距偏移）WITHHELD——这是文档化限制，不是缺陷，不改变 L4 判定。
- 测试：`tests/test_series60*.py` 142 项通过（本审计复跑）。

## 四、落表
```sql
INSERT INTO tensor_maturity_verdicts (repo, scope, mission_id, level, evidence, verdict_by)
VALUES ('TensorCAD', 'm29674 GAP-CAD-T2-PARAM-SERIES', 29824, 4, '<JSON>', 'board-audit');
-- → id=1168, gate_state=pending（finish 后平台门裁 → confirmed）
```
