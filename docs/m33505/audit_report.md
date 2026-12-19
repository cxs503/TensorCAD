# 独立复核 R1 — CAD-CYLINDER-PLANE-INTERSECTION（m33502 → m33505）

**headline: PASS** — m33502 报告经独立复跑与逐项核验，全部数值、门限与收敛性声明成立；未发现改参考值/放宽容差/改测试凑过/硬编码 got 等造假迹象。

## ① 问题与参考值出处

被审案例：TensorCAD `nurbs_surface_intersection` 处理斜切 NURBS 圆柱（半径 1 m、高 4 m、底面 -2 m，法向 `[0, 0.5, 0.8660254]` 与水平面成 30°），交线应为半长轴 `a=R/cos(30°)=2/√3=1.1547005383792515 m`、半短轴 `b=R=1 m` 的闭合椭圆。

参考值独立核验（三路交叉，全部机器精度一致）：
- `a=2/√3`、`b=1`、`A=πab=3.6275987284684352` —— 解析几何直接公式；
- `P=4aE(m)`，`m=1-(b/a)²=0.25`，`E(0.5)=1.4674622093394272` —— mpmath 与 scipy 双库一致，且**直接 Gauss-Legendre 64 点对椭圆弧长 `∫₀^{2π}√((a sin t)²+(b cos t)²)dt` 求积得 6.77791761270177（相对差 0.0）**，与 Abramowitz & Stegun §17.3 出处吻合；
- `closure_defect=0` —— 闭平面二次曲线拓扑性质。

## ② 方法与实现（独立复跑）

- 接力：`git merge --no-edit agent/m33502` 为 fast-forward（origin/main 2e89e8d5 → 917207d2），仅新增 9 个文件。
- 复跑：按 `repro_cmd` 原样执行 `python benchmarks/CAD-CYLINDER-PLANE-INTERSECTION/run.py --out runs/CAD-CYLINDER-PLANE-INTERSECTION`，配置零改动，exit 0，总墙钟 11.2 s。
- 度量：返回折线弦长周长 + Newell 向量面积 + 首末点闭合缺陷 + 圆柱/平面双隐式残差；四档 `(64,16)/(128,24)/(256,32)/(512,48)`，`refine_levels=0`，float64 无随机种子。

## ③ 参数表

| 参数 | 值 |
|---|---|
| 半径 / 高 / 底面 | 1.0 m / 4.0 m / -2.0 m |
| 平面法向 / 过点 | [0, 0.49999999999999994, 0.8660254037844387] / [0,0,0]（单位长，|n|=1） |
| 网格 | [[64,16],[128,24],[256,32],[512,48]] |
| refine_levels | 0 |
| 最细相对容差 | 0.0001 |
| 闭合 / 残差绝对容差 | 1e-09 m / 1e-09 m |
| 最小观测阶 | 1.8 |

## ④ 对照表（独立复跑 got vs 参考）

| 量 | 参考 | 复跑 got | 绝对相对误差 | 门槛 | 判定 |
|---|---:|---:|---:|---:|---|
| 周长 (m) | 6.77791761270177 | 6.777875130755991 | 6.268e-06 | ≤0.0001 | ✓ |
| 面积 (m²) | 3.6275987284684352 | 3.627507973265314 | 2.502e-05 | ≤0.0001 | ✓ |
| 闭合缺陷 (m) | 0 | 0.0 | 0 | ≤1e-09 | ✓ |
| 最大残差 (m) | 0 | 4.441e-16 | 4.441e-16 | ≤1e-09 | ✓ |
| 最小观测阶 | ≥1.8 | 1.948080 | — | ≥1.8 | ✓ |

复跑 got 与 m33502 报告 got **逐位一致**（仅 wall_s/cpu_s 计时不同，属预期）；8 个预声明门全部通过。

## ⑤ 收敛性与敏感性（独立复核）

1. **主收敛**：`h=1/n_u` 相邻阶——周长 1.9956/1.9518/1.9955，面积 2.0015/1.9481/1.9967，最小 1.948080 ≥ 1.8；两条误差序列严格单调下降（手算复核一致）。
2. **v 向敏感性**：`h=1/√(n_u n_v)` 全局阶 2.607（更高），说明 v 加密会抬高表观斜率；方案预声明只以 `h=1/n_u` 验收，避免误判——处理诚实。
3. **接缝**：四档均返回 1 条 `closed_by=seam` 分支，闭合缺陷 0；库自带 `reported_length` 与独立弦长周长差 ≤3.6e-15，`max_gap` ~1e-15，折线均匀无大缺口。
4. **弦长 vs 弧长**：刻意度量弦长，二阶收敛即弦逼近误差预期标度，报告已明示。

## ⑥ 失败模式、造假检查与工件

- **造假检查**：`git diff origin/main..HEAD` = 仅 9 个新文件（benchmark 本体），未触碰任何既有 ref/容差/测试/求解器代码；run.py 参考值由几何公式现算、got 由真实交线调用产出，无硬编码；复跑逐位一致排除了「got 硬编码自另一运行」的可能。
- **失败模式**：本单无；`refine_levels≥1` 斜切接缝 NURBSError 为已记录限制（case.json/README/report 均明示），PASS 不外推。
- **测试**：`pytest tests/test_benchmark_cad_cylinder_plane_intersection.py` 3/3 通过（参考值复现、Newell 面积 vs 鞋带公式、弦长 vs 解析、verdict 契约与门限）。
- **生态摩擦**：开工三查 `/tensor/knowledge_base`、`/tensor/negative_knowledge_ledger`、`/tensor/oss_solutions` 本环境返回 401/404（端点不可达），如实记录，未以缺失替代证据。
- **工件**：`benchmarks/CAD-CYLINDER-PLANE-INTERSECTION/audit.json`（本单）、`runs/CAD-CYLINDER-PLANE-INTERSECTION/{results.json, curve_vs_analytic.png, convergence.png}`（复跑）、`docs/m33505/audit_report.md`（本报告）。

**误差判定（<3%？）**：是。最细周长与面积最大绝对相对误差 2.502e-05（0.0025%），远小于 3%，且满足更严的 0.0001 案例门槛；闭合与残差满足 1e-09 m 绝对门槛。

**最终判定：PASS（APPROVE）。**
