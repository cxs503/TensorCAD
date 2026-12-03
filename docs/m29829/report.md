# CAD-S60-VCB-LCB-LADDER — 独立复核 R1（m29829 复核 m29819）

**Mission**: m29829 · **Role**: independent_reviewer_R1 · **Audited**: m29819 · **Verdict**: **PASS** · **Anchor**: BENCH-CAD-S60-VCB-LCB-LADDER

## 1. 问题与参考值出处

**问题**：上轮验证单 m29819 报告 Series 60（Cb=0.70）母型浮心（VCB/LCB）在 3 档站/水线分辨率梯子 [81×21, 161×41, 321×81] 上网格积分对解析闭式的收敛性为 PASS。本单为独立复核官，不信任上轮报告，独立重跑、独立复算、独立核参考值、查造假。

**参考值**（case.json 钉值）：
- `VCB = 0.30318021201413425 m`（龙骨以上），来源 `VCB/T=(m+1)/(2m+1)` at T=0.6, m=46.6667；
- `LCB = 5.0 m`，来源单指数族前后对称（对称守恒）。

**独立出处核验**（本复核官独立推导，非引用上轮）：
- 剖面 `y(ζ)=(B/2)·ζ^(1/m)`，`z=ζ·T`。`VCB = T·[∫₀¹ ζ^(1+1/m) dζ / ∫₀¹ ζ^(1/m) dζ] = T·[m/(2m+1)]/[m/(m+1)] = T·(m+1)/(2m+1)`。
- 代入 `m=Cb/(Cp−Cb)=0.70/(0.715−0.70)=46.6667`，`T=0.6`：`VCB = 0.6×47.6667/94.3333 = 0.30318021201413425 m` —— 与 case.json 钉值**逐位一致（<1e-15）**。
- `LCB = L/2 = 5.0`（单指数族 `1−|2ξ−1|^n` 前后对称，体积矩对称）—— 精确成立。
- 仓内独立文档佐证：`docs/series60.md:39`（`int zeta*y dzeta / int y dzeta = (m+1)/(2m+1)`）、`docs/series60_family_round2.md:46`、`docs/series60_verification_report.md:120`（VCB/T 解析 vs 网格表）。测试钉：`tests/test_series60.py` `test_vcb_above_keel`（0<VCB<T 带）与 `test_lcb_at_midship`（LCB=L/2），**20/20 通过**。

## 2. 方法与实现（独立复核路径）

1. **接力**：`git merge --no-edit agent/m29819`（fast-forward 语义，8 新文件入树）。
2. **重跑**：`python benchmarks/CAD-S60-VCB-LCB-LADDER/run.py --out runs/case_cad_s60_vcb_lcb_ladder`（配置未动，本地 ~5.7 s CPU，远低于 10-min 阈值，无需 cluster_queue）。
3. **独立复算**：不读上轮结果，直接调 `generate_series60` + `compute_hydrostatics` 逐档取网格 VCB/LCB，独立算 `rel_error=(got−ref)/ref`；独立验证帧换算（网格 z=0 在水线，`vcb_above_keel = T + mesh_vcb_z`）；独立算收敛阶（log|err| vs log h 最小二乘）。
4. **核参考值**：独立数学推导（见 §1）+ 仓内文档交叉引用。
5. **查造假**：`git diff 76639ddd..HEAD`（合并前 origin/main 尖 vs 合并后工作树）——见 §4。

## 3. 参数表

| 参数 | 值 | 说明 |
|---|---|---|
| `cb` | 0.70 | Series 60 母型（Cp=0.715, n=2.5088, m=46.6667） |
| `L_m` / `B_m` / `T_m` | 10.0 / 1.5 / 0.6 m | 主尺度 |
| 网格 rung 1/2/3 | [81,21] / [161,41] / [321,81] | 站×水线 |
| `rel_tol` | 0.02 | 最细档 VCB/LCB 最大 \|相对误差\| 接受线 |
| 单调性条款 | VCB above keel \|误差\| 逐档递减 | 仅 VCB（case.json 明示） |
| 参考 VCB / LCB | 0.30318021201413425 / 5.0 m | 独立推导一致 |

## 4. 对照表（ref vs got + 误差打勾叉）

| rung | 网格 | VCB got (m) | VCB ref (m) | \|rel_err\| | 勾 | LCB got (m) | LCB ref (m) | \|rel_err\| | 勾 |
|---|---|---|---|---|---|---|---|---|---|
| 1 | [81,21] | 0.31007914358568744 | 0.30318021201413425 | 0.022755 | ✗(粗档) | 5.0 | 5.0 | 0.0 | ✓ |
| 2 | [161,41] | 0.3065982563505967 | 0.30318021201413425 | 0.011274 | ✓ | 5.000000000000001 | 5.0 | 1.8e-16 | ✓ |
| 3 | [321,81] | 0.3048689986874221 | 0.30318021201413425 | **0.005570** | **✓** | 4.999999999999999 | 5.0 | 1.8e-16 | ✓ |

**最细档最大 \|相对误差\|（VCB/LCB）= 0.005570 ≤ 0.02 → PASS**。重跑 got 与上轮提交的 `verdict.json` **逐位一致**（确定性复现）。

## 5. 收敛性 / 敏感性（≥2 点）

1. **VCB 单调收敛**：\|误差\| 2.2755% → 1.1274% → 0.5570%，逐档递减（比值 2.018 / 2.024，接近 2 倍网格细化）。
2. **收敛阶**：独立最小二乘 `log|err| ~ log h`（h=1/nx）斜率 = **1.0220509418218835**，与提交值逐位一致 —— 分段线性网格在陡峭 `ζ^(1/m)`（m=46.67）剖面上的 O(h) 质心误差，与同族体积案例（CAD-S60-MESH-CLOSEDFORM-LADDER）同阶。
3. **帧换算敏感性**：若不做 `+T`（把水线帧网格 VCB 直接对龙骨以上闭式）会报 ~−193% 帧错位——`MEASURED_TO_ANALYTIC` 表已文档化此陷阱，run.py 显式 `+T` 并注释，本复核独立验证该换算正确（mesh VCB_z=−0.295131 vs 解析 VCB_z=−0.296820，rel err 0.57%）。
4. **LCB 机器精度**：三档均为 5.0 m（~1e-16 浮点噪声），对称守恒量；其"单调性 false"是浮点符号翻转，非离散化缺陷，且规格单调性条款只针对 VCB——不构成 FAIL。

## 6. 失败模式与工件路径

- **造假检查（通过）**：`git diff 76639ddd..HEAD` 仅 **8 个新文件**（benchmark 案例/runner/verdict/figures/README/docs/报告脚本）+ `benchmarks/README.md` 1 行索引；**零修改** `tensorcad/series60.py`（闭式源）、`tests/test_series60.py`（钉测试）、零改参考值、零放宽容差（rel_tol 恒 0.02）、零硬编码 got（run.py 实时从网格计算，重跑 5.7 s 复现逐位一致）。
- **参考值独立性**：闭式 `(m+1)/(2m+1)` 由本复核官独立推导 + 仓内三处文档交叉印证，非"只信上轮"。
- **范围声明（诚实）**：参考是**模块自身同源闭式**——本案例验证的是网格积分对闭式的收敛性，**不是**与外部 Todd 1951 型值表的一致性（该族是"积分特性正确的解析替身"，不重现 Todd 站型；外部型值锚在 `docs/series60_anchor_acceptance.md` 为 WITHHELD）。任何阻力/型值结论不得建立在本案例上——此局限上轮已如实声明，本复核确认无误。
- **工件**：`benchmarks/CAD-S60-VCB-LCB-LADDER/audit.json`（本单）、`runs/case_cad_s60_vcb_lcb_ladder/results.json` + `convergence.png`（重跑）、`docs/m29829/report.md`（本报告）。

**显式误差判定**：最细档 VCB 相对误差 **0.5570% < 3%**（且 < 2% 接受线），LCB 在机器精度上等于 5.0 m，VCB 单调收敛成立，收敛阶 ~1.02 独立复算一致，无造假迹象。**Verdict = PASS**（独立复核 R1）。
