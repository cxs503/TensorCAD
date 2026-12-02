# 交差核验报告（board-audit）：m17167 · CASE-LBM-RB-ONSET-RA1708 · TensorCAD

- **审计任务**：m29114（交差审计·任务榜令，审计单）
- **被审对象**：m17167（TensorCAD，`status=succeeded`，claimed_by=`tp-glm51-2`，PR#385 merged）
- **锚点**：`CASE-LBM-RB-ONSET-RA1708`（算例池·Rayleigh-Benard 对流起始临界 Ra_c）
- **审计性质**：交差核验（非重做算例）。审计侧只做取证、复算与判级，未改动被审代码。
- **判级结论**：**L2（独立功能实现）**

## 0. 结论摘要

m17167 交付了 `tensorcad/rb_onset.py`（1035 行，纯标准库）——静止态 Boussinesq 线性稳定性的 Chebyshev–Lobatto
谱配点实现，配 Ra 二分（det 变号判据）与波数扫描/抛物线顶点/黄金分割精化，产出 Rayleigh–Benard 起始临界数
Ra_c = 1707.7617841386214（相对 Chandrasekhar 1961 的 1707.762 为 -1.264e-07，算例池容差 <2%）。

**判级 L2**，两条硬事实挡住 L3/L4（均可机器复核）：

1. **无集成调用方**：rb_onset/rb_cell 未在 `tensorcad/__init__.py` 导出；生态仓 7 个仓对 `rb_onset`/`rb_cell`
   的 `.py` **外部引用 = 0**；本锚点的算例池执行器（TensorLBM `benchmarks/case_pool/rayleigh_benard_onset/`，
   PR#1905）**不消费** tensorcad 的 bundle/cell spec。
2. **平台基准裁判缺行**：`tensor_benchmark_cases` 中 `anchor_slug='CASE-LBM-RB-ONSET-RA1708'` **0 行**
   （模糊匹配 'RB-ONSET/Rayleigh/Benard' 亦 0 行），`feature_ledger` 该锚仍 `status='open'`。基准判据缺行，
   「基准验证」无法在平台基准表上被认证。

同时如实记账：m17167 的 7 个运行工件在并入 main 的门禁中被**全部滤除**（`commit 055e38b0`「7 个文件被门禁滤除」，
只入库 docs/examples/tensorcad/tests 四个文件），分支 `agent/m17167` 未推远端——仓库内 `run_artifacts` 实为缺失。
本审计重跑 `examples/rb_onset/run_example.py` 把 7 个工件重建出来，并与原分支工件**逐字节相同**（cmp IDENTICAL）。

**诚实声明**：交付的**数值质量已达基准级**（误差 -1.26e-07、双路判据一致、与 TensorLBM 独立实现差
3.92e-06 相对），但「集成」与「基准登记」两件事实缺失，故按功能实质记 **L2 而非 L4**；
附报告篇幅与工件齐全不改变级别。

## 1. 案例介绍（物理背景 / 几何 / 参数）

两块无限大平行板间的 Boussinesq 流体层，下热上冷；导热基态在 Ra > Ra_c 后失稳。算例池条目
`CASE-LBM-RB-ONSET-RA1708` 要求给出**临界 Rayleigh 数**，判据为「Ra 二分扫描 + 静止态线性稳定性判据」，
基准 Chandrasekhar 1961 ch. II（刚-刚等温板）。

| 参数 | 值 | 来源 |
|---|---|---|
| 基准 Ra_c（刚-刚） | 1707.762 | Chandrasekhar 1961, ch. II, table III（DOI 10.1016/0368-3281(63)90025-1），审计按转录级记账 |
| 基准 a_c（刚-刚） | 3.11632 | 同上 |
| 基准 Ra_c（自由-自由） | 27pi^4/4 = 657.5113644795163 | 解析闭式（一级可推，不依赖文献） |
| 基准 a_c（自由-自由） | pi/sqrt(2) = 2.221441469079183 | 解析闭式 |
| 算例池容差 | <2%（相对） | `feature_ledger.acceptance` |
| 无因次化 | 长度 d、ΔT=1、速度 κ/d、时间 d²/κ；Ra=gβΔTd³/(κν) | 交付文档 |
| 几何 | 矩形胞元 [0, 2π/a_c]×[0,1]，上下等温(热/冷)+刚壁无滑移，左右周期 | 交付 bundle |
| 网格族 | (64,32)/(128,64)/(256,128) | 交付 bundle（供 LBM 侧） |

**交付边界**：本仓（TensorCAD）承担**几何+参考值+判据侧**，LBM 时推进求解器在 TensorLBM/TensorFVM（m17167 自述，
并经审计核对：该侧算例池执行器确在 TensorLBM 仓）。

## 2. 怎么做的（审计侧取证/复现流程 + 交付实现摘要）

### 2.1 审计侧做了什么（不是重做算例）

| 步骤 | 动作 | 结果 |
|---|---|---|
| 取证 | 读 m17167 的 `tensor_dev_missions.result`、`tensor_reports#16161`、分支 `agent/m17167` 与 main 的并入提交 | 交付为 4 文件入库 + 7 工件被滤除 |
| 复现测试 | `python3 -m pytest tests/test_rb_onset.py -q` | **23 passed in 7.29s**（rc=0） |
| 复现算例 | `python3 examples/rb_onset/run_example.py --outdir artifacts/rb_onset` | rc=0，输出与已发布报告逐位一致 |
| 工件字节比对 | 与 `agent/m17167:artifacts/rb_onset/` 7 文件 cmp | **全部 IDENTICAL**（含 3 张 PNG） |
| 对抗探针 A | 篡改 `CHANDRASEKHAR_1961['rayleigh_critical']=1700.0` 后重算 | got 不变（1707.7620778631974），仅相对误差变 → **got 非硬编码** |
| 对抗探针 B | 屏蔽 numpy/scipy/torch/matplotlib 后直载模块 | 导入成功（23 个导出符号）→ 零第三方依赖属实 |
| 平台登记核 | `SELECT ... FROM tensor_benchmark_cases WHERE anchor_slug='CASE-LBM-RB-ONSET-RA1708'` | **0 行**（基准裁判缺行） |
| 集成核 | 全生态仓 grep `rb_onset`/`rb_cell` | 外部 `.py` 引用 **0**；`tensorcad/__init__.py` 未导出 |
| 跨实现交叉 | 对比 TensorLBM 算例池 Route C（二阶 FD + QZ 全谱 + Richardson） | 1707.7684758438002 vs 本仓 1707.7617841386214，差 3.92e-06 相对 |
| 现状核查 | `pytest tests/test_bonjean.py -q` | 27 failed / 12 passed（main 上**与 m17167 无关**的既有失败；m17167 只触及 4 个不相关文件） |

### 2.2 交付实现的方法（读代码结论）

- 静止态线性稳定性方程组：`(D²−a²)²Ψ − RaΘ = 0`、`(D²−a²)Θ + a²Ψ = 0`；刚板 Ψ=DΨ=0、Θ=0；自由板 Ψ=D²Ψ=0、Θ=0。
- Chebyshev–Lobatto 配点 + 边界行替换（bordering），未知量 2n+2；`det M` 用**带主元 LU 在对数空间**累加
  （矩阵元 ~n⁸，普通行列式 n>=20 溢出为 inf/nan——这是交付自陈并被代码确认的坑）。
- Ra 从 1 起乘性包围（×1.25）后二分到相对 1e-6：**det M 首次变号即最低模边缘态**；波数扫描 + 三点抛物线顶点两遍 +
  黄金分割得 min_a。参考值只参与最后的相对误差判分，不参与计算（对抗探针 A 证实）。
- 独立第二判据：同一离散上最小化 σ_min/σ_max（不用行列式、不用变号逻辑），得
  1707.761775915262（-1.31e-07），σ_min/σ_max = 5.22e-19。

## 3. 计算结果（程序化注入，零手抄）

### 3.1 三件套核验

| 项目 | 状态 | 证据 |
|---|---|---|
| run_artifacts | **⚠ 交付时缺失，本审计已重建** | main 并入提交 055e38b0 仅含 4 文件、7 个 `artifacts/rb_onset/*` 被门禁滤除；本审计重跑生成 7 工件，与 `agent/m17167` 逐字节相同 |
| benchmark ref vs got | **✅ 数值在容差内** | 见 §3.2/§6：Ra_c 相对误差 -1.264e-07（容差 2%）；但平台 `tensor_benchmark_cases` **0 行**，判据取自 `feature_ledger.acceptance` |
| repro_cmd | **✅ 可执行** | `python3 examples/rb_onset/run_example.py --outdir artifacts/rb_onset`（rc=0）+ `pytest tests/test_rb_onset.py -q`（23 passed / 7.29s） |
| 报告六段 | **✅** | `tensor_reports#16161` 六段齐全（案例/方法/结果/图/注意点/误差判定），3 图内嵌；`docs/rb_onset.md` 章节 0–6 + References |

### 3.2 判据逐项 ref vs got（独立于工件自带的 reference 字段重算）

| 量 | got | ref | 相对误差 | 绝对% | 判定(<2%) |
|---|---|---|---|---|---|
| Ra_c rigid-rigid vs Chandrasekhar 1707.762 | 1707.7617841386214 | 1707.762 | -1.264e-07 | 1.264e-05% | PASS |
| a_c rigid-rigid vs 3.11632 | 3.116749946128297 | 3.11632 | 1.380e-04 | 1.380e-02% | PASS |
| Ra_c free-free vs 27pi^4/4 | 657.5114331154041 | 657.5113644795163 | 1.044e-07 | 1.044e-05% | PASS |
| a_c free-free vs pi/sqrt(2) | 2.221952670640615 | 2.221441469079183 | 2.301e-04 | 2.301e-02% | PASS |
| Ra_c SVD cross-route vs 1707.762 | 1707.761775915262 | 1707.762 | -1.312e-07 | 1.312e-05% | PASS |

### 3.3 精确闭式自校验（自由-自由边缘曲线 Ra=(pi²+a²)³/a²）

| a | 精确 | 实测 | 相对误差 |
|---|---|---|---|
| 1.500000 | 791.193688842829 | 791.1936886424373 | -2.53e-10 |
| 2.221441 | 657.5113644795164 | 657.5113639879785 | -7.48e-10 |
| 3.000000 | 746.527613439787 | 746.5276156568823 | 2.97e-09 |

最差 **2.97e-09** —— 先对解析闭式验证「离散 + 二分 + min_a」全链，再报刚-刚值。

### 3.4 Chebyshev 阶收敛（固定 a=3.11632）

| 阶 n | Ra_c（刚-刚） | 相对误差 | Ra_c（自由-自由） | 相对误差 |
|---:|---|---|---|---|
| 8 | 1707.563093 | -1.16e-04 | 657.469312 | -6.40e-05 |
| 10 | 1707.756643 | -3.14e-06 | 657.511740 | 5.71e-07 |
| 12 | 1707.761694 | -1.79e-07 | 657.511362 | -3.32e-09 |
| 16 | 1707.761777 | -1.30e-07 | 657.511365 | 1.10e-10 |
| 20 | 1707.761777 | -1.30e-07 | 657.511365 | 1.10e-10 |
| 24 | 1707.761777 | -1.30e-07 | 657.511365 | 1.10e-10 |
| 32 | 1707.761777 | -1.30e-07 | 657.511365 | 1.10e-10 |
| 40 | 1707.761777 | -1.30e-07 | 657.511365 | 1.10e-10 |

阶 >=16 收敛值 1707.7617772544515，阶 16→40 散布 0.0e+00（八位稳定）；
误差地板来自**已发表基准 6 位有效数字的取整**（|偏移| = 2.227e-04 绝对），非离散误差。

### 3.5 跨实现交叉（独立于本仓的第二个实现）

| 实现 | Ra_c | 相对本仓 got |
|---|---|---|
| TensorCAD 谱配点 + det 变号二分（m17167） | 1707.7617841386214 | — |
| TensorLBM 算例池 Route C：二阶 FD + QZ 全谱 + Richardson | 1707.7684758438002 | 3.92e-06 |
| TensorLBM 算例池 Route A：LBM 时推进测 σ*（主指标） | 1711.73858423433 | 不确定度 ±0.40% |

两套**互不引用**的实现（谱配点 vs 有限差分+QZ 全谱）相差 3.92e-06 相对，
与各自声称的误差地板同量级 → 数值互证成立。

## 4. 结果图

- **图1** `audit/figures/fig1_neutral_curve.png`：刚-刚/自由-自由边缘曲线 Ra(a) + 参考值标记（数据取自
  `artifacts/rb_onset/neutral_curves.json`）。
- **图2** `audit/figures/fig2_order_convergence.png`：|相对误差| 随 Chebyshev 阶（半对数），含 2%/3% 判据带
  （数据取自 `artifacts/rb_onset/checks.json` 的 `order_convergence.table`）。
- **图3** `audit/figures/fig3_error_budget.png`：五项被判决量的误差账（对数纵轴）。
- **图4** `artifacts/rb_onset/rb_critical_mode.png`：临界模态场量云图 ψ/θ（交付工件，本审计重跑逐字节复现）。

## 5. 注意点（踩过的坑 / 局限 / 适用范围）+ 缺陷清单

**交付自陈且代码坐实的坑**（评审时值得复看）：

- 行列式溢出：n>=20 时 det 溢出为 inf/nan，必须在**对数空间**累加，否则变号扫描静默失效。
- 边缘曲线在 a 方向平坦（Ra 二分噪声 ~2e-3），a_c 只能报到 ~1e-3 相对精度，而 Ra_c 可到 1e-7 —— 因此只按实际精度给 a_c。
- scipy 广义特征值路线不可用（B 块秩亏 + Chebyshev 量级致条件数崩溃，返回伪根）；改用 SVD 路线。
- 映射坑：z=(1−ξ)/2 ⇒ d/dz = −2 d/dξ；**符号错在 Ra_c 上不可见**（D¹ 只以平方或 DΨ=0 形式出现），由多项式精确性测试抓出。
- 适用范围：Oberbeck–Boussinesq、无限平行板、仅静止起始（不含过稳定/振荡模、不含侧壁与有限展弦比、不含变物性）。

**审计发现的缺陷（D1–D4）**：

| 编号 | 严重度 | 缺陷 | 证据 | 影响 |
|---|---|---|---|---|
| D1 | 中 | 交付层工件在仓库内缺失：7 个 `artifacts/rb_onset/*` 被并入门禁滤除，分支未推远端 | `git show --stat 055e38b0`（「7 个文件被门禁滤除」）；`git ls-files artifacts/rb_onset` → 空 | 违反「工件入库」纪律；**可由代码逐字节重建**（本审计已验证） |
| D2 | 中 | 平台基准裁判缺行 + 同锚参考常数不一致：TensorCAD 用 1707.762，TensorLBM 用 1707.7597（差 1.3e-06 相对） | `tensor_benchmark_cases` 0 行；`feature_ledger` status='open' | 「基准判据是唯一裁判」在本锚上无仲裁行；跨仓比较需先统一常数 |
| D3 | 低 | 文档/报告数字不自洽：报告 §3 写「阶>=16 误差地板 1.79e-07」而表格与工件为 1.30e-07（1.79e-07 是阶 12 的值）；`docs/rb_onset.md` §3.5 写残差 7e-14 而工件为 1.47e-16；示例脚本文件头仍写「SciPy 广义特征值」而实现已改 SVD | 报告 id=16161、docs/rb_onset.md:96-124、artifacts/rb_onset/checks.json | 文档滞后，不影响数值判据 |
| D4 | 中 | 集成缺位：rb_onset 未导出、无任何仓消费其 bundle/cell spec；同锚已有 TensorLBM 执行器却未打通 | `tensorcad/__init__.py` 无导出；全生态仓 grep 外部引用 0 | 交付停在孤立模块层，L3/L4 无法成立 |

**审计未能核验的项（不当作通过）**：
Chandrasekhar 1961 原书/表 III 的**原件扫描**未取得（按转录级 SECONDARY 记账）；TensorLBM Route A（LBM 时推进）
的 25 min 生产复算未在本审计重跑（只读了其已发布 `artifacts/summary.json`）；平台 QA 侧对
`tensor_reports#16161` 的 `qa_status` 仍为 `pending`（未经机器 QA 复核）。

## 6. 误差判定（逐项 vs 基准，显式回答是否 <3%）

| 对比项 | 相对误差 | <3%？ | <2%（算例池容差）？ |
|---|---|---|---|
| Ra_c 刚-刚 vs 1707.762 | -1.264e-07 | **是** | **是** |
| a_c 刚-刚 vs 3.11632 | 1.380e-04 | **是** | **是** |
| Ra_c 自由-自由 vs 27pi^4/4 | 1.044e-07 | **是** | **是** |
| a_c 自由-自由 vs pi/sqrt(2) | 2.301e-04 | **是** | **是** |
| SVD 独立路线 Ra_c vs 1707.762 | -1.312e-07 | **是** | **是** |
| 精确边缘曲线三点最差 | 2.970e-09 | **是** | **是** |
| 跨实现差（TensorLBM Route C） | 3.918e-06 | **是** | **是** |

**显式回答：关键量 vs 基准的误差全部 <3%**（最大项为自由-自由 a_c 的 2.301e-02%，其余在 1.3e-05% 量级）。

**级别 ≠ 数值质量**：数值侧全部达标，但按平台达标判断方案，L3 需要「集成调用方」、L4 需要在基准表登记数值对照，
本单两条皆无（D2/D4），故判 **L2**。升级路径（给返修单的建议）：① 把本模块接入 `tensorcad/__init__.py` 并让
TensorLBM 算例池执行器 `run_case.py` 消费 `rb_onset` 的 cell spec/bundle（形成真实调用方）；② 在
`tensor_benchmark_cases` 登记 `anchor_slug=CASE-LBM-RB-ONSET-RA1708` 行（metric=Ra_c, tolerance=<2%），并统一
1707.762 / 1707.7597 两仓参考常数；③ 把 7 个工件随代码入库（避免门禁滤除再发生）。

---

*审计单 m29114 · board-audit · 2026-12-02 · 全部数字由 `audit/m29114_verify_rb_onset.py` 程序化产出
（`audit/m29114_audit_facts.json`），零手抄。*
