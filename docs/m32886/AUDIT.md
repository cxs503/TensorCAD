# PASS — 独立复核报告 R1: CAD-TORUS-ORDER-6RUNG（mission 32886）

**结论（disposition）**: **PASS** — 上轮 m32879 的 PASS 判定经独立复现与独立重算成立；参考值出处正确；
无改参考值/放宽容差/改测试凑过/硬编码 got 的造假迹象。仅发现 1 处非阻塞文档措辞错误（grid_meaning 方位词写反）。

## 1. 问题与参考值出处

被复核案例：TensorCAD `CAD-TORUS-ORDER-6RUNG` —— 环面（genus-1，R=1.0 m，r=0.3 m）网格体积
对 Pappus 闭式 `V = 2π²Rr²` 的 6 级网格收敛阶梯（n=16,32,64,128,256,512），并要求显式验证二阶收敛阶。

- 案例 ref = `1.7765287921960844` m³（`2π²·1.0·0.3² = 0.18π²`），出处 `tensorcad/mesh_volume.py:231`（`analytic_torus_volume`）——已核对：该函数确在第 231 行，公式 `2.0*math.pi**2*R*r**2` 与规格一致。
- **独立来源核对（3 路，均不依赖仓内函数）**：
  - (a) 50 位精度 mpmath 计算 `0.18π²` = `1.77652879219608441990…`，与案例 ref 的差 = `2.5694695541…`（≈2.6e-17，双精度舍入级）；
  - (b) Pappus 第二形 `(πr²)·(2πR)`（母圆面积×质心路径）代数等价，mpmath 下完全相同；
  - (c) 壳层法数值二重积分 `∫∫ 2π(R+x) dA`（管截面圆盘）：`1.77652877`，
    相对差 `-1.184e-06%`（梯形求积截断）。
- 参考值来源 = 标准 Pappus 质心定理闭式，非实验量；无外部实验基准可引（合成几何体），来源与规格**对得上**。

## 2. 方法与实现

1. **接力**：`git merge --no-edit agent/m32879` → fast-forward 到 `1df2adf0`（无冲突）。
2. **按 verdict.json 的 repro_cmd 原样重跑**（配置未改动）：
   `python benchmarks/CAD-TORUS-ORDER-6RUNG/run.py --out runs/case_cad_torus_order_6rung`
   （4.3 s 本地完成，远低于 10 min 阈值，无需 cluster_queue）。
   重跑先备份原 verdict 到 `work_m32886/verdict_m32879_original.json`，重跑后仅 artifacts 路径不同（工作树路径差异），
   所有 got / rel_error / observed_order 逐位一致（max |Δgot| = 0.0）。
   随后 `git checkout` 复原被重跑覆写的 verdict.json，保证案例零改动。
3. **独立重算**（`work_m32886/independent_recompute.py`，不调用 tensorcad 体积积分器）：
   - 从零重写环面参数化网格（u 绕大圆 nu、v 绕管 nv，同对角线剖分），自写散度定理体积累加 `1/6 Σ a·(b×c)`；
   - 自写唯一边长均值 h，自拟最小二乘 log|err|–log h 斜率；
   - Monte Carlo 点包含（n=64 与 n=512，N=2×10⁶，包围盒采样）作为独立量级校验；
   - 参考值独立算法见 §1。
4. **查造假**：`git show --stat 1df2adf0`（m32879 相对父提交）：仅新增 4 文件
   （case.json / run.py / verdict.json / gen_report_m32879.py），**零修改** tensorcad 源码、tests/ 或任何既有基准的 ref/容差。
   case.json 的 `rel_tol=0.02` 与 ref 与任务规格逐字一致。run.py 在运行时计算全部数值（无硬编码 got/verdict；仅 docstring 引用参考常数）。
   “容差只卡最细一级、粗级超差”是仓库既有 ladder 约定（CAD-TORUS-VOLUME-LADDER 同款 `pass_tol = finest <= rel_tol`），非本轮放宽。

## 3. 参数表

| 参数 | 值 | 单位 |
|---|---|---|
| 大半径 R | 1.0 | m |
| 小半径 r | 0.3 | m |
| 参考体积 V（Pappus） | 1.7765287922 | m³ |
| 分辨率级 n | 16 / 32 / 64 / 128 / 256 / 512 | — |
| 每级网格 (nu×nv) | n × max(8, n//2) | — |
| 容差 rel_tol | 0.02 | — |
| 收敛阶判定带 | [1.5, 2.5] | — |
| 复现命令 | `python benchmarks/CAD-TORUS-ORDER-6RUNG/run.py --out runs/case_cad_torus_order_6rung` | — |

## 4. 对照表：ref vs got + 独立重算 + 误差判定

| 级 | n | 网格 | ref [m³] | 重跑 got [m³] | 独立重算 [m³] | rel_err | abs rel_err ≤2%? |
|---|---|---|---|---|---|---|---|
| 1 | 16 | 16x8 | 1.776528792 | 1.5586447684 | 1.5586447684 | -12.2646% | 12.2646% ❌ |
| 2 | 32 | 32x16 | 1.776528792 | 1.7201164965 | 1.7201164965 | -3.1754% | 3.1754% ❌ |
| 3 | 64 | 64x32 | 1.776528792 | 1.7623015345 | 1.7623015345 | -0.8008% | 0.8008% ✅ |
| 4 | 128 | 128x64 | 1.776528792 | 1.7729641710 | 1.7729641710 | -0.2007% | 0.2007% ✅ |
| 5 | 256 | 256x128 | 1.776528792 | 1.7756371483 | 1.7756371483 | -0.0502% | 0.0502% ✅ |
| 6 | 512 | 512x256 | 1.776528792 | 1.7763058507 | 1.7763058507 | -0.0125% | 0.0125% ✅ |

- 最细一级（n=512）abs rel_err = **0.0125%** — **is <3%: YES**（且 <2% 容差 ✅）。
- 粗级 n=16（12.26%）、n=32（3.18%）超 2% 线，属收敛阶梯动态范围设计（既有约定：容差卡最细级）。
- 独立重算与重跑 got 在**全部 6 级逐位相同**（max |Δ| = 0.0）。

**Monte Carlo 独立校验（点包含于包围盒 [-R-r,R+r]²×[-r,r]，N=2e6）**：

| 级 | MC 体积 [m³] | SE | rel_err |
|---|---|---|---|
| n=64 | 1.775644 | ±1.42e-03 | -0.0498% |
| n=512 | 1.777242 | ±1.42e-03 | +0.0401% |

两级 MC 均与 Pappus 在 ~0.5σ 内一致（MC 测的是连续环面，非网格多面体）。

## 5. 收敛性 / 敏感性

1. **成对误差比**（每次加密 2 倍，二阶理论比=4）：3.8623, 3.9651, 3.9912, 3.9978, 3.9995，
   由 3.86 单调趋近 4.00（渐近二阶，粗级偏离来自高阶项）。
2. **6 点最小二乘收敛阶**（独立重算）：`1.995589`，与 m32879 报告
   `1.995589` **逐位相同**，落在声明带 [1.5, 2.5]（二阶=2 居中）✅；误差单调递减成立（True）。
3. **敏感性/健壮性**：两条求和路径（散度定理 vs 质心四面体）差 ≤1e-15（舍入级）；
   MP/梯形积分/解析三种参考值算法相互一致（最大差 1.2e-8 相对，来自求积截断）。

## 6. 失败模式、发现与工件路径

**Blocking 问题：无。**

**非阻塞发现**：
1. （minor_doc）`case.json` 的 `grid_meaning` 写 "nu poloidal (around tube), nv toroidal (around major circle)"，
   但 `tensorcad/mesh_xval.py:407` 的 `torus()` 中 u(nu) 绕**大圆**、v(nv) 绕**管** —— 方位词写反。
   三角形数 2·nu·nv 与全部数值结果不受影响。建议下轮修正描述。
2. （note）m32879 报告提到的既有测试失败已核实为真且非本轮引入：
   `tests/test_mesh_volume.py::test_ellipsoid_surface_ladder_verdict_is_independently_verified`
   在父提交即失败（断言 mission_id=m30859，提交文件为 m30895）。
3. （note，生态摩擦）开工三查 API `/tensor/knowledge_base`、`/tensor/negative_knowledge_ledger`、
   `/tensor/oss_solutions` 均返回 HTTP 404（与 m30841 审计记录一致），本次 KB 查重未能经平台 API 完成。

**尚未跑到/未覆盖**：无外部实验值（合成环面）；未测更高阶网格（n>512，内存/时间非必要——本案例只要求 6 级）。

**工件路径**：`benchmarks/CAD-TORUS-ORDER-6RUNG/audit.json`、`work_m32886/independent_recompute.py|.json`、
`work_m32886/build_audit.py`、`work_m32886/build_report.py`、`work_m32886/audit_convergence.png`、
`work_m32886/rerun_stdout.json`、`runs/case_cad_torus_order_6rung/{results.json,convergence.png}`。
