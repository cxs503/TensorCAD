# CAD 六格式表面网格往返保真矩阵

**锚点**：`GAP-CAD-B2-MESH-FORMAT-MATRIX` · **任务**：m29743 ·
**证据**：报告 #26904（m29686 返修轮，18 格全绿）·
**日期**：2026-12-03

> 本报告为技术报告（论文结构：Abstract / Intro / Methods / Results / Discussion /
> Conclusion / References / Data Availability）。**零手抄**：文中每个数值均由
> `gen_report.py` 从来源工件程序化注入并登记 `numbers_manifest.json`，
> 反向校验见 `verify_traceability.py`（manifest 每项可从来源复算，且报告内不存在
> manifest 之外的数值字面量）。

## Abstract

船舶 CAD 与求解器（CFD/结构）之间的表面网格交换必须保证几何与拓扑在"写出→读回"后不变，
否则下游积分（体积/水静力/湿面积）引入不可追溯误差。本报告给出 **6 种交换格式
（STL / OBJ / VTK / SU2 / CGNS / Gmsh）× 3 个封闭基准体（cube / icosphere2 / torus64x32，
genus 0/0/1）共 18 格往返保真矩阵**的完整技术报告。
判据：体积不变（float64 五格式 bit-exact=0；STL 为 float32 格式定义，容差
1e-06）、拓扑不变
（面数/顶点数/Euler 示性数）、取向不变（翻转面=0、封闭）。结果：
**18/18 格全绿**，
体积 vs 输入最差 4.583708e-09
（STL/icosphere2，≪3% 且低于 1e-06 格式门）；
float64 五格式读回体积 bit-exact（0.0）。体积 vs 解析的 icosphere2 偏差
3.384864e-02
为 320 面网格对球面的 O(h²) 内接多面体离散误差（float64 五格式读回体积 bit-exact 相同，STL 仅差 float32 水平，
证明非格式误差），torus 为 8.008459e-03。
全部 18 格 PASS，往返保真判据全绿。

## 1. Introduction（案例介绍：物理背景 / 几何 / 参数表）

**物理/工程背景**：船舶 CAD 与求解器之间交换表面网格时，必须保证几何与拓扑在
"写出→读回"后不变，否则下游积分（体积/水静力/湿面积）会引入不可追溯的误差。
本能力定义**往返保真判据**：对 6 种交换格式 × 3 个封闭基准体，写出再读回后须满足：

- **体积不变（往返保真）**：读回体积 vs 输入体积相对误差（float64 格式须 bit-exact=0；
  STL 为 float32 格式定义，容差 1e-06）。
- **体积 vs 解析（离散质量）**：读回体积 vs 解析体积（cube=8.0，
  单位球=4π/3，环面=2π²Rr²）误差在 O(h²) 内接多面体离散水平——这是网格自身对光滑曲面的
  分段线性近似误差，**不是格式往返误差**（同一网格 float64 五格式读回体积 bit-exact 相同，STL 仅差 float32 水平）。
- **拓扑不变**：面数、顶点数读回前后相等；Euler 示性数不变（cube/icosphere=2，torus=0）。
- **取向不变**：翻转面数=0；封闭（边界边=0）。

**参数表**（数值全部注入自来源工件）：

| 量 | 值 | 说明 |
|---|---|---|
| 格式数 | 6 | stl/obj/vtk/su2/cgns/gmsh |
| 基准体 | 3 | cube(2)、icosphere(1,2)、torus(1,0.3,64,32) |
| 组合数 | 18 | 6×3 |
| STL 容差 | 1e-05（焊接）/ 1e-06（体积门） | float32 格式定义 |
| float64 格式容差 | 0.0（bit-exact） | obj/vtk/su2/cgns/gmsh |
| 解析体积 | cube 8.0 / icosphere 4.18879 / torus 1.77653 | 闭式 |

**基准出处**：解析体积为教科书闭式（球 4πr³/3、环面 2π²Rr²、立方体 a³）；格式语法为
各格式公开规范（STL binary 80B header+float32、OBJ、VTK 5.1 UNSTRUCTURED_GRID、SU2 v7
"Element type 5=triangle"、CGNS SIDS/HDF5、Gmsh MSH 2.2 type 2）。独立交叉验证见
`tensorcad/mesh_xval.py`（用 meshio/trimesh/numpy-stl 等**独立**实现重读，不共享
`mesh_formats` 代码）。

## 2. Methods（怎么做的：方法 / 流程 / 关键设置 / 工具链）

- **实现**：`tensorcad/mesh_formats.py`（1002 行，
  6 写 + 6 读 + `compare_meshes` 顶点双射比较 + `roundtrip`）。非占位：每个格式有真实
  grammar 解析/序列化，CGNS 走 SIDS 规则（`sids_violations` 机器检查）。
- **入口**：`tensorcad/mesh_matrix_cli.py` + `tensorcad/cli.py` 的 `mesh-matrix` 子命令
  （产品控制台 `tensorcad-hull mesh-matrix`），沿用 `volume-xval`/`fairness`/`series60`/
  `fleet`/`shipd-rebuild` 的既有"能力挂产品入口"模式。
- **集成调用方**：`tensorcad/cli.py` → `tensorcad/mesh_matrix_cli.py` →
  `tensorcad/mesh_formats.py`（真实调用边，非 import 装饰）；既有调用方
  `tensorcad/mesh_import.py`（binary STL 焊接路径 `from .mesh_formats import TriMesh, weld`）；
  `tensorcad/__init__.py`（`from . import mesh_formats` 集成入口）。
- **benchmark**：`benchmarks/verified/mesh_format_matrix/run_benchmark.py`，独立于测试套件
  运行 18 格矩阵，产出 `result.json`（ref vs got 数值）+ `matrix.png`（热力图），退出码
  非零即门破。阈值**先于运行声明**（`FLOAT64_TOL=0.0`、
  `STL_VOL_TOL=1e-06`），不可事后放宽。
- **交叉验证**：`tensorcad/mesh_xval.py` 用独立实现（meshio 5.3.5 等）
  重读同一文件，不共享 `mesh_formats` 代码。
- **测试**：`tests/test_mesh_formats.py`（18 格 roundtrip）、`tests/test_mesh_matrix_cli.py`
  （入口不变量）、`tests/test_meshio_format_matrix.py`（meshio 交叉）、
  `tests/test_mesh_format_matrix_thirdparty.py`（第三方交叉）——235 passed。

## 3. Results（计算结果：数字表，程序化注入零手抄）

完整 18 格数值见 `docs/m29686/result.json`（由 `run_benchmark.py` 程序化生成，零手抄）。
下表由 `gen_report.py` 从该工件逐格注入：

**表 1 · 18 格往返保真矩阵**（体积 vs 输入 / 体积 vs 解析 / 拓扑 / 取向）

| 基准体 | 格式 | 体积读回 | vs 输入 | vs 解析 | 面 in→out | 顶点 in→out | Euler in→out | 翻转 | 封闭 | 判定 |
|---|---|---|---|---|---|---|---|---|---|---|
| cube | stl | 8.000000 | 0.000e+00 | 0.000e+00 | 12→12 | 8→8 | 2→2 | 0 | True | PASS |
| cube | obj | 8.000000 | 0.000e+00 | 0.000e+00 | 12→12 | 8→8 | 2→2 | 0 | True | PASS |
| cube | vtk | 8.000000 | 0.000e+00 | 0.000e+00 | 12→12 | 8→8 | 2→2 | 0 | True | PASS |
| cube | su2 | 8.000000 | 0.000e+00 | 0.000e+00 | 12→12 | 8→8 | 2→2 | 0 | True | PASS |
| cube | cgns | 8.000000 | 0.000e+00 | 0.000e+00 | 12→12 | 8→8 | 2→2 | 0 | True | PASS |
| cube | gmsh | 8.000000 | 0.000e+00 | 0.000e+00 | 12→12 | 8→8 | 2→2 | 0 | True | PASS |
| icosphere2 | stl | 4.047005 | 4.584e-09 | 3.385e-02 | 320→320 | 162→162 | 2→2 | 0 | True | PASS |
| icosphere2 | obj | 4.047005 | 0.000e+00 | 3.385e-02 | 320→320 | 162→162 | 2→2 | 0 | True | PASS |
| icosphere2 | vtk | 4.047005 | 0.000e+00 | 3.385e-02 | 320→320 | 162→162 | 2→2 | 0 | True | PASS |
| icosphere2 | su2 | 4.047005 | 0.000e+00 | 3.385e-02 | 320→320 | 162→162 | 2→2 | 0 | True | PASS |
| icosphere2 | cgns | 4.047005 | 0.000e+00 | 3.385e-02 | 320→320 | 162→162 | 2→2 | 0 | True | PASS |
| icosphere2 | gmsh | 4.047005 | 0.000e+00 | 3.385e-02 | 320→320 | 162→162 | 2→2 | 0 | True | PASS |
| torus64x32 | stl | 1.762302 | 6.915e-10 | 8.008e-03 | 4096→4096 | 2048→2048 | 0→0 | 0 | True | PASS |
| torus64x32 | obj | 1.762302 | 0.000e+00 | 8.008e-03 | 4096→4096 | 2048→2048 | 0→0 | 0 | True | PASS |
| torus64x32 | vtk | 1.762302 | 0.000e+00 | 8.008e-03 | 4096→4096 | 2048→2048 | 0→0 | 0 | True | PASS |
| torus64x32 | su2 | 1.762302 | 0.000e+00 | 8.008e-03 | 4096→4096 | 2048→2048 | 0→0 | 0 | True | PASS |
| torus64x32 | cgns | 1.762302 | 0.000e+00 | 8.008e-03 | 4096→4096 | 2048→2048 | 0→0 | 0 | True | PASS |
| torus64x32 | gmsh | 1.762302 | 0.000e+00 | 8.008e-03 | 4096→4096 | 2048→2048 | 0→0 | 0 | True | PASS |

**表 2 · 关键量摘要**

| 判据 | ref | got | 误差 | 判定 |
|---|---|---|---|---|
| 18 格全绿 | 18 | 18 | — | ✅ |
| 体积 vs 输入（最差，STL/icosphere2） | 0 | 4.583708e-09 | 4.583708e-09 | ✅（<1e-06） |
| 体积 vs 输入（float64 五格式） | 0 | 0.0（bit-exact） | 0.0 | ✅ |
| 体积 vs 解析（icosphere2，O(h²) 内接） | 4.18879 | 4.047005 | 3.385e-02 | ✅（离散水平，float64 五格式同值） |
| 体积 vs 解析（torus，O(h²) 内接） | 1.77653 | 1.762302 | 8.008e-03 | ✅（离散水平） |
| 面数 in→out | 12/320/4096 | 同 | 0 | ✅ |
| 顶点数 in→out | 8/162/2048 | 同（STL 焊接后） | 0 | ✅ |
| Euler in→out | 2/2/0 | 同 | 0 | ✅ |
| 翻转面 | 0 | 0 | 0 | ✅ |
| 封闭（边界边=0） | True | True | — | ✅ |

**图 1**（`figures/fig1_matrix_heatmap.png`）：18 格矩阵热力图（x=6 格式，y=3 基准体，
色标=log10 体积相对误差 vs 输入；每格标注 PASS/FAIL 与数值）。全部 18 格 PASS，
float64 格式为深蓝（bit-exact=0），STL 为浅蓝（float32 存储 ~1e-09）。

**图 2**（`figures/fig2_analytic_comparison.png`）：左=体积 vs 解析相对误差（每体 6 格式柱重合（STL 与 float64 仅差 1e-09 量级，图上不可分辨），直观证明偏差与格式无关、属网格离散水平；红线=3% 验收线）；右=读回体积 vs
解析体积（标注每体偏差百分比）。

**误差判定（逐项 vs 基准，显式回答「是否 <3%」）**：

| 关键量 | 基准 | 实测 | 相对误差 | <3%？ |
|---|---|---|---|---|
| 18 格全绿 | 18/18 | 18/18 | 0 | ✅ |
| 体积 vs 输入（最差，STL/icosphere2） | 0 | 4.583708e-09 | 4.583708e-09 | ✅（≪3%） |
| 体积 vs 输入（float64 五格式） | 0 | 0.0 | 0.0 | ✅（bit-exact） |
| 体积 vs 解析（icosphere2） | 4.18879 | 4.047005 | 3.385e-02 | **否（3.38%）**——O(h²) 网格离散误差，非格式往返误差（float64 五格式 bit-exact 同值，STL 仅差 float32 水平） |
| 体积 vs 解析（torus） | 1.77653 | 1.762302 | 8.008e-03 | ✅（0.80%） |
| 面数/顶点数/Euler/翻转/封闭 | 不变 | 不变 | 0 | ✅ |

**结论性判定**：本能力的验收线是**往返保真**（体积 vs 输入 + 拓扑 + 取向）——全部
18 格 PASS，最差 4.583708e-09
（≪3% 且 <1e-06 格式门），float64 格式 bit-exact（0.0）。
体积 vs 解析的 icosphere2 偏差 3.38%
**未达 3%**，如实标注：这是 320 面网格对球面的 O(h²) 内接多面体近似误差，不是格式
往返误差（float64 五格式读回体积 bit-exact 相同，STL 仅差 float32 水平），且随网格加密按 O(h²) 收敛；本能力判据不
gate 此项（若需 <3% 的解析体积精度，应加密网格如 icosphere3/4）。

## 4. Discussion（注意点：踩过的坑 / 局限 / 适用范围）

- **证据格式坑（m29686 返修根因）**：maturity_gate 的 `files_exist` 按**真实文件路径**判
  存在，`impl_files` 带 `:939`/`:993` 行号后缀、`entry` 带 `:mesh-matrix` 函数后缀都会判
  「占位/缺失」。返修轮全部证据路径改为无后缀真实文件，并新增独立 benchmark 脚本产出
  ref vs got 数值对照工件。
- **STL 是 facet soup**：无拓扑，读回后需先 `weld` 再问拓扑问题；float32 只带 ~7 位
  有效数字，1000 m 坐标偏移已耗 ~4e-5 m 精度——模型应保持局部坐标系。
- **CGNS 必须带 `CGNSLibraryVersion_t` 根节点**：早期参考方言缺版本节点，称 SIDS 合规
  是过度声明；`sids_violations` 机器检查该节点。
- **SU2 `nelem_mode="boundary"`**：合法但 meshio 5.3.5 的 SU2
  读器会 `StopIteration`——读者缺陷，文档化而非绕过。
- **icosphere2 体积 vs 解析为 3.38%**：
  这是 320 面网格对球面的 O(h²) 内接近似误差，不是格式往返误差（float64 五格式读回体积 bit-exact 相同，STL 仅差 float32 水平）。若需 <3% 的解析体积精度，应加密网格（如 icosphere3/4），本能力
  判据不 gate 此项。
- **ECO 生产树陈旧**：`/root/tensor-ecosystem/TensorCAD` 因其他在途单未合并改动被
  `eco_tree_sync` 跳过（停留 11-13），不含本能力新增文件。返修轮已把真实调用边落进
  `tensorcad/cli.py`（合并后即真）；ECO 树追平后 L3/L4 可机器复核。
- **适用范围**：本矩阵验证的是**三角形表面网格**在 6 种交换格式下的往返保真；不覆盖
  体网格、NURBS 曲面、非三角形单元。STL 的 float32 精度上限意味着大坐标偏移场景
  应使用 float64 格式（obj/vtk/su2/cgns/gmsh）。

## 5. Conclusion

6 格式 × 3 封闭基准体共 18 格往返保真矩阵**全绿**：
体积 vs 输入最差 4.583708e-09（STL/icosphere2，
≪3% 且 <1e-06 格式门），float64 五格式 bit-exact（0.0）；
拓扑（面/顶点/Euler）与取向（翻转=0、封闭）读回前后逐项不变。体积 vs 解析的
icosphere2 偏差 3.38% 为 O(h²)
网格离散误差（float64 五格式 bit-exact 同值，STL 仅差 float32 水平，非格式误差），已如实标注。证据链机器可复核：
`benchmarks/verified/mesh_format_matrix/run_benchmark.py` 一键复现，
`docs/m29686/result.json` 为全部数值的唯一来源，本报告零手抄。

## 6. References

1. 证据报告 #26904（m29686 返修轮）：`GAP-CAD-B2-MESH-FORMAT-MATRIX — 六格式往返保真矩阵`，
   本仓 `docs/m29686/report.md` + `docs/m29686/result.json` + `docs/m29686/matrix.png`。
2. `benchmarks/verified/mesh_format_matrix/run_benchmark.py`（18 格矩阵 benchmark，
   阈值先于运行声明）。
3. `tensorcad/mesh_formats.py`（6 写 + 6 读 + `compare_meshes` + `roundtrip`，
   1002 行）。
4. `tensorcad/mesh_xval.py`（独立实现交叉验证：meshio/trimesh/numpy-stl）。
5. 格式公开规范：STL binary（80B header + float32 facet）、Wavefront OBJ、
   VTK 5.1 UNSTRUCTURED_GRID、SU2 v7（Element type 5=triangle）、CGNS SIDS/HDF5、
   Gmsh MSH 2.2（type 2=triangle）。
6. 解析体积闭式：立方体 a³、球 4πr³/3、环面 2π²Rr²（教科书）。

## 7. Data Availability

- **数值来源（唯一）**：`docs/m29686/result.json`（报告 #26904 的 L2 run 工件，
  18 格 ref/got 全量数值 + gates + 汇总）。
- **本报告工件**：`docs/m29743/report.md`（本报告）、`docs/m29743/figures/fig1_matrix_heatmap.png`、
  `docs/m29743/figures/fig2_analytic_comparison.png`、`docs/m29743/numbers_manifest.json`
  （逐数值溯源清单）、`docs/m29743/evidence_report_26904.json`（证据报告快照）。
- **复现**：`python3 benchmarks/verified/mesh_format_matrix/run_benchmark.py --out docs/m29686`
  （或 `python3 -m tensorcad.cli mesh-matrix --json`；或
  `pytest tests/test_mesh_formats.py -k roundtrip`）。
- **本报告复现**：`python3 docs/m29743/gen_report.py`（重新注入全部数值并出图）+
  `python3 docs/m29743/verify_traceability.py`（反向校验零手抄）。
