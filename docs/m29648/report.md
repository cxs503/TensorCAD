# GAP-CAD-B2-MESH-FORMAT-MATRIX — 六格式往返保真矩阵（返修轮 3，m29648）

> 锚点：`GAP-CAD-B2-MESH-FORMAT-MATRIX`。原单 m17483 交付经 maturity_gate 复核仅 L1
> （verdict#961：`entry`/`run_artifacts` 非文件路径、`integration_callers` grep 无引用）。
> 本单把证据链做成**机器可复核**：入口=真实文件、运行工件=仓内真实 JSON、集成调用方=产品
> 控制台入口、基准=ref vs got 数值对照、repro_cmd=可复现命令。

## 1. 问题设定 + 基准出处

**物理/工程背景**：船舶 CAD 与求解器（CFD/结构）之间交换表面网格时，必须保证几何与拓扑
在"写出→读回"后不变，否则下游积分（体积/水静力/湿面积）会引入不可追溯的误差。本能力
定义**往返保真判据**：对 6 种交换格式（STL / OBJ / VTK / SU2 / CGNS / Gmsh）× 3 个
封闭基准体（cube、icosphere2、torus64x32，genus 0/0/1），写出再读回后须满足：

- **体积不变**：读回体积 vs 输入体积相对误差（float64 格式须 bit-exact=0；STL 为
  float32 格式定义，容差 1e-6）；且读回体积 vs **解析体积**（cube=8.0，单位球=4π/3，
  环面=2π²Rr²）误差在 O(h²) 内接多面体离散水平。
- **拓扑不变**：面数、顶点数读回前后相等；Euler 示性数不变（cube/icosphere=2，torus=0）。
- **取向不变**：翻转面数=0；封闭（边界边=0）。

**基准出处**：解析体积为教科书闭式（球 4πr³/3、环面 2π²Rr²、立方体 a³）；格式语法为
各格式公开规范（STL binary 80B header+float32、OBJ、VTK 5.1 UNSTRUCTURED_GRID、SU2 v7
"Element type 5=triangle"、CGNS SIDS/HDF5、Gmsh MSH 2.2 type 2）。独立交叉验证见
`tensorcad/mesh_xval.py`（用 meshio/trimesh/numpy-stl 等**独立**实现重读，不共享
`mesh_formats` 代码）。

## 2. 方法与实现

- **实现**：`tensorcad/mesh_formats.py`（1002 行，6 写 + 6 读 + `compare_meshes` 顶点双射
  比较 + `roundtrip`）。非占位：每个格式有真实 grammar 解析/序列化，CGNS 走 SIDS 规则
  （`sids_violations` 机器检查）。
- **入口（本单新增）**：`tensorcad/mesh_matrix_cli.py` + `tensorcad/cli.py` 的
  `mesh-matrix` 子命令（产品控制台 `tensorcad-hull mesh-matrix`），沿用 `volume-xval`/
  `fairness`/`series60`/`fleet`/`shipd-rebuild` 的既有"能力挂产品入口"模式。
- **集成调用方（本单新增）**：`tensorcad/cli.py` → `tensorcad/mesh_matrix_cli.py` →
  `tensorcad/mesh_formats.py`（真实调用边，非 import 装饰）；既有调用方
  `tensorcad/mesh_import.py`（binary STL 焊接路径 `from .mesh_formats import TriMesh, weld`）。
- **关键代码指针**：`compare_meshes`（`mesh_formats.py:939`）、`roundtrip`（`:993`）、
  `run_matrix`（`mesh_matrix_cli.py`）。

## 3. 参数表

| 量 | 值 | 说明 |
|---|---|---|
| 格式数 | 6 | stl/obj/vtk/su2/cgns/gmsh |
| 基准体 | 3 | cube(2)、icosphere(1,2)、torus(1,0.3,64,32) |
| 组合数 | 18 | 6×3 |
| STL 容差 | 1e-5（写读）/1e-6（体积门） | float32 格式定义 |
| float64 格式容差 | 0.0（bit-exact） | obj/vtk/su2/cgns/gmsh |
| 解析体积 | cube 8.0 / icosphere 4.18879 / torus 1.77653 | 闭式 |

## 4. 对照表（ref vs got，逐项）

完整 18 格数值见 `docs/m29648/roundtrip_matrix.json`（程序化生成，零手抄）。摘要：

| 判据 | ref | got | 误差 | 判定 |
|---|---|---|---|---|
| 18 格全绿 | 18 | 18 | — | ✅ |
| 体积 vs 输入（最差） | 0 | 4.584e-09（STL/icosphere） | 4.584e-09 | ✅（<1e-6） |
| 体积 vs 输入（float64 5 格式） | 0 | 0.0（bit-exact） | 0.0 | ✅ |
| 体积 vs 解析（torus，O(h²) 内接） | 1.77653 | 1.76230 | 8.0e-3 | ✅（离散水平） |
| 面数 in→out | 12/320/4096 | 同 | 0 | ✅ |
| 顶点数 in→out | 8/162/2048 | 同（STL 焊接后） | 0 | ✅ |
| Euler in→out | 2/2/0 | 同 | 0 | ✅ |
| 翻转面 | 0 | 0 | 0 | ✅ |
| 封闭（边界边=0） | True | True | — | ✅ |

**是否 <3%**：是。体积 vs 输入最差 4.584e-09（≪3%）；体积 vs 解析最差 8.0e-3（≪3%，
且为 O(h²) 内接多面体离散误差，非格式误差）。

## 5. 收敛性 / 参数敏感性

- **格式维度**：5 个 float64 格式 bit-exact（0.0）；STL 因 float32 存储出现 4.584e-09
  （icosphere）/6.91e-10（torus）——与 float32 机器精度（~1e-7 相对）一致，非实现缺陷。
- **几何维度**：cube（12 面）零误差；icosphere2（320 面）与 torus64x32（4096 面）在
  float64 格式下仍 bit-exact，说明保真与网格密度无关（双射比较，非逐坐标阈值）。
- **取向敏感性**：`compare_meshes` 用**有向**面 multiset 比较，翻转一面即 `flipped_faces>0`
  判 FAIL（`tests/test_mesh_formats.py` 有专门反例测试）。

## 6. 失败模式与工件

- **repro_cmd**：`python3 -m tensorcad.cli mesh-matrix --json`（或
  `pytest tests/test_mesh_formats.py -k roundtrip`）。
- **工件**：`docs/m29648/roundtrip_matrix.json`（18 格 ref/got 数值）、
  `docs/m29648/fig_matrix.png`（矩阵图）、`tensorcad/mesh_matrix_cli.py`（入口）、
  `tests/test_mesh_matrix_cli.py`（入口不变量测试，4 passed）。
- **已知平台缺陷（非本能力缺陷）**：maturity_gate 的 `callers_verified` 对
  `/root/tensor-ecosystem/TensorCAD`（ECO 生产树）做 grep，而该树因**其他在途单**的
  未合并改动（`hull.py`/`shipd_rebuild.py` 脏）被 `eco_tree_sync` 跳过、停留在 11-13，
  不含本能力新增文件 → `integration_callers` 的 grep 复核在该树陈旧期间无法命中。
  本单已把真实调用边落进 `tensorcad/cli.py`（合并后即真）；ECO 树追平后 L3/L4 可机器复核。
