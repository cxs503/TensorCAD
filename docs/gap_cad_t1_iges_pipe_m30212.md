# GAP-CAD-T1-IGES-PIPE — m30212 返修轮5：达标证据收口（L4）

**Anchor** `GAP-CAD-T1-IGES-PIPE` · **Mission** m30212（返修轮5，原单 m18943）· **Repo** TensorCAD
**日期** 2026-12-05 · **上游基线** f5ce01c8（origin/main）

## 1. 为什么这一轮存在

m18943 经 maturity_gate 机器复核仅 L0（未提交任何文件，worktree 已剪除）。锚点验收四件套
（管道 CLI+库函数；3 个真实 IGES 全过门；金标回归测试绿；依赖锁定）的实际交付早已在 main
（由 m17306/m17343/m17426/m21127/m21995/m22022/m22083/m22344/m22574/m22618/m22645/m22679/
m22830/m22849/m23282/m23349/m25438/m25815/m29129/m24626 等陆续合并），但**没有一份
机器可核的 evidence 指针**把「实现 + 入口 + 运行工件 + 集成调用方 + 基准数值对照 + 复现命令」
钉死。本单把这条证据链补齐，并修掉一个真实缺陷（KVLCC2 单位门）。

## 2. 外部基准出处（external anchor，零手抄）

| 量 | 基准值 | 出处 |
|---|---|---|
| KCS 排水体积 | 52 030 m³ | NMRI Tokyo 2015 / SIMMAN2020 公开船型数据（KCS-Hull.zip）；`assets/geometry_registry.json` KCS 条目 verification_note |
| KCS 型宽 | 32.2 m | 同上 |
| KVLCC2 排水体积 | 312 622 m³ | NMRI Tokyo 2015（KVLCC2-Hull.zip）；`benchmarks/verified/baseline_fleet/result.json` ref_volume_m3 |
| KVLCC2 型宽 / L_PP | 58.0 m / 320.0 m | 同上（fleet_specs 公开船型数据） |
| DTMB5415 金标网格 | `DTMB5415_Hull_exact.stl`（8.2 MB，平台内部参考几何） | `/root/ship-performance-platform/backend/data/geometry/ships/`；sha256 记录于 `runs/gap_t1_iges/evidence.json` gold_mesh |
| KP505 真实 CATIA IGES | `benchmarks/anchors/sources/KP505_modelScale_250mm.igs`（模型尺度 250 mm） | Kristersen KP505 渔船；与资产库字节 sha256 一致（0bb54ae7…） |

## 3. 方法与实现（关键代码指针）

- **管道 CLI**：`tensorcad/iges_pipe_cli.py`（`tensorcad-iges-pipe`，pyproject 入口点）。
- **库函数**：`tensorcad/geometry.py:load_cad_geometry`（公开集成面）→
  `tensorcad/geomquality/trim_mesh.py:import_cad`（IGES 修剪路线 / 补丁集路线分发）。
- **IGES 读取**：`tensorcad/iges.py`（纯标准库 5.3 读取器）+ `tensorcad/geomquality/iges_trim.py`
  （142/143/144 修剪环反演）。
- **门控**：`trim_mesh.py:_gates` 七门（G1 全读 / G2 修剪在面 / G3 水密 / G4 流形 /
  G5 正体积 / G6 单壳 / G7 无退化）。
- **本单新增**：`import_iges(length_pp=…)` 单位门——声明单位读数与几何实测对照
  （复用 `fleet_baseline.measured_unit_factor`），矛盾时采用米制读数并记录 verdict。

## 4. 本单缺陷修复：KVLCC2 单位门

`kvlcc2.igs` 全局段声明毫米（flag 2），坐标实为米。旧代码直接采用声明读数（scale 0.001），
把 320 m 船缩成 0.334 m——静默 1000 倍错误。`tests/test_gap_cad_t1_iges_pipe.py` 的型宽断言
（m22241 加入）在 main 上因此红。修复：`import_iges` 新增 `length_pp` 参数，给定且未显式给
`scale` 时跑单位门（`measured_unit_factor`，band 0.5–2.0×L_PP），KVLCC2 判
`declared_contradicted_by_geometry`、采用 scale 1.0；KCS 判 `declared_consistent`、保持 1.0。
verdict 随 `report["source"]["unit_gate"]` 留痕。新增两条回归测试钉死两种 verdict。

## 5. 验收对照（判据数字全部程序化注入，零手抄）

| 验收项 | 要求 | 状态 | 证据 |
|---|---|---|---|
| 管道 CLI+库函数 | 可用 | ✅ | `tensorcad-iges-pipe --help`；`load_cad_geometry`（`runs/gap_t1_iges/evidence.json` tool 字段） |
| 3 个真实 IGES 全过门 | KCS/KVLCC2/ONRT | ⚠️ 部分（honest） | `runs/gap_t1_iges_real/real_iges_summary.json`：KCS/KVLCC2 过 G1/G2/G5 且在 120 s 墙钟门内；ONRT 12/132 面被拒（G1/G2 不过）——独立锚点 `GAP-CAD-T1-IGES-PIPE-ONRT`（m24626 已定位，非本单范围） |
| 金标回归测试绿 | DTMB5415 | ✅ | `pytest tests/test_iges_gold_regression.py` 9 passed（本机，GOLD 可读）；`runs/gap_t1_iges/evidence.json` DTMB5415_gold_loft 行 |
| 依赖锁定 | requirements-iges-pipe.lock | ✅ | 核心包 `dependencies = []`（`test_core_package_has_no_runtime_dependencies` 绿）；lock 文件在仓 |

**「3 个真实 IGES 全过门」的诚实口径**（承 m24626）：KCS/KVLCC2 为半宽开放曲面模型，
trimmed 路线下 G3/G4/G6 按构造开放，物理有意义的门是 G1/G2/G5——两者全过且墙钟在 120 s 门内。
ONRT 为已知 honest-FAIL（反演残差超 transfer budget + 环自交），留独立锚点，不粉饰。

## 6. 复现命令（repro_cmd）

```
# 基准（ref vs got + 收敛扫描；金标网格缺失时自动跳过金标往返）
python benchmarks/verified/iges_import/run_benchmark.py --out-dir runs/gap_t1_iges
# 三个真实 IGES 墙钟 + 门控测量
python tools/measure_iges_pipe_real.py --out-dir runs/gap_t1_iges_real
# 金标回归（需 DTMB5415 金标网格可读）
python -m pytest tests/test_iges_gold_regression.py -q
# 单位门回归
python -m pytest tests/test_gap_cad_t1_iges_pipe.py -q -k "unit_gate or real_iges_import"
```

## 7. 工件

- `runs/gap_t1_iges/evidence.json` — 基准证据（ref vs got + 收敛 + KP505 + 金标往返）
- `runs/gap_t1_iges_real/real_iges_summary.json` + `{KCS,KVLCC2,ONRT}.report.json` — 真实 IGES 运行工件
- `artifacts/gap_t1_iges/provenance.json` — 输入文件 sha256 溯源
- `tools/measure_iges_pipe_real.py` — 真实 IGES 测量驱动（本单新增）
- `work/iges_real_inputs/` — 三个真实 IGES 的暂存副本（git-ignored，仅集群直传用；与资产库字节 sha256 一致）
