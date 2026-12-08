# W71 / m30738 — TensorCAD 几何基准验证套件（统一验证表）

课题：`tensorcad-geometry-bench`（research_plan 任务 1）。
统一验证表：SUBOFF 排水体积 + Wigley 湿表面积 + KM/GM 静水力学，
逐几何对比 **Cb / L / B** 与 **排水体积 / 湿表面积 / KM / GM** 的
网格积分值 vs 公开/解析参考值。

## 判据（task W71）

| 量 | 相对误差门限 |
|---|---|
| 排水体积 | < 1 % |
| 湿表面积 | < 2 % |
| KM / GM | < 5 % |

## 几何与参考值溯源（零手抄）

| 几何 | 参考来源 | 关键参考值 |
|---|---|---|
| SUBOFF (DARPA AFF-1) | DTRC/SHD-1298-01（Groves, Huang & Chang 1989），`tensorcad/suboff.py` 常量 + `suboff_reference_geometry()` 偏移表求积 | L = 4.3561 m, R = 0.2540 m, ∇ = 0.699211 m³, S = 5.998 m²（实验） |
| Wigley (ITTC 参考) | `tensorcad/wigley.py` 解析闭式（n = m = 2） | V = 4LBT/9 = 25/9 m³, Cb = 4/9, S = 14.879063105 m²（复合 Gauss-Legendre） |
| Box (10×2×0.8 m) | `docs/stability.md` 闭式 | GM = T/2 + B²/(12T) − KG = 4/15 |
| Hemisphere (R = 1 m) | `docs/stability.md` 闭式 | KM = R（KB = 5R/8, BM = 3R/8） |
| Sine-taper hull | `tensorcad/hydrostatics_analytic.py`（I_T = (B³L/12)·taper_integral(3e)） | GM = KM_T − KG |

## 结果（5 几何全 PASS）

| 几何 | Cb | ∇ (m³) | ∇ err | S (m²) | S err | KM (m) | KM err | GM (m) | GM err |
|---|---|---|---|---|---|---|---|---|---|
| SUBOFF | 0.791451 | 0.698777 | 0.062 % | 5.986083 | 0.199 % | — | — | — | — |
| Wigley | 0.444358 | 2.777235 | 0.020 % | 14.878795 | 0.002 % | 0.527794 | 0.005 % | — | — |
| Box | 1.000000 | 16.000000 | 0.000 % | 39.200000 | 0.000 % | 0.816667 | 0.000 % | 0.266667 | 0.000 % |
| Hemisphere | 0.522443 | 2.089773 | 0.221 % | 6.276250 | 0.110 % | 0.999699 | 0.030 % | 0.499699 | 0.060 % |
| Sine-taper hull | 0.468097 | 7.489554 | 0.308 % | 22.880174 | 0.142 % | 0.917680 | 0.254 % | 0.317680 | 0.736 % |

全部相对误差远低于门限；最差项为 hull GM +0.736 %（< 5 %）。

## 与既有证据面的一致性（bit-identical）

统一表内每个网格积分值均与已提交 benchmark 的 `verdict.json` 逐位一致：

- `benchmarks/CAD-SUBOFF-VOLUME/verdict.json`：V = 0.6987774854479915, S = 5.986082700466417
- `benchmarks/CAD-WIGLEY-WETTED-SURFACE/verdict.json`：S@161x41 = 14.87879518241892
- `benchmarks/CAD-STABILITY-KM-GM-LADDER/verdict.json`：box GM = 0.2666666666666666,
  hemisphere KM = 0.9996990455263096, hull GM = 0.31768049044616176

## 工件

- `papers/artifacts/tensorcad-geometry-bench/run.py` — 一键复现脚本（网格积分 + 解析参考，全部运行时计算）
- `papers/artifacts/tensorcad-geometry-bench/results.json` — 统一验证表（逐几何 Cb/L/B/∇/S/KM/GM/参考值/相对误差 + sha256）
- 复现：`python papers/artifacts/tensorcad-geometry-bench/run.py`（~8 s，本机）

## 注意点

- SUBOFF 为全潜回转体，无吃水线，KM/GM 不适用（表中注明）；其 Cb 采用
  Cb = ∇/(L·πR²)（圆截面中剖，Cm = 1），即 `suboff_reference_geometry()` 的
  prismatic_coefficient。
- Wigley 的 GM 未列入（该算例未指定 KG）；KM 作为补充量报告（rel err 0.005 %）。
- 每个几何行带 sha256（自身 JSON 载荷摘要），防篡改。
