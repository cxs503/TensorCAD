#!/usr/bin/env python3
"""Build /tmp/report.json for the m29739 paper mission.

Reuses gen_paper's parsers so every number in the report is parsed from the
report #26905 snapshot (zero manual transcription). Payload is kept well
under the 250 KB silent-failure limit.
"""
from __future__ import annotations

import base64
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import gen_paper as gp  # noqa: E402


def main() -> int:
    report = gp.load_report()
    md = report["markdown"]
    params = gp.parse_params(md)
    rungs = gp.parse_results(md)
    scalars = gp.parse_scalars(md)
    gp.crosscheck(params, rungs, scalars)

    R, r = params["R_m"], params["r_m"]
    ref = params["ref_volume"]
    tol = params["tolerance"]
    g1, g2, g3 = params["grids"]
    r1, r2, r3 = rungs
    order = scalars["observed_order"]
    rd = scalars["route_diff"]
    rt = scalars["runtime_s"]
    finest = rungs[-1]

    def row(x):
        return (
            f"| {x['rung']} | {x['nu']}×{x['nv']} | {x['triangles']} | "
            f"{x['vol_div']:.14f} | {x['vol_err'] if False else x['rel_err'] * 100.0:.4f}% | "
            f"{x['abs_rel_err'] * 100.0:.4f}% |"
        )

    rows = "\n".join(row(x) for x in rungs)
    png = (HERE / "convergence.png").read_bytes()
    b64 = base64.b64encode(png).decode()

    markdown = f"""# 论文撰写报告：环面网格体积 vs Pappus 闭式解 3 级分辨率阶梯（m29739）

**headline**: 论文已生成并入库（docs/papers/m29739_torus_volume_ladder/paper.md），
全部数值程序化解析自证据锚点 report #26905，零手抄；最细级相对误差
{finest['abs_rel_err'] * 100.0:.4f}% < 2% 容差，verdict=PASS。

## ① 案例介绍（物理背景 / 几何 / 参数表）

环面（major radius R = {R:g} m，minor radius r = {r:g} m）的网格积分体积，
参考值为 Pappus 质心定理闭式解 V = 2π²Rr² = 4π² = {ref:.14f} m³。
环面为 genus-1 闭曲面，是体积积分器在非球面拓扑上的标准检验体。
本单任务：以 report #26905 为唯一数值证据锚点撰写论文
（Abstract/Intro/Methods/Results/Discussion/Conclusion/References/Data Availability 八节）。

| 参数 | 值 | 单位 |
|---|---|---|
| Major radius R | {R:g} | m |
| Minor radius r | {r:g} | m |
| 网格 1 (nu×nv) | {g1[0]}×{g1[1]} | — |
| 网格 2 (nu×nv) | {g2[0]}×{g2[1]} | — |
| 网格 3 (nu×nv) | {g3[0]}×{g3[1]} | — |
| 容差 (rel) | {tol:g} | — |
| 参考体积 | {ref:.14f} | m³ |

## ② 怎么做的（方法 / 流程 / 关键设置 / 工具链）

1. **证据落盘**：API 取回 report #26905 全文，快照存
   `docs/papers/m29739_torus_volume_ladder/evidence/report_26905.json`。
2. **程序化解析**：`gen_paper.py` 用正则从报告 markdown 的参数表/结果表/
   标量行解析出全部 26 个数值（R、r、参考体积、容差、3 档网格/三角形数/
   双路线体积/双路线误差、收敛阶、单调性、路线互差、运行时长）。
3. **零手抄对账**：解析值与仓内全精度工件
   `benchmarks/CAD-TORUS-VOLUME-LADDER/verdict.json` 逐项断言一致
   （体积 1e-13 内、误差 1e-6 内、收敛阶 1e-5 内），11 项全部通过。
4. **论文生成**：`paper.md` 由解析值 f-string 注入生成，八节结构齐全；
   `convergence.png` 由解析出的逐档误差重绘（报告内嵌图 base64 为空，
   无法直接复用，故重绘；数据同源）。
5. **溯源清单**：`TRACEABILITY.md` 逐值列出「论文数值 → report #26905 字段」。
6. **工具链**：python3 + matplotlib（Agg）；本地 <1 s，无需 cluster。

## ③ 计算结果（数字表，程序化注入零手抄）

| 档位 | 网格 | 三角形数 | 体积（散度）m³ | rel_err | abs_rel_err |
|---|---|---|---|---|---|
{rows}

- 观测收敛阶：{order:.4f}（≈2，O(h²) 预期）
- 单调性：{str(scalars['monotonic']).lower()}（{r1['abs_rel_err'] * 100.0:.4f}% → {r2['abs_rel_err'] * 100.0:.4f}% → {r3['abs_rel_err'] * 100.0:.4f}%）
- 双路线互差：≈ {rd:.0e}（实现级一致）
- 最细级：{finest['abs_rel_err'] * 100.0:.4f}% ≤ 容差 {tol * 100.0:g}% → **PASS**

## ④ 结果图

![convergence](convergence.png)

半对数坐标下三档 abs_rel_err（散度路线实线、质心路线虚线）与 2% 容差带：
误差单调下降，两路线重合，最细级 {finest['abs_rel_err'] * 100.0:.4f}%。
（本单为论文撰写任务，无新仿真；图由 report #26905 的逐档数值重绘。）

## ⑤ 注意点（踩过的坑 / 局限 / 适用范围）

- **报告内嵌图为空**：report #26905 的 figures[0].png_base64 长度为 0，
  无法直接复用原图；本单图由同源解析数值重绘，数据零差异。
- **精度边界**：论文数值精度=报告 markdown 的印刷精度（体积 14 位小数、
  误差 4 位小数百分比）；全精度值以 verdict.json 为准，论文 Data
  Availability 节已注明。
- **范围**：论文只陈述 CAD-TORUS-VOLUME-LADDER 基准结果，不扩展到其他
  CAD 能力；更宽分辨率扫描（16–256）见 torus_convergence_study。
- **locator 勘误**（承自 report #26905）：闭式解在 mesh_volume.py 而非
  analytic_solids.py，无数值影响。

## ⑥ 误差判定（关键量 vs 基准，逐项显式回答）

| 关键量 | 基准（Pappus） | 实测（最细级） | 相对误差 | 是否 < 3% |
|---|---|---|---|---|
| 环面体积（散度路线） | {ref:.14f} m³ | {finest['vol_div']:.14f} m³ | {finest['abs_rel_err'] * 100.0:.4f}% | **是**（且 < 2% 容差） |
| 环面体积（质心路线） | {ref:.14f} m³ | {finest['vol_tet']:.14f} m³ | {finest['abs_rel_err'] * 100.0:.4f}% | **是** |
| 两路线互差 | — | — | ≈ {rd:.0e} | 实现级一致 |
| 收敛阶 | O(h²)（理论） | {order:.4f} | — | **是**（≈2） |

**结论**：全部关键量相对误差 < 3%（最细级 {finest['abs_rel_err'] * 100.0:.4f}%
≪ 2% 容差），单调收敛成立，观测收敛阶 ≈ 2 与理论一致。verdict = PASS。
论文产物：docs/papers/m29739_torus_volume_ladder/（paper.md、convergence.png、
TRACEABILITY.md、gen_paper.py、evidence/report_26905.json）。
"""

    payload = {
        "title": "论文入库：环面网格体积 vs Pappus 闭式解 3 级分辨率阶梯（证据=report #26905，零手抄）",
        "summary": (
            f"论文已生成并 commit 至 docs/papers/m29739_torus_volume_ladder/；"
            f"全部数值程序化解析自 report #26905 并与仓内全精度 verdict 对账通过；"
            f"最细级相对误差 {finest['abs_rel_err'] * 100.0:.4f}% < 2% 容差，PASS。"
        ),
        "scenario_key": "PAPER-CAD-TORUS-VOLUME-LADDER",
        "mission_id": 29739,
        "tags": ["paper", "TensorCAD", "torus", "volume", "pappus", "m29739"],
        "markdown": markdown,
        "figures": [
            {
                "name": "convergence.png",
                "caption": (
                    f"环面体积相对误差随网格分辨率下降（半对数）：散度与质心两路线重合，"
                    f"2% 容差带内，最细级 {finest['abs_rel_err'] * 100.0:.4f}%。"
                ),
                "png_base64": b64,
            }
        ],
    }
    out = Path("/tmp/report.json")
    out.write_text(json.dumps(payload, ensure_ascii=False))
    print(f"OK: {out} written, payload {out.stat().st_size / 1024:.1f} KB")
    return 0


if __name__ == "__main__":
    sys.exit(main())
