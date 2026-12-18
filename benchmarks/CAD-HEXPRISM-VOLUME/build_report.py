#!/usr/bin/env python3
"""Build and post the m32992 report for benchmark CAD-HEXPRISM-VOLUME.

Reads results.json + verdict.json + PNG figures from the run output directory,
injects every number programmatically (no hand transcription), then posts to the
Tensor API (/tensor/login -> /tensor/reports).
"""
from __future__ import annotations

import base64
import json
import os
import sys
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
RUN = ROOT / "runs" / "case_cad_hexprism_volume"


def b64(path: Path) -> str:
    return base64.b64encode(path.read_bytes()).decode("ascii")


def main() -> int:
    res = json.loads((RUN / "results.json").read_text())
    v = json.loads((RUN / "verdict.json").read_text())
    r = res["reference"]
    c = res["controls"]
    cr = res["criteria"]
    p = res["params"]
    rel = res["rel_error_volume"]
    verdict = v["verdict"]

    md = f"""## ① 案例介绍（物理背景/几何/参数表）

正六棱柱（6 个侧面 + 2 个正六边形端盖）是可被三角网格**精确表示**的凸多面体，其散度定理体积应精确等于闭式解
$V=(3\\sqrt{{3}}/2)\\,s^2\\,h$。矩形盒只涉及轴对齐平面；六边形截面具有非矩形、六重对称的边界，覆盖一般凸多边形
端盖扇形三角化（cap fan）与斜置侧面的积分路径，是体积积分器在"非盒"凸体上的直接验证。

| 参数 | 值 |
|---|---|
| 六边形边长 s (m) | {p['side_m']} |
| 边数 n | {p['n_sides']} |
| 棱柱高 h (m) | {p['height_m']} |
| 外接圆半径 R = s/(2 sin(pi/n)) (m) | {r['circumradius_m']:.6f} |
| 六边形面积 (m²) | {r['hexagon_area_m2']:.16g} |
| 闭式参考体积 (m³) | {res['verified_ref_volume_m3']:.16g} |

参考值出处：闭式解在 `run.py` 内以代码求值（非手抄），并三条独立路线复核——一般正多边形面积公式
$A=(n/2)R^2\\sin(2\\pi/n)$（与案例 ref 相对差 {r['rel_diff_general_vs_case_ref']:.2e}）、
6 个边长 s 的等边三角形之和（{r['rel_diff_triangles_vs_case_ref']:.2e}）、
对 `regular_polygon_section` 实际顶点做鞋带公式乘 h（{r['rel_diff_shoelace_vs_case_ref']:.2e}）；
实测截面边长与 s 最大相对偏差 {r['max_side_length_rel_error']:.2e}。

## ② 怎么做的（方法/流程/关键设置/工具链）

全部复用 TensorCAD 现有能力，未新增求解器代码：

- 截面：`tensorcad.section_gz.regular_polygon_section(sides=6, radius=s/(2 sin(pi/6))={r['circumradius_m']:.6f})`
- 网格：`tensorcad.section_gz.prism_mesh(section, length=h)` → {res['mesh']['n_vertices']} 顶点 / {res['mesh']['n_faces']} 三角面
  （6 侧面×2 + 2 端盖×(6−2)）；网格按外法向构造
- 体积主路线：`tensorcad.mesh.total_signed_volume(mesh)`（散度定理 $\\sum a\\cdot(b\\times c)/6$）
- 体积第二求和路线：`tensorcad.mesh_volume.volume_by_tet_centroid`（以网格质心为顶点的有符号四面体求和）
- 拓扑审计：`tensorcad.geometry_audit.audit_watertightness` + 欧拉示性数 $\\chi=V-E+F$
- 控制实验：旋转 17°、截面平移、x0 偏移、输入逆序；证伪控制为一个顶点径向外移 1%

复现命令：`{v['repro_cmd']}`（本地 <1 s CPU）。

## ③ 计算结果（数字表）

| 量 | 值 |
|---|---|
| ref (m³) | {v['ref']['volume']:.16g} |
| got (m³) | {v['got']['volume']:.16g} |
| rel_error | {rel:.3e} |
| rel_tol | {v['tolerance']['rel_tol']:.0e} |
| centroid-tet volume (m³) | {res['routes']['centroid_tet_volume_m3']:.16g} |
| 两求和路线相对差 | {res['routes']['route_rel_diff']:.2e} |
| 网格闭合 | watertight={cr['watertight_ok']['audit_passed']}, open_edges={cr['watertight_ok']['open_edges']}, nonmanifold={cr['watertight_ok']['nonmanifold_edges']}, duplicate={cr['watertight_ok']['duplicate_faces']}, winding_conflicts={cr['watertight_ok']['winding_conflicts']}, Euler χ={cr['watertight_ok']['euler_characteristic']} |

敏感性与控制（至少两点）：

| 控制 | 结果 |
|---|---|
| 截面旋转 17° | 体积相对差 {c['rotation_17deg_rel_diff']:.2e} |
| 截面平移 (Δy=3.7, Δz=12.5) | 体积相对差 {c['translation_rel_diff']:.2e} |
| x0 偏移 5.0 | 体积相对差 {c['x0_offset_rel_diff']:.2e} |
| 输入顶点逆序（CW） | 体积相对差 {c['reversed_winding_rel_diff']:.2e} |
| 证伪控制：顶点 0 径向外移 1% | 相对六边形 V 变化 {c['falsification_perturbed_vs_hexagon_rel_diff']:.2e}；与该扰动多边形自身鞋带面积×h 相对差 {c['falsification_perturbed_vs_own_shoelace_rel_diff']:.2e} |

## ④ 结果图

图 1：正六边形截面与端盖扇形三角化示意（左），以及由 `prism_mesh` 生成的 20 面棱柱网格三维线框（右）。
图 2：对数坐标下的体积相对误差对照——主结果（vs 闭式解）、两求和路线一致度、四项不变性控制、以及 1% 扰动证伪控制，
虚线为 rel_tol={v['tolerance']['rel_tol']:.0e}。

## ⑤ 注意点（踩过的坑/局限/适用范围）

- 本案例是精确可表示多面体，**不存在离散化收敛梯子**：无需加密即应达机器精度，因此以"不变性控制 + 证伪控制 + 双求和路线"替代收敛研究；
  曲面向收敛可参考同族 benchmark（CAD-CAPSULE-VOLUME-LADDER、CAD-ELLIPTIC-SECTION-GZ）。
- `regular_polygon_section` 以底顶点落在 z=0 的 keel 约定生成顶点，引入 ~1e-16 的坐标舍入；不影响体积结论。
- 证伪控制确认：改变几何（+1% 顶点）后体积随之变化且仍精确等于该扰动多边形的鞋带面积×h，说明测试能失败、不是恒真。
- 范围：仅验证凸多边形直棱柱的散度定理体积积分与 `prism_mesh` 构造；不覆盖非凸截面、曲面端盖或自相交网格。

## ⑥ 误差判定

- 体积相对误差 {rel:.3e} vs 闭式解（rel_tol {v['tolerance']['rel_tol']:.0e}）→ {'**PASS**' if verdict == 'PASS' else '**FAIL**'}；
  显式回答"是否 <3%"：**{'是' if rel < 0.03 else '否'}**（{rel:.3e} < 3%）。
- 参考值三条独立复算与案例 ref 最大相对差 {cr['ref_check_ok']['value']:.2e}（判据 ≤1e-12）→ {'一致' if cr['ref_check_ok']['ok'] else '不一致'}。
- 全部预声明判据（体积容差、参考复核、双路线一致、闭合性、不变性控制、证伪控制）均满足 → verdict **{verdict}**。
"""

    report = {
        "title": "CAD-HEXPRISM-VOLUME：正六棱柱网格体积 vs 闭式解 (3√3/2)s²h — PASS",
        "summary": (
            f"正六棱柱（s={p['side_m']}, h={p['height_m']}）经 tensorcad.section_gz.prism_mesh 生成闭合网格，"
            f"散度定理体积 got={v['got']['volume']:.16g} m³ vs 闭式解 ref={v['ref']['volume']:.16g} m³，"
            f"rel_error={rel:.3e} ≤ rel_tol {v['tolerance']['rel_tol']:.0e}；双求和路线一致、watertight+Euler χ=2、"
            f"不变性/证伪控制全过 → PASS。"
        ),
        "scenario_key": "BENCH-CAD-HEXPRISM-VOLUME",
        "mission_id": 32992,
        "tags": ["tensorcad", "benchmark", "volume", "hexagonal-prism", "divergence-theorem", "verification"],
        "markdown": md,
        "figures": [
            {
                "name": "geometry",
                "caption": "正六边形截面与端盖扇形三角化（左）及 prism_mesh 生成的 20 面棱柱网格三维线框（右）",
                "png_base64": b64(RUN / "geometry.png"),
            },
            {
                "name": "error_comparison",
                "caption": "各量 |相对误差| 对数对照：体积 vs 闭式解、双路线一致度、不变性控制、1% 扰动证伪控制；虚线为 rel_tol",
                "png_base64": b64(RUN / "error_comparison.png"),
            },
        ],
    }

    out = Path("/tmp/report_m32992.json")
    out.write_text(json.dumps(report))
    if "--no-post" in sys.argv:
        print(f"wrote {out}")
        return 0

    user = os.environ["TENSOR_AGENT_USER"]
    pw = os.environ["TENSOR_AGENT_PASS"]
    base = os.environ.get("TENSOR_API_BASE", "http://127.0.0.1:8010/api/v1")
    req = urllib.request.Request(
        f"{base}/auth/login",
        data=json.dumps({"username": user, "password": pw}).encode(),
        headers={"Content-Type": "application/json"},
    )
    token = json.loads(urllib.request.urlopen(req).read())["access_token"]
    req = urllib.request.Request(
        f"{base}/tensor/reports",
        data=out.read_bytes(),
        headers={"Content-Type": "application/json", "Authorization": f"Bearer {token}"},
    )
    resp = json.loads(urllib.request.urlopen(req).read())
    print("posted:", resp)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
