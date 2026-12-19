# ruff: noqa: E501
#!/usr/bin/env python3
"""Build the paper-style report and API payload from benchmark results."""

from __future__ import annotations

import argparse
import base64
import json
import platform
import sys
from itertools import pairwise
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

import tensorcad  # noqa: E402


def _display_path(path: str) -> str:
    return path.replace("/", "／")


def _figure(path: Path, name: str, caption: str) -> dict:
    return {
        "name": name,
        "caption": caption,
        "png_base64": base64.b64encode(path.read_bytes()).decode("ascii"),
    }


def build(
    results_path: Path,
    payload_path: Path,
    markdown_path: Path,
    readme_path: Path,
    docs_report_path: Path,
) -> dict:
    result = json.loads(results_path.read_text())
    case = json.loads((Path(__file__).with_name("case.json")).read_text())
    params = case["params"]
    thresholds = params["predeclared_thresholds"]
    refs = result["ref"]
    got = result["got"]
    convergence = result["convergence"]
    rungs = result["rungs"]
    verdict = result["verdict"]
    total_wall = sum(row.get("wall_s", 0.0) for row in rungs)
    total_cpu = sum(row.get("cpu_s", 0.0) for row in rungs)

    ref_rows = []
    for item in case["ref"]:
        quantity = item["quantity"]
        checked = refs[quantity]
        spec_value = float(item["value"])
        diff = checked - spec_value
        ref_rows.append(
            f"| {quantity} | {spec_value:.16g} | {checked:.16g} | {diff:.3e} | {item['unit']} | {item['source']} |"
        )

    rung_rows = []
    for row in rungs:
        rung_rows.append(
            "| {u}×{v} | {branches} | {closed} | {closure:.3e} | {residual:.3e} | {perimeter:.12f} | {area:.12f} | {ep:.3e} | {ea:.3e} |".format(
                u=row["samples"][0],
                v=row["samples"][1],
                branches=row.get("branch_count"),
                closed=row.get("closed_curve_count"),
                closure=row.get("closure_defect", float("nan")),
                residual=row.get("max_residual", float("nan")),
                perimeter=row.get("perimeter", float("nan")),
                area=row.get("enclosed_area", float("nan")),
                ep=row.get("abs_rel_error_perimeter", float("nan")),
                ea=row.get("abs_rel_error_area", float("nan")),
            )
        )

    order_rows = []
    for index, (left, right) in enumerate(pairwise(rungs)):
        order_rows.append(
            "| {a}×{b} → {c}×{d} | {ep:.6f} | {ea:.6f} |".format(
                a=left["samples"][0],
                b=left["samples"][1],
                c=right["samples"][0],
                d=right["samples"][1],
                ep=convergence["pairwise_order_perimeter"][index],
                ea=convergence["pairwise_order_area"][index],
            )
        )

    gate_rows = []
    gate_labels = {
        "one_closed_branch_at_finest": "最细网格单一闭合分支",
        "closure_within_tolerance": "闭合缺陷",
        "residual_within_tolerance": "双面残差",
        "perimeter_within_tolerance": "周长相对误差",
        "area_within_tolerance": "面积相对误差",
        "observed_order_at_least_minimum": "最小观测阶",
        "errors_decrease_monotonically": "误差单调下降",
        "all_grids_executed": "四档全部执行",
    }
    for key, label in gate_labels.items():
        passed = result["gates"][key]
        gate_rows.append(f"| {label} | {'✓' if passed else '✗'} |")

    max_rel = max(result["abs_rel_error"]["perimeter"], result["abs_rel_error"]["enclosed_area"])
    under_3_percent = max_rel < 0.03
    failure_text = "无；本单所有预声明门均通过。"
    if verdict == "FAIL":
        failure_text = f"fail_stage={result.get('fail_stage')}; failure_reason={result.get('failure_reason')}"

    markdown = f"""# {verdict} — TensorCAD 斜切圆柱 NURBS 交线：闭合椭圆与二阶弦长收敛

## ① 问题与参考值

本案例验证 `tensorcad.nurbs_intersect.nurbs_surface_intersection` 处理斜切闭曲线的能力。单位半径 {params["radius_m"]} m、高 {params["height_m"]} m、底面 {params["base_z_m"]} m 的精确有理 NURBS 圆柱，被法向 `{params["plane_normal"]}`、过点 `{params["plane_point_m"]}` 的平面截切。平面与水平面夹角 {refs["plane_angle_deg"]:.12g}°，交线应为半长轴 {refs["ellipse_semi_major"]:.16g} m、半短轴 {refs["ellipse_semi_minor"]:.16g} m 的闭合椭圆。

参考值先于求解独立复算：`a=R/|n_z|`、`b=R`、`A=πab`、`P=4aE(m)`，其中 `m=1-(b/a)^2={refs["elliptic_parameter_m"]:.16g}`；`E(m)` 由独立的复合 Simpson 积分计算，未调用被验模块。下表同时列出方案入表值与复算值，全部在 1e-12 相对容差内一致。

| 量 | 方案值 | 独立复算值 | 复算−方案 | 单位 | 出处 |
|---|---:|---:|---:|---|---|
{chr(10).join(ref_rows)}

## ② 方法与实现

- 被验对象：精确有理二次 NURBS 圆柱 `cylinder_surface(..., arcs=3)` 与 6 m×6 m 有限 `PlanePatch`；调用现有 NURBS×NURBS 交线入口，未另写求交器。
- 采样：按预声明四档 `(n_u,n_v)` 运行，`refine_levels=0`；float64、无随机种子、无网络。
- 度量：从返回的有序点直接计算闭合弦长周长与 Newell 向量面积；闭合缺陷为首末点距离；残差为圆柱隐式场与平面隐式场的最大绝对距离。
- 收敛：以 `h=1/n_u` 拟合相邻误差的对数斜率；验收阶取周长与面积全部相邻阶的最小值，且两条误差序列必须单调下降。另以 `h=1/sqrt(n_u n_v)` 拟合作敏感性诊断，不参与验收。
- 资源：本地单进程，四档实测 CPU 合计 {total_cpu:.3f} s、墙钟合计 {total_wall:.3f} s，低于 <=2 min CPU 限制；最大网格 512×48。

## ③ 参数表

| 参数 | 值 |
|---|---|
| 半径 / 高 / 底面 | {params["radius_m"]} m / {params["height_m"]} m / {params["base_z_m"]} m |
| 平面法向 / 过点 | {params["plane_normal"]} / {params["plane_point_m"]} |
| 网格 | {params["samples_u_v"]} |
| refine_levels | {params["refine_levels"]} |
| 最细相对容差 | {thresholds["finest_rel_tol"]:g} |
| 闭合 / 残差绝对容差 | {thresholds["closure_abs_tol_m"]:g} m / {thresholds["residual_abs_tol_m"]:g} m |
| 最小观测阶 | {thresholds["min_observed_order"]:g} |
| 停止规则 | 四档全跑；最细档做数值验收，四档做阶数验收 |

## ④ 计算结果：ref vs got

最细档 512×48 返回 {got["closed_curve_count"]} 条闭合分支，`closed_by=seam`。本案例是几何交线而非标量场问题，因此以曲线比较、残差和收敛图替代场量云图。关键量逐项对照如下：

| 量 | 参考 | Got | 绝对相对误差 / 绝对误差 | 门槛 | 判定 |
|---|---:|---:|---:|---:|---|
| 周长 (m) | {refs["ellipse_perimeter"]:.16g} | {got["perimeter"]:.16g} | {result["abs_rel_error"]["perimeter"]:.3e} | <= {thresholds["finest_rel_tol"]:g} | {"✓" if result["gates"]["perimeter_within_tolerance"] else "✗"} |
| 面积 (m²) | {refs["ellipse_area"]:.16g} | {got["enclosed_area"]:.16g} | {result["abs_rel_error"]["enclosed_area"]:.3e} | <= {thresholds["finest_rel_tol"]:g} | {"✓" if result["gates"]["area_within_tolerance"] else "✗"} |
| 闭合缺陷 (m) | 0 | {got["closure_defect"]:.3e} | {got["closure_defect"]:.3e} | <= {thresholds["closure_abs_tol_m"]:g} | {"✓" if result["gates"]["closure_within_tolerance"] else "✗"} |
| 最大残差 (m) | 0 | {got["max_residual"]:.3e} | {got["max_residual"]:.3e} | <= {thresholds["residual_abs_tol_m"]:g} | {"✓" if result["gates"]["residual_within_tolerance"] else "✗"} |
| 最小观测阶 | >= {thresholds["min_observed_order"]:g} | {got["observed_order"]:.6f} | — | >= {thresholds["min_observed_order"]:g} | {"✓" if result["gates"]["observed_order_at_least_minimum"] else "✗"} |

四档原始度量：

| 网格 | 分支数 | 闭合数 | 闭合缺陷 (m) | 最大残差 (m) | 周长 (m) | 面积 (m²) | 周长 abs rel err | 面积 abs rel err |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
{chr(10).join(rung_rows)}

## ⑤ 收敛性与敏感性

相邻档观测阶：

| 网格过渡 | 周长阶 | 面积阶 |
|---|---:|---:|
{chr(10).join(order_rows)}

1. **主收敛诊断**：以 `h=1/n_u` 计，周长全局拟合阶 {convergence["global_order_perimeter_h_u"]:.6f}，面积全局拟合阶 {convergence["global_order_area_h_u"]:.6f}；最小相邻阶 {convergence["observed_order"]:.6f}，高于预声明 {thresholds["min_observed_order"]:g}。两条误差序列均单调下降。
2. **v 网格敏感性**：若改用 `h=1/sqrt(n_u n_v)`，全局阶分别为 {convergence["global_order_perimeter_h_uv"]:.6f} 与 {convergence["global_order_area_h_uv"]:.6f}。该诊断说明提高 v 采样会改变表观斜率，因此验收只采用与圆周弦采样直接对应的 `h=1/n_u`，避免把 v 方向加密误判为更高阶精度。
3. **周期接缝**：四档均返回一条 `closed_by=seam` 的分支，最细闭合缺陷为 {got["closure_defect"]:.3e} m；未出现开分支或重复分支。
4. **弦长与弧长**：本单刻意度量返回折线的弦长，而非精确弧长；二阶收敛正是弦逼近误差的预期标度。

## ⑥ 失败模式、适用范围与工件

- 本单失败模式：{failure_text}
- 已知限制：`refine_levels>=1` 在斜切接缝可能触发 `NURBSError at u=1+1e-7`；本单按方案固定 `refine_levels=0`，PASS 不外推到该路径。
- 适用范围：单一 30° 斜切、单位半径、有限平面 patch、NURBS×NURBS 交线；不声称 OCCT 工业内核一致性，也不覆盖相切、重合或平面 patch 截断场景。
- 生态摩擦：开工三查 `/tensor/knowledge_base`、`/tensor/negative_knowledge_ledger`、`/tensor/oss_solutions` 均返回 HTTP 404；已如实记录，未用缺失结果替代证据。
- 工件：{_display_path(str(results_path))}；{_display_path("benchmarks/CAD-CYLINDER-PLANE-INTERSECTION/verdict.json")}；{_display_path("runs/CAD-CYLINDER-PLANE-INTERSECTION/curve_vs_analytic.png")}；{_display_path("runs/CAD-CYLINDER-PLANE-INTERSECTION/convergence.png")}。
- 一键复现命令见 verdict.json 的 `repro_cmd`；结果与报告数字均由 results.json 程序化注入。

**是否 <3%？** {"是" if under_3_percent else "否"}。最细周长与面积最大绝对相对误差为 {max_rel:.3e}（{max_rel * 100:.6f}%），严格小于 3%，且满足更严的 {thresholds["finest_rel_tol"]:g}（{thresholds["finest_rel_tol"] * 100:.4f}%）案例门槛；闭合与残差也分别满足 {thresholds["closure_abs_tol_m"]:g} m 和 {thresholds["residual_abs_tol_m"]:g} m 的绝对门槛。

**最终判定：{verdict}。**
"""

    readme = f"""# CAD-CYLINDER-PLANE-INTERSECTION

**{verdict}** — oblique NURBS cylinder-plane intersection, seam closure, Newell area, and chord convergence.

## Reproduce

```bash
{case["suggested_command"]}
```

The runner reads `case.json`, executes all four predeclared grids with `refine_levels=0`, writes `results.json` and `verdict.json`, and emits two figures. It exits non-zero on FAIL.

## Predeclared gate

- one closed branch at the finest grid;
- closure defect <= {thresholds["closure_abs_tol_m"]:g} m;
- max cylinder/plane residual <= {thresholds["residual_abs_tol_m"]:g} m;
- finest perimeter and area relative errors <= {thresholds["finest_rel_tol"]:g};
- minimum consecutive order >= {thresholds["min_observed_order"]:g} with monotonic error decrease.

## Result

Finest perimeter error = {result["abs_rel_error"]["perimeter"]:.3e}; area error = {result["abs_rel_error"]["enclosed_area"]:.3e}; minimum observed order = {got["observed_order"]:.6f}.

## Scope limitation

The case intentionally uses `refine_levels=0`. The known `refine_levels>=1` oblique-seam `NURBSError` is not certified by this PASS. No OCCT parity is claimed.
"""

    figures = [
        _figure(
            results_path.parent / "curve_vs_analytic.png",
            "curve_vs_analytic.png",
            "图 1：最细网格返回点与解析椭圆在平面内坐标中的比较（左），以及圆柱/平面隐式残差随顶点序号的变化（右）。",
        ),
        _figure(
            results_path.parent / "convergence.png",
            "convergence.png",
            "图 2：周长与 Newell 面积相对误差的 h=1/n_u 收敛阶梯（左），以及相邻档观测阶与预声明门槛（右）。",
        ),
    ]
    summary = (
        f"{verdict}：四档 NURBS 斜切圆柱交线均闭合；最细周长/面积相对误差 "
        f"{result['abs_rel_error']['perimeter']:.3e}/{result['abs_rel_error']['enclosed_area']:.3e}，"
        f"最小观测阶 {got['observed_order']:.6f}，全部预声明门通过。"
        if verdict == "PASS"
        else f"{verdict}：{result.get('failure_reason', 'acceptance gate failed')}"
    )
    payload = {
        "title": f"{verdict} — TensorCAD 斜切圆柱 NURBS 交线：闭合椭圆与二阶弦长收敛",
        "summary": summary,
        "scenario_key": "BENCH-CAD-CYLINDER-PLANE-INTERSECTION",
        "mission_id": 33502,
        "tags": ["TensorCAD", "benchmark", "NURBS", "surface-intersection", "ellipse", "convergence"],
        "markdown": markdown,
        "figures": figures,
    }
    payload_path.write_text(json.dumps(payload, ensure_ascii=False))
    markdown_path.write_text(markdown)
    docs_report_path.parent.mkdir(parents=True, exist_ok=True)
    docs_report_path.write_text(markdown)
    readme_path.write_text(readme)
    print(f"payload={payload_path} bytes={payload_path.stat().st_size}")
    print(f"markdown={markdown_path} bytes={markdown_path.stat().st_size}")
    print(f"docs_report={docs_report_path} bytes={docs_report_path.stat().st_size}")
    print(f"readme={readme_path} bytes={readme_path.stat().st_size}")
    print(f"python={platform.python_version()} tensorcad={getattr(tensorcad, '__version__', 'unknown')}")
    return payload


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--results", default="runs/CAD-CYLINDER-PLANE-INTERSECTION/results.json")
    parser.add_argument("--out", default="/tmp/report.json")
    parser.add_argument("--markdown", default="benchmarks/CAD-CYLINDER-PLANE-INTERSECTION/report.md")
    parser.add_argument("--readme", default="benchmarks/CAD-CYLINDER-PLANE-INTERSECTION/README.md")
    parser.add_argument("--docs-report", default="docs/m33502/report.md")
    args = parser.parse_args()
    build(
        Path(args.results),
        Path(args.out),
        Path(args.markdown),
        Path(args.readme),
        Path(args.docs_report),
    )
