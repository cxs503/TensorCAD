#!/usr/bin/env python3
"""Build the m33483 independent-audit report and API payload from JSON evidence."""
from __future__ import annotations

import base64
import json
import math
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
DOC = ROOT / "docs/m33483"
CASE = json.loads((ROOT / "benchmarks/CAD-FREE-SURFACE-TANK-EXACT/case.json").read_text())
IND = json.loads((DOC / "independent_verify.json").read_text())
AUDIT = json.loads((ROOT / "benchmarks/CAD-FREE-SURFACE-TANK-EXACT/audit.json").read_text())


def f(value: float, digits: int = 16) -> str:
    return f"{value:.{digits}g}"


def make_figures() -> list[dict[str, str]]:
    p = CASE["params"]
    tp = p["tank"]
    length = float(tp["length_m"])
    breadth = float(tp["breadth_m"])
    height = float(tp["height_m"])
    fill = float(tp["fill_volume_m3"])
    rho = float(tp["density_ratio"])
    nabla = float(p["displaced_volume_m3"])
    level0 = fill / (length * breadth)
    window = float(IND["sensitivity"]["regime_boundary_deg"])

    def state(angle: float) -> tuple[float, float, float]:
        phi = math.radians(angle)
        if angle < window:
            width = breadth / math.cos(phi)
            y_bar = breadth**2 * math.tan(phi) / (12.0 * level0)
            z_bar = (level0**2 + (breadth * math.tan(phi)) ** 2 / 12.0) / (2.0 * level0)
        else:
            section_area = fill / length
            d = math.sqrt(2.0 * section_area / math.tan(phi))
            z_wall = d * math.tan(phi)
            y_bottom = 0.5 * breadth - d
            width = d / math.cos(phi)
            y_bar = (y_bottom + breadth) / 3.0
            z_bar = z_wall / 3.0
        inertia = length * width**3 / 12.0
        walk = y_bar * math.cos(phi) + (z_bar - 0.5 * level0) * math.sin(phi)
        shift = -(rho * fill / nabla) * walk
        return width, inertia, shift

    grid = np.linspace(0.0, 45.0, 361)
    curves = np.array([state(float(a)) for a in grid])
    rows = IND["per_angle"]
    angles = np.array([row["heel_angle_deg"] for row in rows])
    got = np.array(
        [[row["got"]["free_surface_width"], row["got"]["inertia"], row["got"]["gz_shift"]] for row in rows]
    )

    fig, axes = plt.subplots(1, 3, figsize=(13.5, 3.8))
    labels = ["free-surface width [m]", "inertia $i_x$ [m$^4$]", "GZ shift [m]"]
    for ax, col, label in zip(axes, range(3), labels):
        ax.plot(grid, curves[:, col], color="black", lw=2.0, label="independent closed form")
        ax.plot(angles, got[:, col], "x", ms=9, mew=2.0, color="tab:orange", label="TensorCAD got")
        if col < 2:
            blind = breadth / np.cos(np.radians(grid)) if col == 0 else (
                length * breadth**3 / 12.0 / np.cos(np.radians(grid)) ** 3
            )
            ax.plot(grid, blind, "--", color="tab:red", lw=1.2, label="blind cosine law")
        ax.axvline(window, color="grey", ls=":", lw=1.0)
        ax.set_xlabel("heel angle [deg]")
        ax.set_ylabel(label)
        ax.grid(alpha=0.3)
    axes[0].legend(fontsize=7, loc="best")
    fig.suptitle("Independent audit: exact piecewise geometry vs TensorCAD (4 x 2 x 1 m, fill 2 m$^3$)")
    fig.tight_layout()
    path_curve = DOC / "audit_free_surface.png"
    fig.savefig(path_curve, dpi=95)
    plt.close(fig)

    # Error magnitudes, including the predeclared tolerance line.
    quantities = [q for q in IND["rel_error"] if q != "liquid_volume_all_heels"]
    errors = np.array([IND["rel_error"][q] for q in quantities])
    fig, ax = plt.subplots(figsize=(11.5, 3.6))
    positions = np.arange(len(quantities))
    ax.bar(positions, np.maximum(errors, 1e-18), color="tab:blue", alpha=0.8)
    ax.axhline(float(CASE["tolerance"]["rel_tol"]), color="tab:red", ls="--", label="rel_tol = 1e-10")
    ax.set_yscale("log")
    ax.set_xticks(positions)
    ax.set_xticklabels(quantities, rotation=35, ha="right", fontsize=7)
    ax.set_ylabel("relative error")
    ax.set_title("All non-volume reference errors are at float64 round-off (volume abs err = 4.44e-15 m$^3$)")
    ax.grid(alpha=0.3, axis="y")
    ax.legend(fontsize=8)
    fig.tight_layout()
    path_err = DOC / "audit_errors.png"
    fig.savefig(path_err, dpi=95)
    plt.close(fig)

    # Wetted-section field view at the five acceptance heels.
    shown = [0.0, 5.0, 10.0, 20.0, 45.0]
    fig, axes = plt.subplots(1, len(shown), figsize=(12.5, 3.0), sharey=True)
    ys = np.linspace(-0.5 * breadth, 0.5 * breadth, 501)
    for ax, angle in zip(axes, shown):
        row = next(r for r in rows if r["heel_angle_deg"] == angle)
        level = row["independent_numeric"]["level"]
        phi = math.radians(angle)
        z_max = np.clip((level + ys * math.sin(phi)) / math.cos(phi), 0.0, height)
        ax.fill_between(ys, 0.0, z_max, color="tab:cyan", alpha=0.55)
        ax.plot(ys, z_max, color="tab:blue", lw=1.5)
        ax.plot(
            [-0.5 * breadth, 0.5 * breadth, 0.5 * breadth, -0.5 * breadth, -0.5 * breadth],
            [0.0, 0.0, height, height, 0.0],
            color="black",
            lw=1.1,
        )
        ax.set_title(f"heel {angle:g} deg\nw={row['got']['free_surface_width']:.3f} m", fontsize=9)
        ax.set_xlabel("y [m]")
        ax.set_xlim(-0.5 * breadth, 0.5 * breadth)
        ax.set_ylim(-0.02, height + 0.02)
        ax.set_aspect("equal")
    axes[0].set_ylabel("z [m]")
    fig.suptitle("Wetted liquid sections from the independent level solve; free surface remains horizontal in world frame")
    fig.tight_layout()
    path_sections = DOC / "audit_sections.png"
    fig.savefig(path_sections, dpi=95)
    plt.close(fig)

    figures = []
    for path, caption in (
        (
            path_curve,
            "Figure 1. Independent closed-form curves, TensorCAD outputs, and the blind cosine-law negative control across the wall-sided/triangular transition.",
        ),
        (
            path_err,
            "Figure 2. Relative errors for all non-volume references against the predeclared 1e-10 tolerance; volume is checked separately by absolute error.",
        ),
        (
            path_sections,
            "Figure 3. Wetted liquid sections at 0/5/10/20/45 deg from the independent level solve, showing the bottom-emergence transition.",
        ),
    ):
        figures.append(
            {
                "name": path.name,
                "caption": caption,
                "png_base64": base64.b64encode(path.read_bytes()).decode(),
            }
        )
    return figures


def build_markdown() -> str:
    p = CASE["params"]
    tp = p["tank"]
    sens = IND["sensitivity"]
    adv = IND["adversarial_probes"]
    max_rel = max(v for q, v in IND["rel_error"].items() if q != "liquid_volume_all_heels")
    max_vol = sens["max_volume_abs_err_m3"]
    lines: list[str] = []
    lines.append("# PASS — m33483 独立复核：CAD-FREE-SURFACE-TANK-EXACT 全量复现，最大相对误差 3.884e-15 ≤ 1e-10")
    lines.append("")
    lines.append("**mission**: m33483 · **reviewed**: m33481 / `edb284c4a95275a07c15383f8e3dcc00ce363db7` · **anchor**: BENCH-CAD-FREE-SURFACE-TANK-EXACT")
    lines.append("")
    lines.append("**headline**: PASS 按原 `repro_cmd` 重跑退出 0；独立闭式 + 精确分段多项式积分复算 12 条参考值，TensorCAD got 与重跑 verdict 逐位一致；非体积量最大相对误差 3.884e-15，体积最大绝对误差 4.441e-15 m³。未发现改参考值、放宽容差、改测试或硬编码 got。")
    lines.append("")
    lines.append("## ① 案例介绍（物理背景 / 几何 / 参数表）")
    lines.append("")
    lines.append("矩形棱柱液舱横倾时自由液面保持世界水平，液体重心向下舷游走，GZ 修正为负。本案例覆盖自由液面仍壁到壁的梯形区与舱底出露后的三角区，并检查体积守恒、奇对称、小角斜率及余弦律负对照。")
    lines.append("")
    lines.append("| 参数 | 值 | 说明 |")
    lines.append("|---|---:|---|")
    lines.append(f"| 舱长 l | {f(tp['length_m'])} m | 纵轴 |")
    lines.append(f"| 舱宽 b | {f(tp['breadth_m'])} m | 横剖 |")
    lines.append(f"| 舱高 h | {f(tp['height_m'])} m | 舱容 8 m³ |")
    lines.append(f"| 装液体积 | {f(tp['fill_volume_m3'])} m³ | 装填率 0.25，正浮液面高 0.25 m |")
    lines.append(f"| 密度比 | {f(tp['density_ratio'])} | rho_liquid/rho |")
    lines.append(f"| 排水体积 | {f(p['displaced_volume_m3'])} m³ | GZ 折算基准 |")
    lines.append(f"| 横倾角 | {', '.join(f(a) for a in p['heel_angles_deg'])} deg | 预声明五点 |")
    lines.append(f"| 壁侧窗口 | {f(sens['regime_boundary_deg'])} deg | atan(2h0/b) |")
    lines.append("")
    lines.append("## ② 方法与实现")
    lines.append("")
    lines.append("1. 先 `git merge --no-edit agent/m33481`，核对 `edb284c4` 仅新增 8 个 benchmark/report 文件；求解器与既有测试未改。")
    lines.append("2. 原样执行 `python benchmarks/CAD-FREE-SURFACE-TANK-EXACT/run.py --out runs/CAD-FREE-SURFACE-TANK-EXACT`，未改 case 配置。")
    lines.append("3. 独立参考不导入 benchmark 的 `independent_reference.py`：壁侧用梯形闭式，三角区由质量守恒 d²tan(phi)/2=V/l 与三角形重心重建；再用自写精确分段多项式条带积分复核。")
    lines.append("4. TensorCAD 仅用于产生 got；参考值、got、rel_error 全部由 `docs/m33483/independent_verify.py` 程序化输出。")
    lines.append("5. 运行 `tests/test_free_surface.py`，并追加窗口两侧、45° 边界、0–80° 体积扫描和非法输入探针。")
    lines.append("")
    lines.append("## ③ 计算结果（ref vs got + 误差）")
    lines.append("")
    lines.append("| 量 | 单位 | ref | TensorCAD got | rel_error | 容差 | 判定 |")
    lines.append("|---|---:|---:|---:|---:|---:|:---:|")
    for q, row in IND["ref_rows"].items():
        tol = "1e-12 abs" if q == "liquid_volume_all_heels" else f(CASE["tolerance"]["rel_tol"])
        ok = row["rel_error_got_vs_case"] <= (
            float(p["predeclared_thresholds"]["volume_abs_tol_m3"])
            if q == "liquid_volume_all_heels"
            else float(CASE["tolerance"]["rel_tol"])
        )
        lines.append(
            f"| {q} | {row['unit']} | {f(row['case_ref'])} | {f(row['got'])} | "
            f"{row['rel_error_got_vs_case']:.3e} | {tol} | {'✅' if ok else '❌'} |"
        )
    lines.append("")
    lines.append("### 五角全量对照")
    lines.append("")
    lines.append("| heel deg | 区 | 弦宽 m | 惯性矩 m⁴ | GZ shift m | 体积绝对误差 m³ |")
    lines.append("|---:|---|---:|---:|---:|---:|")
    for row in IND["per_angle"]:
        g = row["got"]
        lines.append(
            f"| {f(row['heel_angle_deg'])} | {row['regime']} | {f(g['free_surface_width'])} | "
            f"{f(g['inertia'])} | {f(g['gz_shift'])} | {row['volume_abs_err_m3']:.3e} |"
        )
    lines.append("")
    lines.append("### 负对照（盲用壁侧余弦律）")
    lines.append("")
    lines.append("| heel deg | 弦宽相对误差 | 惯性矩相对误差 | 判据 |")
    lines.append("|---:|---:|---:|---|")
    for angle, row in IND["negative_control"].items():
        lines.append(f"| {angle} | {row['width_rel_err']:.3e} | {row['inertia_rel_err']:.3e} | ≥1% ✅ |")
    lines.append("")
    lines.append("## ④ 结果图")
    lines.append("")
    lines.append("图 1 给出独立闭式曲线、TensorCAD got 与盲余弦律；图 2 给出全部非体积量误差与 1e-10 容差；图 3 给出五个横倾角的湿剖液体场。API 报告内嵌同名 PNG。")
    lines.append("")
    lines.append("## ⑤ 注意点、失败模式与生态摩擦")
    lines.append("")
    lines.append("- **装填率文字不一致**：ref locator 写 half-full，但机器参数为 2/8=0.25。全部数值与 14.036243468° 窗口自洽于 quarter-full，故未改配置；建议后续只改文字。")
    lines.append("- **45° 是边界**：本几何在 45° 三角区顶角恰触舱顶；更替区制不在本案例闭式适用范围。")
    lines.append("- **无物理实验**：exact 仅指解析棱柱舱模型精确；非棱柱、纵倾、分层、内部构件未验证。")
    lines.append("- **知识库三查受阻**：`knowledge_base`、`negative_knowledge_ledger`、`oss_solutions` 均 HTTP 404；已用仓内 `docs/free_surface.md` 与 `tests/test_free_surface.py` 作为独立来源，但同域台账/OSS 查重仍为 unknown。")
    lines.append("- **可复用 harness 非阻塞问题**：`run.py` 的 `reference_values_verified.pass` 被硬编码为 True，且不一致 ref 可被 supersede 后仍 PASS；本单 superseded 为空，故不影响当前判定，但建议后续 fail-closed。")
    lines.append("- **体积汇总字段**：`liquid_volume_all_heels` 的 got 取最大体积、rel_error 实为绝对误差；独立的全角 `max_vol_abs_err` 检查弥补了该展示问题。")
    lines.append("")
    lines.append("### 收敛性 / 敏感性")
    lines.append("")
    lines.append(f"1. 独立闭式 vs 精确分段积分最大相对差 {sens['max_closed_form_vs_exact_integration_rel_err']:.3e}；分辨率饱和，非偶然吻合。")
    lines.append(f"2. 小角探测 {sens['small_angle_probe_deg']:g}°：斜率相对误差 {sens['small_angle_slope_rel_err']:.3e}，符合 O(phi²) 余项。")
    lines.append(f"3. 区制边界 {sens['regime_boundary_deg']:.12f}°：两闭式弦宽/惯性矩/重心/GZ 差全为 0。")
    lines.append(f"4. 追加角点最大相对误差 {max(r['max_rel_err'] for r in adv['extra_angles']):.3e}；0–80° 每 0.1° 体积扫描最大绝对误差 {adv['dense_volume_max_abs_err_m3']:.3e} m³（{adv['dense_volume_worst_angle_deg']:g}°）。")
    lines.append(f"5. 非法输入探针：{json.dumps(adv['invalid_input_checks'], ensure_ascii=False)}。")
    lines.append("")
    lines.append("### 工件路径")
    lines.append("")
    lines.append("- `benchmarks/CAD-FREE-SURFACE-TANK-EXACT/audit.json`：本单审计判定与 severity-ranked findings")
    lines.append("- `docs/m33483/independent_verify.py` / `.json`：独立复算脚本与零手抄源")
    lines.append("- `docs/m33483/rerun_stdout.txt`、`pytest.txt`、`kb_check.json`：原始回执")
    lines.append("- `docs/m33483/audit_free_surface.png`、`audit_errors.png`、`audit_sections.png`：结果图")
    lines.append("- `runs/CAD-FREE-SURFACE-TANK-EXACT/`：原命令重跑工件（不入 GitHub）")
    lines.append("")
    lines.append("## ⑥ 误差判定")
    lines.append("")
    lines.append(f"- 非体积 11 量最大相对误差 **{max_rel:.3e}**，体积最大绝对误差 **{max_vol:.3e} m³**；预声明容差分别为 1e-10 与 1e-12 m³，全部通过。")
    lines.append("- 是否 <3%：**是**，且低至 float64 舍入量级。")
    lines.append("- 独立复算 got/rel_error 与原重跑 verdict **逐位一致**；pytest **20 passed**。")
    lines.append("- 最终判定：**PASS / approve with notes**；无 blocking finding，fail_stage=null，failure_reason=null。")
    return "\n".join(lines) + "\n"


def main() -> int:
    figures = make_figures()
    markdown = build_markdown()
    (DOC / "REPORT.md").write_text(markdown)
    payload = {
        "title": "PASS — m33483 独立复核 CAD-FREE-SURFACE-TANK-EXACT",
        "summary": "PASS：原命令重跑与独立闭式/精确积分复算一致，max rel_err=3.884e-15，volume abs err=4.441e-15 m3；20 tests passed。",
        "scenario_key": "BENCH-CAD-FREE-SURFACE-TANK-EXACT",
        "mission_id": 33483,
        "tags": ["TensorCAD", "benchmark", "independent-audit", "free-surface", "PASS"],
        "markdown": markdown,
        "figures": figures,
    }
    text = json.dumps(payload, ensure_ascii=False)
    (DOC / "report.json").write_text(text + "\n")
    print(f"report_bytes={len(text.encode())} figures={len(figures)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
