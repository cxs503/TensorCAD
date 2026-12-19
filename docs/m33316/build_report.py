#!/usr/bin/env python3
"""Build the m33316 independent-audit figure, markdown report, and API payload."""
from __future__ import annotations

import base64
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import Rectangle  # noqa: E402

REPO = Path(__file__).resolve().parents[2]
HERE = Path(__file__).resolve().parent
DOCS = REPO / "docs" / "m33316"
BENCH = REPO / "benchmarks" / "CAD-DAMAGE-BOX-GZ-ORACLE"
AUDIT = json.loads((BENCH / "audit.json").read_text())
CASE = json.loads((BENCH / "case.json").read_text())


def fmt(value: float, digits: int = 12) -> str:
    return f"{value:.{digits}g}"


def make_figure(path: Path) -> None:
    p = CASE["params"]
    rows = AUDIT["rerun_got"]["rows"]
    heels = [row["heel_deg"] for row in rows]
    got = [row["got_GZ_m"] for row in rows]
    ref = [row["ref_GZ_m"] for row in rows]
    rel = [max(row["rel_error"], 1e-18) for row in rows]
    L, B, T, fb = p["L_m"], p["B_m"], p["T_m"], p["freeboard_m"]
    x0, x1, z0, z1, mu = p["compartment"]

    fig, axs = plt.subplots(2, 2, figsize=(11.5, 7.6))
    ax = axs[0, 0]
    ax.add_patch(Rectangle((0, -T), L, T + fb, fill=False, lw=2, ec="black"))
    ax.add_patch(Rectangle((x0, z0), x1 - x0, z1 - z0, facecolor="tomato", alpha=0.55, edgecolor="darkred"))
    ax.axhline(0, color="navy", ls="--", lw=1.2, label="calm waterline")
    ax.text((x0 + x1) / 2, (z0 + z1) / 2, f"flooded\nmu={mu}", ha="center", va="center", fontsize=9)
    ax.set_xlim(-0.3, L + 0.3)
    ax.set_ylim(-T - 0.15, fb + 0.15)
    ax.set_aspect("equal", adjustable="box")
    ax.set_xlabel("x (m)")
    ax.set_ylabel("z (m)")
    ax.set_title("A. Box and midships compartment")
    ax.legend(loc="upper right", fontsize=8)
    ax.grid(alpha=0.25)

    ax = axs[0, 1]
    ax.plot(heels, ref, "-", lw=2, label="independent quadrature")
    ax.plot(heels, got, "o", ms=4, label="TensorCAD direct call")
    ax.set_xlabel("heel (deg)")
    ax.set_ylabel("GZ (m)")
    ax.set_title("B. Damaged righting arm")
    ax.grid(alpha=0.3)
    ax.legend(fontsize=8)

    ax = axs[1, 0]
    ax.semilogy(heels, rel, "o-", color="darkgreen")
    ax.axhline(CASE["tolerance"]["rel_tol"], color="red", ls=":", label="rel_tol=1e-9")
    ax.set_xlabel("heel (deg)")
    ax.set_ylabel("relative error (zero ref: absolute)")
    ax.set_title("C. Independent residual")
    ax.grid(alpha=0.3, which="both")
    ax.legend(fontsize=8)

    ax = axs[1, 1]
    dynamic = AUDIT["sensitivity"]["dynamic_response_at_20deg"]
    labels = list(dynamic)
    values = [dynamic[label] for label in labels]
    ax.bar(labels, values, color=["#4c72b0", "#dd8452", "#55a868", "#c44e52"])
    ax.set_ylabel("GZ at 20 deg (m)")
    ax.set_title("D. Dynamic response (not hardcoded)")
    ax.grid(axis="y", alpha=0.3)
    ax.tick_params(axis="x", rotation=20)

    fig.suptitle(f"m33316 independent R1 audit: {AUDIT['verdict']}", fontsize=14)
    fig.tight_layout(rect=(0, 0, 1, 0.96))
    fig.savefig(path, dpi=110, pil_kwargs={"compress_level": 9})
    plt.close(fig)


def build_markdown() -> str:
    p = CASE["params"]
    rows = AUDIT["rerun_got"]["rows"]
    rel = AUDIT["rel_error"]
    refv = AUDIT["reference_validation"]
    sens = AUDIT["sensitivity"]
    lines = [
        f"# {AUDIT['verdict']} — m33316 独立复核：CAD-DAMAGE-BOX-GZ-ORACLE",
        "",
        f"**Headline:** {AUDIT['headline']}",
        "",
        "## 1. 案例介绍与参考出处",
        "",
        "案例为长方形箱形驳船的损伤右臂曲线：船体 `L=10 m, B=2 m, T=0.8 m`，干舷 `1.0 m`，排水体积 `16 m³`，`KG=0.5 m`；中部 `x=4..6 m`、全宽、从龙骨到静水线的舱室 permeability `mu=0.6`。在 0..60° 的 13 个规定横倾角上，直接调用生产路径 `tensorcad.damage.flooded_righting_arm_curve`。",
        "",
        "本案例是一维解析积分，不产生空间场云图；图 A 给出几何示意，图 B 给出与独立解析/数值参考的比较曲线。",
        "",
        "参考值出处有三重且相互独立：",
        "",
        "1. 任务规格与 `case.json` 的设计值；",
        "2. `tests/damage_gz_oracle.py::exact_damaged_arm` 的分段线性闭式一维积分；",
        "3. **本单另行实现**的自适应数值积分（`scipy.integrate.quad` + `brentq`），并对照 `origin/main` 已存在的 `docs/damage_gz.md` 公式与 13 点表格。",
        "",
        f"独立数值积分与闭式 oracle 的最大 GZ 差为 `{fmt(refv['numerical_vs_closed_form_max_abs_m'], 6)} m`；与既有文档表格的最大差为 `{fmt(refv['docs_check']['max_abs_diff_m'], 6)} m`，处于文档 9 位小数舍入范围内。",
        "",
        "## 2. 独立复核方法与实现",
        "",
        "- 先 fast-forward 合入 `agent/m33313`，复核提交 `" + AUDIT["reviewed_commit"] + "`；本地 `main` 指向另一工作树且已分叉，故按任务远端主干对账，基线 `origin/main=" + AUDIT["base_commit"] + "`。",
        "- 严格使用 `verdict.json` 的 `repro_cmd` 重跑原 benchmark，未改配置；随后本单脚本再次直接调用生产 API，`got` 不读取 `results.json`。",
        "- 参考值由本单独立自适应积分重算：对 `h(y)=clip(z0+tan(phi)y-z_lower,0,z_upper-z_lower)` 积分体积、一阶矩和二阶矩，以体积约束解水线，再由 `GZ=(y_B-y_G)cos(phi)+(KB-KG)sin(phi)` 得右臂。",
        "- 造假检查：`origin/main...HEAD` 对 `tensorcad/`、`tests/`、`docs/damage_gz.md` 的 diff 为空；任务参数/参考值/容差逐项匹配；生产源码无 benchmark 参考常数；改变 permeability 与 KG 后输出显著变化。",
        "- 门禁：13 点全部收敛、体积相对误差 `<=1e-9`、最大相对误差 `<=1e-9`、参考值舍入检查通过、三项 mutation 均被判 FAIL、聚焦 pytest 通过。",
        "",
        "## 3. 参数与判据",
        "",
        "| 参数 | 值 |",
        "|---|---:|",
        f"| L (m) | {p['L_m']} |",
        f"| B (m) | {p['B_m']} |",
        f"| T (m) | {p['T_m']} |",
        f"| freeboard (m) | {p['freeboard_m']} |",
        f"| displacement (m³) | {p['displacement_m3']} |",
        f"| KG (m) | {p['KG_m']} |",
        f"| compartment (x0,x1,z0,z1,mu) | {p['compartment']} |",
        f"| heels (deg) | {p['heels_deg']} |",
        f"| rel_tol | {CASE['tolerance']['rel_tol']} |",
        "",
        "零参考点采用绝对误差；非零点采用 `|got-ref|/|ref|`。壁面公式 `sin(phi)(GM+BM/2 tan²phi)` 仅在 `atan(2T/B)=38.6598°` 内有效，本单不把它用作 40..60° 的参考。",
        "",
        "## 4. 计算结果：ref vs got",
        "",
        "| heel (deg) | ref GZ (m) | got GZ (m) | abs error (m) | rel error | <=1e-9 |",
        "|---:|---:|---:|---:|---:|:---:|",
    ]
    for row in rows:
        lines.append(
            f"| {row['heel_deg']:g} | {fmt(row['ref_GZ_m'], 15)} | {fmt(row['got_GZ_m'], 15)} | "
            f"{fmt(row['abs_error_m'], 6)} | {fmt(row['rel_error'], 6)} | {'✅' if row['rel_error'] <= rel['tolerance_rel_tol'] else '❌'} |"
        )
    lines += [
        "",
        f"最大绝对误差 `{fmt(AUDIT['rerun_got']['max_abs_error_m'], 6)} m`；最大相对误差 `{fmt(rel['max_abs_rel_error'], 6)}`；未收敛点 `{AUDIT['rerun_got']['unconverged_points']}`；体积不变量 `{AUDIT['rerun_got']['volume_invariant_pass']}`。",
        "",
        "## 5. 收敛性与敏感性",
        "",
        "### 5.1 Gauss 面板数",
        "",
        "| panels | max abs rel error | all converged |",
        "|---:|---:|:---:|",
    ]
    for item in sens["panel_count_ladder"]:
        lines.append(f"| {item['panels']} | {fmt(item['max_abs_rel_error'], 6)} | {item['all_converged']} |")
    lines += [
        "",
        "### 5.2 Permeability",
        "",
        "| mu | max abs rel error | all converged |",
        "|---:|---:|:---:|",
    ]
    for item in sens["permeability_sweep"]:
        lines.append(f"| {item['permeability']} | {fmt(item['max_abs_rel_error'], 6)} | {item['all_converged']} |")
    lines += [
        "",
        "### 5.3 KG 与动态响应",
        "",
        "| KG (m) | max abs rel error | all converged |",
        "|---:|---:|:---:|",
    ]
    for item in sens["KG_sweep"]:
        lines.append(f"| {item['KG_m']} | {fmt(item['max_abs_rel_error'], 6)} | {item['all_converged']} |")
    lines += [
        "",
        "20° 动态响应：`" + json.dumps(sens["dynamic_response_at_20deg"], ensure_ascii=False) + "`。输出随物理参数改变，排除按参考值硬编码。",
        "",
        "## 6. 误差判定、注意点与工件路径",
        "",
        f"**是否 <3%：是。** 本单最大相对误差 `{fmt(rel['max_abs_rel_error'], 6)}`，远小于 3%，且满足更严格的 `1e-9` 门禁；独立数值积分与闭式 oracle 的最大差 `{fmt(refv['numerical_vs_closed_form_max_abs_m'], 6)} m`。",
        "",
        "注意点与失败模式：",
        "",
        "- 0° 参考为零，必须使用绝对误差，不能除零。",
        "- 壁面公式超过 38.66° 后失效；60° 的设计值只保留 8 位小数，舍入容差为 `5e-9 m`。",
        "- 模型只覆盖自由进水、单一水线、恒定排水量；不覆盖逐步进水、交叉进水或内部破舱加水重量。",
        "- 60° 以后损伤舱进水条件可能改变，本案例不外推。",
        "- 开工三查降级：知识引擎 `engine_offline`，OSS 端点 404；negative ledger 最新 1000 条中无 damage/GZ/righting 专项负知识。该摩擦不改变数值结论。",
        "",
        "未运行：外部文献检索、全仓测试、集群作业（本单本地 benchmark <1 s）。",
        "",
        "工件：",
        "",
        "- `benchmarks/CAD-DAMAGE-BOX-GZ-ORACLE/audit.json`",
        "- `benchmarks/CAD-DAMAGE-BOX-GZ-ORACLE/audit_m33316.py`",
        "- `docs/m33316/report.md`",
        "- `docs/m33316/damage_gz_audit.png`",
        "- `docs/m33316/report_receipt.json`",
        "- 本地原始重跑：`runs/case_cad_damage_box_gz/results.json`",
        "",
        f"**Disposition:** {AUDIT['disposition']}；blocking findings = 0。",
        "",
    ]
    return "\n".join(lines)


def main() -> None:
    DOCS.mkdir(parents=True, exist_ok=True)
    figure = DOCS / "damage_gz_audit.png"
    make_figure(figure)
    markdown = build_markdown()
    (DOCS / "report.md").write_text(markdown)
    payload = {
        "title": f"{AUDIT['verdict']} — m33316 independent R1 audit of CAD-DAMAGE-BOX-GZ-ORACLE",
        "summary": AUDIT["headline"],
        "scenario_key": "BENCH-CAD-DAMAGE-BOX-GZ-ORACLE",
        "mission_id": 33316,
        "tags": ["TensorCAD", "benchmark", "independent-audit", "damage-stability", "GZ", "exact-oracle", AUDIT["verdict"]],
        "markdown": markdown,
        "figures": [{
            "name": "damage_gz_audit",
            "caption": "Independent m33316 audit: damaged box geometry, direct-library GZ versus independent quadrature, relative residual, and dynamic response to permeability/KG.",
            "png_base64": base64.b64encode(figure.read_bytes()).decode("ascii"),
        }],
    }
    out = Path("/tmp/m33316/report.json")
    out.write_text(json.dumps(payload, ensure_ascii=False))
    print(json.dumps({"report": str(DOCS / "report.md"), "figure": str(figure), "figure_bytes": figure.stat().st_size, "payload_bytes": out.stat().st_size, "verdict": AUDIT["verdict"]}, indent=2))


if __name__ == "__main__":
    main()
