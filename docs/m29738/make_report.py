#!/usr/bin/env python3
"""Publish the paper-level progress report for mission m29738.

The report body is *generated* from the same artefacts as the paper, so no
number in it is transcribed by hand, and every cell of its result tables is
the value that was cross-checked against platform report #26926.

Six elements are mandatory on this platform:
  (1) case introduction (physics / geometry / parameter table)
  (2) how it was done (method / flow / key settings / tool chain)
  (3) computed results (numeric tables, injected programmatically)
  (4) figures (field plot + comparison curves against the closed forms)
  (5) caveats (pitfalls / limitations / scope)
  (6) error judgement (per-quantity error vs the reference, and an explicit
      answer to "is it < 3 %?")

Usage:
    python docs/m29738/make_report.py            # write the payload only
    python docs/m29738/make_report.py --post     # write and publish
"""
from __future__ import annotations

import base64
import importlib.util
import io
import json
import math
import os
import sys
import urllib.request
from pathlib import Path

DOC_DIR = Path(__file__).resolve().parent
REPO_ROOT = DOC_DIR.parent.parent
sys.path.insert(0, str(REPO_ROOT))

_spec = importlib.util.spec_from_file_location("make_paper_m29738", DOC_DIR / "make_paper.py")
mp = importlib.util.module_from_spec(_spec)
sys.modules[_spec.name] = mp
_spec.loader.exec_module(mp)

MISSION_ID = 29738
SCENARIO_KEY = "paper::m29738::wigley-hydrostatics-benchmark"
PAYLOAD_BUDGET = 240 * 1024  # the platform rejects oversized report payloads
REPORT_FIGURES = [
    ("fig2_form_and_waterplane.png",
     "解析半宽场云图 + 网格采样点 / 水线环 vs 解析水线（field contour + waterplane comparison）"),
    ("fig1_convergence.png",
     "六量绝对相对误差 vs 站数的三级收敛梯，与 2% 预声明门限比较（comparison curves vs the closed forms）"),
    ("fig3_coefficients.png",
     "Cb/Cm/Cp 与 VCB 随网格收敛到精确有理值（coefficient recovery）"),
]


def shrink(png_bytes: bytes, max_width: int = 1000, colours: int = 96) -> bytes:
    """Re-encode a PNG small enough to fit the report payload budget."""
    from PIL import Image

    with Image.open(io.BytesIO(png_bytes)) as image:
        image = image.convert("RGB")
        if image.width > max_width:
            height = max(1, int(image.height * max_width / image.width))
            image = image.resize((max_width, height), Image.LANCZOS)
        quantised = image.quantize(colors=colours, method=Image.MEDIANCUT, dither=Image.FLOYDSTEINBERG)
        buffer = io.BytesIO()
        quantised.save(buffer, format="PNG", optimize=True)
    return buffer.getvalue()


def build_figures() -> list[dict]:
    figures = []
    for name, caption in REPORT_FIGURES:
        raw = (DOC_DIR / "figures" / name).read_bytes()
        small = shrink(raw)
        figures.append({
            "name": name,
            "caption": caption,
            "png_base64": base64.b64encode(small).decode("ascii"),
        })
        print(f"  figure {name}: {len(raw) / 1024:.0f} kB -> {len(small) / 1024:.0f} kB")
    return figures


def build_markdown(source: dict) -> str:
    case, spec, audit = source["case"], source["spec"], source["audit"]
    mutation = source["mutation"]
    rows = mp.build_rows(case, source["results"], audit)
    orders = mp.convergence_orders(rows)
    p = case["params"]
    tol = p["tolerance"]
    finest = [r for r in rows if r["rung"] == "321x81"]
    coarsest = [r for r in rows if r["rung"] == "81x21"]
    max_err = max(r["rel_err"] for r in finest)
    max_err_q = max(finest, key=lambda r: r["rel_err"])["quantity"]
    lib_vs_ind = audit["library_vs_independent_max_rel"]
    ref_quad = audit["ref_derivation_independent"]["max_rel_error"]

    # re-derive the cross-check against the evidence report, so that the numbers
    # quoted in this report are computed here and not copied from a file
    report_rows = mp.parse_report_table(source["report"]["markdown"])
    deviations, cells = [], 0
    for r in rows:
        printed = report_rows[(r["rung"], r["quantity"])]
        for value, key in ((r["ref"], "ref"), (r["got"], "got"), (r["rel_err"], "rel_err")):
            check = mp.agree(value, printed[key])
            assert check["agrees"], f"{r['rung']} {r['quantity']} {key} does not trace"
            deviations.append(check["abs_deviation"])
            cells += 1
    max_dev = max(deviations)
    literal_count = len(json.loads((DOC_DIR / "literal_numbers.json").read_text())["literals"])
    test_count = (REPO_ROOT / "tests" / "test_wigley_benchmark_paper.py").read_text().count("def test_")
    n_rungs = len(case["params"]["grids"])
    test_run = json.loads((DOC_DIR / "evidence" / "test_run_m29738.json").read_text())
    tc = test_run["counts"]
    review_mission = 29688
    orders_of_magnitude = math.floor(math.log10(0.03 / max_err))
    factor_vs_3pct = 0.03 / max_err
    n_mut = len(mutation["mutation_check"])
    n_quad = int(__import__("re").search(r"(\d+)-point",
                                       audit["ref_derivation_independent"]["method"]).group(1))
    ref_band = __import__("re").search(
        r"REF_CONSISTENCY_TOL\s*=\s*([0-9eE.+\-]+)",
        (REPO_ROOT / "benchmarks" / "CAD-WIGLEY-HYDRO-LADDER" / "run.py").read_text()).group(1)

    t_params = [
        "| 参数 | 符号 | 值 | 来源 |",
        "|---|---|---:|---|",
        f"| 船长 | $L$ | {p['L']} m | case.json |",
        f"| 船宽 | $B$ | {p['B']} m | case.json |",
        f"| 吃水 | $T$ | {p['T']} m | case.json |",
        f"| 纵向指数 | $n$ | {p['n']} | 经典 Wigley |",
        f"| 垂向指数 | $m$ | {p['m']} | 经典 Wigley |",
        f"| 分辨率梯 | $n_x \\times n_z$ | "
        f"{' / '.join(f'{g[0]}x{g[1]}' for g in p['grids'])} | 均匀加密 |",
        f"| 预声明容差 | -- | {tol} | case.json（跑之前定死） |",
    ]

    t_ladder = ["| rung | quantity | ref | got | abs rel err | < 3% |",
                "|---|---|---:|---:|---:|:--:|"]
    for r in rows:
        t_ladder.append(f"| {r['rung']} | {r['quantity']} | {mp.fmt_got(r['ref'])} | "
                        f"{mp.fmt_got(r['got'])} | {mp.fmt_err(r['rel_err'])} | "
                        f"{'是' if r['rel_err'] < 0.03 else '否'} |")

    t_err = ["| 关键量 | 精确值 | 最细档实测 | 绝对相对误差 | 是否 < 3% | 是否 < 预声明 2% |",
             "|---|---:|---:|---:|:--:|:--:|"]
    for r in finest:
        t_err.append(f"| {r['quantity']} | {mp.fmt_got(r['ref'])} | {mp.fmt_got(r['got'])} | "
                     f"{mp.fmt_err(r['rel_err'])} | "
                     f"{'是' if r['rel_err'] < 0.03 else '否'} | "
                     f"{'是' if r['rel_err'] <= tol else '否'} |")

    t_order = ["| quantity | rung pair | 误差下降倍率 | 拟合阶 $p$ |",
               "|---|---|---:|---:|"]
    for o in orders:
        t_order.append(f"| {o['quantity']} | {o['from_rung']} -> {o['to_rung']} | "
                       f"{mp.fmt_got(o['error_reduction_factor'])}x | {mp.fmt_order(o['order'])} |")

    t_mut = ["| # | 注入的缺陷 | 期望 | 实际 | 符合 |", "|---:|---|---|---|:--:|"]
    for i, entry in enumerate(mutation["mutation_check"], start=1):
        t_mut.append(f"| {i} | {entry['mutation']} | {entry['expected']} | "
                     f"{entry['verdict']} | {'是' if entry['ok'] else '**否**'} |")

    md = f"""# Wigley 水静力 benchmark 论文（m29738）：网格积分水静力 vs 精确有理闭式的三级收敛梯

**产物**：`docs/m29738/paper.md`（论文全文，Abstract/Intro/Methods/Results/Discussion/
Conclusion/References/Data Availability）+ `docs/m29738/traceability.json`（逐单元格溯源矩阵）
+ `docs/m29738/figures/` + `tests/test_wigley_benchmark_paper.py`（{test_count} 个 pytest 测试函数）。
**证据锚点**：平台报告 #{mp.REPORT_ID}（mission {mp.REPORT_MISSION_ID}）——本单所有结果数值
都在其打印精度内逐单元格回验通过（{cells}/{cells} 单元格，最大偏差 {mp.fmt_err(max_dev)}）。

## ① 案例介绍（物理背景 / 几何 / 参数表）

经典 Wigley 抛物线船型（$n = m = 2$）的水静力系数是**精确有理数**：
$V = 4LBT/9$、$A_{{wp}} = 2LB/3$、$\\mathrm{{VCB}} = 5T/8$（keel 以上）、$C_b = 4/9$、
$C_m = 2/3$、$C_p = 2/3$。因此基准不是"另一个网格"而是**代数**——这是它能当验证靶的
根本原因。本 benchmark 问一个问题：网格积分的水静力是否随站/水线加密**单调收敛**到这些
闭式。

几何方程（`docs/wigley.md` / `tensorcad/wigley.py`）：
$y(x,w) = \\frac{{B}}{{2}}(1-|2x/L-1|^n)(1-(w/T)^m)$，$w$ = 设计水线以下深度。

{chr(10).join(t_params)}

## ② 怎么做的（方法 / 流程 / 关键设置 / 工具链）

- **测量链**：`tensorcad.wigley.generate_wigley` 采样方程 → `tensorcad.hydrostatics.compute_hydrostatics`
  积分闭合网格 → 排水体积 / 水线面 / 浮心 / 三个形状系数。VCB 由积分器按**水线相对**报出，
  harness 用 `keel_z` 换算到**keel 以上**再比较（换算在测量链内，mutation check 覆盖）。
- **流程**：跑 benchmark（{n_rungs} 级梯）→ 独立复核（reviewer 自写 {n_quad} 点 Gauss-Legendre 求积
  复核基准 + reviewer 自写散度定理积分器复核测量）→ {n_mut} 项 mutation check 证伪 → 正式案例入库
  （报告 #{mp.REPORT_ID}）→ 本单写论文并做逐数值溯源。
- **工具链**：Python {source['result_meta']['environment']['python']}，
  {source['result_meta']['environment']['platform']}；benchmark 单次运行
  {mp.fmt_got(source['result_meta']['execution']['duration_seconds'])} s；
  无随机数，故每档 1 次重复即完整样本。
- **预声明判据**（`case.json` / `spec.json`，跑前定死、事后不调）：
  (i) 最细档六量最大绝对相对误差 ≤ {tol}；(ii) 排水体积/水线面/VCB 的绝对相对误差逐档不增。
  另加两条 harness 自检：量不出来 = FAIL（不是跳过），声明基准必须与闭式一致到 {ref_band}。

## ③ 计算结果（数字表，程序化注入零手抄）

**Verdict: PASS**（`verdict.json`）。三级梯逐档数字，全部来自重跑工件
`docs/m29738/evidence/results.json`，并逐单元格回验平台报告 #{mp.REPORT_ID}：

{chr(10).join(t_ladder)}

**拟合收敛阶**（$rel.err. \\sim C h^p$，$h \\propto 1/n_x$）：

{chr(10).join(t_order)}

**独立复核**（两套互不共享代码的实现）：
- 基准侧：reviewer 的 {n_quad} 点 Gauss-Legendre 求积
  与声明基准的最大相对偏差 **{mp.fmt_err(ref_quad)}**（= case.json 的打印舍入，不是建模差异）；
- 测量侧：reviewer 积分器 vs 生产积分器，最大相对偏差 **{mp.fmt_err(lib_vs_ind)}**。

**mutation check（证伪证据，{n_mut}/{n_mut} 按预期）**：

{chr(10).join(t_mut)}

## ④ 结果图

{len(REPORT_FIGURES)} 张图全部由 `docs/m29738/make_figures.py` 从同一批工件生成（matplotlib，无手绘数值）：
1. `fig2_form_and_waterplane.png`——**场量云图**（解析半宽场 contourf + 81x21 网格采样点）
   与水线环 vs 解析水线的比较；
2. `fig1_convergence.png`——**与解析闭式的比较曲线**：六量绝对相对误差 vs 站数（log-log），
   画出 {tol:.0%} 预声明门限与二阶参考线；
3. `fig3_coefficients.png`——$C_b/C_m/C_p$ 与 VCB 随网格收敛到精确有理值。

## ⑤ 注意点（踩过的坑 / 局限 / 适用范围）

- **符号约定**：VCB 基准是 keel 以上，积分器报水线相对，差一个 `keel_z`；对不同约定的读者
  符号会相反。
- **文献 caveat**：沙箱无外网（doi.org 被策略拦），"Wigley" 标签=仓库对显式方程 (1) 的命名，
  **未**与历史定义核对；论文里没有引用任何外部文献数值，参考文献里明确写了这一点。
- **离散误差是单边的**（弦面切在解析面内侧，故误差恒为负）——这是生成器的性质，
  若符号翻转说明生成器不再采样所声明的曲面。
- **只有一个几何**：单一主尺度 + 单一指数对。收敛*阶*是离散化的性质，但给定网格下的
  误差*量值*随长宽比变化，故不能据此宣称对整个族都成立。
- **既有无关失败**：`tests/test_wigley.py::test_the_smooth_form_beats_the_sine_family_on_the_same_grid`
  因 `tensorcad/hull.py` 陈旧关键字参数失败，与本案例量无关（复跑确认：{tc['passed']} passed /
  {tc['failed']} failed / {tc['skipped']} skipped，失败项即此）。
- **适用范围**：只验证光滑无附体的水静力；不含艏艉纵倾力矩（该船型 LCB=LCF=L/2 恒等，
  测不到）、不含稳性/阻力/结构/规范。

## ⑥ 误差判定（关键量 vs 基准，逐项）

基准 = 精确有理闭式（`tensorcad/wigley.py` docstring 手推 + `docs/wigley.md` 独立文档 +
`tests/test_wigley.py` 钉住 + mission {review_mission} 独立求积复现 {mp.fmt_err(ref_quad)}）。

{chr(10).join(t_err)}

**显式回答「是否 < 3%」：是，六项全部 < 3%**——最细档（321x81）最大绝对相对误差
**{mp.fmt_err(max_err)}**（出现在 {max_err_q}），比 3% 小 {mp.fmt_got(factor_vs_3pct)} 倍
（约 {orders_of_magnitude} 个数量级），比预声明的 {tol:.0%} 门限还小
{mp.fmt_got(tol / max_err)} 倍；三级单调收敛
（{mp.fmt_got(max(r['rel_err'] for r in coarsest) / max_err)} 倍于最粗档误差）。

**逐数值溯源**：论文 `docs/m29738/paper.md` 与本报告的全部结果数字都由
`docs/m29738/make_paper.py` 从工件注入，并在**报告打印精度**（半 ULP 带）内逐单元格回验
平台报告 #{mp.REPORT_ID}——{cells}/{cells} 单元格通过，最大偏差 {mp.fmt_err(max_dev)}；溯源矩阵见
`docs/m29738/traceability.json`。模板里**手写的数字**只有 {literal_count} 个，全部在
`docs/m29738/literal_numbers.json` 里逐个登记了出处（结构性编号 + 闭式符号 + 平台 3% 阈值 +
文献 caveat 的 1934 + 复核 mission 号），生成器发现未登记的字面量即构建失败。
"""
    return md


def build_summary(source: dict) -> str:
    """The one-paragraph summary -- every number in it computed here."""
    case, audit = source["case"], source["audit"]
    rows = mp.build_rows(case, source["results"], audit)
    finest = [r for r in rows if r["rung"] == "321x81"]
    max_err = max(r["rel_err"] for r in finest)
    report_rows = mp.parse_report_table(source["report"]["markdown"])
    deviations, cells = [], 0
    for r in rows:
        printed = report_rows[(r["rung"], r["quantity"])]
        for value, key in ((r["ref"], "ref"), (r["got"], "got"), (r["rel_err"], "rel_err")):
            check = mp.agree(value, printed[key])
            assert check["agrees"], f"{r['rung']} {r['quantity']} {key} does not trace"
            deviations.append(check["abs_deviation"])
            cells += 1
    n_test = (REPO_ROOT / "tests" / "test_wigley_benchmark_paper.py").read_text().count("def test_")
    mean_order = sum(o["order"] for o in mp.convergence_orders(rows)) / len(
        mp.convergence_orders(rows))
    n_quad = int(__import__("re").search(r"(\d+)-point", audit["ref_derivation_independent"]["method"]).group(1))
    n_mut = len(source["mutation"]["mutation_check"])
    return (
        "TensorCAD 的 Wigley 水静力 benchmark 论文（Abstract/Intro/Methods/Results/Discussion/"
        "Conclusion/References/Data Availability）写成并落库：产物 docs/m29738/paper.md + "
        f"traceability.json + figures + {n_test} 个 pytest 测试函数。"
        f"证据锚点=平台报告 #{mp.REPORT_ID}；全部结果数值程序化注入，并在其打印精度内逐单元格回验"
        f"（{cells}/{cells} 通过，最大偏差 {mp.fmt_err(max(deviations))}），零手抄。"
        f"最细档 321x81 最大绝对相对误差 {mp.fmt_err(max_err)} < {case['params']['tolerance']}，"
        f"三级单调收敛，拟合阶 {mean_order:.3g}；独立复核：基准侧 {n_quad} 点 Gauss-Legendre 求积 "
        f"{mp.fmt_err(audit['ref_derivation_independent']['max_rel_error'])}、测量侧 reviewer 积分器 "
        f"{mp.fmt_err(audit['library_vs_independent_max_rel'])}；mutation check {n_mut}/{n_mut} 按预期翻转。"
    )


def main() -> int:
    source = mp.load_evidence_sources()
    markdown = build_markdown(source)
    summary_text = build_summary(source)
    figures = build_figures()
    payload = {
        "title": "论文：Wigley 水静力 benchmark——网格积分水静力 vs 精确有理闭式的三级收敛梯（m29738）",
        "summary": summary_text,
        "scenario_key": SCENARIO_KEY,
        "mission_id": str(MISSION_ID),
        "tags": ["paper", "TensorCAD", "wigley", "hydrostatics", "benchmark",
                 "verification", "traceability", "m29738"],
        "markdown": markdown,
        "figures": figures,
    }
    body = json.dumps(payload, ensure_ascii=False).encode()
    print(f"payload: {len(body) / 1024:.1f} kB (budget {PAYLOAD_BUDGET / 1024:.0f} kB)")
    if len(body) > PAYLOAD_BUDGET:
        raise SystemExit("payload exceeds the platform budget -- shrink the figures")
    out = Path("/tmp/report_m29738.json")
    out.write_bytes(body)
    print(f"wrote {out}")

    if "--post" in sys.argv:
        base = os.environ.get("TENSOR_API_BASE", "http://127.0.0.1:8010/api/v1")
        login = urllib.request.Request(
            base + "/auth/login",
            data=json.dumps({"username": os.environ["TENSOR_AGENT_USER"],
                             "password": os.environ["TENSOR_AGENT_PASS"]}).encode(),
            headers={"Content-Type": "application/json"}, method="POST")
        token = json.load(urllib.request.urlopen(login, timeout=30))["access_token"]
        request = urllib.request.Request(
            base + "/tensor/reports", data=body,
            headers={"Content-Type": "application/json",
                     "Authorization": "Bearer " + token}, method="POST")
        with urllib.request.urlopen(request, timeout=120) as response:
            answer = json.load(response)
            print("REPORT_PUBLISHED id=", answer.get("id"), "status=", response.status)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
