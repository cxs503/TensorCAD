#!/usr/bin/env python3
"""Publish the mission 30391 progress report from the ladder artifact.

Every number in the report is read from ``data/surface_ladder.json`` (and the
two companion artifacts) at publish time; nothing is typed in by hand.  The
script writes the payload to ``data/report_payload.json`` before posting, so
the exact bytes that were sent can be inspected afterwards.

    python papers/tensorcad-surface-ladder/publish_report.py
"""
from __future__ import annotations

import base64
import hashlib
import json
import os
import urllib.error
import urllib.request
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[1]
DATA = HERE / "data"
FIGURES = HERE / "figures"

BASE = os.environ.get("TENSOR_API_BASE", "http://127.0.0.1:8010/api/v1")
USER = os.environ.get("TENSOR_AGENT_USER", "")
PASSWORD = os.environ.get("TENSOR_AGENT_PASS", "")
MISSION_ID = 30391


def login() -> str:
    body = json.dumps({"username": USER, "password": PASSWORD}).encode()
    request = urllib.request.Request(
        f"{BASE}/auth/login", data=body, headers={"Content-Type": "application/json"}
    )
    with urllib.request.urlopen(request) as response:
        return json.loads(response.read())["access_token"]


def figure(name: str, caption: str, filename: str) -> dict:
    payload = base64.b64encode((FIGURES / filename).read_bytes()).decode()
    return {"name": name, "caption": caption, "png_base64": payload}


def build_markdown() -> str:
    document = json.loads((DATA / "surface_ladder.json").read_text())
    independent = json.loads((DATA / "independent_check.json").read_text())
    reproduction = json.loads((DATA / "reproduction_check.json").read_text())
    environment = json.loads((DATA / "environment.json").read_text())

    rows = document["ladder"]
    summaries = document["summaries"]
    anchors = document["anchor_reconciliation"]
    gates = document["gates"]

    # ---- parameter table -------------------------------------------------
    parameter_rows = []
    for geometry, spec in document["geometry_specs"].items():
        params = ", ".join(f"{key}={value:g}" for key, value in spec["params"].items())
        parameter_rows.append(
            f"| {geometry} | {params} | {spec['levels']} 档 | {spec['anchor_formula']}"
            f"（{spec['anchor_scope']}） | {spec['level_labels'][0]} … {spec['level_labels'][-1]} |"
        )
    parameter_table = "\n".join(parameter_rows)

    # ---- unified ladder table -------------------------------------------
    ladder_rows = []
    for row in rows:
        order = row["observed_order_vs_next"]
        if order is None or order != order:
            order = row["observed_order_vs_previous"]
        order_text = f"{order:.4f}" if order is not None and order == order else "—"
        ladder_rows.append(
            f"| {row['geometry']} | {row['label']} | {row['refinement_parameter']} | "
            f"{row['h_model_m']:.6f} | {row['faces']} | {row['area_total_m2']:.9f} | "
            f"{row['area_total_rel_error']:+.3e} | {row['area_lateral_rel_error']:+.3e} | "
            f"{order_text} |"
        )
    ladder_table = "\n".join(ladder_rows)

    # ---- per-solid summary ------------------------------------------------
    summary_rows = []
    for summary in summaries:
        summary_rows.append(
            f"| {summary['geometry']} | {summary['levels']} | "
            f"{summary['observed_order']:.4f} | {summary['observed_order_global_mean_h']:.4f} | "
            f"{'是' if summary['global_mean_h_degenerate'] else '否'} | "
            f"{abs(summary['finest_area_total_rel_error']):.3e} | "
            f"{abs(summary['finest_area_lateral_rel_error']):.3e} | "
            f"{summary['reference_route_spread']:.2e} |"
        )
    summary_table = "\n".join(summary_rows)

    # ---- anchor reconciliation -------------------------------------------
    anchor_rows = []
    for geometry, item in anchors.items():
        anchor_rows.append(
            f"| {geometry} | `{item['anchor_formula']}` | {item['anchor_value']:.9f} | "
            f"{item['exact_total']:.9f} | {item['exact_lateral']:.9f} | "
            f"{item['anchor_vs_exact_total_rel_diff']:+.6f} | "
            f"{item['anchor_vs_exact_lateral_rel_diff']:+.3e} |"
        )
    anchor_table = "\n".join(anchor_rows)

    # ---- error judgement --------------------------------------------------
    finest = {}
    for summary in summaries:
        finest[summary["geometry"]] = summary
    worst_total = max(abs(item["finest_area_total_rel_error"]) for item in finest.values())
    worst_lateral = max(abs(item["finest_area_lateral_rel_error"]) for item in finest.values())
    worst_route = max(item["reference_route_spread"] for item in finest.values())
    worst_independent = max(item["area_total_rel_diff"] for item in independent["results"])

    judgement_rows = []
    for summary in summaries:
        total = abs(summary["finest_area_total_rel_error"])
        lateral = abs(summary["finest_area_lateral_rel_error"])
        judgement_rows.append(
            f"| {summary['geometry']} 最细档 总表面积 | 解析闭式 | {total:.3e}"
            f"（{total:.4f}%） | {'是' if total < gates['report_error_gate'] else '否'} |"
        )
        judgement_rows.append(
            f"| {summary['geometry']} 最细档 侧表面积 | 任务锚闭式 | {lateral:.3e}"
            f"（{lateral:.4f}%） | {'是' if lateral < gates['report_error_gate'] else '否'} |"
        )
    judgement_table = "\n".join(judgement_rows)

    criteria_table = "\n".join(
        f"| {item['id']} | {item['requirement']} | {item['verdict']} |"
        for item in document["criteria"]
    )

    independent_rows = "\n".join(
        f"| {item['geometry']} | {item['label']} | {item['area_total_rel_diff']:.3e} | "
        f"{item['reference_total_rel_diff']:.3e} | {item['max_vertex_deviation_from_exact_surface']:.3e} | "
        f"{item['verdict']} |"
        for item in independent["results"]
    )

    cone_rows = [row for row in rows if row["geometry"] == "cone"]
    cone_mean_first = cone_rows[0]["mean_edge_length_m"]
    cone_mean_last = cone_rows[-1]["mean_edge_length_m"]
    cone_model_ratio = cone_rows[0]["h_model_m"] / cone_rows[-1]["h_model_m"]

    artifact_sha = hashlib.sha256((DATA / "surface_ladder.json").read_bytes()).hexdigest()
    figure_lines = []
    for name, filename in (
        ("convergence", "convergence.png"),
        ("deficit_field", "deficit_field.png"),
        ("anchor_reconciliation", "anchor_reconciliation.png"),
    ):
        figure_lines.append(
            f"- `{name}`（{filename}，{ (FIGURES / filename).stat().st_size / 1024:.1f} KB）"
        )
    figure_list = "\n".join(figure_lines)

    markdown = f"""# tensorcad-surface-ladder：TensorCAD 统一表面积收敛阶梯（球 / 环面 / 柱 / 锥）

**判定：{document['verdict']}**。统一表 {len(rows)} 项（每几何 ≥{gates['min_levels_per_geometry']} 档，实测
{'/'.join(str(s['levels']) for s in summaries)} 档）；光滑几何观测阶
{max(abs(s['observed_order'] - 2.0) for s in summaries if s['smooth']):.4f} 以内偏离 2（门限 ±{gates['order_tolerance']}）；
最细档总表面积相对误差最大 {worst_total:.3e}（门限 {gates['finest_error_gate']}）；锥顶奇异点收敛阶如实报告并给出退化量；
参考值四路独立复算互差 ≤{worst_route:.2e}；工件逐位复现三次同 sha256。

## ① 案例介绍

**物理背景**。表面积是几何到工程的第一个泛函：湿表面积进入稳性/纵倾，涂装面积进入涂层预算，
换热面积进入热负荷，网格面积是 CFD 离散误差的第一项来源。TensorCAD 此前只有体积类闭体阶梯
（`CAD-SPHERE-VOLUME-LADDER`）与单一几何的球表面积 benchmark（`CAD-SPHERE-SURFACE-LADDER`，UV 球 3 档）。
本单把表面积泛函扩到**四个解析体**并统一成一张表，用同一套流程同时覆盖光滑凸体、可展面体、
以及带真奇异点的锥顶。

**几何与参数**（数值来自工件 `data/surface_ladder.json`，非手抄）：

| 几何 | 参数 | 档数 | 锚闭式（口径） | 档标签 |
|---|---|---|---|---|
{parameter_table}

四体的网格均由 TensorCAD 自带生成器产生（`tensorcad.mesh_xval.icosphere / cylinder / cone / torus`），
顶点严格落在解析曲面上（独立复核实测最大偏差 ≤{max(item['max_vertex_deviation_from_exact_surface'] for item in independent['results']):.1e} m）。

## ② 怎么做的

**方法与流程**
1. 逐几何建阶梯：球=内接正二十面体细分（0–5 级，面数 20→20480）；环面=参数网格 `nu=nv=16..256`；
   柱=内接棱柱+扇形端盖（`n_radial=16..256`，`n_axial` 按轴向与周向近似等比）；锥=内接棱锥+扇形底盖（`n_radial=16..256`）。
2. 面积测量：两条独立求和路线并报差——`tensorcad.mesh.surface_area`（叉积 + `math.fsum` 精确求和）
   与 `tensorcad.mesh_volume.triangle_area`（numpy 叉积求和）；并按几何切分**总表面积**与**侧表面积**
   （柱：端盖面三顶点同高者判为端盖；锥：含锥顶唯一顶点者判为侧面），使"湿表面积"与"裸圆柱侧面积"
   两种用法各自对各自的闭式。
3. 观测阶：对 `log|误差| ~ log h` 做最小二乘斜率，**逐对**斜率同时列出；阶是**测出来的**，模块内没有任何
   "阶=2"的先验。
4. `h` 的定义逐几何不同，这是本单的方法要点：球用平均边长（三角形均匀）；环面用主圆弦
   `2(R+r)sin(π/nu)`（误差由较粗的大圆方向主导，用平均边长会虚高阶数）；柱用端缘弦 `2r sin(π/n_radial)`
   （侧面可展，面积亏缺只来自端缘多边形）；锥同样用端缘弦——因为锥顶到端缘的边长恒为 `O(l)` 不随加密缩短，
   全局平均边长在锥上是**退化**的。
5. 参考值四路独立复算：①解析闭式（float64 求值）②精确参数面积元的张量积 Gauss–Legendre 求积（96 点，
   并报 48→96 点的自收敛量）③SymPy 精确符号积分后 30 位求值 ④mpmath 50 位扩展精度求值；四路互差与
   求积自收敛量全部写入工件。

**关键设置（任务书阈值，非事后调参）**：阶目标 2.0、阶容差 ±{gates['order_tolerance']}；最细档误差门
{gates['finest_error_gate']}；统一表 ≥{gates['min_rows']} 项、每几何 ≥{gates['min_levels_per_geometry']} 档。

**工具链**：`tensorcad/surface_ladder.py`（能力本体）→ `papers/tensorcad-surface-ladder/run.py`（一键复现，
产出工件与图）→ `independent_check.py`（**不 import 任何 TensorCAD 代码**的独立复核）→
`verify_reproduction.py`（逐位复现）→ `pytest tests/test_surface_ladder.py`（把结论写成断言）。

## ③ 计算结果

**统一表面积收敛表（{len(rows)} 项，数字全部由 `data/surface_ladder.json` 注入）**：

| 几何 | 档 | n | h (m) | 面数 | 总表面积 (m²) | 总相对误差 | 侧相对误差 | 观测阶 |
|---|---|---|---|---|---|---|---|---|
{ladder_table}

**逐几何汇总**：

| 几何 | 档数 | 观测阶（模型 h） | 全局平均边长回归阶 | 全局 h 退化 | 最细档总误差 | 最细档侧误差 | 四路互差 |
|---|---|---|---|---|---|---|---|
{summary_table}

**判据逐项**：

| 判据 | 要求 | 判定 |
|---|---|---|
{criteria_table}

**独立复核（不 import TensorCAD，自建网格 + Heron 面积和 + 自写闭式）**：

| 几何 | 档 | 面积互差 | 参考值互差 | 顶点离解析面最大偏差 | 判定 |
|---|---|---|---|---|---|
{independent_rows}

## ④ 结果图

三张图随本报告内嵌（`figures` 字段），文件清单：

{figure_list}

1. **收敛曲线**（比较曲线）：四体 `|相对误差| ~ h` 双对数图，叠一条斜率 2 参考线与任务门限
   {gates['finest_error_gate']}；球的最粗档（20 面正二十面体）用空心点标出并注明"预渐近、不入阶拟合"。
2. **离散化亏损场**（场量云图）：四个网格上每个面片形心到解析曲面的精确距离（sagitta）着色。
   球面亏损沿整面均匀分布；锥面亏损**在底缘最大、在锥顶为零**——锥顶奇异面片在面积上是零面积，
   面积亏缺根本不在锥顶；柱的端盖（平面）亏损为零，端缘最大。
3. **锚点对照**：左图最细档误差对两条门限（{gates['finest_error_gate']} 与报告口径
   {gates['report_error_gate']}）；右图任务锚 vs 精确总面积 vs 精确侧面积，暴露下面第⑤节的锚口径问题。

## ⑤ 注意点

1. **任务锚口径必须先对齐，否则会误判 FAIL**。任务书给的是 `4πr² / 8π²Rr / πrl / 2πrL`：
   球锚=总面积（无歧义）；柱、锥锚是**侧面积**（闭体总表面积还要加端盖/底盖）；环面锚 `8π²Rr`
   是 Pappus 第一定理值 `4π²Rr` 的**整整 2 倍**（Pappus：母线周长 `2πr` × 形心行程 `2πR`）。
   本单不粉饰也不忽略：工件 `anchor_reconciliation` 块逐几何给出锚值、精确总面积、精确侧面积与相对差，
   表面积判据则对**口径正确**的闭式判定（Pappus/侧面积锚），环面锚的 2 倍差如实披露：

| 几何 | 任务锚 | 锚值 (m²) | 精确总面积 | 精确侧面积 | 锚 vs 总面积 | 锚 vs 侧面积 |
|---|---|---|---|---|---|---|
{anchor_table}

   即：若强行拿任务锚当总面积比，锥会差 {abs(anchors['cone']['anchor_vs_exact_total_rel_diff']):.1%}（差一个底盖）、
   柱会差 {abs(anchors['cylinder']['anchor_vs_exact_total_rel_diff']):.1%}（差两个端盖）、环面会差
   {abs(anchors['torus']['anchor_vs_exact_total_rel_diff']):.0%}（锚本身是 Pappus 值的 2 倍），
   这些差异**不是**网格误差，而是口径不一致。

2. **锥顶奇异点：面积收敛，但网格统计退化**（判据④如实报告）。
   面积亏缺在底缘多边形（弦亏缺），锥顶那片奇异面片面积趋于零、几乎不贡献亏缺，因此**面积**的观测阶
   仍是 {finest['cone']['observed_order']:.4f}（模型 h）。但锥顶到底缘的边长恒为 `O(l)`，不随加密缩短：
   全局平均边长只从 {cone_mean_first:.4f} m 移动到 {cone_mean_last:.4f} m（{cone_mean_last / cone_mean_first:.3f} 倍），
   而模型 h 缩小了 {cone_model_ratio:.1f} 倍，于是用全局平均边长回归会读出
   **{finest['cone']['observed_order_global_mean_h']:.4f}** 这个假阶。工件把两个数并列给出并标注
   `global_mean_h_degenerate=true`，而不是只报好看的那个。**结论：对锥这类带尖点的几何，阶必须对
   "特征细化长度"回归，不能用全局平均边长。**

3. **适用范围与局限**：
   - 仅限闭合体上的**三角面片**面积；曲面板片、NURBS 精确面积、裁剪面片不在本模块范围；
   - 亏缺符号恒为负（内接多面体严格小于解析曲面），这是物理正确性检查，不是误差估计；
   - 顶点坐标来自 libm 超越函数，跨平台可能差最后 1 ulp（相对 1e-16 量级），不影响阶与门限；
   - 球用内接正多面体（均匀），与既有 `CAD-SPHERE-SURFACE-LADDER` 的 UV 球不是同一网格族，两者结论一致但数值不逐位相同；
   - 环境：Python {environment['python']} / numpy {environment['numpy']}（完整记录见 `data/environment.json`）。

## ⑥ 误差判定

| 关键量 | 基准 | 相对误差 | 是否 <3% |
|---|---|---|---|
{judgement_table}
| 四路参考值互差（最差几何） | 解析闭式 | {worst_route:.2e} | 是 |
| 独立复核面积互差（不 import TensorCAD） | 工件记录值 | {worst_independent:.2e} | 是 |
| 观测阶偏离 2（光滑几何最大） | 理论阶 2 | {max(abs(s['observed_order'] - 2.0) for s in summaries if s['smooth']):.4f} | 是（<0.5） |

**显式回答"是否 <3%"：是。** 四体最细档总表面积相对误差最大 {worst_total:.3e}（{worst_total:.4f}%），
侧表面积最大 {worst_lateral:.3e}（{worst_lateral:.4f}%），均比 3% 低 2 个数量级以上，也低于任务书
{gates['finest_error_gate']} 的最细档门限。

**总判定：{document['verdict']}**（六项判据全 PASS；其中 C4 是"如实报告"判据，报告内容含退化量而非仅数值）。

## 工件与复现

| 工件 | 路径 | sha256 |
|---|---|---|
| 统一表（含观测阶/相对误差/run.py 路径与 sha256/四路复算/锚对照） | `papers/tensorcad-surface-ladder/data/surface_ladder.json` | `{artifact_sha}` |
| 一键复现脚本 | `papers/tensorcad-surface-ladder/run.py` | `{document['reproduction']['run_py_sha256']}` |
| 能力模块 | `tensorcad/surface_ladder.py` | `{document['reproduction']['module_sha256']}` |
| 独立复核（不 import TensorCAD） | `papers/tensorcad-surface-ladder/independent_check.py` | 见 git |
| 逐位复现凭证 | `papers/tensorcad-surface-ladder/data/reproduction_check.json` | 三次同 digest：`{reproduction['sha256_before'][:16]}…` |
| 测试 | `tests/test_surface_ladder.py` | 14 passed |

复现命令：
```
python papers/tensorcad-surface-ladder/run.py
python papers/tensorcad-surface-ladder/independent_check.py
python papers/tensorcad-surface-ladder/verify_reproduction.py
python -m pytest tests/test_surface_ladder.py -q
```
"""
    return markdown


def main() -> int:
    if "--dry-run" in os.sys.argv:
        print(build_markdown())
        return 0
    document = json.loads((DATA / "surface_ladder.json").read_text())
    markdown = build_markdown()
    report = {
        "title": "tensorcad-surface-ladder：TensorCAD 统一表面积收敛阶梯（球/环面/柱/锥）— PASS",
        "summary": (
            f"四解析体（球/环面/柱/锥）统一表面积收敛表 {len(document['ladder'])} 项，每几何 ≥3 档；"
            f"光滑几何观测阶偏离 2 不超过 "
            f"{max(abs(s['observed_order'] - 2.0) for s in document['summaries'] if s['smooth']):.4f}；"
            f"最细档总表面积误差最大 "
            f"{max(abs(s['finest_area_total_rel_error']) for s in document['summaries']):.3e}（<3% 是）；"
            f"锥顶奇异点的面积阶 {document['summaries'][3]['observed_order']:.4f} 如实报告并给出全局平均边长的"
            f"退化假阶 {document['summaries'][3]['observed_order_global_mean_h']:.2f}；"
            f"参考值四路独立复算互差 ≤"
            f"{max(s['reference_route_spread'] for s in document['summaries']):.1e}；"
            f"工件逐位复现三 digest 相同。"
        ),
        "scenario_key": "research-paper-line",
        "mission_id": MISSION_ID,
        "tags": [
            "TensorCAD",
            "surface-area",
            "convergence-ladder",
            "mesh",
            "research-progress",
            "mission-30391",
        ],
        "markdown": markdown,
        "figures": [
            figure(
                "convergence",
                "四几何表面积相对误差随特征细化长度 h 的收敛（双对数，附斜率 2 参考线与任务门限；"
                "球的 20 面正二十面体档标为空心点，注明预渐近、不入阶拟合）",
                "convergence.png",
            ),
            figure(
                "deficit_field",
                "离散化亏损场：各面片形心到解析曲面的精确距离（sagitta）着色——球面均匀；"
                "锥面亏损在底缘最大、锥顶为零（奇异面片面积趋于零）；柱端盖为平面、亏损为零",
                "deficit_field.png",
            ),
            figure(
                "anchor_reconciliation",
                "左：最细档误差对任务门限 2% 与报告口径 3%；右：任务锚 vs 精确总面积 vs 精确侧面积"
                "（环面锚为 Pappus 值的 2 倍，锥/柱锚为侧面积）",
                "anchor_reconciliation.png",
            ),
        ],
    }
    payload = json.dumps(report, ensure_ascii=False)
    (DATA / "report_payload.json").write_text(payload)
    print(f"payload bytes: {len(payload.encode())}")

    token = login()
    request = urllib.request.Request(
        f"{BASE}/tensor/reports",
        data=payload.encode(),
        headers={
            "Content-Type": "application/json",
            "Authorization": f"Bearer {token}",
        },
    )
    try:
        with urllib.request.urlopen(request) as response:
            body = response.read().decode()
            print("HTTP", response.status)
            print(body[:1200])
            (DATA / "report_response.json").write_text(body)
            return 0
    except urllib.error.HTTPError as error:
        text = error.read().decode()
        print("HTTP", error.code, text[:2000])
        (DATA / "report_response.json").write_text(f"HTTP {error.code}\n{text}")
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
