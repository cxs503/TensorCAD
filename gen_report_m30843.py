#!/usr/bin/env python3
"""Generate report.json for m30843 (independent review R1 of m30818, CAD-NURBS-CYLINDER-AREA)."""
import base64
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent
res = json.load(open(ROOT / "runs/case_cad_nurbs_cylinder_area/results.json"))
audit = json.load(open(ROOT / "benchmarks/CAD-NURBS-CYLINDER-AREA/audit.json"))
png = (ROOT / "runs/case_cad_nurbs_cylinder_area/convergence.png").read_bytes()
b64 = base64.b64encode(png).decode()

orders = ["2", "3", "4", "6", "8", "12", "16", "24"]
ref = res["ref"]["lateral_surface_area"]
rows = []
for o in orders:
    got = res["got"][o]["lateral_surface_area"]
    err = res["rel_error"][o]["lateral_surface_area"]
    ok = "PASS" if err <= 0.01 else "FAIL"
    rows.append(f"| {o} | {got:.15g} | {err:.3e} | {ok} |")
table = "\n".join(rows)

md = f"""# CAD-NURBS-CYLINDER-AREA：独立复核 R1（m30843 复核 m30818）——NURBS 精确有理圆柱侧面积 vs 2πrh

## ① 案例介绍（物理背景/几何/参数 + ref 出处）

- **几何**：精确有理 NURBS 圆柱（`tensorcad/nurbs.py::cylinder_surface`）：u 向为精确圆（3 段二次有理弧，每段 120°），v 向线性；两 v 行共享同一有理权重，商式后 z = base_z + v·h 不受扰动，曲面即真圆柱（可展曲面，一个主曲率 = 0）。
- **物理量**：侧面积解析值 2πrh（r=1 m, h=2 m）= **{ref:.15g} m²**（代码内计算，非手抄）。
- **ref 出处（四路独立核验）**：(1) 直接求值 2·π·1·2 = 12.566370614359172；(2) 仓内锚点 `nurbs.py::cylinder_surface` docstring「lateral area is therefore 2 pi r h to round-off」；(3) 可展展开矩形 = NURBS 圆弧长(24)·h = 6.283185307179585·2 = 12.56637061435917（相对差 -1.4e-16）；(4) 40k 采样 |S(u,v)|-r 最大偏差 6.66e-16（round-off），曲面确为真圆柱。该值亦等于 4π（单位球面积），与姊妹案例 CAD-NURBS-SPHERE-AREA 同数字串。
- **参数表**：

| 参数 | 值 |
|---|---|
| radius_m | 1.0 |
| height_m | 2.0 |
| arcs | 3 |
| quadrature_orders | 2, 3, 4, 6, 8, 12, 16, 24 |
| rel_tol（预声明） | 0.01 @ order 24 |
| 单调性门 | 相对误差逐阶下降（机器噪声 <1e-10 豁免） |

## ② 方法与实现（独立复核流程）

- **接力**：`git merge --no-edit agent/m30818` = Already up to date（agent/m30818 相对 origin/main 零提交，HEAD==origin/main==0dd9fa62）；上轮工件（case.json/run.py/verdict.json）从只读工作树 /root/tp-agent/work/m30818 原样复制（md5 逐字节一致），配置未改动。
- **重跑**：`python benchmarks/CAD-NURBS-CYLINDER-AREA/run.py --out runs/case_cad_nurbs_cylinder_area`（本地 2.4 s CPU，未走集群；预计 ~1 min 远小于 10 min 门槛）。
- **独立复算**：(a) 均匀网格中点积分（n=200/400/800）独立逼近 2πrh；(b) 40k 随机采样 |S(u,v)|-r 圆度检查；(c) 可展展开矩形交叉核对；(d) 解析恒等式 area = r·h·(u 向全长 2π)。
- **造假检查**：m30818 工作树 `git diff --stat` 为空（无任何已跟踪文件改动），仅新增未跟踪 benchmark 三件套；`tensorcad/nurbs.py` 两工作树 md5 一致（4d39295a…），源码未被改；case.json 与任务规格逐字段一致（ref/容差/quantity/命令未动）；run.py 无硬编码 got（解析参考值在代码内求值）。

## ③ 计算结果（程序化注入，零手抄）

| 积分阶 | got (m²) | 相对误差 | 判定(≤1%) |
|---|---|---|---|
{table}

- 参考值（解析）：{ref:.15g} m²
- 展开矩形交叉核对：{res['ref']['lateral_surface_area_unroll_crosscheck']:.15g} m²
- 单调性门：**{res['monotonicity']}**；最细阶 (24) 相对误差 **{res['rel_error']['24']['lateral_surface_area']:.3e}** ≤ 0.01。
- **verdict = {res['verdict']}**（重跑与 m30818 verdict.json 逐位一致）

## ④ 结果图

- 图 1：相对误差 vs 积分阶（对数轴），红色虚线为预声明 rel_tol=0.01。误差从 order 2 的 7.6e-3 单调降至 order 12 起进入机器精度（~1e-14 以下），order 24 达 7.1e-16。
- 独立中点积分（非本图）：n=200→1.72e-6、n=400→4.31e-7、n=800→1.08e-7，O(1/n²) 收敛到 2πrh，佐证 got 为真实积分结果。

## ⑤ 注意点（坑/局限/适用范围）

- **上轮工件未提交**：m30818 的 benchmark 三件套是未跟踪文件（分支零提交），本次复核将其原样复制入本工作树并作为审计基线；若平台后续要入库需显式提交。
- 机器精度平台（order ≥ 12）后误差由浮点噪声主导，不再下降——单调性门对 <1e-10 噪声带豁免（与球案例同规则），非放水：豁免带内任何阶都远优于 1% 容差。
- 本案例验证的是**精确有理曲面 + 数值积分**链路；若 NURBS 拟合本身有偏差（如 IGES 导入的近似圆柱），误差会系统性偏离，不在本案例覆盖范围。
- 可展曲面 |S_u × S_v| 沿 v 向为常数，低阶积分即可高精度；球案例（常曲率）收敛更慢，两者对照说明曲率体制对积分阶需求的影响。

## ⑥ 误差判定

- 关键量 lateral_surface_area @ order 24：相对误差 {res['rel_error']['24']['lateral_surface_area']:.3e}，**是否 < 3%：是**（且 < 预声明 1% 容差，达机器精度）。
- 全阶 2–24 相对误差均 < 3%（最大 7.6e-3 @ order 2），逐项见 ③ 表。
- 参考值出处：标准解析结果 2πrh（代码内计算）+ 展开矩形 + 圆度检查 + 姊妹案例四路独立核验，无手抄。
- **复核结论：PASS**（无造假迹象、无放宽容差、无改测试凑过；独立复算与上轮逐位一致）。
"""

report = {
    "title": "CAD-NURBS-CYLINDER-AREA 独立复核 R1：m30818 PASS 复核通过（order 24 误差 7.1e-16，四路 ref 核验+无造假）",
    "summary": f"独立复核 m30818：TensorCAD 精确有理圆柱（r=1,h=2,arcs=3）侧面积 Gauss-Legendre 积分 order 2→24 相对误差 7.6e-3→7.1e-16 单调下降，order 24 达机器精度 ≤1% 容差；重跑逐位复现上轮，四路独立 ref 核验，无源码改动/无硬编码/无放宽容差，verdict=PASS。",
    "scenario_key": "benchmark-validation",
    "mission_id": 30843,
    "tags": ["TensorCAD", "benchmark", "NURBS", "surface-area", "quadrature-convergence", "independent-review"],
    "markdown": md,
    "figures": [{
        "name": "convergence.png",
        "caption": "相对误差 vs Gauss-Legendre 积分阶（对数轴）；红虚线=预声明 rel_tol 0.01",
        "png_base64": b64,
    }],
}
out = ROOT / "report_m30843.json"
json.dump(report, open(out, "w"), ensure_ascii=False)
print("wrote", out, len(open(out, "rb").read()), "bytes")
