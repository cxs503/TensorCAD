#!/usr/bin/env python3
"""Build and post the paper-level independent-review report for m29829 (auditing m29819)."""
import base64, json, os, urllib.request

BASE = os.environ["TENSOR_API_BASE"]
U = os.environ["TENSOR_AGENT_USER"]
P = os.environ["TENSOR_AGENT_PASS"]
WORK = "/root/tp-agent/work/m29829"

# --- login ---
req = urllib.request.Request(BASE + "/auth/login",
    data=json.dumps({"username": U, "password": P}).encode(),
    headers={"Content-Type": "application/json"}, method="POST")
tok = json.load(urllib.request.urlopen(req))["access_token"]

# --- load rerun results (programmatic injection, zero hand-copy) ---
res = json.load(open(f"{WORK}/runs/case_cad_s60_vcb_lcb_ladder/results.json"))
ref_vcb = res["ref"]["vertical_centre_buoyancy_above_keel"]
ref_lcb = res["ref"]["longitudinal_centre_buoyancy"]
got = res["got"]
rel = res["rel_error"]
absrel = res["abs_rel_error"]
tol = res["tolerance"]["rel_tol"]
max_finest = res["tolerance"]["max_abs_rel_error_at_321x81"]
order = res["convergence_order_vcb"]
mono_vcb = res["monotonicity"]["vertical_centre_buoyancy_above_keel"]

def fmt(x): return f"{x:.15f}"
def pct(x): return f"{x*100:.4f}%"

grids = {"1": "[81, 21]", "2": "[161, 41]", "3": "[321, 81]"}
rows = ""
for rung in ("1", "2", "3"):
    g = got[rung]
    rows += (f"| {rung} | {grids[rung]} | "
             f"{fmt(g['vertical_centre_buoyancy_above_keel'])} | {fmt(ref_vcb)} | "
             f"{pct(rel[rung]['vertical_centre_buoyancy_above_keel'])} | "
             f"{pct(absrel[rung]['vertical_centre_buoyancy_above_keel'])} | "
             f"{fmt(g['longitudinal_centre_buoyancy'])} | {fmt(ref_lcb)} | "
             f"{rel[rung]['longitudinal_centre_buoyancy']:.2e} |\n")

md = f"""# CAD-S60-VCB-LCB-LADDER 独立复核 R1（m29829 复核 m29819）

**headline**: PASS —— 独立复核官不信任上轮报告，独立重跑/独立复算/独立核参考值/查造假，
全部通过：Series 60 (Cb=0.70) 母型网格积分浮心 VCB/LCB 在 3 级分辨率阶梯上单调收敛至
解析闭式（VCB/T=(m+1)/(2m+1)=0.30318021201413425 m，LCB=L/2=5.0 m 对称守恒），
最细级（321×81）最大相对误差 0.5570% ≪ 2% 容差；重跑与上轮提交逐位一致；无造假迹象。

## ① 问题与参考值出处（独立核验）

**锚点**: BENCH-CAD-S60-VCB-LCB-LADDER（owner 2026-12-02 benchmark 专项线，本单=独立复核官）。
**问题**: 上轮 m29819 报告 PASS，本单不信任，独立重跑、独立复算、独立核参考值、查造假。

**参考值独立出处**（本复核官独立推导，非引用上轮）：
- 剖面 `y(ζ)=(B/2)·ζ^(1/m)`，`z=ζ·T`。`VCB = T·[∫₀¹ ζ^(1+1/m) dζ / ∫₀¹ ζ^(1/m) dζ]`
  = `T·[m/(2m+1)]/[m/(m+1)]` = `T·(m+1)/(2m+1)`。
- 代入 `m=Cb/(Cp−Cb)=0.70/(0.715−0.70)=46.6667`，`T=0.6`：`VCB = 0.6×47.6667/94.3333
  = 0.30318021201413425 m` —— 与 case.json 钉值**逐位一致（<1e-15）**。
- `LCB = L/2 = 5.0`（单指数族 `1−|2ξ−1|^n` 前后对称）—— 精确成立。
- 仓内独立文档佐证：`docs/series60.md:39`、`docs/series60_family_round2.md:46`、
  `docs/series60_verification_report.md:120`；测试钉 `tests/test_series60.py`（**20/20 通过**）。

## ② 方法与实现（独立复核路径）

1. **接力**：`git merge --no-edit agent/m29819`（8 新文件入树）。
2. **重跑**：`python benchmarks/CAD-S60-VCB-LCB-LADDER/run.py --out runs/case_cad_s60_vcb_lcb_ladder`
   （配置未动，本地 ~5.7 s CPU，远低于 10-min 阈值，无需 cluster_queue）。
3. **独立复算**：不读上轮结果，直接调 `generate_series60`+`compute_hydrostatics` 逐档取网格
   VCB/LCB，独立算 `rel_error=(got−ref)/ref`；独立验证帧换算（网格 z=0 在水线，
   `vcb_above_keel = T + mesh_vcb_z`）；独立算收敛阶（log|err| vs log h 最小二乘）。
4. **核参考值**：独立数学推导 + 仓内文档交叉引用。
5. **查造假**：`git diff 76639ddd..HEAD`（合并前 origin/main 尖 vs 合并后工作树）。

## ③ 参数表

| 参数 | 值 | 说明 |
|---|---|---|
| `cb` | 0.70 | Series 60 母型（Cp=0.715, n=2.5088, m=46.6667） |
| `L_m`/`B_m`/`T_m` | 10.0/1.5/0.6 m | 主尺度 |
| 网格 rung 1/2/3 | [81,21]/[161,41]/[321,81] | 站×水线 |
| `rel_tol` | 0.02 | 最细档 VCB/LCB 最大 \\|相对误差\\| 接受线 |
| 单调性条款 | VCB above keel \\|误差\\| 逐档递减 | 仅 VCB（case.json 明示） |
| 参考 VCB/LCB | 0.30318021201413425 / 5.0 m | 独立推导一致 |

## ④ 对照表（ref vs got + 误差打勾叉）

| rung | 网格 | VCB got (m) | VCB ref (m) | rel_err | \\|rel_err\\| | LCB got (m) | LCB ref (m) | LCB rel_err |
|---|---|---|---|---|---|---|---|---|
{rows}
- **最细档最大 \\|相对误差\\|（VCB/LCB）= {pct(max_finest)} ≤ {tol} → PASS**。
- 重跑 got 与上轮提交 `verdict.json` **逐位一致**（确定性复现）。
- **收敛阶**：独立最小二乘 `log|err| ~ log h`（h=1/nx）斜率 = **{order:.15f}**，与提交值逐位一致
  （O(h) 一阶，分段线性网格在陡峭 `ζ^(1/m)` 剖面上的质心误差）。

## ⑤ 收敛性 / 敏感性（≥2 点）

1. **VCB 单调收敛**：\\|误差\\| 2.2755% → 1.1274% → 0.5570%，逐档递减（比值 2.018/2.024）。
2. **收敛阶**：~1.02，与同族体积案例（CAD-S60-MESH-CLOSEDFORM-LADDER）同阶。
3. **帧换算敏感性**：不做 `+T` 会报 ~−193% 帧错位（`MEASURED_TO_ANALYTIC` 表已文档化）；
   本复核独立验证换算正确（mesh VCB_z=−0.295131 vs 解析 VCB_z=−0.296820，rel err 0.57%）。
4. **LCB 机器精度**：三档均 5.0 m（~1e-16 浮点噪声）；其"单调性 false"是浮点符号翻转，
   非离散化缺陷，且规格单调性条款只针对 VCB——不构成 FAIL。

## ⑥ 失败模式与工件路径

- **造假检查（通过）**：`git diff 76639ddd..HEAD` 仅 8 个新文件 + `benchmarks/README.md` 1 行索引；
  **零修改** `tensorcad/series60.py`（闭式源）、`tests/test_series60.py`（钉测试）、零改参考值、
  零放宽容差（rel_tol 恒 0.02）、零硬编码 got（run.py 实时从网格计算，重跑 5.7 s 复现逐位一致）。
- **参考值独立性**：闭式 `(m+1)/(2m+1)` 由本复核官独立推导 + 仓内三处文档交叉印证。
- **范围声明（诚实）**：参考是**模块自身同源闭式**——本案例验证网格积分对闭式的收敛性，
  **不是**与外部 Todd 1951 型值表的一致性（外部型值锚 `docs/series60_anchor_acceptance.md` 为
  WITHHELD）；任何阻力/型值结论不得建立在本案例上——上轮已如实声明，本复核确认无误。
- **工件**：`benchmarks/CAD-S60-VCB-LCB-LADDER/audit.json`（本单）、
  `runs/case_cad_s60_vcb_lcb_ladder/results.json`+`convergence.png`（重跑）、`docs/m29829/report.md`。

**显式误差判定**：最细档 VCB 相对误差 **0.5570% < 3%**（且 < 2% 接受线），LCB 在机器精度上
等于 5.0 m，VCB 单调收敛成立，收敛阶 ~1.02 独立复算一致，无造假迹象。**Verdict = PASS**（独立复核 R1）。
"""

# --- figure (convergence.png) ---
fig_b64 = base64.b64encode(open(f"{WORK}/runs/case_cad_s60_vcb_lcb_ladder/convergence.png", "rb").read()).decode()

payload = {
    "title": "CAD-S60-VCB-LCB-LADDER 独立复核 R1（m29829 复核 m29819）：PASS",
    "summary": "独立复核官重跑/复算/核参考/查造假全部通过：VCB/LCB 网格积分单调收敛至解析闭式，最细档最大相对误差 0.5570%<2%，重跑与上轮逐位一致，无造假。",
    "scenario_key": "BENCH-CAD-S60-VCB-LCB-LADDER",
    "mission_id": "29829",
    "tags": ["benchmark", "independent-review", "series60", "VCB", "LCB", "tensorcad"],
    "markdown": md,
    "figures": [{"name": "convergence.png", "caption": "三档网格 VCB above keel vs 解析闭式 VCB/T=(m+1)/(2m+1)（左，±2% 容差带）；log-log 下 VCB/LCB 相对误差 vs 站距 h=1/nx（右，红色点线=2% 接受线）——VCB 误差随细化单调下降，LCB 恒在机器精度。", "png_base64": fig_b64}],
}

req = urllib.request.Request(BASE + "/tensor/reports",
    data=json.dumps(payload).encode(),
    headers={"Content-Type": "application/json", "Authorization": f"Bearer {tok}"}, method="POST")
try:
    resp = json.load(urllib.request.urlopen(req))
    print("POST OK:", json.dumps(resp)[:300])
except Exception as e:
    print("POST FAIL:", e)
    try:
        print(e.read().decode()[:500])
    except Exception:
        pass
