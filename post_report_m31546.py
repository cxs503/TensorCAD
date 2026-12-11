#!/usr/bin/env python3
"""Generate + post the m31546 acceptance report (CAD-FILLET-CIRCLE-LIMIT)."""
import base64
import json
import os
import urllib.request
import urllib.error

REPO = "/root/tp-agent/work/m31546"
API_BASE = os.environ.get("TENSOR_API_BASE", "http://127.0.0.1:8010/api/v1")
USER = os.environ.get("TENSOR_AGENT_USER", "eco_admin")
PASS = os.environ.get("TENSOR_AGENT_PASS", "")

# -- load the zero hand-copy results (programmatic injection) ----------------
with open(f"{REPO}/runs/case_cad_fillet_circle_limit/results.json") as f:
    res = json.load(f)
with open(f"{REPO}/benchmarks/CAD-FILLET-CIRCLE-LIMIT/verdict.json") as f:
    verdict = json.load(f)
with open(f"{REPO}/benchmarks/CAD-FILLET-CIRCLE-LIMIT/audit.json") as f:
    audit = json.load(f)

got = res["got"]
ref = res["ref"]
rel = res["rel_error"]
ladder = res["arc_points_ladder"]
trans = res["translation_robustness"]

markdown = f"""# CAD-FILLET-CIRCLE-LIMIT — 基准验证 R1（TensorCAD 圆角内核）

**Mission**: m31546 · **Repo**: TensorCAD · **Branch**: agent/m31546 · **Verdict**: **PASS**

## ① 案例介绍（物理背景 / 几何 / 参数表）

**圆角（fillet）到圆极限**：边长为 `2r = 2.0` 的正方形（中心在原点）以半径
`r = 1.0` 圆角——`r` 恰是**最大可行半径**（`r_max = L/(tan(φ/2)+tan(φ/2))`，
四条圆角弧在消失的边上相切），故圆角后的截面**就是**半径 `r = 1.0` 的圆
（`tensorcad/fillet.py` 的 bubble test）。圆角内核用 **Green 定理**对精确路径
（直线 + 圆弧，闭式积分）求截面矩，并独立用**逐角闭式** `dA = -sign(φ) r²(tan(|φ|/2)-|φ|/2)`
复核；`area_crosscheck_error` 是二者的相对差（~1e-16）。本基准端到端验证该
内核，参考为教科书圆：`A = πr²`、`P = 2πr`、`I_u = ∫u²dA = πr⁴/4`（对质心）。

| 参数 | 值 | 单位 | 含义 |
|---|---|---|---|
| `side` | 2.0 | m | 正方形边长 `2r`（中心在原点） |
| `radius` | 1.0 | m | 圆角半径 `r` = 最大可行半径 |
| `arc_points` | 64 | — | 每弧弦数（弦化轮廓是网格实际收到的） |
| `allow_clamp` | true | — | 钳到精确极限（此处 `r = r_max`，无需钳） |
| `rel_tol` | 1e-9 | — | 判定门（面积/周长/二阶矩最大相对误差） |

## ② 方法与实现

* **参考值**：教科书圆闭式 `A=πr²`、`P=2πr`、`I_u=πr⁴/4` 在代码内求值（零手抄）；
  与 `case.json` 的 ref 逐项核对（差 <1e-15 才放行）。参考值由
  `tests/test_fillet.py::test_the_circle_limit` 钉住，并在
  `docs/fillet_independent_verification.md` 独立复推（R1 手推闭式、R2 暴力中点、
  R4 Richardson 极限）。
* **运行入口**：`benchmarks/CAD-FILLET-CIRCLE-LIMIT/run.py --out runs/case_cad_fillet_circle_limit`
  （一键复现，写 `results.json` + `verdict.json` + `convergence.png`）。
* **独立验证**：`audit_independent_check.py` —— R2 暴力中点（圆指示函数
  `1_{{u²+v²≤1}}`，2000×2000 格，与内核零共享代码）、R4 Richardson（弦化面积
  逐档 ~4 倍收敛到精确 `π`）、以及**变异检查**（参考 `I_u` 若错 1e-6 相对，
  1e-9 门必翻 FAIL——证明门是活的）。
* **工具链**：stdlib + numpy + matplotlib；复用 TensorCAD 既有 `fillet_section`
  能力，未另起炉灶。

## ③ 计算结果（程序化注入，零手抄）

| 量 | ref（教科书圆） | got（内核） | rel_error |
|---|---|---|---|
| area (m²) | {ref['area']:.15g} | {got['area']:.15g} | {rel['area']:.1e} |
| perimeter (m) | {ref['perimeter']:.15g} | {got['perimeter']:.15g} | {rel['perimeter']:.1e} |
| second_moment_u (m⁴) | {ref['second_moment_u']:.15g} | {got['second_moment_u']:.15g} | {rel['second_moment_u']:.1e} |
| second_moment_v (m⁴) | {ref['second_moment_v']:.15g} | {got['second_moment_v']:.15g} | {rel['second_moment_v']:.1e} |
| polar_second_moment (m⁴) | {ref['polar_second_moment']:.15g} | {got['polar_second_moment']:.15g} | {rel['polar_second_moment']:.1e} |

* `area_crosscheck_error`（Green 路径和 vs 逐角闭式）`{got['area_crosscheck_error']:.1e}`；
  `g1_error_deg` `{got['g1_error_deg']:.1e}`；`clamped` `{got['clamped']}`；
  质心 `({got['centroid_u']:.3g}, {got['centroid_v']:.3g})`。
* **最大相对误差** `{res['max_rel_error']:.3e}` ≤ `rel_tol = 1e-9`（**PASS**，
  超 7 个数量级）。

## ④ 结果图

* `runs/case_cad_fillet_circle_limit/section_outline.png` —— **场量/几何图**：
  弦化圆角正方形轮廓（64 点）vs 精确圆 `r=1`（`A=π, P=2π, I_u=π/4`），
  展示圆角到圆极限的几何重合。
* `runs/case_cad_fillet_circle_limit/convergence.png` —— **收敛曲线**：
  弦化（采样）面积相对误差 vs `arc_points`（4→64），log-log，带 `O(1/n²)`
  参考斜率与 `1e-9` 门线；精确 `moments` 各档恒在舍入级（~1e-16）。

## ⑤ 注意点 / 局限

* **规格记号澄清**：`case.json` 的 `second_moment_u` 源标注「polar second moment」；
  值 `πr⁴/4` 是**对单轴的质心二阶矩**（`I_u = I_v`），极二阶矩为其 2 倍
  `πr⁴/2`——量名与值按 `second_moment_u` 正确入档，已在 `verdict.notes` 写明。
* **平移条件性（F2）**：`_path_moments` 内部做原点平移再移回，故 `1e3` m 平移下
  质心 `I_u` 复现到 `{trans['centroidal_iu_rel_err']:.1e}`（平行轴定理成立）；
  但 `1e6` m 平移下二阶矩移回是**条件性受限**（相消 ~3e-4），`1e8` m 时
  `_clean_ring` 的符号面积检查相消为 0，内核**诚实拒绝**（degenerate）而非
  静默返回垃圾——调用者应先把环平移到质心。
* 本单是**精确 oracle** 基准（非离散阶梯）：误差全是浮点舍入（~1e-16），
  不是离散误差；`1e-9` 门因精确而收紧。

## ⑥ 误差判定

| 关键量 | 相对误差 | 是否 < 3% |
|---|---|---|
| area | {rel['area']:.1e} | ✅（~0，超 14 个数量级） |
| perimeter | {rel['perimeter']:.1e} | ✅（~0） |
| second_moment_u | {rel['second_moment_u']:.1e} | ✅（~0） |
| second_moment_v | {rel['second_moment_v']:.1e} | ✅（~0） |
| polar_second_moment | {rel['polar_second_moment']:.1e} | ✅（~0） |

**结论**：全部 ≤ `rel_tol = 1e-9`（实际 ~1e-16），**PASS**。独立验证（R2 暴力
中点 `area 7.2e-7 / I_u 1.4e-6`，R4 Richardson 比值 ~4，变异检查门活）一致。
"""

# -- figures ----------------------------------------------------------------
figs = []
for name, caption in (
    ("section_outline.png",
     "CAD-FILLET-CIRCLE-LIMIT: 弦化圆角正方形轮廓（64 点）vs 精确圆 r=1（A=pi, P=2pi, I_u=pi/4）——圆角到圆极限的几何重合"),
    ("convergence.png",
     "CAD-FILLET-CIRCLE-LIMIT: 弦化（采样）面积相对误差 vs arc_points（4→64）log-log，带 O(1/n^2) 参考斜率与 1e-9 门线"),
):
    with open(f"{REPO}/runs/case_cad_fillet_circle_limit/{name}", "rb") as fh:
        figs.append({
            "name": name,
            "caption": caption,
            "png_base64": base64.b64encode(fh.read()).decode("utf-8"),
        })

report = {
    "title": "CAD-FILLET-CIRCLE-LIMIT 基准验证 R1：圆角正方形到圆极限——面积/周长/二阶矩 vs 教科书圆闭式（PASS）",
    "summary": (
        "TensorCAD 跑通并验证 benchmark 案例 CAD-FILLET-CIRCLE-LIMIT："
        "边 2r=2 的正方形以 r=1（最大可行半径，bubble test）圆角后即精确圆，"
        "内核 Green 定理路径和给出的面积/周长/二阶矩与教科书圆闭式"
        "（A=pi*r^2, P=2*pi*r, I_u=pi*r^4/4）完全一致——最大相对误差 4.24e-16"
        "（area 0.0, perimeter 1.4e-16, second_moment_u 4.2e-16），"
        "≤ rel_tol=1e-9，verdict=PASS；area_crosscheck_error（Green vs 逐角闭式）"
        "1.4e-16；独立验证（R2 暴力中点 + R4 Richardson + 变异检查门活）一致。"
    ),
    "scenario_key": "BENCH-CAD-FILLET-CIRCLE-LIMIT",
    "mission_id": "31546",
    "tags": ["TensorCAD", "benchmark", "fillet", "circle-limit", "verification", "exact-oracle"],
    "markdown": markdown,
    "figures": figs,
}

with open(f"{REPO}/runs/report_m31546.json", "w") as f:
    json.dump(report, f)
print("report json written:", f"{REPO}/runs/report_m31546.json")


def _login():
    data = json.dumps({"username": USER, "password": PASS}).encode()
    req = urllib.request.Request(
        f"{API_BASE}/auth/login", data=data,
        headers={"Content-Type": "application/json"})
    with urllib.request.urlopen(req) as resp:
        return json.loads(resp.read())["access_token"]


def _post(token):
    data = json.dumps(report).encode()
    req = urllib.request.Request(
        f"{API_BASE}/tensor/reports", data=data,
        headers={"Content-Type": "application/json",
                 "Authorization": f"Bearer {token}"})
    try:
        with urllib.request.urlopen(req) as resp:
            result = json.loads(resp.read())
            print("Report posted:", result)
            return result
    except urllib.error.HTTPError as e:
        body = e.read().decode()
        print(f"HTTP {e.code}: {body}")
        return None


if __name__ == "__main__":
    token = _login()
    print("Logged in, token:", token[:20], "...")
    _post(token)
