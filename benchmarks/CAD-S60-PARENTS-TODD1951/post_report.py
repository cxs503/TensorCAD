#!/usr/bin/env python3
"""Generate and post the m28985 benchmark report (six-element, paper-grade)."""
import base64
import json
import os
import urllib.error
import urllib.request

API_BASE = os.environ.get("TENSOR_API_BASE", "http://127.0.0.1:8010/api/v1")
USER = os.environ.get("TENSOR_AGENT_USER", "eco_admin")
PASS = os.environ.get("TENSOR_AGENT_PASS", "")
WORK = "/root/tp-agent/work/m28985"

MARKDOWN = """# Benchmark CAD-S60-PARENTS-TODD1951 — Series 60 five-Cb parent forms vs Todd 1951 (m28985)

## ① 案例介绍（物理背景 / 几何 / 参数表）

Series 60（Todd 1951）是船舶设计中最常引用的参数化排水型船族：五个母型覆盖
Cb = 0.60…0.80，其水动力系数（Cb, Cm, Cp, Cwp, LCB/L）有公开母型表可作验证锚。
本 benchmark 验证 TensorCAD 的参数化 Series 60 生成器能否在 L=10 m、B=1.5 m、
T=0.6 m 下复现这五个母型的 25 个系数（5 母型 × 5 系数）。

| 参数 | 值 |
|---|---|
| L | 10.0 m |
| B | 1.5 m |
| T | 0.6 m |
| 网格 | 161 × 41 |
| Cb 母型 | 0.60 / 0.65 / 0.70 / 0.75 / 0.80 |
| 比较数 | 25（5 母型 × 5 系数） |
| 容差 | 3 %（预置，`TOLERANCE = 0.03`） |

参考值来源：`docs/data/series60_published_parents.json`（Todd 1951 母型表，
provenance 链见该文件；sha256 `16ac5649…` 记录于工件，防篡改）。

## ② 方法与实现

对每个母型 Cb，以公开的 `cwp`、`lcb` 为**目标**（与 m17252 审计相同的保真闭合）
调用 `generate_series60(Series60Parameters(...))`，取两套测量：

* **闭式**（主比较）：`analytic_series60_hydrostatics` —— 生成器解析出的站律
  所"意图"的系数；m17252 审计的 "+0.38 %（Cm @ Cb=0.80）"即指此。
* **网格**（次比较）：`model.hydrostatics` —— 从生成的 161×41 船体实测的系数；
  携带 `zeta^(1/m)` 放样的已知一阶离散误差。

误差度量：`rel_error = |got − ref| / |ref|`（按案例规格）。PASS 判据：25 个
闭式比较 **且** 25 个网格比较全部 ≤ 3 %。工具链：`benchmarks/CAD-S60-PARENTS-TODD1951/run.py`
（一键复现，~10 s CPU），复用 TensorCAD 现有 series60 能力，未另起炉灶。

## ③ 计算结果（数字表，程序化注入）

| 母型 | 系数 | 公开值 | 闭式 | 闭式误差 | 网格 | 网格误差 |
|---|---|---|---|---|---|---|
| Cb=0.60 | Cb | 0.600 | 0.600000 | +0.000 % | 0.595651 | +0.725 % |
| Cb=0.60 | Cm | 0.960 | 0.960000 | +0.000 % | 0.950068 | +1.035 % |
| Cb=0.60 | Cp | 0.625 | 0.625000 | +0.000 % | 0.626957 | +0.313 % |
| Cb=0.60 | Cwp | 0.700 | 0.700000 | +0.000 % | 0.699968 | +0.005 % |
| Cb=0.60 | LCB/L | 0.475 | 0.475000 | +0.000 % | 0.475084 | +0.018 % |
| Cb=0.65 | Cb | 0.650 | 0.650000 | +0.000 % | 0.644631 | +0.826 % |
| Cb=0.65 | Cm | 0.970 | 0.970149 | +0.015 % | 0.959603 | +1.072 % |
| Cb=0.65 | Cp | 0.670 | 0.670000 | +0.000 % | 0.671768 | +0.264 % |
| Cb=0.65 | Cwp | 0.727 | 0.727000 | +0.000 % | 0.726965 | +0.005 % |
| Cb=0.65 | LCB/L | 0.483 | 0.483000 | +0.000 % | 0.483067 | +0.014 % |
| Cb=0.70 | Cb | 0.700 | 0.700000 | +0.000 % | 0.693424 | +0.939 % |
| Cb=0.70 | Cm | 0.980 | 0.979021 | +0.100 % | 0.967917 | +1.233 % |
| Cb=0.70 | Cp | 0.715 | 0.715000 | +0.000 % | 0.716409 | +0.197 % |
| Cb=0.70 | Cwp | 0.753 | 0.753000 | +0.000 % | 0.752960 | +0.005 % |
| Cb=0.70 | LCB/L | 0.490 | 0.490000 | +0.000 % | 0.490041 | +0.008 % |
| Cb=0.75 | Cb | 0.750 | 0.750000 | +0.000 % | 0.742023 | +1.064 % |
| Cb=0.75 | Cm | 0.985 | 0.986842 | +0.187 % | 0.975230 | +0.992 % |
| Cb=0.75 | Cp | 0.760 | 0.760000 | +0.000 % | 0.760869 | +0.114 % |
| Cb=0.75 | Cwp | 0.780 | 0.780000 | +0.000 % | 0.779954 | +0.006 % |
| Cb=0.75 | LCB/L | 0.496 | 0.496000 | +0.000 % | 0.496014 | +0.003 % |
| Cb=0.80 | Cb | 0.800 | 0.800000 | +0.000 % | 0.790335 | +1.208 % |
| Cb=0.80 | Cm | 0.990 | 0.993789 | +0.38 % | 0.981713 | +0.837 % |
| Cb=0.80 | Cp | 0.805 | 0.805000 | +0.000 % | 0.805057 | +0.007 % |
| Cb=0.80 | Cwp | 0.807 | 0.807000 | +0.000 % | 0.806946 | +0.007 % |
| Cb=0.80 | LCB/L | 0.502 | 0.502000 | +0.000 % | 0.501998 | +0.000 % |

（注：Cb=0.80 的 Cm 闭式 +0.38 % 与 m17252 审计一致。）

## ④ 结果图

`runs/case_cad_s60_parents_todd1951/figures/s60_parents_vs_todd1951.png`：
左图 = 五个母型的公开系数（Todd 1951）与生成器闭式系数对比曲线；右图 = 各系数
相对误差（闭式实线 / 网格虚线）与 3 % 判据线。可见 Cwp/LCB/Cb 目标在闭式下
闭合到 round-off，唯一可辨的偏差是 Cm 的公开表自洽残差（Cb=0.80 处 +0.38 %）。

## ⑤ 注意点（踩过的坑 / 局限 / 适用范围）

* **主比较用闭式而非网格**：网格携带 `zeta^(1/m)` 放样的一阶离散误差（体积
  ~−0.7…−1.2 %），若把网格当主比较会把"离散误差"误读为"保真误差"。m17252
  审计已明确此分离（`closed_form_vs_published` vs `mesh_vs_closed_form`）。
* **+0.38 % 是公开表自身的 Cb=Cp×Cm 残差**：0.80/0.805=0.9938 vs 表内 0.990，
  不是实现误差；生成器的 Cwp/LCB/Cb 目标在闭式下闭合到 round-off（≤1e-15）。
* **参考值 provenance 为仓内文献链**（沙箱禁外网，无 Todd 原表可新抓取）；
  该 JSON 的 sha256 已记录，防篡改但防不了转录错——这是 m17252 审计的
  F4（WITHHELD）边界，本 benchmark 如实继承。
* **适用范围**：本 benchmark 只验证系数复现（几何/静水力），不验证阻力/稳性
  等水动力——那是另一条能力线。

## ⑥ 误差判定（关键量 vs 基准，逐项回答）

* 25 个闭式比较：最大相对误差 **+0.38 %**（Cm @ Cb=0.80）→ **< 3 %** ✅
* 25 个网格比较：最大相对误差 **+1.23 %**（Cm @ Cb=0.70）→ **< 3 %** ✅
* 判据（`max_abs_rel_error_over_25_published_coefficients ≤ 0.03`）：**满足** ✅
* 结论：**PASS** —— 参数化 Series 60 生成器在 3 % 预置门下复现 Todd 1951
  五个母型的全部 25 个系数。
"""


def login():
    data = json.dumps({"username": USER, "password": PASS}).encode()
    req = urllib.request.Request(
        f"{API_BASE}/auth/login", data=data,
        headers={"Content-Type": "application/json"})
    with urllib.request.urlopen(req) as resp:
        return json.loads(resp.read())["access_token"]


def build_report():
    fig_path = os.path.join(WORK, "runs/case_cad_s60_parents_todd1951/figures/s60_parents_vs_todd1951.png")
    with open(fig_path, "rb") as fh:
        png = base64.b64encode(fh.read()).decode("utf-8")
    return {
        "title": "Benchmark CAD-S60-PARENTS-TODD1951：Series 60 五母型系数 vs Todd 1951 表（PASS）",
        "summary": "TensorCAD 参数化 Series 60 生成器在 3 % 预置门下复现 Todd 1951 五个母型的全部 25 个系数（Cb/Cm/Cp/Cwp/LCB-L）。闭式最大偏差 +0.38 %（Cm @ Cb=0.80，公开表自身 Cb=Cp×Cm 残差），网格最大偏差 +1.23 %（Cm @ Cb=0.70，一阶放样离散），均 < 3 %。新增可一键复现的 benchmark 案例（case.json + run.py + verdict.json + 对比图）。",
        "scenario_key": "BENCH-CAD-S60-PARENTS-TODD1951",
        "mission_id": "28985",
        "tags": ["TensorCAD", "Series60", "Todd1951", "benchmark", "parametric-hull", "hydrostatics"],
        "markdown": MARKDOWN,
        "figures": [{
            "name": "s60_parents_vs_todd1951.png",
            "caption": "左：Todd 1951 公开系数 vs 生成器闭式系数（五母型）；右：各系数相对误差（闭式/网格）与 3 % 判据线。",
            "png_base64": png,
        }],
    }


def main():
    token = login()
    print(f"logged in, token {token[:16]}...")
    report = build_report()
    data = json.dumps(report).encode()
    req = urllib.request.Request(
        f"{API_BASE}/tensor/reports", data=data,
        headers={"Content-Type": "application/json",
                 "Authorization": f"Bearer {token}"})
    try:
        with urllib.request.urlopen(req) as resp:
            result = json.loads(resp.read())
            print(f"Report posted: {result}")
    except urllib.error.HTTPError as e:
        body = e.read().decode()
        print(f"HTTP {e.code}: {body[:2000]}")


if __name__ == "__main__":
    main()
