#!/usr/bin/env python3
"""m29743 零手抄反向校验。

两道门：
  G1  manifest 每一项数值可从其声明来源**独立复算**且相等
      （result.json 字段 / benchmark 常量 / live 现场复核 / 证据报告 #26904 文本 / 派生式）。
  G2  report.md 中**不存在** manifest 之外的数值字面量：
      先掩蔽全部 identifier token，再扫描剩余数字字面量，
      每个字面量必须是某个 manifest 数值按声明格式渲染结果的子串（或反之）。
全过 → exit 0；任一失败 → 打印违例并 exit 1。
"""
from __future__ import annotations

import json
import math
import re
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO / "benchmarks" / "verified" / "mesh_format_matrix"))

import run_benchmark as rb  # noqa: E402

result = json.loads((REPO / "docs" / "m29686" / "result.json").read_text())
evidence = json.loads((HERE / "evidence_report_26904.json").read_text())
manifest = json.loads((HERE / "numbers_manifest.json").read_text())
report = (HERE / "report.md").read_text()

assert evidence["id"] == 26904
FLOAT64 = ["obj", "vtk", "su2", "cgns", "gmsh"]
cells = result["cells"]
by_body = {}
for c in cells:
    by_body.setdefault(c["body"], []).append(c)

fails: list[str] = []


def close(a: float, b: float) -> bool:
    return math.isclose(a, b, rel_tol=1e-12, abs_tol=1e-15)


def resolve(source: str, field: str):
    """从声明来源独立复算 manifest 条目。"""
    if source == "result.json":
        node = result
        for part in re.findall(r"([A-Za-z_*][\w*]*|\[[^\]]+\])", field):
            if part.startswith("["):
                key = part[1:-1]
                if key == "*float64":
                    vals = {c[field.split("].")[-1]] for c in cells if c["format"] in FLOAT64}
                    assert len(vals) == 1, f"float64 不一致: {vals}"
                    return vals.pop()
                if "," in key:
                    b, f = key.split(",")
                    node = next(c for c in cells if c["body"] == b and c["format"] == f)
                else:
                    node = next(c for c in cells if c["body"] == key)
            else:
                node = node[part]
        return node
    if source == "benchmark":
        if field.startswith("ANALYTIC_VOLUME."):
            return float(rb.ANALYTIC_VOLUME[field.split(".", 1)[1]])
        if field.startswith("BODIES."):
            _, body, attr = field.split(".")
            lam = next(l for name, l in rb.BODIES if name == body)
            consts = [c for c in lam.__code__.co_consts if c is not None]
            idx = {"side": 0, "radius": 0, "subdiv": 1, "R": 0, "r": 1,
                   "n_major": 2, "n_minor": 3}[attr]
            return float(consts[idx])
        return getattr(rb, field)
    if source == "live":
        if field.startswith("wc -l"):
            out = subprocess.run(["wc", "-l", str(REPO / "tensorcad" / "mesh_formats.py")],
                                 capture_output=True, text=True).stdout.split()[0]
            return float(out)
        if field == "meshio.__version__":
            import meshio
            return meshio.__version__
        raise ValueError(field)
    if source == "report#26904":
        return field  # 文本事实，G1 只校验 token 出现在证据报告中
    if source == "criterion":
        return None  # 判据为任务声明，无外部来源
    if source == "derived":
        if field.startswith("order-of-magnitude"):
            w = result["worst_volume_rel_err_vs_input"]
            return 10.0 ** math.floor(math.log10(w))
        raise ValueError(field)
    if source == "spec":
        return None  # 公开规范常量，无本地来源
    raise ValueError(source)


# ---------------------------------------------------------------- G1
for i, e in enumerate(manifest["entries"]):
    if e["fmt"] == "ident":
        tok = e["token"]
        if e["source"] == "report#26904" and tok not in evidence["markdown"]:
            fails.append(f"G1[{i}] ident {tok!r} 未出现在证据报告 #26904 markdown")
        continue
    try:
        ref = resolve(e["source"], e["field"])
    except Exception as ex:  # noqa: BLE001
        fails.append(f"G1[{i}] {e['source']}:{e['field']} 复算异常 {ex}")
        continue
    if ref is None:
        continue
    if not close(float(ref), e["value"]):
        fails.append(f"G1[{i}] {e['source']}:{e['field']} 复算={ref!r} != manifest={e['value']!r}")

# ---------------------------------------------------------------- G2
text = report
idents = [e["token"] for e in manifest["entries"] if e["fmt"] == "ident"]
for tok in sorted(set(idents), key=len, reverse=True):
    if len(tok) >= 3:
        text = text.replace(tok, "\u27e8ID\u27e9")          # 长 token：子串掩蔽（最长优先）
    else:
        text = re.sub(r"(?<![\w.])" + re.escape(tok) + r"(?![\w.])",
                      "\u27e8ID\u27e9", text)               # 短 token：词边界掩蔽

expected = set()
for e in manifest["entries"]:
    if e["fmt"] != "ident":
        expected.add(e["fmt"].format(e["value"]))

lit_re = re.compile(r"\d+(?:\.\d+)?(?:[eE][+-]?\d+)?")
seen_bad: list[str] = []
for m in lit_re.finditer(text):
    lit = m.group(0)
    if not any(lit in exp for exp in expected):
        seen_bad.append(lit)

if seen_bad:
    fails.append("G2 manifest 之外的数值字面量: " + ", ".join(sorted(set(seen_bad))))

# ---------------------------------------------------------------- 汇总
print(f"manifest entries: {len(manifest['entries'])} (numeric {sum(1 for e in manifest['entries'] if e['fmt'] != 'ident')}, ident {sum(1 for e in manifest['entries'] if e['fmt'] == 'ident')})")
print(f"numeric literals scanned in report.md: {len(list(lit_re.finditer(text)))}")
if fails:
    print("FAIL:")
    for f in fails:
        print("  -", f)
    sys.exit(1)
print("PASS: G1 全部 manifest 数值可从来源复算；G2 报告内无 manifest 之外的数值字面量（零手抄成立）")
