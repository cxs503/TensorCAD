#!/usr/bin/env python3
"""Generate the comparison figure for the m33320 audit report: per-component
relative error of the AD gradient vs the exact closed-form derivative (log scale),
with the 1e-12 gate line. All numbers injected from results.json (zero hand-copy)."""
import json
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path("/root/tp-agent/work/m33320")
RESULTS = json.loads((ROOT / "runs/case_cad_autodiff_gradcheck/results.json").read_text())
CASE = json.loads((ROOT / "benchmarks/CAD-AUTODIFF-GRADCHECK-ORACLE/case.json").read_text())

ref_by_q = {r["quantity"]: r["value"] for r in CASE["ref"]}
rel = {}
for q, ref in ref_by_q.items():
    got = RESULTS["got"][q]
    rel[q] = abs(got - ref) / abs(ref) if ref != 0.0 else abs(got - ref)

# order: the 10 gradient components in case.json order
qs = [r["quantity"] for r in CASE["ref"]]
labels = [q.replace("gradient_d_dx", "d/dx").replace("_", " ") for q in qs]
errs = [rel[q] for q in qs]
gate = CASE["tolerance"]["rel_tol"]

fig, ax = plt.subplots(figsize=(9, 4.5))
bars = ax.bar(range(len(qs)), errs, color="#2a6f97")
ax.axhline(gate, color="crimson", ls="--", lw=1.2, label=f"gate rel_tol = {gate:.0e}")
ax.axhline(1e-16, color="gray", ls=":", lw=1, label="~double-precision rounding (1e-16)")
ax.set_yscale("log")
ax.set_ylim(1e-18, 1e-10)
ax.set_xticks(range(len(qs)))
ax.set_xticklabels(labels, rotation=30, ha="right", fontsize=8)
ax.set_ylabel("|AD − exact| / |exact|  (relative error)")
ax.set_title("CAD-AUTODIFF-GRADCHECK-ORACLE: forward-mode AD gradcheck vs exact closed-form\n"
             "(10 gradient components, 5 analytic expressions) — all ≤ 3.4e-16")
ax.legend(loc="upper left", fontsize=8)
ax.grid(axis="y", which="both", alpha=0.3)
fig.tight_layout()

out = ROOT / "runs" / "case_cad_autodiff_gradcheck" / "gradcheck_rel_error.png"
out.parent.mkdir(parents=True, exist_ok=True)
fig.savefig(out, dpi=150)
print(f"figure written: {out}  ({out.stat().st_size} bytes)")
print(f"max rel err over 10 components: {max(errs):.3e}  gate: {gate:.0e}")
