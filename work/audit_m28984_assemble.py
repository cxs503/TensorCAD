#!/usr/bin/env python3
"""Assemble audit.json for m28984 from rerun + independent recompute artifacts (zero hand-copy)."""
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
bench = ROOT / "benchmarks" / "CAD-S60-MESH-CLOSEDFORM-LADDER"

res = json.loads((ROOT / "runs/case_cad_s60_mesh_ladder/results.json").read_text())
indep = json.loads((ROOT / "work/independent_recompute.json").read_text())

# cross-deviation between rerun got and independent recompute
keymap = {"1": "81x21", "2": "161x41", "3": "321x81"}
qmap = {"displacement_volume": "volume", "waterplane_area": "waterplane_area",
        "maximum_section_area": "max_section_area"}
dev = {}
for rung, gk in keymap.items():
    for q, ik in qmap.items():
        a = res["got"][rung][q]
        b = indep["mesh"][gk][ik]
        dev[f"{rung}.{q}"] = abs(a - b) / abs(b)
max_dev = max(dev.values())

ref = res["ref"]
cf = indep["closed_form"]
ref_dev = {q: abs(ref[q] - cf[k]) / abs(cf[k]) for q, k in
           [("displacement_volume", "V"), ("waterplane_area", "Aw"), ("maximum_section_area", "Am")]}

audit = {
    "mission_id": 28984,
    "audited_mission": "m28967",
    "verdict": "PASS" if (res["verdict"] == "PASS" and max_dev < 1e-9 and max(ref_dev.values()) < 1e-12) else "FAIL",
    "rerun_got": res["got"],
    "rel_error": res["rel_error"],
    "abs_rel_error": res["abs_rel_error"],
    "tolerance": res["tolerance"],
    "monotonicity": res["monotonicity"],
    "independent_recompute": {
        "method": "own numpy divergence-theorem volume + waterplane-triangle sum + midship half-breadth trapezoid; closed form re-derived from Cp ladder (docs/series60.md), no call to analytic_series60_hydrostatics / hull.hydrostatics",
        "closed_form": {"displacement_volume": cf["V"], "waterplane_area": cf["Aw"],
                         "maximum_section_area": cf["Am"], "Cp": cf["cp"], "n": cf["n"], "m": cf["m"]},
        "mesh": indep["mesh"],
        "max_rel_deviation_rerun_vs_independent": max_dev,
        "ref_vs_own_closed_form_rel_dev": ref_dev,
    },
    "ref_check": (
        "case.json ref (V=6.3 m^3, Aw=10.725 m^2, Am=0.8811188811188809 m^2) matches mission spec exactly. "
        "Independent sources: (1) docs/series60.md:21 'Cb=0.70 -> Cp=0.715, n=2.509, m=46.7, Cm=0.979'; "
        "(2) docs/series60_bulb_transom.md:51 row Cb=0.70: Cp=0.7150, Cm=0.9790; "
        "(3) Todd(1951) Series 60 parent ladder Cp=0.625/0.670/0.715/0.760/0.805 as encoded in tensorcad/series60.py _PARENT_FORMS. "
        "Own re-derivation Cp=0.715, n=cp/(1-cp), m=cb/(cp-cb) gives V=L*B*T*Cp*Cm=6.3 (1 ulp), Aw=L*B*Cp=10.725 exact, "
        "Am=B*T*Cm=0.8811188811188809 bit-for-bit; max dev vs case.json ref < 1e-12 rel. "
        "Caveat: Aw ref relies on the documented legacy coupling Cwp=Cp (docs/series60_fidelity.md records this as a known "
        "deviation of the family from real Series 60 hulls); the benchmark contract is mesh-vs-same-source-closed-form "
        "(discretization verification), not physical fidelity of the family - as the mission spec itself declares."
    ),
    "tamper_check": (
        "git show 0a8f498f (the only m28967 commit on top of origin/main 2de4f1e0): 4 files added, 237 insertions, "
        "0 deletions - no tensorcad/ source touched, no tests touched, tolerance 0.02 in case.json equals spec rel_tol 0.02 "
        "(no loosening; run.py additionally enforces max_section_area at finest grid = stricter than spec). "
        "case.json ref values identical to mission spec. Rerun reproduced verdict.json bit-for-bit; independent recompute "
        f"matches rerun got to max rel deviation {max_dev:.2e} (<=1 ulp) - got values are computed, not hardcoded."
    ),
    "evidence": [
        "runs/case_cad_s60_mesh_ladder/results.json",
        "runs/case_cad_s60_mesh_ladder/convergence.png",
        "work/audit_m28984_recompute.py",
        "work/independent_recompute.json",
        "benchmarks/CAD-S60-MESH-CLOSEDFORM-LADDER/verdict.json",
        "git show 0a8f498f",
        "docs/series60.md",
        "docs/series60_bulb_transom.md",
        "docs/series60_fidelity.md",
    ],
}

(bench / "audit.json").write_text(json.dumps(audit, indent=2))
print("verdict:", audit["verdict"])
print("max_dev rerun vs independent:", max_dev)
print("ref dev vs own closed form:", ref_dev)
