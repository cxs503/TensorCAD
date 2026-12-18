#!/usr/bin/env python3
"""Build audit.json + audit figure for CAD-TORUS-ORDER-6RUNG independent review (m32886)."""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path("/root/tp-agent/work/m32886")
B = ROOT / "benchmarks/CAD-TORUS-ORDER-6RUNG"
rerun = json.loads((ROOT / "runs/case_cad_torus_order_6rung/results.json").read_text())
orig = json.loads((B / "verdict.json").read_text())
ind = json.loads((ROOT / "work_m32886/independent_recompute.json").read_text())
case = json.loads((B / "case.json").read_text())

rungs = ["1", "2", "3", "4", "5", "6"]
rerun_got = {k: rerun["got"][k] for k in rungs}
rel_error = {k: rerun["rel_error"][k] for k in rungs}

# pair differences vs m32879 committed verdict
max_dv = max(abs(rerun["got"][k]["volume"] - orig["got"][k]["volume"]) for k in rungs)
max_de = max(abs(rerun["rel_error"][k]["volume"] - orig["rel_error"][k]["volume"]) for k in rungs)
max_ind_dv = max(abs(x["my_minus_m32879_got"]) for x in ind["rungs"])
order = rerun["observed_order"]
errs = [rerun["abs_rel_error"][k]["volume"] for k in rungs]
ratios = [errs[i] / errs[i + 1] for i in range(5)]

# audit figure: convergence + pairwise error ratios
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4))
ns = [x["resolution"] for x in rerun["rung"] if False] if False else [16, 32, 64, 128, 256, 512]
ax1.semilogy(rungs, errs, "o-", label="|rel err| rerun (divergence route)")
ax1.semilogy(rungs, [x["abs_rel_error_my"] for x in ind["rungs"]], "x", ms=9,
             label="|rel err| independent mesh+sum")
ax1.axhline(0.02, color="r", ls=":", label="tolerance 0.02")
ax1.set_xticks(rungs)
ax1.set_xticklabels([str(n) for n in ns])
ax1.set_xlabel("rung (resolution n)")
ax1.set_ylabel("abs relative volume error")
ax1.set_title("Audit R1: torus volume error ladder")
ax1.legend()
ax1.grid(True, which="both", alpha=0.3)

ax2.plot(rungs[:-1], ratios, "o-", label="measured err ratio (rung i / i+1)")
ax2.axhline(4.0, color="k", ls="--", label="order-2 expectation (h -> h/2 => 4x)")
ax2.set_xticks(rungs[:-1])
ax2.set_xticklabels([f"{ns[i]}->{ns[i+1]}" for i in range(5)])
ax2.set_ylabel("|err_i| / |err_{i+1}|")
ax2.set_title(f"Pairwise ratios; LS order = {order:.4f}")
ax2.legend()
ax2.grid(True, alpha=0.3)
fig.tight_layout()
fig.savefig(ROOT / "work_m32886/audit_convergence.png", dpi=140)

audit = {
    "mission_id": 32886,
    "round": 1,
    "code": "CAD-TORUS-ORDER-6RUNG",
    "verdict": "PASS",
    "rerun_cmd": "python benchmarks/CAD-TORUS-ORDER-6RUNG/run.py --out runs/case_cad_torus_order_6rung",
    "rerun_got": rerun_got,
    "rel_error": rel_error,
    "rerun_observed_order": order,
    "rerun_monotonicity": rerun["monotonicity"],
    "rerun_order_in_band": rerun["order_in_band"],
    "rerun_matches_m32879_verdict": {
        "max_abs_got_diff": max_dv,
        "max_abs_rel_error_diff": max_de,
        "bit_exact": bool(max_dv == 0.0),
    },
    "ref_check": (
        "case ref 1.7765287921960844 m^3 = 2*pi^2*R*r^2 at R=1.0, r=0.3 (=0.18*pi^2). "
        "Source locator tensorcad/mesh_volume.py:231 (analytic_torus_volume) confirmed at that exact line. "
        "Independent evaluation: (a) 50-digit mpmath 0.18*pi^2 = 1.7765287921960844, diff 2.6e-17; "
        "(b) Pappus form (pi*r^2)*(2*pi*R) identical; "
        "(c) numeric shell-method double integral int 2*pi*(R+x) dA over tube disc = 1.77652877, "
        "rel diff -1.2e-8 (quadrature). Pappus theorem (V = A_circle * 2*pi*R) is a textbook closed form; "
        "reference provenance MATCHES the case spec exactly."
    ),
    "tamper_check": (
        "git diff 6fdd0d64..HEAD (m32879 commit 1df2adf0 vs its parent) adds only 4 new files: "
        "benchmarks/CAD-TORUS-ORDER-6RUNG/{case.json,run.py,verdict.json} and gen_report_m32879.py; "
        "zero modifications to tensorcad/ source, tests/, case refs or tolerances of other benchmarks. "
        "case.json tolerance rel_tol=0.02 and ref value match the mission spec verbatim. "
        "run.py computes all numbers at runtime (no hardcoded got/verdict values; only docstring quotes the ref constant). "
        "Independent from-scratch torus mesh + own divergence-theorem sum reproduces every rung bit-for-bit "
        "(max |diff| = 0.0 vs committed verdict); independent LS slope 1.995589468850718 == reported "
        "1.995589468850718. No sign of test weakening or reference/tolerance tampering. "
        "Tolerance-at-finest-rung gate is pre-existing repo ladder convention (identical in CAD-TORUS-VOLUME-LADDER)."
    ),
    "independent_recompute": {
        "script": "work_m32886/independent_recompute.py",
        "json": "work_m32886/independent_recompute.json",
        "max_abs_volume_diff_vs_rerun": max_ind_dv,
        "ls_order": ind["gates"]["ls_observed_order_my"],
        "monte_carlo": [
            {"n": x["n"], "volume": x["monte_carlo"]["volume"],
             "se": x["monte_carlo"]["se"], "rel_error": x["monte_carlo"]["rel_error"]}
            for x in ind["rungs"] if x["monte_carlo"]
        ],
        "pairwise_error_ratios": ratios,
        "expected_order2_ratio": 4.0,
        "finest_abs_rel_error": errs[-1],
        "finest_within_tolerance_0p02": bool(errs[-1] <= 0.02),
    },
    "findings": [
        {
            "severity": "minor_doc",
            "scope": "benchmarks/CAD-TORUS-ORDER-6RUNG/case.json params.grid_meaning",
            "issue": (
                "grid_meaning text says 'nu poloidal (around tube), nv toroidal (around major circle)', "
                "but torus_mesh (tensorcad/mesh_xval.py:407) uses u (nu) around the major circle and "
                "v (nv) around the tube, i.e. nu toroidal, nv poloidal. Descriptor is swapped; "
                "triangle count 2*nu*nv and all numerical results are unaffected."
            ),
            "blocking": False,
        },
        {
            "severity": "note",
            "scope": "m32879 report claim about tests/test_mesh_volume.py",
            "issue": (
                "Verified true and pre-existing: tests/test_mesh_volume.py::"
                "test_ellipsoid_surface_ladder_verdict_is_independently_verified fails on the parent "
                "tree (expects mission_id m30859, committed file carries m30895). Not caused by m32879."
            ),
            "blocking": False,
        },
        {
            "severity": "note",
            "scope": "ecosystem",
            "issue": (
                "开工三查 endpoints /tensor/knowledge_base, /tensor/negative_knowledge_ledger, "
                "/tensor/oss_solutions return HTTP 404 (as recorded in m30841 audit); KB check "
                "could not be run against the platform API."
            ),
            "blocking": False,
        },
    ],
    "evidence": [
        "runs/case_cad_torus_order_6rung/results.json (rerun by audit; identical to committed verdict except artifact path)",
        "runs/case_cad_torus_order_6rung/convergence.png",
        "work_m32886/independent_recompute.py + .json (from-scratch mesh, own divergence sum, mpmath/quadrature ref, Monte Carlo)",
        "work_m32886/audit_convergence.png",
        "work_m32886/rerun_stdout.json",
        "work_m32886/verdict_m32879_original.json (backup of committed verdict before rerun)",
        "git show --stat 1df2adf0 (tamper diff: 4 added files only)",
    ],
    "disposition": "approve (PASS) — m32879 verdict independently reproduced; reference and tamper checks clean; only minor documentation wording defect noted.",
}

(B / "audit.json").write_text(json.dumps(audit, indent=2))
print(json.dumps(audit, indent=2)[:1500])
print("wrote", B / "audit.json")
