#!/usr/bin/env python3
"""Build the required audit.json from machine-readable audit evidence."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
DOC = ROOT / "docs" / "m33237"
BENCH = ROOT / "benchmarks" / "CAD-CONICAL-SHELL-AREA"

ind = json.loads((DOC / "independent_recompute.json").read_text())
tamper = json.loads((DOC / "tamper_check.json").read_text())
rerun = json.loads((DOC / "rerun_results.json").read_text())
source = json.loads((DOC / "ref_source_mathworld.json").read_text())

ref = ind["ref_check"]["value"]
got = ind["rerun_got"]["lateral_surface_area"]
rel = ind["rel_error"]["lateral_surface_area"]
tol = ind["tolerance"]["rel_tol"]

evidence = [
    "docs/m33237/rerun_results.json",
    "docs/m33237/rerun_stdout.json",
    "docs/m33237/rerun_stderr.txt",
    "docs/m33237/rerun_exit_code.txt",
    "docs/m33237/independent_recompute.py",
    "docs/m33237/independent_recompute.json",
    "docs/m33237/ref_source_mathworld.json",
    "docs/m33237/tamper_check.json",
    "docs/m33237/three_checks.json",
    "docs/m33237/subject_case.json",
    "docs/m33237/subject_verdict_m33228.json",
    "docs/m33237/convergence.png",
]

audit = {
    "mission_id": 33237,
    "verdict": ind["verdict"],
    "headline": f"{ind['verdict']} — independent replay and scalar recomputation reproduce lateral area {got:.15g} m^2; relative error {rel:+.6e} is within {tol:g}.",
    "reviewed_commit": tamper["reviewed_subject_commit"],
    "audit_merge_head": tamper["audit_merge_head"],
    "rerun": {
        "command": rerun["repro_cmd"],
        "exit_code": int((DOC / "rerun_exit_code.txt").read_text().strip()),
        "subject_verdict": rerun["verdict"],
        "config_modified_by_auditor": False,
    },
    "rerun_got": ind["rerun_got"],
    "rel_error": ind["rel_error"],
    "ref_check": (
        f"MathWorld 'Conical Frustum' equations (1)-(3), {source['url']} "
        f"(HTTP {source['http_status']}, accessed {source['accessed_utc']}, HTML SHA-256 "
        f"{source['html_sha256']}) give s=sqrt((R-r)^2+h^2) and A=pi*(R+r)*s. "
        f"For R=1 m, r=0.5 m, h=1 m this independently evaluates to {ref:.15g} m^2. "
        f"The ticket value 5.263789084341391 m^2 is inconsistent with the ticket's own "
        f"slant height and has relative error {ind['ref_check']['ticket_design_value_rel_error']:.6e}; "
        f"the subject's documented correction to {ref:.15g} m^2 is therefore accepted. "
        f"The case locator title 'Circular Conical Frustum' is not the exact MathWorld page title, "
        f"but the equation content matches."
    ),
    "tamper_check": (
        f"Focused git diff main...HEAD adds only case.json, run.py and verdict.json for this benchmark. "
        f"The ticket parameters, grid, convergence ladder, suggested command and rel_tol=0.02 are unchanged. "
        f"The reference value was changed from the ticket, but the change is explicitly documented and "
        f"independently confirmed by MathWorld; it is classified as a justified reference correction, not tampering. "
        f"History after the initial benchmark commit changes only figure rendering/DPI. "
        f"got_lateral is computed by triangle_area from mesh points/faces, and rel_error/pass_gate are computed from it; "
        f"no hardcoded got, tolerance loosening, or test edit was found."
    ),
    "evidence": evidence,
    "evidence_sha256": {
        p: hashlib.sha256((ROOT / p).read_bytes()).hexdigest()
        for p in evidence
        if (ROOT / p).is_file()
    },
    "independence_limitations": [
        "The audit shares the repository object library and reruns the subject command once, but the numerical cross-check uses a separate scalar implementation with no TensorCAD or subject-runner imports.",
        "No OpenCASCADE/Gmsh B-rep mesh was generated; the independent check reconstructs the specified triangle topology rather than validating a second geometry kernel.",
        "The subject worktree /root/tp-agent/work/m33228 was not modified.",
    ],
    "scope_and_checks": [
        "Exact repro_cmd replay with exit-code and raw stdout/stderr capture.",
        "Independent scalar mesh reconstruction, triangle-area summation, reference evaluation, relative-error calculation and convergence-order calculation.",
        "Independent retrieval of the MathWorld source page and formula/hash capture.",
        "Focused diff/history review for reference, tolerance, test and hardcoding tampering.",
    ],
    "findings": [
        {
            "severity": "info",
            "title": "Documented reference correction is valid",
            "evidence": "docs/m33237/independent_recompute.json and docs/m33237/ref_source_mathworld.json",
            "impact": "No blocking impact; the corrected reference matches the independent source formula.",
        },
        {
            "severity": "low",
            "title": "MathWorld locator title is imprecise",
            "evidence": "case.json says 'Circular Conical Frustum'; accessible page title is 'Conical Frustum'.",
            "impact": "Metadata only; equation content matches. Recommend correcting the locator in a future maintenance change.",
        },
        {
            "severity": "low",
            "title": "Runner overwrites tracked verdict.json during replay",
            "evidence": "run.py writes bench_dir/verdict.json; the audit restored the subject copy after capturing rerun_results.json.",
            "impact": "Non-blocking for this fixed-case audit, but a side effect that can dirty a worktree.",
        },
    ],
    "checks_not_run": ind["checks_not_run"],
    "disposition": "PASS / approve with non-blocking notes",
}

(BENCH / "audit.json").write_text(json.dumps(audit, indent=2, ensure_ascii=False) + "\n")
print(json.dumps(audit, indent=2, ensure_ascii=False))
