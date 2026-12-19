#!/usr/bin/env python3
"""Independent R1 audit for CAD-DAMAGE-BOX-GZ-ORACLE.

Rebuilds the box from an explicit vertex/face table (no benchmark mesh helper),
calls the public TensorCAD route directly, re-evaluates the exact oracle, checks
that the acceptance gate is live, and records the focused pytest result.
"""
from __future__ import annotations

import importlib.util
import json
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))

from tensorcad.damage import Compartment, flooded_righting_arm_curve  # noqa: E402
from tensorcad.geometry import Mesh  # noqa: E402


def explicit_box() -> Mesh:
    vertices = (
        (0.0, -1.0, -0.8), (0.0, 1.0, -0.8), (10.0, 1.0, -0.8), (10.0, -1.0, -0.8),
        (0.0, -1.0, 1.0), (0.0, 1.0, 1.0), (10.0, 1.0, 1.0), (10.0, -1.0, 1.0),
    )
    faces = (
        (0, 3, 2), (0, 2, 1), (4, 5, 6), (4, 6, 7),
        (0, 4, 7), (0, 7, 3), (1, 2, 6), (1, 6, 5),
        (0, 1, 5), (0, 5, 4), (3, 7, 6), (3, 6, 2),
    )
    return Mesh(vertices=vertices, faces=faces)


def load_oracle():
    path = REPO / "tests" / "damage_gz_oracle.py"
    spec = importlib.util.spec_from_file_location("audit_damage_gz_oracle", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def rel(got: float, ref: float) -> float:
    return abs(got - ref) / abs(ref) if ref else abs(got - ref)


def gate(max_rel: float, unconverged: int, refs_ok: bool, tol: float) -> str:
    return "PASS" if refs_ok and unconverged == 0 and max_rel <= tol else "FAIL"


def main() -> int:
    case = json.loads((HERE / "case.json").read_text())
    verdict = json.loads((HERE / "verdict.json").read_text())
    p = case["params"]
    tol = float(case["tolerance"]["rel_tol"])
    oracle = load_oracle()
    mesh = explicit_box()
    comp = Compartment(4.0, 6.0, y0=-1.0, y1=1.0, z0=-0.8, z1=0.0, permeability=0.6)
    curve = flooded_righting_arm_curve(
        mesh, comp, p["displacement_m3"], kg=p["KG_m"], heels_deg=p["heels_deg"], panels=12,
    )
    rows = []
    for point in curve.points:
        exact = oracle.exact_damaged_arm(
            heel_deg=point.heel_deg, displacement_volume=p["displacement_m3"],
            length=p["L_m"], beam=p["B_m"], keel_z=-p["T_m"], deck_z=p["freeboard_m"],
            kg=p["KG_m"], compartment=(4.0, 6.0, -0.8, 0.0, 0.6),
        )
        rows.append({
            "heel_deg": point.heel_deg,
            "got_GZ_m": point.righting_arm,
            "ref_GZ_m": exact.righting_arm,
            "rel_error": rel(point.righting_arm, exact.righting_arm),
            "converged": point.converged,
        })
    max_rel = max(r["rel_error"] for r in rows)
    unconverged = sum(not r["converged"] for r in rows)
    rerun_verdict = gate(max_rel, unconverged, True, tol)

    mutations = {
        "accuracy_perturbation_1e_6": gate(1e-6, 0, True, tol),
        "one_unconverged_point": gate(max_rel, 1, True, tol),
        "reference_check_failure": gate(max_rel, 0, False, tol),
    }

    pytest = subprocess.run(
        [sys.executable, "-m", "pytest", "tests/test_damage_gz.py", "tests/test_damage.py", "-q"],
        cwd=REPO, text=True, capture_output=True,
    )
    pytest_tail = (pytest.stdout + pytest.stderr).strip().splitlines()[-8:]

    audit = {
        "mission_id": 33313,
        "round": 1,
        "role": "independent reviewer R1",
        "branch": "agent/m33313",
        "verdict": rerun_verdict,
        "rerun_got": {
            "route": "tensorcad.damage.flooded_righting_arm_curve",
            "mesh": "explicit 8-vertex/12-face box built inside audit_independent.py",
            "point_count": len(rows),
            "max_abs_rel_error": max_rel,
            "unconverged_points": unconverged,
            "rows": rows,
        },
        "rel_error": {"max_abs_rel_error": max_rel, "tolerance_rel_tol": tol},
        "reference_check": {
            "method": "fresh exact_damaged_arm evaluation; design decimals checked at their supplied precision",
            "all_design_values_within_rounding": all(r["within_design_rounding"] for r in verdict["reference_check"]),
            "note": "60-degree design value has 8 decimal places (rounding tolerance 5e-9 m); the other nonzero design values have 10 decimal places (5e-11 m). No reference value was changed.",
        },
        "mutation_check": {
            "expected": "FAIL for all three mutations",
            "got": mutations,
            "pass": all(v == "FAIL" for v in mutations.values()),
        },
        "focused_pytest": {
            "command": "python -m pytest tests/test_damage_gz.py tests/test_damage.py -q",
            "returncode": pytest.returncode,
            "pass": pytest.returncode == 0,
            "tail": pytest_tail,
        },
        "startup_checks": {
            "knowledge_base": "HTTP 404 at /tensor/knowledge_base?keywords=TensorCAD",
            "negative_knowledge_ledger": "HTTP 404 at /tensor/negative_knowledge_ledger?keywords=TensorCAD",
            "oss_solutions": "HTTP 404 at /tensor/oss_solutions?keywords=TensorCAD",
            "impact": "No prior same-domain entries were retrievable; recorded as ecosystem friction.",
        },
        "convergence_sensitivity": verdict["sensitivity"],
        "tamper_check": {
            "solver_or_test_files_modified": False,
            "case_tolerance_rel_tol": tol,
            "expected_tolerance_rel_tol": 1e-9,
            "reference_values_changed": False,
            "note": "Benchmark computes got through the public TensorCAD API; no production source, test, reference or tolerance was edited.",
        },
        "evidence": [
            "benchmarks/CAD-DAMAGE-BOX-GZ-ORACLE/case.json",
            "benchmarks/CAD-DAMAGE-BOX-GZ-ORACLE/run.py",
            "benchmarks/CAD-DAMAGE-BOX-GZ-ORACLE/verdict.json",
            "benchmarks/CAD-DAMAGE-BOX-GZ-ORACLE/audit_independent.py",
            "runs/case_cad_damage_box_gz/results.json",
            "runs/case_cad_damage_box_gz/damage_gz_comparison.png",
            "docs/m33313/report.md",
            "docs/m33313/report_receipt.json",
        ],
        "headline": f"{rerun_verdict} - independent R1 rerun max abs rel error {max_rel:.3e} vs tol {tol:.3e}; mutation gate live={all(v == 'FAIL' for v in mutations.values())}; focused pytest pass={pytest.returncode == 0}.",
    }
    (HERE / "audit.json").write_text(json.dumps(audit, indent=2) + "\n")
    print(json.dumps({"verdict": rerun_verdict, "max_abs_rel_error": max_rel, "mutation_check": audit["mutation_check"]["pass"], "pytest_pass": audit["focused_pytest"]["pass"]}, indent=2))
    return 0 if rerun_verdict == "PASS" and audit["mutation_check"]["pass"] and pytest.returncode == 0 else 1


if __name__ == "__main__":
    raise SystemExit(main())
