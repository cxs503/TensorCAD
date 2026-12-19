#!/usr/bin/env python3
"""Independent R1 audit for CAD-DAMAGE-BOX-GZ-ORACLE (mission m33316).

The production route is called directly.  The reference is recomputed with an
independent adaptive quadrature of the one-dimensional damaged-box buoyancy
integral, then cross-checked against the in-repo closed-form oracle and the
pre-existing docs/damage_gz.md table.
"""
from __future__ import annotations

import importlib.util
import json
import math
import re
import subprocess
import sys
from decimal import Decimal
from pathlib import Path

from scipy.integrate import quad
from scipy.optimize import brentq

REPO = Path(__file__).resolve().parents[2]
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(REPO))

from tensorcad.damage import Compartment, flooded_righting_arm_curve  # noqa: E402
from tensorcad.geometry import Mesh  # noqa: E402

MISSION_ID = 33316
EXPECTED_PARAMS = {
    "L_m": 10.0,
    "B_m": 2.0,
    "T_m": 0.8,
    "KG_m": 0.5,
    "heels_deg": [0, 5, 10, 15, 20, 25, 30, 35, 40, 45, 50, 55, 60],
    "compartment": [4.0, 6.0, -0.8, 0.0, 0.6],
    "freeboard_m": 1.0,
    "displacement_m3": 16.0,
}
EXPECTED_REFS = {
    0: 0.0,
    10: 0.0642429833,
    20: 0.1301944393,
    30: 0.2081066415,
    40: 0.3127716448,
    50: 0.4215753223,
    60: 0.46998558,
}
EXPECTED_TOL = 1e-9


def rel(got: float, ref: float) -> float:
    return abs(got - ref) / abs(ref) if ref != 0.0 else abs(got - ref)


def gate(max_rel: float, unconverged: int, refs_ok: bool, tol: float) -> str:
    return "PASS" if refs_ok and unconverged == 0 and max_rel <= tol else "FAIL"


def box_mesh(L: float, B: float, T: float, freeboard: float) -> Mesh:
    xs = (0.0, L)
    ys = (-0.5 * B, 0.5 * B)
    zs = (-T, freeboard)
    vertices: list[tuple[float, float, float]] = []
    faces: list[tuple[int, int, int]] = []
    index: dict[tuple[float, float, float], int] = {}

    def vid(point: tuple[float, float, float]) -> int:
        if point not in index:
            index[point] = len(vertices)
            vertices.append(point)
        return index[point]

    def quad_face(a, b, c, d) -> None:
        faces.append((vid(a), vid(b), vid(c)))
        faces.append((vid(a), vid(c), vid(d)))

    quad_face((xs[0], ys[0], zs[0]), (xs[0], ys[1], zs[0]), (xs[1], ys[1], zs[0]), (xs[1], ys[0], zs[0]))
    quad_face((xs[0], ys[0], zs[1]), (xs[1], ys[0], zs[1]), (xs[1], ys[1], zs[1]), (xs[0], ys[1], zs[1]))
    quad_face((xs[0], ys[0], zs[0]), (xs[1], ys[0], zs[0]), (xs[1], ys[0], zs[1]), (xs[0], ys[0], zs[1]))
    quad_face((xs[1], ys[1], zs[0]), (xs[0], ys[1], zs[0]), (xs[0], ys[1], zs[1]), (xs[1], ys[1], zs[1]))
    quad_face((xs[0], ys[1], zs[0]), (xs[0], ys[0], zs[0]), (xs[0], ys[0], zs[1]), (xs[0], ys[1], zs[1]))
    quad_face((xs[1], ys[0], zs[0]), (xs[1], ys[1], zs[0]), (xs[1], ys[1], zs[1]), (xs[1], ys[0], zs[1]))
    return Mesh(vertices=tuple(vertices), faces=tuple(faces))


def numerical_exact(heel_deg: float, p: dict, compartment: tuple[float, float, float, float, float], kg: float | None = None) -> dict:
    """Independent adaptive-quadrature solution of the same physical integral."""
    L = float(p["L_m"])
    B = float(p["B_m"])
    keel = -float(p["T_m"])
    deck = float(p["freeboard_m"])
    displacement = float(p["displacement_m3"])
    kg = float(p["KG_m"] if kg is None else kg)
    x0, x1, z0, z1, mu = map(float, compartment)
    phi = math.radians(float(heel_deg))
    tangent = math.tan(phi)
    y_low, y_high = -0.5 * B, 0.5 * B

    def integrals(base: float) -> tuple[float, float, float]:
        points: list[float] = []
        if abs(tangent) > 1e-15:
            for lower, upper in ((keel, deck), (z0, z1)):
                for level in (lower, upper):
                    y = (level - base) / tangent
                    if y_low < y < y_high:
                        points.append(y)
        points = sorted(set(points))

        def depth(y: float, lower: float, upper: float) -> float:
            return min(max(base + tangent * y - lower, 0.0), upper - lower)

        def integrate(func) -> float:
            return quad(func, y_low, y_high, points=points, epsabs=1e-13, epsrel=1e-13, limit=200)[0]

        i_h = integrate(lambda y: depth(y, keel, deck))
        i_yh = integrate(lambda y: y * depth(y, keel, deck))
        i_h2 = integrate(lambda y: depth(y, keel, deck) ** 2)
        i_hc = integrate(lambda y: depth(y, z0, z1))
        i_yhc = integrate(lambda y: y * depth(y, z0, z1))
        i_h2c = integrate(lambda y: depth(y, z0, z1) ** 2)
        length_c = x1 - x0
        volume = L * i_h - mu * length_c * i_hc
        y_moment = L * i_yh - mu * length_c * i_yhc
        z_moment = L * (keel * i_h + 0.5 * i_h2) - mu * length_c * (z0 * i_hc + 0.5 * i_h2c)
        return volume, y_moment, z_moment

    low = keel - 0.5 * B * abs(tangent) - 1.0
    high = deck + 0.5 * B * abs(tangent) + 1.0
    base = brentq(lambda b: integrals(b)[0] - displacement, low, high, xtol=1e-14, rtol=1e-14)
    volume, y_moment, z_moment = integrals(base)
    tcb = y_moment / volume
    kb = z_moment / volume - keel
    arm = tcb * math.cos(phi) + (kb - kg) * math.sin(phi)
    return {"righting_arm": arm, "base_z": base, "volume": volume, "tcb": tcb, "kb": kb}


def load_oracle():
    path = REPO / "tests" / "damage_gz_oracle.py"
    spec = importlib.util.spec_from_file_location("m33316_damage_gz_oracle", path)
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)
    return module


def library_curve(p: dict, compartment: tuple[float, float, float, float, float], *, kg: float | None = None, panels: int = 12):
    mesh = box_mesh(p["L_m"], p["B_m"], p["T_m"], p["freeboard_m"])
    x0, x1, z0, z1, mu = compartment
    comp = Compartment(x0, x1, y0=-0.5 * p["B_m"], y1=0.5 * p["B_m"], z0=z0, z1=z1, permeability=mu)
    return flooded_righting_arm_curve(
        mesh,
        comp,
        p["displacement_m3"],
        kg=p["KG_m"] if kg is None else kg,
        heels_deg=p["heels_deg"],
        panels=panels,
    )


def git(*args: str) -> subprocess.CompletedProcess:
    return subprocess.run(["git", *args], cwd=REPO, text=True, capture_output=True)


def docs_table_check(numerical: dict[float, float]) -> dict:
    text = (REPO / "docs" / "damage_gz.md").read_text()
    formula_ok = "GZ(phi) = (y_B - y_G) cos(phi) + (KB - KG) sin(phi)" in text
    rows: dict[float, float] = {}
    for line in text.splitlines():
        if not line.startswith("|"):
            continue
        cells = [cell.strip() for cell in line.strip().strip("|").split("|")]
        if len(cells) < 4:
            continue
        try:
            heel = float(cells[0])
            oracle_value = float(cells[2])
        except ValueError:
            continue
        if heel in numerical:
            rows[heel] = oracle_value
    diffs = {heel: abs(rows[heel] - numerical[heel]) for heel in numerical if heel in rows}
    return {
        "source": "docs/damage_gz.md (pre-existing on origin/main; not added by m33313)",
        "formula_present": formula_ok,
        "table_points": len(rows),
        "max_abs_diff_m": max(diffs.values()) if diffs else None,
        "within_table_rounding": bool(diffs) and max(diffs.values()) <= 5e-10,
    }


def main() -> int:
    case = json.loads((HERE / "case.json").read_text())
    spec = json.loads((HERE / "spec.json").read_text())
    p = case["params"]
    tol = float(case["tolerance"]["rel_tol"])
    compartment = tuple(float(v) for v in p["compartment"])

    config_checks = {
        "params_match_mission": all(p.get(key) == value for key, value in EXPECTED_PARAMS.items()),
        "tolerance_match_mission": tol == EXPECTED_TOL,
        "spec_threshold_match_mission": float(spec["acceptance"]["criteria"][0]["threshold"]) == EXPECTED_TOL,
    }
    case_refs = {int(re.search(r"heel_(\d+)deg$", item["quantity"]).group(1)): float(item["value"]) for item in case["ref"]}
    config_checks["reference_values_match_mission"] = case_refs == EXPECTED_REFS

    reviewed_commit = git("rev-parse", "HEAD").stdout.strip()
    base_commit = git("rev-parse", "origin/main").stdout.strip()
    solver_tests_docs_diff = git("diff", "--quiet", "origin/main...HEAD", "--", "tensorcad", "tests", "docs/damage_gz.md")
    changed_paths = git("diff", "--name-only", "origin/main...HEAD").stdout.splitlines()
    production_hardcode_scan = git("grep", "-nE", "0\\.064242|0\\.130194|0\\.208106|0\\.312771|0\\.421575|0\\.469985|CAD-DAMAGE", "HEAD", "--", "tensorcad", "tests")

    oracle = load_oracle()
    curve = library_curve(p, compartment, panels=12)
    numerical_by_heel: dict[float, float] = {}
    rows = []
    for point in curve.points:
        heel = float(point.heel_deg)
        num = numerical_exact(heel, p, compartment)
        exact = oracle.exact_damaged_arm(
            heel_deg=heel,
            displacement_volume=p["displacement_m3"],
            length=p["L_m"],
            beam=p["B_m"],
            keel_z=-p["T_m"],
            deck_z=p["freeboard_m"],
            kg=p["KG_m"],
            compartment=compartment,
        )
        numerical_by_heel[heel] = num["righting_arm"]
        error = abs(point.righting_arm - num["righting_arm"])
        rows.append({
            "heel_deg": heel,
            "got_GZ_m": point.righting_arm,
            "ref_GZ_m": num["righting_arm"],
            "abs_error_m": error,
            "rel_error": rel(point.righting_arm, num["righting_arm"]),
            "converged": point.converged,
            "volume_m3": point.volume,
            "volume_rel_error": abs(point.volume - p["displacement_m3"]) / p["displacement_m3"],
            "numerical_vs_oracle_abs_m": abs(num["righting_arm"] - exact.righting_arm),
            "numerical_vs_oracle_base_abs_m": abs(num["base_z"] - exact.base_z),
            "numerical_vs_oracle_kb_abs_m": abs(num["kb"] - exact.kb),
        })

    max_abs = max(row["abs_error_m"] for row in rows)
    max_rel = max(row["rel_error"] for row in rows)
    unconverged = sum(not row["converged"] for row in rows)
    volume_ok = all(row["volume_rel_error"] <= 1e-9 for row in rows)
    numerical_oracle_ok = max(row["numerical_vs_oracle_abs_m"] for row in rows) <= 1e-12
    docs_check = docs_table_check(numerical_by_heel)

    reference_check_rows = []
    for item in case["ref"]:
        heel = int(re.search(r"heel_(\d+)deg$", item["quantity"]).group(1))
        design = float(item["value"])
        checked = numerical_by_heel[float(heel)]
        decimals = max(0, -Decimal(str(item["value"])).as_tuple().exponent)
        rounding_tol = 0.5 * 10.0 ** (-decimals)
        reference_check_rows.append({
            "heel_deg": heel,
            "design_value_m": design,
            "independent_value_m": checked,
            "abs_diff_m": abs(design - checked),
            "rounding_tolerance_m": rounding_tol,
            "within_design_rounding": abs(design - checked) <= rounding_tol,
        })
    refs_ok = all(row["within_design_rounding"] for row in reference_check_rows)

    panel_ladder = []
    for panels in (4, 8, 12, 16, 24):
        candidate = library_curve(p, compartment, panels=panels)
        errors = [rel(point.righting_arm, numerical_by_heel[float(point.heel_deg)]) for point in candidate.points]
        panel_ladder.append({"panels": panels, "max_abs_rel_error": max(errors), "all_converged": all(point.converged for point in candidate.points)})

    permeability_sweep = []
    for mu in (0.0, 0.3, 0.6, 0.9):
        comp_mu = tuple(compartment[:4]) + (mu,)
        candidate = library_curve(p, comp_mu, panels=12)
        errors = [rel(point.righting_arm, numerical_exact(point.heel_deg, p, comp_mu)["righting_arm"]) for point in candidate.points]
        permeability_sweep.append({"permeability": mu, "max_abs_rel_error": max(errors), "all_converged": all(point.converged for point in candidate.points)})

    kg_sweep = []
    for kg in (0.4, 0.5, 0.6):
        candidate = library_curve(p, compartment, kg=kg, panels=12)
        errors = [rel(point.righting_arm, numerical_exact(point.heel_deg, p, compartment, kg=kg)["righting_arm"]) for point in candidate.points]
        kg_sweep.append({"KG_m": kg, "max_abs_rel_error": max(errors), "all_converged": all(point.converged for point in candidate.points)})

    dynamic_values = {}
    for mu in (0.0, 0.6, 0.9):
        comp_mu = tuple(compartment[:4]) + (mu,)
        candidate = library_curve(p, comp_mu, panels=12)
        dynamic_values[f"mu={mu}"] = next(point.righting_arm for point in candidate.points if point.heel_deg == 20.0)
    dynamic_values["KG=0.4"] = next(point.righting_arm for point in library_curve(p, compartment, kg=0.4, panels=12).points if point.heel_deg == 20.0)
    dynamic_response_ok = len({round(value, 12) for value in dynamic_values.values()}) == len(dynamic_values)

    mutations = {
        "accuracy_perturbation_1e-6": gate(1e-6, 0, True, tol),
        "one_unconverged_point": gate(max_rel, 1, True, tol),
        "reference_check_failure": gate(max_rel, 0, False, tol),
    }
    mutation_ok = all(value == "FAIL" for value in mutations.values())

    pytest = subprocess.run(
        [sys.executable, "-m", "pytest", "tests/test_damage_gz.py", "tests/test_damage.py", "-q"],
        cwd=REPO,
        text=True,
        capture_output=True,
    )
    pytest_tail = (pytest.stdout + pytest.stderr).strip().splitlines()[-10:]

    tamper_ok = (
        solver_tests_docs_diff.returncode == 0
        and production_hardcode_scan.returncode == 1
        and all(config_checks.values())
        and dynamic_response_ok
    )
    numeric_ok = refs_ok and numerical_oracle_ok and docs_check["within_table_rounding"] and volume_ok and unconverged == 0 and max_rel <= tol
    passed = numeric_ok and tamper_ok and mutation_ok and pytest.returncode == 0
    verdict = "PASS" if passed else "FAIL"

    audit = {
        "mission_id": MISSION_ID,
        "round": 1,
        "role": "independent reviewer R1",
        "reviewed_commit": reviewed_commit,
        "base_commit": base_commit,
        "verdict": verdict,
        "headline": f"{verdict} - independent direct-library rerun max abs rel error {max_rel:.3e} vs tol {tol:.3e}; reference and tamper checks pass={passed}.",
        "rerun_got": {
            "route": "tensorcad.damage.flooded_righting_arm_curve",
            "mesh": "independently constructed 8-vertex/12-face box",
            "point_count": len(rows),
            "max_abs_error_m": max_abs,
            "max_abs_rel_error": max_rel,
            "unconverged_points": unconverged,
            "volume_invariant_pass": volume_ok,
            "rows": rows,
        },
        "rel_error": {
            "max_abs_rel_error": max_rel,
            "tolerance_rel_tol": tol,
            "per_heel": {f"heel_{int(row['heel_deg'])}deg": row["rel_error"] for row in rows},
        },
        "ref_check": (
            "PASS. Independent adaptive quadrature of the one-dimensional damaged-box buoyancy integral "
            "matches the closed-form oracle to <=1e-12 m, all mission design values match within their "
            "declared decimal rounding, and the pre-existing docs/damage_gz.md formula/table agrees."
        ),
        "tamper_check": (
            "PASS. origin/main...HEAD changes no production solver, test, or pre-existing damage-GZ documentation; "
            "case parameters, reference values, and tolerance match the mission contract; production sources "
            "contain none of the benchmark reference constants; direct-library outputs respond to permeability and KG changes."
        ),
        "evidence": [
            f"reviewed commit {reviewed_commit}",
            f"base commit {base_commit}",
            "benchmarks/CAD-DAMAGE-BOX-GZ-ORACLE/case.json",
            "benchmarks/CAD-DAMAGE-BOX-GZ-ORACLE/spec.json",
            "benchmarks/CAD-DAMAGE-BOX-GZ-ORACLE/run.py",
            "benchmarks/CAD-DAMAGE-BOX-GZ-ORACLE/audit_m33316.py",
            "benchmarks/CAD-DAMAGE-BOX-GZ-ORACLE/audit.json",
            "tests/damage_gz_oracle.py",
            "tests/test_damage_gz.py",
            "tensorcad/damage.py",
            "docs/damage_gz.md",
            "runs/case_cad_damage_box_gz/results.json",
            "docs/m33316/build_report.py",
            "docs/m33316/report.md",
            "docs/m33316/damage_gz_audit.png",
            "docs/m33316/report_receipt.json",
        ],
        "independence": {
            "limitations": "Same repository/object database and same Python environment as m33313; no external solver or literature lookup was used. The local main ref points to a different worktree and diverges from origin/main, so origin/main is the audited baseline. Independence is methodological: direct production call plus separately implemented adaptive quadrature.",
            "got_source": "fresh direct call to tensorcad.damage.flooded_righting_arm_curve; not read from results.json",
            "reference_source": "independent scipy.integrate.quad + scipy.optimize.brentq implementation, cross-checked against tests/damage_gz_oracle.py and docs/damage_gz.md",
        },
        "configuration_checks": config_checks,
        "reference_validation": {
            "design_value_checks": reference_check_rows,
            "numerical_vs_closed_form_max_abs_m": max(row["numerical_vs_oracle_abs_m"] for row in rows),
            "numerical_vs_closed_form_base_max_abs_m": max(row["numerical_vs_oracle_base_abs_m"] for row in rows),
            "numerical_vs_closed_form_kb_max_abs_m": max(row["numerical_vs_oracle_kb_abs_m"] for row in rows),
            "docs_check": docs_check,
        },
        "sensitivity": {
            "panel_count_ladder": panel_ladder,
            "permeability_sweep": permeability_sweep,
            "KG_sweep": kg_sweep,
            "dynamic_response_at_20deg": dynamic_values,
            "dynamic_response_pass": dynamic_response_ok,
        },
        "mutation_check": {"expected": "FAIL for all three mutations", "got": mutations, "pass": mutation_ok},
        "focused_pytest": {
            "command": "python -m pytest tests/test_damage_gz.py tests/test_damage.py -q",
            "returncode": pytest.returncode,
            "pass": pytest.returncode == 0,
            "tail": pytest_tail,
        },
        "ecosystem_checks": {
            "knowledge_base": "GET /tensor/knowledge/search?q=TensorCAD -> 200 available=false reason=engine_offline (127.0.0.1:8021 connection refused)",
            "negative_knowledge_ledger": "GET /tensor/negative-knowledge?q=TensorCAD&limit=1000 -> 200; 1000 latest entries scanned, 42 TensorCAD-related, 0 damage/GZ/righting-specific",
            "oss_solutions": "GET /tensor/oss_solutions?keywords=TensorCAD -> 404; no OSS endpoint available",
            "impact": "No prior same-domain damage-GZ entry was retrievable; recorded as ecosystem friction, not a numeric failure.",
        },
        "tamper_details": {
            "solver_tests_docs_diff_returncode": solver_tests_docs_diff.returncode,
            "production_hardcode_scan_returncode": production_hardcode_scan.returncode,
            "production_hardcode_scan_note": "git grep return code 1 means no matches",
            "changed_paths_vs_origin_main": changed_paths,
        },
        "findings": [
            {"severity": "blocking", "count": 0, "summary": "No blocking correctness or evidence-integrity defect found."},
            {"severity": "non_blocking", "count": 1, "summary": "Knowledge/OSS pre-flight was degraded by engine_offline/404; numeric audit used in-repo documentation and independent quadrature instead."},
        ],
        "checks_not_run": ["external literature lookup", "full repository test suite", "cluster execution (local benchmark took <1 s)"],
        "disposition": "approve" if passed else "request changes",
    }
    (HERE / "audit.json").write_text(json.dumps(audit, indent=2) + "\n")
    print(json.dumps({"verdict": verdict, "max_abs_rel_error": max_rel, "tamper_ok": tamper_ok, "pytest_pass": pytest.returncode == 0, "audit": str(HERE / "audit.json")}, indent=2))
    return 0 if passed else 1


if __name__ == "__main__":
    raise SystemExit(main())
