"""Contract and reference guards for the oblique cylinder-plane benchmark."""

from __future__ import annotations

import importlib.util
import json
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
BENCH = ROOT / "benchmarks" / "CAD-CYLINDER-PLANE-INTERSECTION"
SPEC = importlib.util.spec_from_file_location("cad_cylinder_plane_intersection_run", BENCH / "run.py")
assert SPEC is not None and SPEC.loader is not None
runner = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(runner)


def _load_case() -> dict:
    return json.loads((BENCH / "case.json").read_text())


def test_references_are_independently_reproduced() -> None:
    case = _load_case()
    refs, check = runner.analytic_references(case)
    assert check["match_within_1e-12_relative"]
    assert refs["ellipse_semi_major"] == 1.0 / math.cos(math.pi / 6.0)
    assert refs["ellipse_semi_minor"] == 1.0
    assert math.isclose(refs["ellipse_area"], math.pi / math.cos(math.pi / 6.0), rel_tol=1e-14)
    assert math.isclose(refs["ellipse_perimeter"], 6.77791761270177, rel_tol=1e-13)


def test_newell_area_and_chord_perimeter_on_analytic_ellipse() -> None:
    case = _load_case()
    refs, _ = runner.analytic_references(case)
    points = [
        (
            refs["ellipse_semi_minor"] * math.cos(2.0 * math.pi * i / 4096.0),
            refs["ellipse_semi_major"] * math.sin(2.0 * math.pi * i / 4096.0),
            0.0,
        )
        for i in range(4096)
    ]
    shoelace = 0.5 * abs(
        math.fsum(a[0] * b[1] - a[1] * b[0] for a, b in zip(points, points[1:] + points[:1], strict=True))
    )
    assert math.isclose(runner.newell_area(points), shoelace, rel_tol=1e-14)
    assert math.isclose(runner.newell_area(points), refs["ellipse_area"], rel_tol=1e-6)
    assert math.isclose(runner.chord_perimeter(points), refs["ellipse_perimeter"], rel_tol=1e-7)


def test_verdict_contract_and_predeclared_gates() -> None:
    verdict = json.loads((BENCH / "verdict.json").read_text())
    required = {
        "mission_id",
        "round",
        "verdict",
        "ref",
        "got",
        "rel_error",
        "tolerance",
        "repro_cmd",
        "artifacts",
        "notes",
    }
    assert required <= verdict.keys()
    assert verdict["mission_id"] == "m33502"
    assert verdict["round"] == 1
    assert verdict["verdict"] == "PASS"
    assert all(verdict["gates"].values())
    assert verdict["got"]["closed_curve_count"] == 1
    assert verdict["got"]["closure_defect"] <= verdict["tolerance"]["closure_abs_tol_m"]
    assert verdict["got"]["max_residual"] <= verdict["tolerance"]["residual_abs_tol_m"]
    assert verdict["abs_rel_error"]["perimeter"] <= verdict["tolerance"]["rel_tol"]
    assert verdict["abs_rel_error"]["enclosed_area"] <= verdict["tolerance"]["rel_tol"]
    assert verdict["got"]["observed_order"] >= verdict["tolerance"]["min_observed_order"]
    assert verdict["repro_cmd"].startswith("python benchmarks/CAD-CYLINDER-PLANE-INTERSECTION/run.py")
