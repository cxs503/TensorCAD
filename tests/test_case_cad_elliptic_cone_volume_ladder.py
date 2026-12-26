"""Contract and reference guards for the elliptic-cone volume ladder benchmark."""

from __future__ import annotations

import importlib.util
import json
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
BENCH = ROOT / "benchmarks" / "CAD-ELLIPTIC-CONE-VOLUME-LADDER"
SPEC = importlib.util.spec_from_file_location("cad_elliptic_cone_run", BENCH / "run.py")
assert SPEC is not None and SPEC.loader is not None
runner = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(runner)


def _load_case() -> dict:
    return json.loads((BENCH / "case.json").read_text())


def test_references_are_independently_reproduced() -> None:
    case = _load_case()
    p = case["params"]
    a, b, h = p["a_m"], p["b_m"], p["h_m"]
    ref = runner.closed_form_references(a, b, h)
    assert math.isclose(ref["displacement_volume"], math.pi * a * b * h / 3.0, rel_tol=1e-14)
    assert math.isclose(ref["base_area"], math.pi * a * b, rel_tol=1e-14)
    lat = runner.lateral_area_quadrature(a, b, h)
    lat2 = runner.lateral_area_double_quadrature(a, b, h)
    assert math.isclose(lat, lat2, rel_tol=1e-10)
    refs_in = {r["quantity"]: r["value"] for r in case["ref"]}
    assert math.isclose(refs_in["displacement_volume"], ref["displacement_volume"], rel_tol=1e-12)
    assert math.isclose(refs_in["base_area"], ref["base_area"], rel_tol=1e-12)
    # corrected lateral-area reference (proposal value was 0.25% low)
    assert math.isclose(refs_in["lateral_area"], lat, rel_tol=1e-9)


def test_mesh_is_closed_and_inscribed() -> None:
    mesh = runner.elliptic_cone_mesh(1.2, 0.8, 2.0, 24, 8)
    assert len(mesh.faces) == 2 * 24 * 8
    assert mesh.boundary_edges() == 0
    assert mesh.euler() == 2
    assert mesh.volume() < math.pi * 1.2 * 0.8 * 2.0 / 3.0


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
    assert required <= set(verdict)
    assert verdict["mission_id"] == 35375
    assert verdict["round"] == 1
    assert verdict["verdict"] in {"PASS", "FAIL"}
    assert verdict["notes"].startswith(f"Verdict: {verdict['verdict']}")
    tol = verdict["tolerance"]["rel_tol"]
    assert tol == 0.02
    assert verdict["monotonicity"] is True
    assert verdict["all_errors_negative"] is True
    assert verdict["watertight_all_rungs"] is True
    for key, errors in verdict["abs_rel_error"].items():
        assert errors["displacement_volume"] <= tol, key
    assert verdict["verdict"] == "PASS"
