"""CAD-CATENOID-MINIMAL-H0: the discrete mean curvature of a catenoid against ``H = 0``.

The verified case owns the full ladder and the figures
(``benchmarks/CAD-CATENOID-MINIMAL-H0``); this test pins the three claims that must
not silently drift -- the finest rung stays inside the absolute 2 %-of-``1/a`` bound,
the error strictly decreases rung to rung, and the anti-vacuity control still returns
the exact cylinder value with the outward/convex-positive sign.
"""
from __future__ import annotations

import importlib.util
import json
import sys
from pathlib import Path

import pytest

_REPO_ROOT = Path(__file__).resolve().parents[1]
_CASE_DIR = _REPO_ROOT / "benchmarks" / "CAD-CATENOID-MINIMAL-H0"


def _load_case():
    spec = importlib.util.spec_from_file_location(
        "case_cad_catenoid_minimal_h0", _CASE_DIR / "run.py"
    )
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


@pytest.fixture(scope="module")
def outcome():
    """One full evaluation of the case, shared by the assertions below (~3 s)."""
    module = _load_case()
    case = json.loads((_CASE_DIR / "case.json").read_text())
    return module.run_case(case)


def test_reference_is_zero_three_ways(outcome):
    reference = outcome["reference_verification"]
    assert reference["fundamental_forms_analytic"]["max_abs_H_per_m"] < 1e-14
    assert reference["fundamental_forms_finite_difference"]["max_abs_H_per_m"] < 1e-6
    assert reference["tensorcad_principal_curvatures"]["max_abs_mean_curvature_per_m"] < 1e-9
    neck = reference["tensorcad_principal_curvatures"]
    assert neck["neck_kappa_max_per_m"] == pytest.approx(1.0, rel=1e-9)
    assert neck["neck_kappa_min_per_m"] == pytest.approx(-1.0, rel=1e-9)


def test_finest_rung_inside_absolute_bound(outcome):
    acceptance = outcome["acceptance"]["A1_finest_rung_absolute_bound"]
    assert acceptance["passed"], acceptance
    assert acceptance["value_per_m"] <= 0.02
    assert acceptance["margin_factor"] > 10.0


def test_error_decreases_rung_to_rung(outcome):
    values = [rung["max_abs_mean_curvature_interior_per_m"] for rung in outcome["rungs"]]
    assert len(values) == 3
    assert values[0] > values[1] > values[2]
    # second-order decay: halving the spacing quarters the error
    assert values[0] / values[1] > 3.0
    assert values[1] / values[2] > 3.0


def test_control_cylinder_is_not_vacuous(outcome):
    control = outcome["acceptance"]["A3_control_cylinder"]
    assert control["passed"], control
    rung = control["finest_rung"]
    assert rung["signed_H_at_max_per_m"] == pytest.approx(0.5, rel=1e-6)
    assert rung["outward_normal_fraction"] == 1.0


def test_boundary_rings_are_the_reason_they_are_excluded(outcome):
    """The excluded end rings carry a large spurious |H| (incomplete one-ring)."""
    profile = outcome["rungs"][-1]["ring_max_abs_H_per_m"]
    assert profile[0] > 100.0 * outcome["rungs"][-1]["max_abs_mean_curvature_interior_per_m"]
    assert profile[-1] > 100.0 * outcome["rungs"][-1]["max_abs_mean_curvature_interior_per_m"]
