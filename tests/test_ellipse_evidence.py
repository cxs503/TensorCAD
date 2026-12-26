"""Detect inconsistent or incomplete CPU records, including the negative controls."""

import copy
import importlib
import json
from pathlib import Path

import pytest


@pytest.fixture
def checker(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "examples" / "geometry_core"))
    return importlib.import_module("check_ellipse_cell")


def test_gradient_evidence_is_consistent(checker):
    ref = json.loads((checker.REFERENCE / "gradient.json").read_text())
    checker.check(ref, ref)
    for field, bad in (("relative_budget_error", float("nan")), ("axes_over_period", [0.21, 0.21])):
        actual = copy.deepcopy(ref)
        actual["gradients"][1]["center"][field] = bad
        with pytest.raises(ValueError):
            checker.check(actual, ref)
    actual = copy.deepcopy(ref)
    actual["gradients"][1]["checks"][0]["lower"] += 1e-12
    with pytest.raises(ValueError, match="finite difference"):
        checker.check(actual, ref)


def test_failed_cuts_cannot_be_erased(checker):
    ref = json.loads((checker.REFERENCE / "controls.json").read_text())
    actual = copy.deepcopy(ref)
    failed = next(x["repaired"] for x in actual["controls"] if x["repaired"]["failed_flux_checks"])
    failed["failed_flux_checks"].clear()
    with pytest.raises(ValueError, match="failed_flux_checks"):
        checker.check(actual, ref)
    actual["controls"].pop()
    with pytest.raises(ValueError, match="sample count"):
        checker.check(actual, ref)
