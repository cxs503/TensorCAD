"""Regression guard for benchmark CAD-REFINE-CUBE-CONSERVATION (mission 33472).

Runs the benchmark entry point into a temporary directory and asserts that
midpoint refinement of the outward-wound unit cube stays geometry-neutral and
topology-preserving, and that the committed verdict.json agrees with a fresh
run. Cheap (~0.4 s), deterministic, no network.
"""
from __future__ import annotations

import importlib.util
import json
from pathlib import Path

BENCH = Path(__file__).resolve().parents[1] / "benchmarks" / "CAD-REFINE-CUBE-CONSERVATION"


def _load_run_module():
    spec = importlib.util.spec_from_file_location("cad_refine_cube_run", BENCH / "run.py")
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)
    return module


def test_refine_cube_conservation_passes(tmp_path):
    mod = _load_run_module()
    verdict = mod.run_benchmark(str(tmp_path))
    assert verdict["verdict"] == "PASS"
    assert all(verdict["gates"].values())

    rungs = verdict["got"]["rungs"]
    assert [r["target_edge_length_m"] for r in rungs] == [1.0, 0.5, 0.25]
    assert [r["faces"] for r in rungs] == [24, 96, 384]
    for rung in rungs:
        assert rung["volume"] == 1.0
        assert rung["surface_area"] == 6.0
        assert rung["centroid"] == [0.5, 0.5, 0.5]
        assert rung["centroid_shift"] == 0.0
        assert rung["euler_characteristic"] == 2
        assert rung["watertight"] is True
        assert rung["edge_manifold"] is True
        assert rung["zero_area_faces"] == 0
        assert rung["volume_relative_change"] == 0.0
        assert rung["area_relative_change"] == 0.0

    committed = json.loads((BENCH / "verdict.json").read_text())
    assert committed["mission_id"] == 33472
    assert committed["verdict"] == verdict["verdict"]
    assert committed["verdict"] == "PASS"
    assert committed["tolerance"]["rel_tol"] == 1e-12
    assert [r["faces"] for r in committed["got"]["rungs"]] == [24, 96, 384]
