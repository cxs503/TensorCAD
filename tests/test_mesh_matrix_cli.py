"""Tests for the six-format round-trip matrix product entry (mesh-matrix CLI).

This pins the *integration caller*: the package console script
``tensorcad-hull mesh-matrix`` must reach :mod:`tensorcad.mesh_formats` and emit
a machine-readable 18-cell report (6 formats x 3 bodies) that is all green.  It
asserts invariants (cell count, all-green, zero flipped faces, exact topology),
not merely that the command executes.
"""
from __future__ import annotations

import json

import pytest

from tensorcad import cli
from tensorcad import mesh_matrix_cli as mmc


def test_cli_module_reaches_mesh_formats():
    # The CLI module must import the capability module (the real call edge).
    assert hasattr(mmc, "mf")
    import tensorcad.mesh_formats as mf
    assert mmc.mf is mf


def test_run_matrix_is_18_cells_all_green():
    report = mmc.run_matrix()
    assert report["n_cells"] == 18
    assert report["n_formats"] == 6
    assert report["n_bodies"] == 3
    assert report["n_pass"] == 18
    assert report["all_green"] is True
    # Every cell: topology exact, orientation exact, closed.
    for c in report["cells"]:
        assert c["pass"] is True
        assert c["faces_in"] == c["faces_out"]
        assert c["vertices_in"] == c["vertices_out"]
        assert c["flipped_faces"] == 0
        assert c["closed"] is True
        assert c["euler_in"] == c["euler_out"]
        # Volume fidelity: bit-exact for float64 grammars, float32-tight for STL.
        tol = 1e-6 if c["format"] == "stl" else 0.0
        assert c["volume_rel_err_vs_input"] <= tol


def test_cli_main_returns_zero_and_emits_json(tmp_path, capsys):
    out = tmp_path / "report.json"
    rc = cli.main(["mesh-matrix", "--json", "--out", str(out)])
    assert rc == 0
    data = json.loads(out.read_text())
    assert data["all_green"] is True
    assert data["n_pass"] == 18
    # stdout carries the JSON report.
    printed = json.loads(capsys.readouterr().out)
    assert printed["n_cells"] == 18


def test_cli_main_returns_one_on_red_matrix(monkeypatch):
    # Force a red cell: the command must exit non-zero (honest failure surface).
    real = mmc.run_matrix

    def red(*a, **k):
        r = real(*a, **k)
        r["cells"][0]["pass"] = False
        r["n_pass"] = r["n_cells"] - 1
        r["all_green"] = False
        return r

    monkeypatch.setattr(mmc, "run_matrix", red)
    rc = cli.main(["mesh-matrix"])
    assert rc == 1
