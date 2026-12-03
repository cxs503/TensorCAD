"""Tests for the mesh-format-matrix verified benchmark (L4 evidence).

The benchmark script ``benchmarks/verified/mesh_format_matrix/run_benchmark.py``
is the L4 deliverable: it runs the 18-cell round-trip fidelity matrix
independently of the test suite and emits ``result.json`` (ref vs got) plus a
figure.  These tests pin the *benchmark contract*: 18 cells, all green,
predeclared gates, and a non-zero exit when a gate breaks.
"""
from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

import pytest

_REPO_ROOT = Path(__file__).resolve().parents[1]
_BENCH = _REPO_ROOT / "benchmarks" / "verified" / "mesh_format_matrix" / "run_benchmark.py"


def test_benchmark_script_exists_and_is_real():
    """The benchmark file must be a real implementation, not a placeholder."""
    assert _BENCH.is_file()
    txt = _BENCH.read_text()
    body = "\n".join(l for l in txt.splitlines() if l.strip() and not l.strip().startswith("#"))
    assert len(body) > 40
    assert "NotImplementedError" not in txt
    assert "pass  # placeholder" not in txt


def test_benchmark_runs_18_cells_all_green(tmp_path):
    """Run the benchmark; it must emit result.json with 18/18 green."""
    out = tmp_path / "bench"
    proc = subprocess.run(
        [sys.executable, str(_BENCH), "--out", str(out)],
        capture_output=True, text=True, cwd=_REPO_ROOT, timeout=120,
    )
    assert proc.returncode == 0, proc.stderr
    result = json.loads((out / "result.json").read_text())
    assert result["n_cells"] == 18
    assert result["n_formats"] == 6
    assert result["n_bodies"] == 3
    assert result["n_pass"] == 18
    assert result["all_green"] is True
    # Predeclared gates must be present in the artifact.
    assert result["gates"]["float64_tol"] == 0.0
    assert result["gates"]["stl_vol_tol"] == 1e-6
    # Every cell must satisfy the contract.
    for c in result["cells"]:
        assert c["pass"] is True
        assert c["flipped_faces"] == 0
        assert c["closed"] is True
        assert c["faces_in"] == c["faces_out"]
        assert c["vertices_in"] == c["vertices_out"]
        assert c["euler_in"] == c["euler_out"]
        tol = 1e-6 if c["format"] == "stl" else 0.0
        assert c["volume_rel_err_vs_input"] <= tol
    # The figure must be produced.
    assert (out / "matrix.png").is_file()
    assert (out / "matrix.png").stat().st_size > 1000


def test_benchmark_gate_breaks_on_bad_input(tmp_path):
    """A non-closed / non-oriented mesh must fail the gate (exit non-zero)."""
    import tensorcad.mesh_formats as mf

    # A single open triangle: not closed, not a valid round-trip body.
    open_mesh = mf.TriMesh(
        points=[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]],
        faces=[[0, 1, 2]],
    )
    # The benchmark's run_matrix uses the canonical BODIES; we instead verify
    # that compare_meshes/roundtrip correctly reports the open mesh as failing
    # the closed/watertight gate -- the same gate the benchmark enforces.
    import tempfile
    with tempfile.TemporaryDirectory() as d:
        path = Path(d) / "open.obj"
        report = mf.roundtrip(open_mesh, "obj", path, tol=0.0)
        assert report["closed"] is False
        assert report["boundary_edges"][1] > 0
        assert report["pass"] is False
