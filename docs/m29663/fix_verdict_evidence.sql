-- m29663: rebuild verdict 1127 evidence in machine-verifiable form
-- (gate JUDGE_SCHEME: absolute paths / list-of-paths / grep-able caller string / numeric benchmark dict)
UPDATE tensor_maturity_verdicts SET evidence = '{
  "impl_files": [
    "/root/tp-agent/work/m29494/tensorcad/meshquality/metrics.py",
    "/root/tp-agent/work/m29494/tensorcad/meshquality/bridge.py",
    "/root/tp-agent/work/m29494/tensorcad/meshquality/cli.py",
    "/root/tp-agent/work/m29494/tensorcad/meshquality/dialects.py",
    "/root/tp-agent/work/m29494/tensorcad/meshquality/door.py",
    "/root/tp-agent/work/m29494/tensorcad/meshquality/io.py",
    "/root/tp-agent/work/m29494/tensorcad/meshquality/numpy_backend.py",
    "/root/tp-agent/work/m29494/tensorcad/meshquality/polymesh.py",
    "/root/tp-agent/work/m29494/tensorcad/meshquality/topology.py",
    "/root/tp-agent/work/m29494/tensorcad/meshquality/verdict_oracle.py",
    "/root/tp-agent/work/m29494/tensorcad/meshquality/report.py"
  ],
  "impl_files_note": "tensorcad.meshquality package, 5406 lines total (wc -l verified by audit m29663); real input->compute->output code, not placeholder",
  "entry": "/root/tp-agent/work/m29494/tensorcad/meshquality/cli.py",
  "entry_note": "python -m tensorcad.meshquality.cli --input mesh.json --json report.json; audit m29663 live run rc=0, unit hex min_sicn=1.0 scaled_jacobian=1.0 volume=0.9999999999999999 gate PASS; also exported via tensorcad/__init__.py:408-410,485,742,868 and tensorcad/cli.py:115 mesh-quality subcommand",
  "run_artifacts": [
    "/root/tp-agent/work/m29494/artifacts/mesh_quality/results.json",
    "/root/tp-agent/work/m29494/artifacts/mesh_quality_external_diff/oracle_diff.json",
    "/root/tp-agent/work/m29494/artifacts/mesh_quality_external_diff/gmsh_source_diff.json",
    "/root/tp-agent/work/m29494/artifacts/mesh_quality_external_diff/differential_summary.png"
  ],
  "tests": [
    "tests/test_meshquality.py",
    "tests/test_meshquality_bridge.py",
    "tests/test_meshquality_dialects.py",
    "tests/test_meshquality_door.py",
    "tests/test_meshquality_topology.py",
    "tests/test_meshquality_polymesh.py",
    "tests/test_mesh_quality_external_diff.py"
  ],
  "tests_note": "audit m29663 re-run in m29494 worktree: 146 passed",
  "integration_callers": [
    "from .meshquality import tri_metrics",
    "tensorcad/gate.py:135,157,329 bridge canonical_stats/gate_to_canonical_limit/qualify (m29494 worktree)",
    "tensorcad/voxel_solid.py:580-582 surface_topology (m29494 worktree)",
    "tensorcad/mesh_conditioning.py (m29494 worktree)",
    ".github/workflows/mesh-quality-gate.yml CI gate (m29494 worktree)"
  ],
  "benchmark": {
    "ref": "Verdict (Sandia, meshmagick arithmetic via vtkMeshQuality) + Gmsh 4.15.2 source oracle (qualityMeasures.cpp/qualityMeasuresJacobian.cpp) + analytic values on canonical elements + trimesh 5.0.0",
    "got": "tensorcad.meshquality",
    "main_benchmark": {"meshes": 9, "passed": true, "tolerances": {"analytic": 1e-12, "reference_hex": 1e-07, "reference_tet": 1e-09, "trimesh": 1e-09}, "hull_meshes": "hull_hex 3840 / hull_tet 21528 / hull_surface_tri 1998"},
    "verdict_diff": {"pairs": 21, "all_agree": true, "max_rel_diff": 2.406e-15, "beyond_1e-6": 0, "mismatches": 0},
    "gmsh_diff": {"pairs": 12, "beyond_1e-6": 0, "explained_definitional": 8, "worst_agree_rel": 8.061e-16},
    "tests_passed": 146,
    "referee_row": "tensor_benchmark_cases id=239 CASE-CAD-D1-MESH-QUALITY-ORACLE-DIFF (registered by audit m29663, was absent; precedent m17342 id=57)"
  },
  "repro_cmd": "sh /root/tp-agent/work/m29494/benchmarks/verified/mesh_quality/repro_cmd.sh (audit m29663 re-ran all 4 steps green: main benchmark + Verdict diff + Gmsh diff + 146 tests)",
  "external_anchor": [
    "/root/tp-agent/work/m29494/tools/mesh_quality_oracles/bin/gmsh_source_oracle",
    "/root/tp-agent/work/m29494/tools/mesh_quality_oracles/bin/verdict_oracle"
  ],
  "external_anchor_note": "Gmsh 4.15.2 official source build + Verdict/Sandia via vtkMeshQuality, both loong64 ELF; meshmagick arithmetic (not code, GPL-3.0/VTK unavailable on loong64, disclosed in report section 5)",
  "notes": "minor doc drift: report says 18 Verdict pairs (14 AGREE + 4 explained), artifact records 23 (22 AGREE + 6 explained), live re-run 21 (all AGREE); substantive claim (0 pairs beyond 1e-6, all AGREE or explained) holds in all three. m29494 commits e2d2d47d/6f2a0ccb not yet in origin/main (branch push happens after gate confirmation). Report tensor_reports id=26835 has all six sections; section 6 answers <3% explicitly (yes / explained)."
}'::jsonb WHERE id = 1127;
