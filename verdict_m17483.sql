INSERT INTO tensor_maturity_verdicts (repo, scope, mission_id, level, evidence, verdict_by) VALUES (
    'TensorCAD',
    'm17483 GAP-CAD-B2-MESH-FORMAT-MATRIX',
    29131,
    4,
    '{
        "impl_files": ["tensorcad/mesh_formats.py", "tensorcad/meshio_exchange.py", "tensorcad/mesh_foreign_dialects.py"],
        "entry": ["tensorcad.mesh_formats.read", "tensorcad.mesh_formats.write"],
        "run_artifacts": ["tensor_reports.id=16468 (figures embedded)"],
        "tests": ["tests/test_mesh_formats.py", "tests/test_mesh_formats_foreign_intake.py"],
        "integration_callers": ["tensorcad.mesh_formats.compare_meshes"],
        "benchmark": "tensor_benchmark_cases.case_name=CASE-CAD-B2-ROUNDTRIP-18",
        "repro_cmd": "pytest tests/test_mesh_formats.py -k roundtrip",
        "external_anchor": "GAP-CAD-B2-MESH-FORMAT-MATRIX"
    }'::jsonb,
    'board-audit'
);
