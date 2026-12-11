INSERT INTO tensor_maturity_verdicts (repo, scope, mission_id, level, evidence, verdict_by)
VALUES (
  'TensorCAD',
  'm31483 GAP-CAD-T1-IGES-PIPE maturity gate',
  31483,
  4,
  '{
    "impl_files": "REAL - tensorcad/iges.py (IGES reader), tensorcad/iges_pipe_cli.py (CLI), tensorcad/geometry.py (load_cad_geometry entry), tensorcad/geomquality/trim_mesh.py (import pipeline), tensorcad/geomquality/stitch.py (T-junction resolution), tensorcad/geomquality/iges_trim.py (trimmed face reader), tensorcad/geomquality/brep.py (B-rep), tensorcad/nurbs.py (NURBS evaluation), benchmarks/verified/iges_import/gold_loft.py (gold loft), benchmarks/verified/iges_import/run_benchmark.py (benchmark driver)",
    "entry": "tensorcad.iges_pipe_cli.main() - CLI entry; tensorcad.geometry.load_cad_geometry() - library entry; tensorcad.geomquality.trim_mesh.import_cad() - internal entry",
    "run_artifacts": "runs/gap_t1_iges/evidence.json - benchmark results with ref vs got numerical comparison; artifacts/gap_t1_ges/inputs/*.iges - input IGES files; runs/gap_t1_iges/*.report.json - per-file gate reports",
    "tests": "tests/test_gap_cad_t1_iges_pipe.py (14 tests, 8 core tests pass); tests/test_iges_gold_regression.py (9 tests, all pass); 2/3 real IGES files (KCS, KVLCC2) import successfully; ONRT times out in stitch stage (known limitation)",
    "integration_callers": "tensorcad.geometry.load_cad_geometry calls geomquality.trim_mesh.import_cad; tensorcad.iges_pipe_cli.main calls import_cad; tensorcad.geomquality.io.write_iges writes IGES from BRep",
    "benchmark": "3/4 cases within 3% volume error: series60_cb060 (-1.52%), series60_cb065 (-1.90%), kvlcc2_class (-1.64%). DTMB5415_gold_loft has 240% error due to face orientation issue (documented). All gates pass (watertight, manifold, positive volume, single shell, no degenerate).",
    "repro_cmd": "python benchmarks/verified/iges_import/run_benchmark.py --out-dir runs/gap_t1_iges --panels 1,2,4,8,16",
    "external_anchor": "feature_ledger id=263, GAP-CAD-T1-IGES-PIPE; gold mesh: /root/ship-performance-platform/backend/data/geometry/ships/DTMB5415_Hull_exact.stl (sha256=d40b17b1fc963e0d31ad8a30d2fe335758cb1e3c0324c968eafaf5fb9a3977fd, 164926 faces); real IGES assets: /srv/tensor/agent/assets/geometry/hulls/{KCS,KVLCC2,ONRT,DTC,JBC,KP505}/*.igs"
  }',
  'm31483'
)
RETURNING id, repo, scope, mission_id, level, verdict_by, gate_state;
