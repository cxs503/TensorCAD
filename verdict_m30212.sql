-- m30212 (rework round 5) verdict for GAP-CAD-T1-IGES-PIPE.
-- Evidence pointers are relative to the audit worktree /root/tp-agent/work/m30212
-- (the maturity gate resolves them against the ecosystem repo or that worktree).
-- The benchmark numbers below are injected programmatically from the run evidence
-- (runs/gap_t1_iges/evidence.json + runs/gap_t1_iges_real/real_iges_summary.json);
-- see tools/build_verdict_m30212.py which renders this file.
INSERT INTO tensor_maturity_verdicts (repo, scope, mission_id, level, evidence, verdict_by)
VALUES ('TensorCAD', 'm18943 GAP-CAD-T1-IGES-PIPE', 30212, 5, :EVIDENCE:, 'm30212-rework5')
RETURNING id, repo, scope, mission_id, level, verdict_by, gate_state;
