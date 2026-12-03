-- Update verdict 1168 to be gate-compatible (entry=file path, run_artifacts=absolute paths)
UPDATE tensor_maturity_verdicts
SET evidence = '{
  "impl_files": [
    "tensorcad/series60.py",
    "tensorcad/hull.py",
    "tensorcad/series60_cli.py",
    "tools/series60_family/anchor_acceptance.py",
    "tools/hull_gate_power/mutate.py"
  ],
  "entry": "tensorcad/series60_cli.py",
  "run_artifacts": [
    "/root/tp-agent/work/m29674/artifacts/series60_gate_power/gate_power_series60.json",
    "/root/tp-agent/work/m29674/artifacts/series60_anchor_acceptance/anchor_acceptance.json",
    "/root/tp-agent/work/m29674/runs/m19694_series60_family/figures/five_cb_gradient.png",
    "/root/tp-agent/work/m29674/runs/m19694_series60_family/figures/convergence_ladder.png",
    "/root/tp-agent/work/m29674/runs/m19694_series60_family/figures/transom_sweep.png",
    "/root/tp-agent/work/m29674/docs/data/series60_published_parents.json"
  ],
  "tests": [
    "tests/test_series60.py",
    "tests/test_series60_anchor_acceptance.py",
    "tests/test_series60_cli.py",
    "tests/test_series60_family_conformance.py",
    "tests/test_series60_five_parent_verification.py",
    "tests/test_series60_gate_power_record.py",
    "tests/test_series60_domain_and_surface.py"
  ],
  "integration_callers": [
    "from tensorcad.series60 import",
    "tensorcad/hull.py",
    "tensorcad/series60_cli.py",
    "tools/series60_family/round2_evidence.py"
  ],
  "benchmark": "tensor_benchmark_cases id=126/127/128 (anchor GAP-CAD-T2-PARAM-SERIES): case126 Series60 五档 Cb vs 公开父型表 worst -0.658% @321x81 <3% PASS; case127 网格积分 vs 解析闭式 worst 0.605% @321x81 <2% monotone PASS; case128 gate-power 突变测试 21/21=100% >=80% PASS",
  "repro_cmd": "python3 tools/series60_family/round2_evidence.py --out <dir> && python3 tools/series60_family/anchor_acceptance.py && python3 tools/hull_gate_power/mutate.py --only S60-",
  "external_anchor": "Todd 1951 published parent particulars Cb/Cm/Cp/Cwp/LCB (docs/data/series60_published_parents.json, in-repo); Todd station-offset table WITHHELD (absent in-repo, no network) - honestly declared",
  "discrepancy": "None blocking: all 3 benchmark cases within tolerance, repro executable, report (id 27078) has all six sections. External shape anchor (station offsets) WITHHELD is a documented limitation, not a defect; caps level at L4 (no L5 shape verification)."
}'::jsonb
WHERE id = 1168
RETURNING id, gate_state;
