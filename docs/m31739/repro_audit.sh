#!/usr/bin/env bash
# m31739 audit reproduction for m31508 (GAP-CAD-T1-IGES-PIPE)
# Run from a TensorCAD checkout at/after commit 1a0c800d (main, includes PR#1000).
# NOTE: the repro_cmd recorded in case.json/spec.json ('cd /root/tp-agent/work/m31508 && ...')
# is NOT executable (worktree deleted; run.py sys.path bug; pip tensorcad -> dead path).
# This script is the audit-verified working form.
set -euo pipefail
cd "$(git rev-parse --show-toplevel)"

echo "== 1. benchmark runner (expect volume=17671.4176 area=8083.0511, PASS) =="
PYTHONPATH=. python3 benchmarks/CAD-T1-IGES-PIPE/run.py

echo "== 2. CLI entry (expect 55/55 faces; CLI standard gate: 4/7 FAIL on open half-hull) =="
PYTHONPATH=. python3 -m tensorcad.iges_pipe_cli work/assets/kcs.igs || true

echo "== 3. tests (expect 25 passed, 2 skipped, 1 xfailed) =="
PYTHONPATH=. python3 -m pytest tests/test_iges_pipe_gate.py tests/test_iges_trim_import.py tests/test_iges_symmetry_closure.py -q

echo "== 4. old benchmark, external analytic refs (expect -1.517/-1.901/-1.635% <3%; DTMB5415 +240.15% documented) =="
PYTHONPATH=. python3 benchmarks/verified/iges_import/run_benchmark.py --out-dir runs/m31739_audit_iges --panels 1,2,4,8,16

echo "== 5. judge table (expect 0 rows for the anchor) =="
psql -U postgres -d tensorplatform -tAc \
  "SELECT count(*) FROM tensor_benchmark_cases WHERE anchor_slug='GAP-CAD-T1-IGES-PIPE'"
