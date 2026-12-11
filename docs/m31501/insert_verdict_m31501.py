#!/usr/bin/env python3
"""board-audit verdict for m31483 / GAP-CAD-T1-IGES-PIPE (audit task m31501).

Independent re-verification (2026-12-11, m31501 worktree, read-only on m31483 tree):
- 10 impl files present; 12/12 core tests re-run PASS (17.44s).
- Benchmark re-run: committed evidence.json is bit-identical ONLY with
  --panels 1,2,4,8,16. The repro_cmd recorded INSIDE evidence.json omits
  --panels; run verbatim (default panels 1,2,4) it does NOT reproduce the
  committed evidence (all refs "ladder not settled", all_within_3pct=false).
- tensor_benchmark_cases: 0 rows for anchor_slug='GAP-CAD-T1-IGES-PIPE'
  (judge table empty -> benchmark not registered for machine adjudication).
- tensor_reports: 0 rows for mission_id=31483 (no six-section report posted).
- Acceptance (feature_ledger id=263) "3 个真实 IGES 全过门" met only 2/3
  (ONRT times out in stitch stage, documented).
- 1/4 benchmark cases (DTMB5415_gold_loft) +240.15% volume error (documented).

Self-verdict (verdict_m31483.sql, verdict_by='m31483') claimed L4.
Audit downgrades to L3: real integrated implementation (L2+L3) but L4
benchmark-verification closure NOT met (judge table empty, recorded
repro_cmd incomplete, no report, 1/4 case failing, 2/3 real IGES).
"""
import json
import psycopg2

evidence = {
    "impl_files": [
        "tensorcad/iges.py (1219L, IGES reader)",
        "tensorcad/iges_pipe_cli.py (242L, CLI)",
        "tensorcad/geometry.py (216L, load_cad_geometry entry)",
        "tensorcad/geomquality/trim_mesh.py (1547L, import pipeline)",
        "tensorcad/geomquality/stitch.py (349L, T-junction resolution)",
        "tensorcad/geomquality/iges_trim.py (1525L, trimmed face reader)",
        "tensorcad/geomquality/brep.py (1085L, B-rep)",
        "tensorcad/nurbs.py (1930L, NURBS evaluation)",
        "benchmarks/verified/iges_import/gold_loft.py (507L)",
        "benchmarks/verified/iges_import/run_benchmark.py (383L)",
    ],
    "entry": "tensorcad.iges_pipe_cli.main() (CLI); tensorcad.geometry.load_cad_geometry() (library); tensorcad.geomquality.trim_mesh.import_cad() (internal)",
    "run_artifacts": [
        "runs/gap_t1_iges/evidence.json (ref-vs-got, 4 cases)",
        "runs/gap_t1_iges/DTMB5415_gold_loft.report.json",
        "runs/gap_t1_iges/kvlcc2_class.report.json",
        "runs/gap_t1_iges/series60_cb060.report.json",
        "runs/gap_t1_iges/series60_cb065.report.json",
        "artifacts/gap_t1_iges/inputs/{series60_cb060,series60_cb065,kvlcc2_class,DTMB5415_gold_loft}.iges",
        "artifacts/gap_t1_iges/provenance.json (sha256 per input)",
    ],
    "tests": [
        "tests/test_gap_cad_t1_iges_pipe.py (14 tests)",
        "tests/test_iges_gold_regression.py (9 tests)",
        "AUDIT RE-RUN 2026-12-11: 12/12 core tests PASS (17.44s) in m31483 worktree",
    ],
    "integration_callers": [
        "tensorcad.geometry.load_cad_geometry -> geomquality.trim_mesh.import_cad",
        "tensorcad.iges_pipe_cli.main -> import_cad",
    ],
    "benchmark": (
        "4 cases in runs/gap_t1_iges/evidence.json: series60_cb060 -1.517%, "
        "series60_cb065 -1.901%, kvlcc2_class -1.635% (all within 3%); "
        "DTMB5415_gold_loft +240.15% (OUT of tolerance, documented face-orientation "
        "limitation). AUDIT: tensor_benchmark_cases has 0 rows for "
        "anchor_slug='GAP-CAD-T1-IGES-PIPE' -> judge table EMPTY, benchmark not "
        "registered for machine adjudication (sole-judge check cannot pass)."
    ),
    "repro_cmd": (
        "RECORDED in evidence.json: 'python benchmarks/verified/iges_import/"
        "run_benchmark.py --out-dir runs/gap_t1_iges' (INCOMPLETE - omits --panels). "
        "AUDIT: run verbatim (default panels 1,2,4) it does NOT reproduce the "
        "committed evidence (all refs 'ladder not settled', all_within_3pct=false). "
        "TRUE repro (bit-identical to committed evidence, verified 2026-12-11): "
        "'python benchmarks/verified/iges_import/run_benchmark.py --out-dir "
        "runs/gap_t1_iges --panels 1,2,4,8,16'."
    ),
    "external_anchor": (
        "feature_ledger id=263, GAP-CAD-T1-IGES-PIPE, status=open, acceptance="
        "'管道 CLI+库函数；3 个真实 IGES 全过门；金标回归测试绿；依赖锁定'. "
        "PR#991 merged. AUDIT: acceptance '3 个真实 IGES 全过门' met only 2/3 "
        "(KCS, KVLCC2 import; ONRT times out in stitch stage, documented)."
    ),
    "report": (
        "AUDIT: tensor_reports has 0 rows for mission_id=31483 and no report_id in "
        "mission result -> six-section report NOT posted (report gate unmet)."
    ),
    "discrepancy": (
        "Self-verdict (verdict_m31483.sql, verdict_by='m31483') claimed L4. Audit "
        "downgrades to L3. L4 (benchmark verification: complete case + error "
        "analysis + reproducible) closure NOT met because: (1) tensor_benchmark_cases "
        "0 rows for the anchor (judge table empty - the sole judge has nothing to "
        "adjudicate); (2) the repro_cmd recorded inside evidence.json omits "
        "--panels 1,2,4,8,16 and does NOT reproduce the recorded evidence when run "
        "verbatim; (3) no six-section report posted for m31483; (4) acceptance "
        "'3 个真实 IGES 全过门' met only 2/3 (ONRT timeout); (5) 1/4 benchmark cases "
        "(DTMB5415_gold_loft) +240.15% volume error. L3 IS supported: real code "
        "(10 impl files), 12/12 core tests re-run PASS, benchmark reproducible "
        "bit-identical with the correct --panels flag (3/4 within 3%), library+CLI "
        "entry, integrated into the TensorCAD library (load_cad_geometry -> "
        "import_cad). Do NOT close GAP-CAD-T1-IGES-PIPE on the strength of m31483 "
        "alone; register the 4 benchmark cases in tensor_benchmark_cases, fix the "
        "recorded repro_cmd, post the six-section report, and resolve ONRT before "
        "re-claiming L4."
    ),
}

sql = """
INSERT INTO tensor_maturity_verdicts (repo, scope, mission_id, level, evidence, verdict_by)
VALUES (%s, %s, %s, %s, %s, %s)
RETURNING id, repo, scope, mission_id, level, verdict_by, gate_state
"""
params = (
    "TensorCAD",
    "m31483 GAP-CAD-T1-IGES-PIPE",
    31501,
    3,
    json.dumps(evidence, ensure_ascii=False),
    "board-audit",
)

conn = psycopg2.connect(dbname="tensorplatform", user="postgres", host="/var/run/postgresql")
try:
    with conn:
        with conn.cursor() as cur:
            cur.execute(sql, params)
            row = cur.fetchone()
    print("INSERTED verdict:", row)
    with conn.cursor() as cur:
        cur.execute(
            "SELECT level, gate_state, evidence->>'discrepancy' FROM tensor_maturity_verdicts "
            "WHERE repo=%s AND scope=%s AND verdict_by=%s",
            ("TensorCAD", "m31483 GAP-CAD-T1-IGES-PIPE", "board-audit"),
        )
        print("READBACK:", cur.fetchone())
finally:
    conn.close()
