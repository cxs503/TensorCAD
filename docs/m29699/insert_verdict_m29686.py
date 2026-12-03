#!/usr/bin/env python3
"""board-audit verdict for m29686 / GAP-CAD-B2-MESH-FORMAT-MATRIX (task m29699).

Independent re-verification (2026-12-03, worktree /root/tp-agent/work/m29686,
branch agent/m29686 head ec052371; same files present on main via PR #910):

1. run_artifacts exist: docs/m29686/{result.json,matrix.png,report.md}
2. repro_cmd re-run: python3 benchmarks/verified/mesh_format_matrix/run_benchmark.py
   --out /tmp/audit_m29686 -> exit 0, 18/18 green, result.json bit-identical to
   the committed artifact (all 18 cells compared field-by-field).
3. CLI entry: python3 -m tensorcad.cli mesh-matrix --json -> all_green=True,
   18 cells, worst volume rel err vs input 4.5837e-09.
4. pytest tests/test_mesh_formats.py test_mesh_matrix_cli.py
   test_meshio_format_matrix.py test_mesh_format_matrix_thirdparty.py
   test_mesh_format_matrix_benchmark.py -> 238 passed, 6 skipped (25.2 s).
5. Benchmark case: tensor_benchmark_cases.id=60 CASE-CAD-B2-ROUNDTRIP-18
   status=passed (2026-11-18); tolerance "volume rel err <= 1e-3 (worst
   measured 4.584e-09, STL float32); topology identical; 0 flipped faces;
   cross-writer agreement 18/18; CGNS SIDS 0 violations" -> got values all
   inside tolerance (worst 4.5837e-09 <= 1e-3; faces/verts/euler identical,
   closed=True, flipped=0 in all 18 cells).
6. Report id=26904 six elements complete (case/method/numbers/figure/
   caveats/error-judgment + repro).

Level = L4 (benchmark-verified: complete case + error analysis + reproducible).
Not L5: capability matrix, not a research-engineering deliverable.

Evidence paths are plain file paths (no :line/:func suffixes) so the
maturity_gate files_exist check sees real files (the m29648 verdict id=1129
was reopened for exactly that format defect; m29686 is the rework).
"""
import json

import psycopg2

evidence = {
    "impl_files": [
        "tensorcad/mesh_formats.py",
        "tensorcad/mesh_matrix_cli.py",
    ],
    "entry": "tensorcad/mesh_matrix_cli.py",
    "run_artifacts": [
        "docs/m29686/result.json",
        "docs/m29686/matrix.png",
        "docs/m29686/report.md",
    ],
    "tests": [
        "tests/test_mesh_formats.py",
        "tests/test_mesh_matrix_cli.py",
        "tests/test_meshio_format_matrix.py",
        "tests/test_mesh_format_matrix_thirdparty.py",
        "tests/test_mesh_format_matrix_benchmark.py",
    ],
    "integration_callers": [
        "tensorcad/cli.py",
        "tensorcad/mesh_import.py",
        "tensorcad/__init__.py",
    ],
    "benchmark": (
        "tensor_benchmark_cases.id=60 CASE-CAD-B2-ROUNDTRIP-18 status=passed "
        "(passed_at 2026-11-18); tolerance: volume rel err <= 1e-3 (worst "
        "measured 4.584e-09, STL float32), topology identical (bijection, face "
        "multiset, oriented multiset, watertight, Euler), 0 flipped faces, "
        "cross-writer agreement 18/18, CGNS SIDS 0 violations. Independent "
        "re-run 2026-12-03 (m29699 audit): 18/18 green, worst vs input "
        "4.5837e-09 <= 1e-3, faces/verts/euler identical + closed + flipped=0 "
        "in all 18 cells, result.json bit-identical to committed artifact."
    ),
    "repro_cmd": "python3 benchmarks/verified/mesh_format_matrix/run_benchmark.py --out docs/m29686",
    "external_anchor": (
        "GAP-CAD-B2-MESH-FORMAT-MATRIX (feature_ledger id=280, domain=TensorCAD, "
        "status=open); PR #910 merged 2026-12-03 (head ec052371); report id=26904"
    ),
    "line_pointers": (
        "tensorcad/mesh_formats.py:939 compare_meshes; "
        "tensorcad/mesh_formats.py:993 roundtrip; "
        "tensorcad/mesh_formats.py:711 sids_violations; "
        "tensorcad/cli.py:127-129 mesh-matrix dispatch; "
        "tensorcad/mesh_import.py:265 TriMesh/weld import; "
        "tensorcad/__init__.py:917 submodule exposure"
    ),
    "audit": (
        "m29699 board-audit 2026-12-03: (1) run_artifacts exist in m29686 "
        "worktree and on main; (2) repro_cmd re-run exit 0, 18/18 green, "
        "bit-identical result.json; (3) CLI entry all_green=True 18 cells; "
        "(4) pytest 5 files -> 238 passed 6 skipped; (5) benchmark case id=60 "
        "passed; (6) report 26904 six elements complete."
    ),
    "known_limitations": (
        "ECO production tree /root/tensor-ecosystem/TensorCAD stale at "
        "2026-11-13 (eco_tree_sync skipped) and lacks the new files - "
        "disclosed in m29686 report; files exist on main (PR #910). Report "
        "body says '235 passed' while mission result and independent re-run "
        "give 238 passed 6 skipped (minor stale number, non-blocking). "
        "icosphere2 volume vs analytic 3.385% is O(h^2) mesh discretization "
        "(bit-identical across all 6 formats), not a format round-trip error; "
        "the acceptance gate is round-trip fidelity (worst 4.584e-09 <= 1e-3)."
    ),
}

SQL = (
    "INSERT INTO tensor_maturity_verdicts "
    "(repo, scope, mission_id, level, evidence, verdict_by) "
    "VALUES (%s, %s, %s, %s, %s, %s) "
    "RETURNING id, repo, scope, mission_id, level, verdict_by, gate_state"
)
PARAMS = (
    "TensorCAD",
    "m29686 GAP-CAD-B2-MESH-FORMAT-MATRIX",
    29699,
    4,
    json.dumps(evidence, ensure_ascii=False),
    "board-audit",
)


def main() -> None:
    with psycopg2.connect(dbname="tensorplatform", user="postgres",
                          host="/var/run/postgresql") as conn:
        with conn.cursor() as cur:
            cur.execute(SQL, PARAMS)
            row = cur.fetchone()
            print("INSERTED verdict:", row)
    print("evidence keys:", sorted(evidence.keys()))


if __name__ == "__main__":
    main()
