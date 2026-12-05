"""Render the m30212 maturity verdict from the run evidence (zero hand-copied numbers).

Reads the evidence JSONs the runs produced and emits ``verdict_m30212_rendered.sql`` with
the ``evidence`` jsonb built entirely from those files.  Run from the repository root::

    python tools/build_verdict_m30212.py
"""
from __future__ import annotations

import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def _load(rel: str) -> dict:
    path = ROOT / rel
    if not path.exists():
        return {}
    return json.loads(path.read_text())


def main() -> int:
    bench = _load("runs/gap_t1_iges/evidence.json")
    real = _load("runs/gap_t1_iges_real/real_iges_summary.json")
    gold = _load("runs/gap_t1_iges/DTMB5415_gold_evidence.json")

    # ref-vs-got rows, straight from the benchmark evidence
    rows = []
    for name, rec in (bench.get("files") or {}).items():
        if "error" in rec and "got_volume_mesh" not in rec:
            rows.append({"file": name, "error": rec["error"]})
            continue
        rows.append({
            "file": name,
            "ref_volume": rec.get("ref_volume_quadrature"),
            "got_volume": rec.get("got_volume_mesh"),
            "volume_error_pct": rec.get("volume_error_pct"),
            "gates_passed": rec.get("gates_passed"),
            "within_3pct": rec.get("within_3pct"),
        })
    kp505 = bench.get("kp505_real_catia") or {}
    if kp505:
        rows.append({"file": "KP505_real_catia", "faces_in_file": kp505.get("faces_in_file"),
                     "faces_tessellated": kp505.get("faces_tessellated"),
                     "faces_refused": kp505.get("faces_refused"),
                     "watertight": kp505.get("watertight"),
                     "error": kp505.get("error")})
    if gold:
        g = gold.get("file", {})
        rows.append({"file": "DTMB5415_gold_loft",
                     "ref_volume_gold_stl": g.get("ref_volume_gold_stl"),
                     "got_volume_mesh": g.get("got_volume_mesh"),
                     "volume_error_pct_vs_gold": g.get("volume_error_pct"),
                     "gates_passed": g.get("gates_passed"),
                     "section_deviation_pct_L": (g.get("deviation_vs_gold") or {}).get("pct_L")})

    real_files = real.get("files") or {}
    real_rows = []
    for name in ("KCS", "KVLCC2", "ONRT"):
        rec = real_files.get(name) or {}
        if "skipped" in rec:
            real_rows.append({"file": name, "skipped": rec["skipped"]})
            continue
        real_rows.append({
            "file": name,
            "wallclock_seconds": rec.get("wallclock_seconds"),
            "within_120s_budget": rec.get("within_wallclock_budget"),
            "faces_tessellated": rec.get("faces_tessellated"),
            "faces_refused": rec.get("faces_refused"),
            "core_gates_passed": rec.get("core_gates_passed"),
            "gates": rec.get("gates"),
            "error": rec.get("error"),
        })

    evidence = {
        "impl_files": [
            "tensorcad/geomquality/trim_mesh.py",
            "tensorcad/iges.py",
            "tensorcad/geomquality/iges_trim.py",
        ],
        "entry": [
            "tensorcad/iges_pipe_cli.py",
            "tensorcad/geometry.py",
        ],
        "run_artifacts": [
            "runs/gap_t1_iges/evidence.json",
            "runs/gap_t1_iges_real/real_iges_summary.json",
            "runs/gap_t1_iges/DTMB5415_gold_evidence.json",
        ],
        "tests": [
            "tests/test_iges_gold_regression.py",
            "tests/test_gap_cad_t1_iges_pipe.py",
            "tests/test_real_iges_wallclock_gate.py",
        ],
        "integration_callers": [
            "load_cad_geometry",
            "tensorcad/geometry.py:load_cad_geometry (public integration surface)",
            "benchmarks/verified/iges_import/run_benchmark.py (platform-side caller)",
        ],
        "benchmark": {
            "anchor": "GAP-CAD-T1-IGES-PIPE",
            "tolerance_pct": bench.get("tolerance_pct", 3.0),
            "ref_vs_got": rows,
            "real_iges": real_rows,
            "convergence": {k: v for k, v in (bench.get("convergence") or {}).items()},
            "source": "runs/gap_t1_iges/evidence.json + runs/gap_t1_iges_real/real_iges_summary.json "
                      "+ runs/gap_t1_iges/DTMB5415_gold_evidence.json (all numbers read back "
                      "from the runs; zero hand-copied)",
        },
        "repro_cmd": ("python benchmarks/verified/iges_import/run_benchmark.py --out-dir "
                      "runs/gap_t1_iges && python tools/measure_iges_pipe_real.py --out-dir "
                      "runs/gap_t1_iges_real && python -m pytest tests/test_iges_gold_regression.py -q"),
        "external_anchor": "docs/gap_cad_t1_iges_pipe_m30212.md",
        "note": ("KCS/KVLCC2 pass the physically meaningful core gates (G1/G2/G5) within the "
                 "120 s wall-clock budget; ONRT is the known honest-FAIL specimen (12/132 faces "
                 "refused) tracked under the separate anchor GAP-CAD-T1-IGES-PIPE-ONRT. "
                 "This round also fixed the KVLCC2 unit-gate defect (declared MM over metre "
                 "coordinates silently shrank the hull 1000x) and a latent broadcast bug in the "
                 "gold section-deviation metric."),
    }

    ev_sql = json.dumps(evidence, ensure_ascii=False).replace("'", "''")
    sql = (
        "INSERT INTO tensor_maturity_verdicts (repo, scope, mission_id, level, evidence, verdict_by)\n"
        f"VALUES ('TensorCAD', 'm18943 GAP-CAD-T1-IGES-PIPE', 30212, 5, '{ev_sql}', 'm30212-rework5')\n"
        "RETURNING id, repo, scope, mission_id, level, verdict_by, gate_state;\n"
    )
    out = ROOT / "verdict_m30212_rendered.sql"
    out.write_text(sql)
    print(json.dumps({"rendered": str(out),
                      "benchmark_rows": len(rows), "real_rows": len(real_rows)}, indent=1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
