#!/usr/bin/env python3
"""Benchmark runner for CAD-S60-GATEPOWER-MUTANTS.

Runs the Series 60 gate-power mutation harness (tools/hull_gate_power/mutate.py)
over the Series-60 single-defect mutants (S60-1..S60-21) and measures the mutant
kill rate: the fraction of mutants whose assigned guard tests fail (kill
criterion: pytest returncode != 0).

Pre-declared gate (11-11 GAP ledger, anchor BENCH-CAD-S60-GATEPOWER-MUTANTS):
kill rate >= 0.80, i.e. at most 20% of the mutants may survive. The reference
kill rate is 1.0 (every mutant killed); rel_tol 0.20 against ref 1.0 encodes the
same gate.

The legacy hull/analytic mutants (HUL-*, ANA-*) are a separate chain (audited in
docs/hull_gate_power.md) and are excluded from this Series-60 rate: mixing the
two chains is what made the earlier 80.0% figure unreadable.

The mutant set is selected programmatically from the harness's own MUTANTS list
(every id starting with "S60-"), so the gate -- a rate -- stays valid as the set
grows. For this round the set is exactly the 21 mutants S60-1..S60-21.

Writes results.json into the output directory and verdict.json into the case
directory.

Usage (one-click, re-runs the tree-mutating harness from a clean tree)::

    python3 benchmarks/CAD-S60-GATEPOWER-MUTANTS/run.py --out runs/case_cad_s60_gatepower

Or, to recompute the verdict from an already-fetched results.json without
re-running the harness::

    python3 benchmarks/CAD-S60-GATEPOWER-MUTANTS/run.py --out runs/case_cad_s60_gatepower --from-results
"""
from __future__ import annotations

import argparse
import importlib.util
import json
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
CASE_DIR = Path(__file__).resolve().parent
HARNESS = ROOT / "tools" / "hull_gate_power" / "mutate.py"
MISSION_ID = "m30660"
ROUND = 1
REF_KILL_RATE = 1.0
REL_TOL = 0.2  # gate: kill rate >= 0.80


def load_harness_module():
    spec = importlib.util.spec_from_file_location("hull_gate_power_mutate", HARNESS)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def series60_ids(harness) -> list[str]:
    """The Series-60 mutants the harness defines, in definition order."""
    return [m["id"] for m in harness.MUTANTS if m["id"].startswith("S60-")]


def run_harness(out_dir: Path, ids: list[str]) -> int:
    out_dir.mkdir(parents=True, exist_ok=True)
    results_path = out_dir / "results.json"
    if results_path.exists():
        results_path.unlink()  # force a fresh, reproducible run
    cmd = [sys.executable, str(HARNESS), "--out", str(results_path),
           "--only", ",".join(ids)]
    print("[run] " + " ".join(cmd), flush=True)
    proc = subprocess.run(cmd, cwd=ROOT, text=True)
    return proc.returncode


def compute(results: dict, ids: list[str]) -> dict:
    entries = {mid: results.get(mid) for mid in ids}
    ok = [mid for mid, e in entries.items()
          if e is not None and e.get("status") == "ok"]
    killed = [mid for mid in ok if entries[mid]["run"]["killed"]]
    survived = [mid for mid in ok if not entries[mid]["run"]["killed"]]
    missing = [mid for mid, e in entries.items() if e is None]
    non_ok = {mid: e.get("status") for mid, e in entries.items()
              if e is not None and e.get("status") != "ok"}
    kill_rate = (len(killed) / len(ok)) if ok else 0.0
    return {
        "n_selected": len(ids),
        "n_ok": len(ok),
        "n_killed": len(killed),
        "n_survived": len(survived),
        "missing": missing,
        "non_ok": non_ok,
        "killed": killed,
        "survived": survived,
        "kill_rate": kill_rate,
    }


def per_mutant_detail(results: dict, ids: list[str]) -> dict:
    detail = {}
    for mid in ids:
        e = results.get(mid)
        if e is None or e.get("status") != "ok":
            detail[mid] = {"status": (e or {}).get("status", "missing"),
                           "killed": None}
            continue
        detail[mid] = {
            "killed": e["run"]["killed"],
            "exit": e["run"]["returncode"],
            "wall_seconds": e["run"]["wall_seconds"],
            "failed_tests": e["run"].get("failed", []),
        }
    return detail


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", default="runs/case_cad_s60_gatepower")
    parser.add_argument("--from-results", action="store_true",
                        help="skip the (tree-mutating) harness; recompute the "
                             "verdict from the existing results.json")
    args = parser.parse_args()

    out_dir = Path(args.out)
    if not out_dir.is_absolute():
        out_dir = ROOT / out_dir
    results_path = out_dir / "results.json"

    harness = load_harness_module()
    ids = series60_ids(harness)

    if not args.from_results:
        rc = run_harness(out_dir, ids)
        if rc != 0:
            print(f"[abort] harness exited {rc}", file=sys.stderr)
            return rc
    if not results_path.exists():
        print(f"[abort] no results at {results_path}", file=sys.stderr)
        return 1

    results = json.loads(results_path.read_text())
    stats = compute(results, ids)

    got = stats["kill_rate"]
    rel_error = abs(got - REF_KILL_RATE) / abs(REF_KILL_RATE)
    verdict = "PASS" if rel_error <= REL_TOL else "FAIL"

    notes = (f"Series-60 gate-power mutation test, round {ROUND}: "
             f"{stats['n_killed']}/{stats['n_ok']} mutants killed "
             f"(kill rate {got:.4f}; gate >= {1.0 - REL_TOL:.2f}). ")
    if stats["survived"]:
        notes += "Survivors: " + ", ".join(stats["survived"]) + ". "
    else:
        notes += "No survivors. "
    if stats["missing"]:
        notes += "Missing from record: " + ", ".join(stats["missing"]) + ". "
    if stats["non_ok"]:
        notes += "Non-ok entries: " + json.dumps(stats["non_ok"]) + ". "
    notes += ("Mutant set selected from the harness MUTANTS list (ids starting "
              "'S60-'); the legacy HUL-*/ANA-* chain is excluded. Reference "
              "kill rate 1.0, rel_tol 0.20 (gate: kill rate >= 0.80).")

    verdict_doc = {
        "mission_id": MISSION_ID,
        "round": ROUND,
        "verdict": verdict,
        "ref": {"mutant_kill_rate": REF_KILL_RATE},
        "got": {
            "mutant_kill_rate": got,
            "n_killed": stats["n_killed"],
            "n_mutants": stats["n_ok"],
            "survivors": stats["survived"],
        },
        "rel_error": {"mutant_kill_rate": rel_error},
        "tolerance": {
            "rel_tol": REL_TOL,
            "quantity": "mutant_kill_rate",
            "gate": "kill_rate >= 0.80 (at most 20% of the mutants may survive)",
        },
        "per_mutant": per_mutant_detail(results, ids),
        "repro_cmd": ("python3 benchmarks/CAD-S60-GATEPOWER-MUTANTS/run.py "
                      "--out runs/case_cad_s60_gatepower"),
        "artifacts": [f"{args.out}/results.json"],
        "notes": notes,
    }
    (CASE_DIR / "verdict.json").write_text(json.dumps(verdict_doc, indent=2) + "\n")
    print(f"gate power: {stats['n_killed']}/{stats['n_ok']} killed "
          f"(kill rate {got:.4f}, gate >= {1.0 - REL_TOL:.2f}) -> {verdict}",
          flush=True)
    if stats["survived"]:
        print("survivors: " + ", ".join(stats["survived"]), flush=True)
    print(f"verdict written to {CASE_DIR / 'verdict.json'}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
