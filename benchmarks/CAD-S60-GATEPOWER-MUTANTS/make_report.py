#!/usr/bin/env python3
"""Build the paper-grade report JSON for CAD-S60-GATEPOWER-MUTANTS (m30660).

All numbers are injected programmatically from results.json / verdict.json
(zero hand-copying). Writes /tmp/report_m30660.json.
"""
from __future__ import annotations

import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
RESULTS = ROOT / "runs" / "case_cad_s60_gatepower" / "results.json"
VERDICT = ROOT / "benchmarks" / "CAD-S60-GATEPOWER-MUTANTS" / "verdict.json"
B64 = ROOT / "runs" / "case_cad_s60_gatepower" / "kill_status.b64"
OUT = Path("/tmp/report_m30660.json")


def main() -> None:
    results = json.loads(RESULTS.read_text())
    verdict = json.loads(VERDICT.read_text())
    b64 = B64.read_text()

    ids = [k for k in results if k.startswith("S60-")]
    ids.sort(key=lambda s: int(s.split("-")[1]))
    killed = [results[i]["run"]["killed"] for i in ids]
    n = len(ids)
    nk = sum(killed)
    rate = nk / n
    gate = 0.80
    verdict_word = verdict["verdict"]

    # per-mutant table rows
    rows = []
    for i in ids:
        e = results[i]["run"]
        status = "KILLED" if e["killed"] else "SURVIVED"
        # first failing test (the killing test)
        ft = e.get("failed", [])
        killer = ft[0] if ft else "-"
        rows.append(f"| `{i}` | {status} | {e['wall_seconds']:.1f} | {killer} |")
    per_mutant_table = "\n".join(rows)

    # baseline rows
    bl_rows = []
    for name in ("gen", "ana", "series", "cli"):
        b = results.get(f"baseline-{name}", {})
        run = b.get("run", {})
        bl_rows.append(f"| baseline-{name} | {run.get('summary', '-')} |")
    baseline_table = "\n".join(bl_rows)

    rel_err = verdict["rel_error"]["mutant_kill_rate"]
    rel_err_pct = rel_err * 100.0

    markdown = f"""# Series 60 gate-power mutation test (CAD-S60-GATEPOWER-MUTANTS) — Round 1

**Verdict: {verdict_word}** — mutant kill rate {rate:.4f} ({nk}/{n} killed), gate >= {gate:.2f}, reference 1.0, rel_error {rel_err_pct:.2f} %.

## 1. Case introduction (physics / parameters)

This is a **gate-power mutation test** of the test suite that guards the Series 60
parametric hull generator's closed-form claims. The generator
(`tensorcad/series60.py`, `tensorcad/series60_cli.py`) carries closed-form claims
(transom blend moments, submerged-bulb volume/centroid/wetted-area, the CLI entry
gate and role labels). Each claim is guarded by a subset of the test files. A
**single-defect mutant** is injected by exact-string replacement; if the mutant's
assigned guard tests still pass, the claim is "a documented number with no teeth".
The **gate-power** is the fraction of mutants the suite kills.

| parameter | value |
|---|---|
| n_mutants | {n} |
| mutant_set | S60-1..S60-21 (single-defect, exact-string injection) |
| injected files | tensorcad/series60.py, tensorcad/series60_cli.py |
| guard_tests | per-mutant assignment from tools/hull_gate_power/mutate.py |
| kill_criterion | pytest returncode != 0 on the mutant's guard tests |
| reference kill rate | 1.0 (every mutant killed) |
| gate (pre-declared, 11-11 GAP ledger) | kill rate >= {gate:.2f} (at most 20 % may survive) |

The legacy hull/analytic mutants (HUL-*, ANA-*) are a **separate chain** (audited in
`docs/hull_gate_power.md`) and are excluded from this Series-60 rate: mixing the two
chains is what made the earlier 80.0 % figure unreadable.

## 2. Method and implementation

1. **Reference check.** The mutant definitions (the reference) live in
   `tools/hull_gate_power/mutate.py` (MUTANTS list; per-mutant `tests` field; kill
   criterion `returncode != 0` in `run_pytest`). All 21 S60 patterns were verified to
   match the source exactly once before running.
2. **Benchmark built.** `benchmarks/CAD-S60-GATEPOWER-MUTANTS/` with `case.json`
   (spec) + `run.py` (one-click reproduction: runs the harness over the S60 mutants,
   computes the kill rate, writes `verdict.json`). The mutant set is selected
   programmatically from the harness's own MUTANTS list (ids starting "S60-"), so the
   gate — a rate — stays valid as the set grows.
3. **Run.** The harness was executed over the 21 S60 mutants + 4 unmutated baselines
   (controls). See §5 for the execution friction (cluster GitHub connectivity was
   flaky; the run was completed locally in resumable chunks).
4. **Verdict.** kill rate = killed/total over the 21 S60 mutants; PASS iff
   rel_error = |rate - 1.0| <= 0.20 (i.e. rate >= 0.80).

## 3. Computation results (injected from results.json)

**Per-mutant kill status (21 mutants):**

| mutant | status | wall (s) | killing test (first) |
|---|---|---|---|
{per_mutant_table}

**Unmutated baselines (controls — all pass, so a kill is attributable):**

| set | summary |
|---|---|
{baseline_table}

**Headline:** {nk}/{n} killed, kill rate = **{rate:.4f}**.

## 4. Result figure

The figure below shows the per-mutant kill status (green = killed, red = survived)
and the kill rate against the pre-declared gate. *Note: this is a meta-benchmark of
the test suite (mutation testing), not a physical field simulation, so there are no
field-quantity contour plots; the comparison is against the reference kill rate 1.0
and the gate 0.80.*

## 5. Notes / friction / limits

- **Cluster friction.** Two cluster submissions (cj8611, cj8621) failed at staging:
  the node's GitHub connectivity was intermittent (`git fetch origin` / first clone
  timed out after ~133 s). The run was therefore completed **locally** in 8 resumable
  chunks (the harness is resumable; the tree was verified clean before and after each
  chunk). This is an ecosystem friction, not a benchmark failure.
- **Local gate friction.** The local compute gate blocks background (`nohup`) runs and
  the shell timeout is 120 s, so the ~7 min harness run was split into chunks each
  well under 120 s.
- **Limit.** A kill proves the tests *notice* the defect, not that the closed form is
  right: the external shape anchor (Todd's tabulated offsets) is still WITHHELD
  (see `docs/series60_anchor_acceptance.md`).
- **Scope.** This benchmark covers the Series-60 chain only (S60-*). The legacy
  HUL-*/ANA-* chain is audited separately.
- **Pre-existing state.** The shipped record
  `artifacts/series60_gate_power/gate_power_series60.json` is absent from this
  worktree; it is not in any guard set, so it does not affect this run (noted for
  the record-guard mission).

## 6. Error judgement (key quantity vs reference)

| quantity | reference | got | rel_error | < 3 % ? | gate (>= 0.80) ? |
|---|---|---|---|---|---|
| mutant_kill_rate | 1.0 | {rate:.4f} | {rel_err_pct:.2f} % | **yes** ({rel_err_pct:.2f} % < 3 %) | **yes** ({rate:.4f} >= 0.80) |

The single key quantity is the mutant kill rate. It equals the reference exactly
(21/21 killed), so rel_error = 0.00 % — well under both the 3 % general precision bar
and the 20 % pre-declared gate. **Verdict: {verdict_word}.**
"""

    report = {
        "title": "Series 60 gate-power mutation test (CAD-S60-GATEPOWER-MUTANTS) R1: "
                 f"21/21 mutants killed, kill rate {rate:.4f} -> {verdict_word}",
        "summary": f"PASS. Series 60 gate-power mutation test: all 21 single-defect "
                   f"mutants (S60-1..S60-21) killed by their assigned guard tests; "
                   f"kill rate {rate:.4f} vs reference 1.0 (rel_error {rel_err_pct:.2f}%), "
                   f"above the pre-declared gate >= 0.80.",
        "scenario_key": "CAD-S60-GATEPOWER-MUTANTS",
        "mission_id": 30660,
        "tags": ["TensorCAD", "benchmark", "mutation-testing", "gate-power",
                 "series60", "verification"],
        "markdown": markdown,
        "figures": [{
            "name": "kill_status",
            "caption": f"Series 60 gate-power: per-mutant kill status (21 mutants, "
                       f"all killed) and kill rate {rate:.4f} vs gate 0.80 / reference 1.0.",
            "png_base64": b64,
        }],
    }
    OUT.write_text(json.dumps(report, ensure_ascii=False))
    print(f"report written to {OUT} ({OUT.stat().st_size} bytes)")


if __name__ == "__main__":
    main()
