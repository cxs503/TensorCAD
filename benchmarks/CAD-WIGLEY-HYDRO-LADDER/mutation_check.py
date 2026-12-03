"""Mutation check for CAD-WIGLEY-HYDRO-LADDER: is the PASS gate live?

A benchmark that returns PASS no matter what is worthless. This script copies the
benchmark to a temporary directory, breaks it five different ways and checks
that each mutation flips the verdict to FAIL:

1. **tolerance** -- tighten the declared tolerance from 2 % to 1e-9 %, so the
   discretisation error that is legitimately present must trip the gate;
2. **declared reference** -- move one reference value in ``case.json`` by
   2.5 %, so a reference that no longer matches the hull form must be caught
   instead of absorbed;
3. **harness closed form** -- break the closed form the harness computes, so a
   harness that silently disagrees with the declared reference must be caught;
4. **unmeasurable quantity** -- make one quantity impossible to measure, so the
   rung must fail instead of silently skipping the row;
5. **measurement** -- scale the measured displacement volume by 1.05 inside the
   harness, so a doctored measurement must trip the tolerance gate.

Nothing in the repository is touched: every mutation is applied to a copy under
``tempfile.mkdtemp()``.

Usage:
    python benchmarks/CAD-WIGLEY-HYDRO-LADDER/mutation_check.py
"""
from __future__ import annotations

import json
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

BENCH_DIR = Path(__file__).resolve().parent
REPO_ROOT = BENCH_DIR.parent.parent


def _run(case_dir: Path, out_dir: Path) -> dict:
    env = dict(os.environ)
    # The copy lives outside the repository, so the repository root goes on the
    # import path explicitly.
    env["PYTHONPATH"] = str(REPO_ROOT) + os.pathsep + env.get("PYTHONPATH", "")
    proc = subprocess.run(
        [sys.executable, str(case_dir / "run.py"), "--out", str(out_dir)],
        cwd=str(REPO_ROOT),
        capture_output=True,
        text=True,
        env=env,
    )
    verdict_path = out_dir / "verdict.json"
    if not verdict_path.exists():
        raise RuntimeError(f"no verdict.json written:\n{proc.stdout}\n{proc.stderr}")
    return json.loads(verdict_path.read_text())


def _mutate(case_dir: Path, old: str, new: str) -> None:
    path = case_dir / "run.py"
    text = path.read_text()
    if old not in text:
        raise RuntimeError(f"mutation anchor not found: {old!r}")
    path.write_text(text.replace(old, new, 1))


def main() -> int:
    results = []
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)

        # 0: the unmutated benchmark must PASS (control).
        control = tmp / "control"
        shutil.copytree(BENCH_DIR, control)
        verdict = _run(control, tmp / "control_out")
        results.append({"mutation": "none (control)", "verdict": verdict["verdict"],
                        "expected": "PASS", "ok": verdict["verdict"] == "PASS"})

        # 1: tolerance tightened.
        tol = tmp / "tol"
        shutil.copytree(BENCH_DIR, tol)
        case = json.loads((tol / "case.json").read_text())
        case["params"]["tolerance"] = 1e-9
        (tol / "case.json").write_text(json.dumps(case, indent=2))
        verdict = _run(tol, tmp / "tol_out")
        results.append({"mutation": "tolerance 2e-2 -> 1e-9", "verdict": verdict["verdict"],
                        "expected": "FAIL", "ok": verdict["verdict"] == "FAIL"})

        # 2: the declared reference value moves by 2.5 %.
        ref = tmp / "ref"
        shutil.copytree(BENCH_DIR, ref)
        case = json.loads((ref / "case.json").read_text())
        case["ref"]["displacement_volume"] = 4.0 * 1.025
        (ref / "case.json").write_text(json.dumps(case, indent=2))
        verdict = _run(ref, tmp / "ref_out")
        results.append({"mutation": "declared reference displacement_volume +2.5 %",
                        "verdict": verdict["verdict"], "expected": "FAIL",
                        "ok": verdict["verdict"] == "FAIL"})

        # 3: the harness' own closed form is wrong.
        closed = tmp / "closed"
        shutil.copytree(BENCH_DIR, closed)
        _mutate(
            closed,
            "    V = L * B * T * n * m / ((n + 1.0) * (m + 1.0))",
            "    V = L * B * T * n * m / ((n + 1.0) * (m + 1.0)) * 1.05",
        )
        verdict = _run(closed, tmp / "closed_out")
        results.append({"mutation": "harness closed form volume x1.05",
                        "verdict": verdict["verdict"], "expected": "FAIL",
                        "ok": verdict["verdict"] == "FAIL"})

        # 4: a quantity cannot be measured any more.
        unmeasurable = tmp / "unmeasurable"
        shutil.copytree(BENCH_DIR, unmeasurable)
        _mutate(
            unmeasurable,
            "                    got = hydro.maximum_section_area / (B * T)",
            "                    got = None",
        )
        verdict = _run(unmeasurable, tmp / "unmeasurable_out")
        results.append({"mutation": "midship coefficient unmeasurable",
                        "verdict": verdict["verdict"], "expected": "FAIL",
                        "ok": verdict["verdict"] == "FAIL"})

        # 5: the measured volume is doctored inside the harness.
        meas = tmp / "meas"
        shutil.copytree(BENCH_DIR, meas)
        _mutate(
            meas,
            "                rel_err = abs(got - ref[key]) / abs(ref[key])",
            "                rel_err = abs(got * (1.05 if key == 'displacement_volume' else 1.0)"
            " - ref[key]) / abs(ref[key])",
        )
        verdict = _run(meas, tmp / "meas_out")
        results.append({"mutation": "measured displacement volume x1.05",
                        "verdict": verdict["verdict"], "expected": "FAIL",
                        "ok": verdict["verdict"] == "FAIL"})

    ok = all(r["ok"] for r in results)
    print(json.dumps({"mutation_check": results, "all_as_expected": ok}, indent=2))
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
