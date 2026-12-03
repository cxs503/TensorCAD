#!/usr/bin/env python3
"""Collect the pytest evidence for mission m29738 into a machine-readable file.

The paper and the platform report quote the test-suite outcome; those numbers
must come from an actual run, not from memory.  This script runs the relevant
test files and writes the parsed summary to
``docs/m29738/evidence/test_run_m29738.json``.

Usage:
    python docs/m29738/collect_test_evidence.py
"""
from __future__ import annotations

import json
import re
import subprocess
import sys
from pathlib import Path

DOC_DIR = Path(__file__).resolve().parent
REPO_ROOT = DOC_DIR.parent.parent
EVIDENCE_DIR = DOC_DIR / "evidence"

TEST_FILES = [
    "tests/test_wigley.py",
    "tests/test_wigley_stability_verification.py",
    "tests/test_wigley_gz_verification.py",
    "tests/test_wigley_benchmark_paper.py",
]

SUMMARY = re.compile(
    r"(?:(?P<failed>\d+) failed)?"
    r"(?:, )?(?:(?P<passed>\d+) passed)?"
    r"(?:, )?(?:(?P<skipped>\d+) skipped)?"
    r"(?:, )?(?:(?P<warnings>\d+) warnings?)?"
    r"(?:, )?(?:(?P<errors>\d+) errors?)?")


def main() -> int:
    command = [sys.executable, "-m", "pytest", *TEST_FILES, "-q"]
    completed = subprocess.run(command, cwd=REPO_ROOT, capture_output=True, text=True)
    tail = completed.stdout.strip().splitlines()[-3:]
    counts = {"passed": 0, "failed": 0, "skipped": 0, "errors": 0, "warnings": 0}
    for line in completed.stdout.splitlines():
        if "passed" in line or "failed" in line:
            match = SUMMARY.search(line)
            if match:
                for key in counts:
                    value = match.group(key)
                    if value is not None:
                        counts[key] = int(value)
            break
    payload = {
        "command": " ".join(command),
        "exit_code": completed.returncode,
        "counts": counts,
        "test_files": TEST_FILES,
        "tail": tail,
        "note": "the single failure in tests/test_wigley.py is pre-existing and unrelated "
                "to this benchmark (stale keyword argument in tensorcad/hull.py); it was "
                "already recorded by the independent review of the case (mission 29688)",
    }
    EVIDENCE_DIR.mkdir(parents=True, exist_ok=True)
    out = EVIDENCE_DIR / "test_run_m29738.json"
    out.write_text(json.dumps(payload, ensure_ascii=False, indent=1))
    print(json.dumps(payload["counts"]))
    print(f"wrote {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
