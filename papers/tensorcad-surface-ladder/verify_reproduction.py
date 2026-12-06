#!/usr/bin/env python3
"""Verify that the ladder artifact reproduces bit for bit.

Runs ``run.py`` twice in a row and compares the SHA-256 of
``data/surface_ladder.json`` before and after.  Three identical digests mean
the artifact is a function of the code and the inputs only: no timestamp, no
environment string, no unseeded randomness, no dict-order artefact.

    python papers/tensorcad-surface-ladder/verify_reproduction.py

Writes ``data/reproduction_check.json``.
"""
from __future__ import annotations

import hashlib
import json
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ARTIFACT = HERE / "data" / "surface_ladder.json"
OUT = HERE / "data" / "reproduction_check.json"


def digest(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> int:
    if not ARTIFACT.exists():
        print("artifact missing: run run.py first", file=sys.stderr)
        return 1
    before = digest(ARTIFACT)
    digests = [before]
    for _ in range(2):
        completed = subprocess.run(
            [sys.executable, str(HERE / "run.py")],
            capture_output=True,
            text=True,
            check=False,
        )
        if completed.returncode != 0:
            print(completed.stdout)
            print(completed.stderr, file=sys.stderr)
            return completed.returncode
        digests.append(digest(ARTIFACT))
    identical = len(set(digests)) == 1
    document = {
        "schema": "tensorcad.surface_ladder.reproduction_check/1",
        "mission_id": 30391,
        "artifact": "papers/tensorcad-surface-ladder/data/surface_ladder.json",
        "sha256_before": digests[0],
        "sha256_after_run_1": digests[1],
        "sha256_after_run_2": digests[2],
        "bit_identical": identical,
        "verdict": "PASS" if identical else "FAIL",
    }
    OUT.write_text(json.dumps(document, indent=2) + "\n")
    print(f"sha256 before : {digests[0]}")
    print(f"sha256 run 1  : {digests[1]}")
    print(f"sha256 run 2  : {digests[2]}")
    print(f"verdict       : {document['verdict']}")
    return 0 if identical else 1


if __name__ == "__main__":
    raise SystemExit(main())
