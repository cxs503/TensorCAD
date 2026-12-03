#!/usr/bin/env python3
"""Adversarial mutation tests for the CAD-DTMB5415-PRINCIPALS gate (scratch).

1. inflate measured displacement volume by 5%  -> verdict must flip to FAIL
2. tamper case.json reference (displacement +5%) -> run must abort (RuntimeError)
3. loosen the tolerance in case.json to 0.5    -> run must abort (predeclared band guard)
"""
import json
import shutil
import subprocess
import sys
from pathlib import Path

REPO = Path("/root/tp-agent/work/m29828")
BENCH = REPO / "benchmarks" / "CAD-DTMB5415-PRINCIPALS"
sys.path.insert(0, str(REPO))

# --- mutation 1: inflate volume by 5% via a wrapper script -------------------
mut = REPO / "work" / "mutate1_m29828.py"
mut.write_text(f'''
import sys
sys.path.insert(0, {str(REPO)!r})
import tensorcad.dtmb5415 as m
_orig = m.DTMB5415Space.hydrostatics
def _patched(self, v=None, waterline_z=m.WATERLINE_Z):
    h = _orig(self, v, waterline_z)
    h["displacement_volume_m3"] = h["displacement_volume_m3"] * 1.05
    h["cb"] = h["cb"] * 1.05
    return h
m.DTMB5415Space.hydrostatics = _patched
sys.path.insert(0, {str(BENCH)!r})
import runpy
try:
    runpy.run_path({str(BENCH / "run.py")!r}, run_name="__main__")
except SystemExit as e:
    print("EXIT_CODE", e.code)
''')
# run.py uses argparse with --out; pass via env is not supported, so call run_benchmark directly
mut.write_text(f'''
import sys
sys.path.insert(0, {str(REPO)!r})
import tensorcad.dtmb5415 as m
_orig = m.DTMB5415Space.hydrostatics
def _patched(self, v=None, waterline_z=m.WATERLINE_Z):
    h = _orig(self, v, waterline_z)
    h["displacement_volume_m3"] = h["displacement_volume_m3"] * 1.05
    h["cb"] = h["cb"] * 1.05
    return h
m.DTMB5415Space.hydrostatics = _patched
sys.path.insert(0, {str(BENCH)!r})
import importlib.util
spec = importlib.util.spec_from_file_location("bench_run", {str(BENCH / "run.py")!r})
mod = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mod)
out = mod.run_benchmark({str(REPO / "work" / "mut_out1")!r})
print("MUT1_VERDICT", out["verdict"], "vol_rel_err",
      out["rel_error"]["displacement_volume"])
''')
r = subprocess.run([sys.executable, str(mut)], capture_output=True, text=True,
                   cwd=REPO, timeout=600)
print("MUT1 stdout tail:", r.stdout.strip().splitlines()[-2:])
print("MUT1 stderr tail:", r.stderr.strip().splitlines()[-2:] if r.stderr else "")

# --- mutation 2: tamper case.json reference -----------------------------------
case_path = BENCH / "case.json"
case_orig = case_path.read_text()
try:
    case = json.loads(case_orig)
    for e in case["ref"]:
        if e["quantity"] == "displacement_volume":
            e["value"] = e["value"] * 1.05
    case_path.write_text(json.dumps(case))
    r2 = subprocess.run([sys.executable, str(BENCH / "run.py"),
                         "--out", str(REPO / "work" / "mut_out2")],
                        capture_output=True, text=True, cwd=REPO, timeout=600)
    print("MUT2 exit:", r2.returncode)
    print("MUT2 stderr tail:", r2.stderr.strip().splitlines()[-1:] if r2.stderr else "")
finally:
    case_path.write_text(case_orig)

# --- mutation 3: loosen tolerance ---------------------------------------------
try:
    case = json.loads(case_orig)
    case["tolerance"]["rel_tol"] = 0.5
    case_path.write_text(json.dumps(case))
    r3 = subprocess.run([sys.executable, str(BENCH / "run.py"),
                         "--out", str(REPO / "work" / "mut_out3")],
                        capture_output=True, text=True, cwd=REPO, timeout=600)
    print("MUT3 exit:", r3.returncode)
    print("MUT3 stderr tail:", r3.stderr.strip().splitlines()[-1:] if r3.stderr else "")
finally:
    case_path.write_text(case_orig)

print("case.json restored:", case_path.read_text() == case_orig)
