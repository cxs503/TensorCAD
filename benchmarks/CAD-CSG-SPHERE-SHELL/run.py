#!/usr/bin/env python3
"""Benchmark: CAD-CSG-SPHERE-SHELL

CSG boolean difference of two concentric spheres (outer radius Ro, inner radius ri)
extracts to a watertight mesh whose divergence-theorem volume converges to
the analytic spherical-shell volume as the sampling grid is refined.

Reference volume (closed form):
  V = (4/3)*pi*(Ro^3 - ri^3)
  Ro=1.0, ri=0.5 -> V = 7*pi/6 = 3.665191429188092
"""
from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

import numpy as np

# Ensure the local tensorcad package is importable
sys.path.insert(0, str(Path(__file__).resolve().parent.parent.parent))

from tensorcad.csg import difference
from tensorcad.geometry_field import SphereField, to_mesh

# ---------------------------------------------------------------------------
# Parameters
# ---------------------------------------------------------------------------
Ro = 1.0  # outer sphere radius (m)
ri = 0.5  # inner sphere radius (m)
rungs = [48, 96, 192]
rel_tol = 0.02  # 2%

# ---------------------------------------------------------------------------
# Analytic reference
# ---------------------------------------------------------------------------
ref_volume = (4.0 / 3.0) * math.pi * (Ro ** 3 - ri ** 3)
# Verify: 7*pi/6
ref_volume_alt = 7.0 * math.pi / 6.0
assert math.isclose(ref_volume, ref_volume_alt), f"Reference formulas disagree: {ref_volume} vs {ref_volume_alt}"

print(f"Reference volume: {ref_volume:.15f} m^3")
print(f"  (4/3)*pi*(Ro^3 - ri^3) = (4/3)*pi*(1.0^3 - 0.5^3) = 7*pi/6")

# ---------------------------------------------------------------------------
# Build the CSG field: outer sphere MINUS inner sphere
# ---------------------------------------------------------------------------
outer = SphereField(radius=Ro, center=(0.0, 0.0, 0.0))
inner = SphereField(radius=ri, center=(0.0, 0.0, 0.0))
shell_field = difference(outer, inner)

print(f"Shell field bounds: {shell_field.bounds()}")
print(f"Shell field kind: {shell_field.kind}, quantity: {shell_field.quantity}")

# ---------------------------------------------------------------------------
# Volume calculation helper (divergence theorem)
# ---------------------------------------------------------------------------
def mesh_volume(mesh) -> float:
    """Signed volume by the divergence theorem, V = 1/6 sum a.(b x c)."""
    pts = np.array(mesh.vertices)
    faces = np.array(mesh.faces)
    a = pts[faces[:, 0]]
    b = pts[faces[:, 1]]
    c = pts[faces[:, 2]]
    return float(np.einsum("ij,ij->i", a, np.cross(b, c)).sum() / 6.0)

# ---------------------------------------------------------------------------
# Run the resolution ladder
# ---------------------------------------------------------------------------
results = []
for res in rungs:
    print(f"Sampling at resolution {res}^3 ...")
    sampled = to_mesh(shell_field, resolution=res, validate=False)
    mesh = sampled.mesh
    vol = mesh_volume(mesh)
    rel_err = abs(vol - ref_volume) / ref_volume
    results.append({
        "resolution": res,
        "volume": vol,
        "rel_error": rel_err,
        "faces": len(mesh.faces),
        "vertices": len(mesh.vertices),
    })
    print(f"  Volume: {vol:.10f}, rel_err: {rel_err:.6e}")

# ---------------------------------------------------------------------------
# Verdict
# ---------------------------------------------------------------------------
finest = results[-1]
passed = finest["rel_error"] < rel_tol
monotonic = all(
    results[i]["rel_error"] >= results[i+1]["rel_error"]
    for i in range(len(results) - 1)
)

verdict = {
    "mission_id": "m35755",
    "round": 1,
    "verdict": "PASS" if passed else "FAIL",
    "ref": {
        "shell_volume": ref_volume,
        "source": "closed form: V = (4/3)*pi*(Ro^3 - ri^3) = 7*pi/6",
        "Ro_m": Ro,
        "ri_m": ri,
    },
    "got": {
        "shell_volume": finest["volume"],
        "resolution": finest["resolution"],
    },
    "rel_error": {
        "shell_volume": finest["rel_error"],
    },
    "tolerance": {
        "rel_tol": rel_tol,
        "quantity": "shell_volume",
    },
    "monotonicity": monotonic,
    "rungs": results,
    "repro_cmd": "python benchmarks/CAD-CSG-SPHERE-SHELL/run.py",
    "artifacts": [
        "benchmarks/CAD-CSG-SPHERE-SHELL/case.json",
        "benchmarks/CAD-CSG-SPHERE-SHELL/run.py",
        "benchmarks/CAD-CSG-SPHERE-SHELL/verdict.json",
    ],
    "notes": (
        f"Finest rung {finest['resolution']}^3 rel_err={finest['rel_error']:.6e} "
        f"{'<= ' + str(rel_tol) + ' PASS' if passed else '> ' + str(rel_tol) + ' FAIL'}"
    ),
}

# Write verdict
out_dir = Path("benchmarks/CAD-CSG-SPHERE-SHELL")
out_dir.mkdir(parents=True, exist_ok=True)
with open(out_dir / "verdict.json", "w") as f:
    json.dump(verdict, f, indent=2)

print(f"\nVerdict: {verdict['verdict']}")
print(f"Notes: {verdict['notes']}")
