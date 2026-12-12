#!/usr/bin/env python3
"""Benchmark: CAD-CSG-SPHERE-LENS

CSG boolean intersection of two equal spheres (radius R, centre distance d)
extracts to a watertight mesh whose divergence-theorem volume converges to
the analytic spherical-lens volume as the sampling grid is refined.

Reference volume (closed form):
  V = pi*(4R+d)*(2R-d)^2 / 12
  R=1.0, d=1.0 -> V = 5*pi/12 = 1.3089969389957472
"""
from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import numpy as np

# Ensure the local tensorcad package is importable
sys.path.insert(0, str(Path(__file__).resolve().parent.parent.parent))

from tensorcad.csg import intersection
from tensorcad.geometry_field import SphereField, to_mesh

# ---------------------------------------------------------------------------
# Parameters
# ---------------------------------------------------------------------------
R = 1.0
d = 1.0
rungs = [48, 96, 192]
rel_tol = 0.02  # 2%

# ---------------------------------------------------------------------------
# Analytic reference
# ---------------------------------------------------------------------------
# Two spherical caps of height h = R - d/2
h = R - d / 2
ref_volume = 2.0 * math.pi * h**2 * (R - h / 3.0)
# Verify against the other formula
ref_volume_alt = math.pi * (4 * R + d) * (2 * R - d) ** 2 / 12.0
assert math.isclose(ref_volume, ref_volume_alt), f"Reference formulas disagree: {ref_volume} vs {ref_volume_alt}"

print(f"Reference volume: {ref_volume:.15f}")

# ---------------------------------------------------------------------------
# Build the CSG field
# ---------------------------------------------------------------------------
sphere1 = SphereField(radius=R, center=(0.0, 0.0, 0.0))
sphere2 = SphereField(radius=R, center=(d, 0.0, 0.0))
lens_field = intersection(sphere1, sphere2)

print(f"Intersection field bounds: {lens_field.bounds()}")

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
    sampled = to_mesh(lens_field, resolution=res, validate=False)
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
    "mission_id": "m31750",
    "round": 1,
    "verdict": "PASS" if passed else "FAIL",
    "ref": {
        "lens_volume": ref_volume,
        "source": "closed form: V = 2*pi*h^2*(R-h/3), h=R-d/2",
    },
    "got": {
        "lens_volume": finest["volume"],
        "resolution": finest["resolution"],
    },
    "rel_error": {
        "lens_volume": finest["rel_error"],
    },
    "tolerance": {
        "rel_tol": rel_tol,
        "quantity": "lens_volume",
    },
    "monotonicity": monotonic,
    "rungs": results,
    "repro_cmd": "python benchmarks/CAD-CSG-SPHERE-LENS/run.py",
    "artifacts": [
        "benchmarks/CAD-CSG-SPHERE-LENS/case.json",
        "benchmarks/CAD-CSG-SPHERE-LENS/run.py",
        "benchmarks/CAD-CSG-SPHERE-LENS/verdict.json",
    ],
    "notes": (
        f"Finest rung {finest['resolution']}^3 rel_err={finest['rel_error']:.6e} "
        f"{'<= ' + str(rel_tol) + ' PASS' if passed else '> ' + str(rel_tol) + ' FAIL'}"
    ),
}

# Write verdict
out_dir = Path("benchmarks/CAD-CSG-SPHERE-LENS")
out_dir.mkdir(parents=True, exist_ok=True)
with open(out_dir / "verdict.json", "w") as f:
    json.dump(verdict, f, indent=2)

print(f"\nVerdict: {verdict['verdict']}")
print(f"Notes: {verdict['notes']}")
