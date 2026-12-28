#!/usr/bin/env python3
"""TensorCAD Geometry Kernel Correctness Suite

Three cases against closed-form solutions (relative error < 0.1%):
1. loft-sphere: NURBS loft of circular sections -> sphere surface area
2. csg-sphere-shell: CSG difference of concentric spheres -> shell volume
3. sphere-sphere-intersect-circle: CSG intersection of two spheres -> lens volume

Artifacts: verdict.json, convergence.png
"""
from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent.parent))

from tensorcad.loft import loft_sections
from tensorcad.nurbs import NURBSCurve, circle_curve
from tensorcad.csg import difference, intersection
from tensorcad.geometry_field import SphereField, to_mesh
from tensorcad.mesh import total_signed_volume

# ---------------------------------------------------------------------------
# Parameters
# ---------------------------------------------------------------------------
R = 1.0  # sphere radius
Ro = 1.0  # outer sphere radius for shell
ri = 0.6  # inner sphere radius for shell
R_lens = 0.75  # radius for intersecting spheres
d_sep = 1.0  # separation between centers for lens
ladder = [16, 32, 64]
rel_tol = 0.001  # 0.1%

# ---------------------------------------------------------------------------
# Case 1: loft-sphere
# ---------------------------------------------------------------------------
def sphere_section(x: float, radius: float, unit: NURBSCurve) -> NURBSCurve:
    r = math.sqrt(max(radius * radius - x * x, 0.0))
    return NURBSCurve(
        degree=unit.degree,
        knots=unit.knots,
        control_points=tuple((x, r * p[0], r * p[1]) for p in unit.control_points),
        weights=unit.weights,
    )

def station_xs(n: int, x_lo: float, x_hi: float) -> list[float]:
    return [x_lo + (x_hi - x_lo) * i / (n - 1) for i in range(n)]

def loft_sphere_area(n_stations: int) -> float:
    unit = circle_curve(1.0, arcs=8)
    xs = station_xs(n_stations, -R, R)
    sections = [sphere_section(x, R, unit) for x in xs]
    loft = loft_sections(sections, degree_u=3)
    return loft.surface.area(order=16)

ref_loft_area = 4.0 * math.pi * R * R

# ---------------------------------------------------------------------------
# Case 2: csg-sphere-shell
# ---------------------------------------------------------------------------
def shell_volume(res: int) -> float:
    outer = SphereField(radius=Ro, center=(0.0, 0.0, 0.0))
    inner = SphereField(radius=ri, center=(0.0, 0.0, 0.0))
    shell_field = difference(outer, inner)
    mesh = to_mesh(shell_field, resolution=res, validate=False).mesh
    return total_signed_volume(mesh)

ref_shell_volume = (4.0 / 3.0) * math.pi * (Ro ** 3 - ri ** 3)

# ---------------------------------------------------------------------------
# Case 3: sphere-sphere-intersect-circle (lens volume)
# ---------------------------------------------------------------------------
def lens_volume(res: int) -> float:
    left = SphereField(radius=R_lens, center=(0.0, 0.0, 0.0))
    right = SphereField(radius=R_lens, center=(d_sep, 0.0, 0.0))
    lens_field = intersection(left, right)
    mesh = to_mesh(lens_field, resolution=res, validate=False).mesh
    return total_signed_volume(mesh)

ref_lens_volume = math.pi * (4.0 * R_lens + d_sep) * (2.0 * R_lens - d_sep) ** 2 / 12.0

# ---------------------------------------------------------------------------
# Run suite
# ---------------------------------------------------------------------------
print("=" * 60)
print("TensorCAD Geometry Kernel Correctness Suite")
print("=" * 60)

results = {
    "loft-sphere": [],
    "csg-sphere-shell": [],
    "sphere-sphere-intersect-circle": [],
}

# Case 1: loft-sphere
print("\n[1/3] loft-sphere: NURBS loft area convergence")
print(f"  Reference: 4*pi*R^2 = {ref_loft_area:.12f}")
for n in ladder:
    area = loft_sphere_area(n)
    rel_err = abs(area - ref_loft_area) / ref_loft_area
    results["loft-sphere"].append({"n_stations": n, "area": area, "rel_error": rel_err})
    print(f"  n={n:3d}: area={area:.12f}, rel_err={rel_err:.6e}")

# Case 2: csg-sphere-shell
print("\n[2/3] csg-sphere-shell: CSG difference volume convergence")
print(f"  Reference: (4/3)*pi*(Ro^3 - ri^3) = {ref_shell_volume:.12f}")
for res in ladder:
    vol = shell_volume(res)
    rel_err = abs(vol - ref_shell_volume) / ref_shell_volume
    results["csg-sphere-shell"].append({"resolution": res, "volume": vol, "rel_error": rel_err})
    print(f"  res={res:3d}: vol={vol:.12f}, rel_err={rel_err:.6e}")

# Case 3: sphere-sphere-intersect-circle
print("\n[3/3] sphere-sphere-intersect-circle: CSG intersection volume convergence")
print(f"  Reference: pi*(4R+d)*(2R-d)^2/12 = {ref_lens_volume:.12f}")
for res in ladder:
    vol = lens_volume(res)
    rel_err = abs(vol - ref_lens_volume) / ref_lens_volume
    results["sphere-sphere-intersect-circle"].append({"resolution": res, "volume": vol, "rel_error": rel_err})
    print(f"  res={res:3d}: vol={vol:.12f}, rel_err={rel_err:.6e}")

# ---------------------------------------------------------------------------
# Verdict
# ---------------------------------------------------------------------------
finest_loft = results["loft-sphere"][-1]
finest_shell = results["csg-sphere-shell"][-1]
finest_lens = results["sphere-sphere-intersect-circle"][-1]

all_pass = (
    finest_loft["rel_error"] < rel_tol and
    finest_shell["rel_error"] < rel_tol and
    finest_lens["rel_error"] < rel_tol
)

verdict = {
    "mission_id": "m35819",
    "round": 1,
    "verdict": "PASS" if all_pass else "FAIL",
    "tolerance": {
        "rel_tol": rel_tol,
        "description": "Relative error < 0.1% against closed-form solution"
    },
    "cases": {
        "loft-sphere": {
            "description": "NURBS loft of circular sections -> sphere surface area",
            "reference": ref_loft_area,
            "got": finest_loft["area"],
            "rel_error": finest_loft["rel_error"],
            "passed": finest_loft["rel_error"] < rel_tol,
            "convergence": results["loft-sphere"]
        },
        "csg-sphere-shell": {
            "description": "CSG difference of concentric spheres -> shell volume",
            "reference": ref_shell_volume,
            "got": finest_shell["volume"],
            "rel_error": finest_shell["rel_error"],
            "passed": finest_shell["rel_error"] < rel_tol,
            "convergence": results["csg-sphere-shell"]
        },
        "sphere-sphere-intersect-circle": {
            "description": "CSG intersection of two spheres -> lens volume",
            "reference": ref_lens_volume,
            "got": finest_lens["volume"],
            "rel_error": finest_lens["rel_error"],
            "passed": finest_lens["rel_error"] < rel_tol,
            "convergence": results["sphere-sphere-intersect-circle"]
        }
    },
    "repro_cmd": "python benchmarks/CAD-GEOMETRY-CORE-CORRECTNESS/run.py",
    "artifacts": [
        "benchmarks/CAD-GEOMETRY-CORE-CORRECTNESS/run.py",
        "benchmarks/CAD-GEOMETRY-CORE-CORRECTNESS/verdict.json",
        "benchmarks/CAD-GEOMETRY-CORE-CORRECTNESS/convergence.png"
    ],
    "notes": (
        f"Finest rung: loft n={finest_loft['n_stations']} rel_err={finest_loft['rel_error']:.6e}, "
        f"shell res={finest_shell['resolution']} rel_err={finest_shell['rel_error']:.6e}, "
        f"lens res={finest_lens['resolution']} rel_err={finest_lens['rel_error']:.6e}. "
        f"{'ALL PASS' if all_pass else 'SOME FAIL'}"
    )
}

out_dir = Path("benchmarks/CAD-GEOMETRY-CORE-CORRECTNESS")
out_dir.mkdir(parents=True, exist_ok=True)
with open(out_dir / "verdict.json", "w") as f:
    json.dump(verdict, f, indent=2)

print(f"\nVerdict: {verdict['verdict']}")
print(f"Notes: {verdict['notes']}")

# ---------------------------------------------------------------------------
# Convergence plot
# ---------------------------------------------------------------------------
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

fig, axes = plt.subplots(1, 3, figsize=(18, 5))
colors = ['#1f77b4', '#ff7f0e', '#2ca02c']
labels = ['loft-sphere', 'csg-sphere-shell', 'sphere-sphere-intersect-circle']
x_labels = ['n_stations', 'resolution', 'resolution']
y_labels = ['Relative Error', 'Relative Error', 'Relative Error']

for idx, (case_name, ax) in enumerate(zip(labels, axes)):
    data = results[case_name]
    x = [d['n_stations'] if 'n_stations' in d else d['resolution'] for d in data]
    y = [d['rel_error'] for d in data]
    ax.semilogy(x, y, 'o-', color=colors[idx], label=case_name, linewidth=2, markersize=8)
    ax.axhline(y=rel_tol, color='r', linestyle='--', label=f'Tolerance ({rel_tol*100}%)')
    ax.set_xlabel(x_labels[idx])
    ax.set_ylabel(y_labels[idx])
    ax.set_title(f'{case_name}')
    ax.grid(True, which='both', linestyle=':', alpha=0.6)
    ax.legend()

plt.tight_layout()
plt.savefig(out_dir / "convergence.png", dpi=150)
plt.close()
print(f"Saved convergence.png to {out_dir / 'convergence.png'}")
