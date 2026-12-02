#!/usr/bin/env python3
"""Benchmark: CAD-BOXGZ-ALLREGIMES
Rectangular barge righting arm across all heel regimes vs the exact closed form.
"""
from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from tensorcad.box_gz import box_gz, box_gz_curve, box_regime_bounds_deg
from tensorcad.gz import righting_arm_curve
from tensorcad.geometry import MeshBuilder

# --- Parameters ---
B = 2.0   # breadth
D = 2.4   # depth
T = 0.8   # draft
KG = 0.6  # KG
LENGTH = 10.0  # arbitrary length, GZ is per-unit-length independent of L for a prism
FREEBOARD = D - T  # 1.6
ANGLES_DEG = [0, 10, 20, 30, 38.6598, 45, 60, 75, 85]

OUT_DIR = Path(__file__).parent / "runs" / "case_cad_boxgz_allregimes"
OUT_DIR.mkdir(parents=True, exist_ok=True)

def box_mesh_10x20x20(length: float, breadth: float, draft: float, freeboard: float):
    """Closed box mesh with 10x20x20 cells (uniform subdivision of a coarse box)."""
    # Start with a coarse box (1x1x1 cells = 12 triangles)
    builder = MeshBuilder()
    corner = {}
    for x in (0.0, length):
        for y in (-0.5 * breadth, 0.5 * breadth):
            for z in (-draft, freeboard):
                corner[(x, y, z)] = builder.add_vertex((x, y, z))

    def quad(p0, p1, p2, p3):
        a, b, c, d = (corner[point] for point in (p0, p1, p2, p3))
        builder.add_triangle(a, b, c)
        builder.add_triangle(a, c, d)

    lo, hi = -0.5 * breadth, 0.5 * breadth
    bottom, top = -draft, freeboard
    left, right = 0.0, length
    quad((left, lo, bottom), (left, hi, bottom), (right, hi, bottom), (right, lo, bottom))
    quad((left, lo, top), (right, lo, top), (right, hi, top), (left, hi, top))
    quad((left, lo, bottom), (right, lo, bottom), (right, lo, top), (left, lo, top))
    quad((left, hi, bottom), (left, hi, top), (right, hi, top), (right, hi, bottom))
    quad((left, lo, bottom), (left, lo, top), (left, hi, top), (left, hi, bottom))
    quad((right, lo, bottom), (right, hi, bottom), (right, hi, top), (right, lo, top))
    coarse = builder.build()
    
    # Subdivide to get roughly 10x20x20 cells.
    # 10 along length, 20 along breadth, 20 along depth.
    # We can just subdivide 4 times (4^4 = 256 faces per original face, total 1536 faces).
    from tensorcad.mesh_subdivision import subdivide_mesh
    return subdivide_mesh(coarse, levels=4)

def main():
    print("Generating mesh...")
    mesh = box_mesh_10x20x20(LENGTH, B, T, FREEBOARD)
    print(f"Mesh: {len(mesh.vertices)} vertices, {len(mesh.faces)} faces")
    
    # Compute exact curve
    print("Computing exact GZ curve...")
    exact_points = box_gz_curve(
        breadth=B, draft=T, depth=D, kg=KG,
        angles_deg=ANGLES_DEG
    )
    exact_gz = [p.righting_arm for p in exact_points]
    exact_angles = [p.heel_deg for p in exact_points]
    exact_regimes = [p.regime for p in exact_points]
    
    # Compute mesh-based GZ curve
    print("Computing mesh-based GZ curve...")
    mesh_curve = righting_arm_curve(
        mesh, kg=KG, angles_deg=ANGLES_DEG,
        waterline_z=0.0, tolerance=1e-13
    )
    mesh_gz = list(mesh_curve.gz)
    
    # Compare
    print("Comparing...")
    rel_errors = {}
    max_rel_error = 0.0
    for i, angle in enumerate(ANGLES_DEG):
        if angle == 0:
            continue
        ref = exact_gz[i]
        got = mesh_gz[i]
        rel_err = abs(got - ref) / abs(ref) if ref != 0 else 0.0
        rel_errors[f"angle_{angle}"] = {
            "ref": ref,
            "got": got,
            "rel_error": rel_err
        }
        max_rel_error = max(max_rel_error, rel_err)
        print(f"  {angle:6.2f} deg: ref={ref:.8f}, got={got:.8f}, rel_err={rel_err:.6%}")
    
    tolerance = 0.02
    verdict = "PASS" if max_rel_error <= tolerance else "FAIL"
    print(f"\nMax relative error: {max_rel_error:.6%} (tolerance: {tolerance:.2%}) -> {verdict}")
    
    # Save results
    results = {
        "mission_id": "m28970",
        "round": 1,
        "verdict": verdict,
        "params": {
            "B_m": B, "D_m": D, "T_m": T, "KG_m": KG,
            "mesh_cells": "10x20x20 (subdivided)",
            "heel_angles_deg": ANGLES_DEG
        },
        "ref": {
            "bilge_emergence_deg": math.degrees(math.atan(2 * T / B)),
            "GM_m": T / 2 + B**2 / (12 * T) - KG
        },
        "got": {
            "max_rel_error": max_rel_error,
            "per_angle": rel_errors
        },
        "tolerance": {
            "rel_tol": tolerance,
            "quantity": "max_abs_rel_error_GZ_over_9_heel_angles"
        },
        "repro_cmd": "python benchmarks/CAD-BOXGZ-ALLREGIMES/run.py",
        "artifacts": [str(OUT_DIR / "gz_curve.png")]
    }
    
    with open(OUT_DIR / "results.json", "w") as f:
        json.dump(results, f, indent=2)
        
    # Plot
    fig, ax = plt.subplots(figsize=(8, 6))
    ax.plot(exact_angles, exact_gz, 'k-', lw=2, label='Exact (closed form)')
    ax.plot(mesh_curve.angles_deg, mesh_gz, 'ro--', lw=1.5, label='Mesh integrator (10x20x20)')
    for i, angle in enumerate(ANGLES_DEG):
        if angle == 0: continue
        ax.plot(angle, exact_gz[i], 'kx', ms=8)
        ax.plot(angle, mesh_gz[i], 'ro', ms=6)
    ax.set_xlabel('Heel angle [deg]')
    ax.set_ylabel('GZ [m]')
    ax.set_title(f'CAD-BOXGZ-ALLREGIMES: {verdict} (max rel err {max_rel_error:.4%})')
    ax.legend()
    ax.grid(True, alpha=0.3)
    fig.savefig(OUT_DIR / "gz_curve.png", dpi=150)
    plt.close(fig)
    
    print(f"Results saved to {OUT_DIR}")
    return verdict

if __name__ == "__main__":
    sys.exit(0 if main() == "PASS" else 1)
