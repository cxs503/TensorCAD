#!/usr/bin/env python3
"""Benchmark runner for CAD-HEMISPHERE-VOLUME-LADDER.

Generates hemisphere meshes with varying resolution and computes their
integrated volumes via tensorcad's divergence-theorem integrator.
Compares against the analytic closed form V = (2/3)*pi*r^3.
"""
import argparse
import json
import math
import os
import sys
from pathlib import Path

import numpy as np

# Ensure tensorcad is importable from the worktree
# __file__ is in benchmarks/CAD-HEMISPHERE-VOLUME-LADDER/
# parent.parent.parent is the worktree root
sys.path.insert(0, str(Path(__file__).resolve().parent.parent.parent))

from tensorcad.mesh_volume import check_closed_body
from tensorcad.mesh_xval import TriMesh


def generate_hemisphere_mesh(r: float, n_lon: int, n_lat: int, include_base: bool = True) -> TriMesh:
    """Generate a closed hemisphere mesh (spherical cap + optional flat base).

    Parameters
    ----------
    r : float
        Radius of the hemisphere.
    n_lon : int
        Number of longitudinal divisions (meridians).
    n_lat : int
        Number of latitudinal divisions (parallels) on the cap.
    include_base : bool
        If True, includes the flat circular base disc.

    Returns
    -------
    TriMesh
        A tensorcad TriMesh object with points and faces.
    """
    # Spherical cap vertices (theta from 0 to pi/2, phi from 0 to 2*pi)
    # theta: 0 at north pole, pi/2 at equator
    # phi: 0 to 2*pi around the axis
    theta_vals = np.linspace(0, np.pi / 2, n_lat + 1)
    phi_vals = np.linspace(0, 2 * np.pi, n_lon, endpoint=False)

    # Create vertex grid
    theta_grid, phi_grid = np.meshgrid(theta_vals, phi_vals, indexing='ij')
    
    # Convert to Cartesian coordinates
    x = r * np.sin(theta_grid) * np.cos(phi_grid)
    y = r * np.sin(theta_grid) * np.sin(phi_grid)
    z = r * np.cos(theta_grid)
    
    # Flatten and collect vertices
    vertices_cap = np.column_stack([x.ravel(), y.ravel(), z.ravel()])
    n_cap_verts = len(vertices_cap)
    
    # Create faces for the cap
    faces_cap = []
    for i in range(n_lat):
        for j in range(n_lon):
            # Current quad indices
            idx00 = i * n_lon + j
            idx01 = i * n_lon + (j + 1) % n_lon
            idx10 = (i + 1) * n_lon + j
            idx11 = (i + 1) * n_lon + (j + 1) % n_lon
            
            # Two triangles per quad (consistent winding)
            faces_cap.append([idx00, idx10, idx01])
            faces_cap.append([idx01, idx10, idx11])
    
    faces_cap = np.array(faces_cap)
    
    if include_base:
        # Add flat base disc (circle at z=0)
        # Center vertex index
        center_idx = n_cap_verts
        
        # Equator vertices are the last row of the grid
        # Their indices in vertices_cap are n_lon * n_lat to n_lon * (n_lat + 1) - 1
        equator_start_idx = n_lon * n_lat
        
        # Create base faces (fan from center to equator)
        faces_base = []
        for j in range(n_lon):
            v0 = center_idx
            v1 = equator_start_idx + j
            v2 = equator_start_idx + (j + 1) % n_lon
            faces_base.append([v0, v1, v2])
        
        faces_base = np.array(faces_base)
        
        # Combine
        points = np.vstack([vertices_cap, np.array([[0.0, 0.0, 0.0]])])
        faces = np.vstack([faces_cap, faces_base])
    else:
        points = vertices_cap
        faces = faces_cap
    
    return TriMesh(points=points, faces=faces, name="hemisphere")


def run_benchmark(out_dir: str):
    """Run the hemisphere volume ladder benchmark."""
    # Load case config
    case_path = Path(__file__).parent / "case.json"
    with open(case_path) as f:
        case = json.load(f)
    
    r = case["params"]["r_m"]
    grids = case["params"]["grids"]
    ref_value = case["ref"][0]["value"]
    rel_tol = case["tolerance"]["rel_tol"]
    
    # Analytic reference
    analytic_volume = (2.0 / 3.0) * math.pi * r**3
    analytic_area = 3.0 * math.pi * r**2  # curved (2*pi*r^2) + base (pi*r^2)
    
    results = []
    all_pass = True
    
    print(f"Running CAD-HEMISPHERE-VOLUME-LADDER benchmark")
    print(f"Radius: {r} m")
    print(f"Analytic volume: {analytic_volume:.10f} m^3")
    print(f"Analytic area: {analytic_area:.10f} m^2")
    print(f"Tolerance: {rel_tol*100:.1f}%")
    print("-" * 60)
    
    for n_lon, n_lat in grids:
        print(f"\nGrid: {n_lon}x{n_lat}")
        
        # Generate mesh
        mesh = generate_hemisphere_mesh(r, n_lon, n_lat, include_base=True)
        
        # Compute volume using tensorcad
        check = check_closed_body(
            mesh,
            name="hemisphere",
            family="analytic_solid",
            reference_volume=analytic_volume,
            reference_area=analytic_area
        )
        got_volume = check.measured_volume
        
        # Calculate error
        rel_error = abs(got_volume - analytic_volume) / abs(analytic_volume)
        passed = rel_error <= rel_tol
        
        result = {
            "grid": [n_lon, n_lat],
            "analytic_volume": analytic_volume,
            "got_volume": got_volume,
            "rel_error": rel_error,
            "rel_tol": rel_tol,
            "passed": passed
        }
        results.append(result)
        
        status = "PASS" if passed else "FAIL"
        print(f"  Got volume: {got_volume:.10f} m^3")
        print(f"  Rel error:  {rel_error:.6f} ({rel_error*100:.4f}%)")
        print(f"  Status:     {status}")
        
        if not passed:
            all_pass = False
    
    # Write results
    os.makedirs(out_dir, exist_ok=True)
    
    results_path = Path(out_dir) / "results.json"
    with open(results_path, 'w') as f:
        json.dump({
            "case": case,
            "analytic_volume": analytic_volume,
            "results": results,
            "all_passed": all_pass
        }, f, indent=2)
    
    print(f"\nResults written to {results_path}")
    
    # Write verdict
    error_values = [r["rel_error"] for r in results]
    volume_values = [r["got_volume"] for r in results]
    
    verdict = {
        "mission_id": "m33227",
        "round": 1,
        "verdict": "PASS" if all_pass else "FAIL",
        "ref": {
            "unit": "m^3",
            "value": analytic_volume,
            "source": "Analytic closed form for hemisphere volume: V = (2/3)*pi*r^3",
            "locator": "MathWorld, 'Hemisphere Volume'"
        },
        "got": {
            "unit": "m^3",
            "values": volume_values
        },
        "rel_error": {
            "unit": "ratio",
            "values": error_values
        },
        "tolerance": {
            "rel_tol": rel_tol,
            "quantity": "volume"
        },
        "repro_cmd": f"python {case_path} --out {out_dir}",
        "artifacts": [str(results_path)],
        "notes": f"All grids passed: {all_pass}. Errors: {[f'{e:.6f}' for e in error_values]}"
    }
    
    verdict_path = Path(__file__).parent / "verdict.json"
    with open(verdict_path, 'w') as f:
        json.dump(verdict, f, indent=2)
    
    print(f"Verdict written to {verdict_path}")
    return all_pass


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Run CAD-HEMISPHERE-VOLUME-LADDER benchmark")
    parser.add_argument("--out", type=str, default="runs/case_cad_hemisphere_volume_ladder",
                        help="Output directory for results")
    args = parser.parse_args()
    
    success = run_benchmark(args.out)
    sys.exit(0 if success else 1)
