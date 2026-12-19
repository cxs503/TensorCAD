#!/usr/bin/env python3
"""Generate report figures for CAD-NURBS-KNOT-INSERTION-INV audit."""
import json
import math
import base64
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

# Load results
results_path = Path("runs/CAD-NURBS-KNOT-INSERTION-INV/results.json")
if results_path.exists():
    with open(results_path) as f:
        results = json.load(f)
else:
    # Fallback to verdict.json if results.json is not found
    verdict_path = Path("benchmarks/CAD-NURBS-KNOT-INSERTION-INV/verdict.json")
    with open(verdict_path) as f:
        results = json.load(f)

# Extract data
got = results.get("got", results)
cross_checks = results.get("cross_checks", {})
density = cross_checks.get("evaluation_density", [])
incremental = cross_checks.get("incremental_insertion", [])

# Plot 1: Evaluation density sensitivity
if density:
    n_evals = [d["n_eval"] for d in density]
    deviations = [d["max_pointwise_deviation_m"] for d in density]
    radial_errors = [d["max_radial_error_m"] for d in density]

    fig, ax = plt.subplots(figsize=(8, 6))
    ax.semilogy(n_evals, deviations, 'o-', label='Max Pointwise Deviation')
    ax.semilogy(n_evals, radial_errors, 's-', label='Max Radial Error')
    ax.axhline(y=1e-12, color='r', linestyle='--', label='Tolerance (1e-12)')
    ax.set_xlabel('Number of Evaluation Points')
    ax.set_ylabel('Error (m)')
    ax.set_title('Evaluation Density Sensitivity')
    ax.legend()
    ax.grid(True, which='both')
    fig.savefig('runs/CAD-NURBS-KNOT-INSERTION-INV/density_sensitivity.png', dpi=100, bbox_inches='tight')
    plt.close(fig)

# Plot 2: Incremental insertion
if incremental:
    steps = [f"u={i['u']}, t={i['cumulative_times']}" for i in incremental]
    devs = [i["max_pointwise_deviation_m"] for i in incremental]
    cps = [i["control_points"] for i in incremental]

    fig, ax1 = plt.subplots(figsize=(8, 6))
    color = 'tab:blue'
    ax1.set_xlabel('Insertion Step')
    ax1.set_ylabel('Max Pointwise Deviation (m)', color=color)
    ax1.plot(steps, devs, 'o-', color=color, label='Deviation')
    ax1.tick_params(axis='y', labelcolor=color)
    ax1.axhline(y=1e-12, color='r', linestyle='--', label='Tolerance (1e-12)')

    ax2 = ax1.twinx()
    color = 'tab:red'
    ax2.set_ylabel('Control Points', color=color)
    ax2.plot(steps, cps, 's-', color=color, label='Control Points')
    ax2.tick_params(axis='y', labelcolor=color)

    fig.tight_layout()
    fig.savefig('runs/CAD-NURBS-KNOT-INSERTION-INV/incremental_insertion.png', dpi=100, bbox_inches='tight')
    plt.close(fig)

print("Figures generated successfully.")
