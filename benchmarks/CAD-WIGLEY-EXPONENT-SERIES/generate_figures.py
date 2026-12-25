#!/usr/bin/env python3
"""Generate figures and report for CAD-WIGLEY-EXPONENT-SERIES benchmark."""
from __future__ import annotations

import json
import base64
import io
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec

# Load results
results_path = Path(__file__).parent.parent / "runs" / "case_cad_wigley_exponent_series" / "results.json"
with open(results_path) as f:
    results = json.load(f)

pairs = results["exponent_pairs"]
quantities = results["quantities"]
pair_results = results["pair_results"]

# ----------------------------------------------------------------------- figures

fig, axes = plt.subplots(3, 3, figsize=(18, 15))
axes = axes.flatten()

for idx, qty in enumerate(quantities):
    ax = axes[idx]
    errors = []
    labels = []
    for pr in pair_results:
        for qr in pr["quantity_results"]:
            if qr["quantity"] == qty:
                errors.append(qr["abs_rel_error"])
                labels.append(f"({pr['n']},{pr['m']})")
                break
    
    ax.bar(range(len(errors)), errors, color='steelblue', alpha=0.8)
    ax.axhline(y=results["tolerance_rel"], color='red', linestyle='--', label=f'tol={results["tolerance_rel"]}')
    ax.set_xlabel('Exponent pair index')
    ax.set_ylabel(f'Abs rel error ({qty})')
    ax.set_title(f'{qty}')
    ax.set_xticks(range(len(errors)))
    ax.set_xticklabels(labels, rotation=45, ha='right', fontsize=7)
    ax.legend(fontsize=8)
    ax.set_yscale('log')
    ax.grid(True, alpha=0.3)

# Hide unused subplot
axes[8].set_visible(False)

fig.suptitle('CAD-WIGLEY-EXPONENT-SERIES: Mesh vs Analytic Relative Errors\n'
             f'Grid: {results["grid"]["nx"]}×{results["grid"]["nz"]}, '
             f'Max err: {results["max_abs_relative_error"]:.2e}',
             fontsize=14, fontweight='bold')
plt.tight_layout()
fig.savefig(str(Path(__file__).parent.parent / "runs" / "case_cad_wigley_exponent_series" / "errors_by_quantity.png"), dpi=150)
plt.close()

# Figure 2: Max error per pair
fig2, ax2 = plt.subplots(1, 1, figsize=(12, 6))
max_errors = []
for pr in pair_results:
    max_err = max(qr["abs_rel_error"] for qr in pr["quantity_results"])
    max_errors.append(max_err)

x_pos = range(len(pairs))
ax2.bar(x_pos, max_errors, color='coral', alpha=0.8)
ax2.axhline(y=results["tolerance_rel"], color='red', linestyle='--', label=f'tol={results["tolerance_rel"]}')
ax2.set_xlabel('Exponent pair index')
ax2.set_ylabel('Max abs rel error')
ax2.set_title('Max Relative Error per (n, m) Pair')
ax2.set_xticks(x_pos)
ax2.set_xticklabels([f"({p[0]},{p[1]})" for p in pairs], rotation=45, ha='right')
ax2.legend()
ax2.set_yscale('log')
ax2.grid(True, alpha=0.3)
plt.tight_layout()
fig2.savefig(str(Path(__file__).parent.parent / "runs" / "case_cad_wigley_exponent_series" / "max_error_per_pair.png"), dpi=150)
plt.close()

# Figure 3: Reference vs Measured for key quantities
fig3, axes3 = plt.subplots(2, 3, figsize=(18, 10))
axes3 = axes3.flatten()

for idx, qty in enumerate(["displacement_volume", "waterplane_area", "block_coefficient", 
                           "prismatic_coefficient", "midship_coefficient", "vertical_centre_buoyancy"]):
    ax = axes3[idx]
    refs = []
    gots = []
    for pr in pair_results:
        for qr in pr["quantity_results"]:
            if qr["quantity"] == qty:
                refs.append(qr["reference"])
                gots.append(qr["measured"])
                break
    
    ax.scatter(refs, gots, color='steelblue', s=60)
    min_val = min(min(refs), min(gots))
    max_val = max(max(refs), max(gots))
    ax.plot([min_val, max_val], [min_val, max_val], 'r--', alpha=0.5, label='y=x')
    ax.set_xlabel('Reference')
    ax.set_ylabel('Measured')
    ax.set_title(f'{qty}')
    ax.legend()
    ax.grid(True, alpha=0.3)

axes3[5].set_visible(False)
fig3.suptitle('Reference vs Measured: Key Quantities', fontsize=14, fontweight='bold')
plt.tight_layout()
fig3.savefig(str(Path(__file__).parent.parent / "runs" / "case_cad_wigley_exponent_series" / "ref_vs_meas.png"), dpi=150)
plt.close()

print("Figures generated successfully.")
