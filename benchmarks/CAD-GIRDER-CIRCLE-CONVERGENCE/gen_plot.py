#!/usr/bin/env python3
"""Generate convergence plot for CAD-GIRDER-CIRCLE-CONVERGENCE."""
import json
import math
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import os

out_dir = "runs/case_cad_girder_circle_convergence"
with open(os.path.join(out_dir, "results.json")) as f:
    results = json.load(f)

sides = [r["sides"] for r in results]
rel_errors = [r["rel_error"] for r in results]
conv_coeffs = [r["convergence_coefficient"] for r in results]

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 5))

# Plot 1: Convergence of second moment
ax1.loglog(sides, rel_errors, 'o-', label='Measured rel error')
# Theoretical 1/n^2 curve
n_theory = [16, 64, 256, 1024]
coeff = 4.0 * math.pi**2 / 3.0
theory_errors = [coeff / (n**2) for n in n_theory]
ax1.loglog(n_theory, theory_errors, '--', label=f'Theoretical 1/n^2 (C={coeff:.4f})')
ax1.set_xlabel('Number of sides (n)')
ax1.set_ylabel('Relative error |I_poly - I_exact| / I_exact')
ax1.set_title('Convergence of Second Moment: Inscribed Polygon vs Circle')
ax1.legend()
ax1.grid(True, which='both', ls=':')

# Plot 2: Convergence coefficient
ax2.plot(sides, conv_coeffs, 'o-', label='Measured C = rel_err * n^2')
ax2.axhline(y=coeff, color='r', linestyle='--', label=f'Theoretical C = 4π²/3 ≈ {coeff:.4f}')
ax2.set_xlabel('Number of sides (n)')
ax2.set_ylabel('Convergence coefficient C')
ax2.set_title('Convergence Coefficient: C → 4π²/3')
ax2.legend()
ax2.grid(True, ls=':')

plt.tight_layout()
plt.savefig(os.path.join(out_dir, "convergence_plot.png"), dpi=150)
print("Plot saved to convergence_plot.png")
