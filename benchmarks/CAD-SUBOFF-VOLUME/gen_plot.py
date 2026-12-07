import json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from pathlib import Path
import base64
import io

# Load results
results_path = Path("/root/tp-agent/work/m30550/benchmarks/CAD-SUBOFF-VOLUME/runs/results.json")
with open(results_path) as f:
    results = json.load(f)

ref_vol = 0.699211
ref_area = 5.988264

# Plot convergence
fig, ax1 = plt.subplots()

grids = [r["grid"] for r in results]
volumes = [r["volume_m3"] for r in results]
areas = [r["wetted_area_m2"] for r in results]
total_cells = [g[0] * g[1] * g[1] for g in grids] # Approximate total cells

ax1.plot(total_cells, volumes, 'o-', label='Mesh Volume', color='blue')
ax1.axhline(y=ref_vol, color='red', linestyle='--', label='Reference Volume')
ax1.set_xlabel('Total Cells (approx)')
ax1.set_ylabel('Volume (m³)')
ax1.set_title('SUBOFF Volume Convergence')
ax1.legend()
ax1.grid(True)

# Save plot
plot_path = Path("/root/tp-agent/work/m30550/benchmarks/CAD-SUBOFF-VOLUME/runs/convergence.png")
fig.savefig(plot_path)
plt.close()

# Convert to base64
with open(plot_path, "rb") as f:
    plot_b64 = base64.b64encode(f.read()).decode('utf-8')

print(f"Plot saved to {plot_path}")
print(f"Base64 length: {len(plot_b64)}")
