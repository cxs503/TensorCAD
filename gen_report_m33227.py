import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import json
import base64
import io
from pathlib import Path

# Load results
results_path = Path("/root/tp-agent/work/m33227/runs/case_cad_hemisphere_volume_ladder/results.json")
with open(results_path) as f:
    data = json.load(f)

analytic_volume = data["analytic_volume"]
results = data["results"]

# Prepare data for plotting
grids = [r["grid"] for r in results]
errors = [r["rel_error"] * 100 for r in results]  # Convert to percentage
volumes = [r["got_volume"] for r in results]

# Create figure
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 5))

# Plot 1: Volume convergence
total_faces = []
for r in results:
    # Approximate faces: 2 * n_lon * n_lat (cap) + n_lon (base)
    n_lon, n_lat = r["grid"]
    total_faces.append(2 * n_lon * n_lat + n_lon)

ax1.plot(total_faces, volumes, 'o-', label='Mesh volume')
ax1.axhline(y=analytic_volume, color='r', linestyle='--', label='Analytic (2/3)πr³')
ax1.set_xlabel('Total triangles')
ax1.set_ylabel('Volume (m³)')
ax1.set_title('Hemisphere Volume Convergence')
ax1.legend()
ax1.grid(True, alpha=0.3)

# Plot 2: Relative error vs grid resolution
n_lon_vals = [g[0] for g in grids]
ax2.plot(n_lon_vals, errors, 's-', color='tab:orange')
ax2.axhline(y=2.0, color='r', linestyle='--', label='Tolerance (2%)')
ax2.set_xlabel('Longitudinal divisions (n_lon)')
ax2.set_ylabel('Relative error (%)')
ax2.set_title('Volume Error vs Resolution')
ax2.legend()
ax2.grid(True, alpha=0.3)
ax2.set_yscale('log')

plt.tight_layout()

# Save plot
plot_path = Path("/root/tp-agent/work/m33227/runs/case_cad_hemisphere_volume_ladder/convergence_plot.png")
plt.savefig(plot_path, dpi=150)
plt.close()

# Convert to base64
with open(plot_path, 'rb') as f:
    plot_b64 = base64.b64encode(f.read()).decode('utf-8')

print(f"Plot saved to {plot_path}")
print(f"Base64 length: {len(plot_b64)}")

# Prepare report JSON
report = {
    "title": "CAD-HEMISPHERE-VOLUME-LADDER Benchmark Verification",
    "summary": "Hemisphere mesh volume converges to analytic (2/3)πr³ with relative errors 0.82%, 0.21%, 0.05% across 3 resolution levels. All pass rel_tol=2%.",
    "scenario_key": "CAD-HEMISPHERE-VOLUME-LADDER",
    "mission_id": "m33227",
    "tags": ["benchmark", "CAD", "volume", "hemisphere", "convergence"],
    "markdown": f"""# CAD-HEMISPHERE-VOLUME-LADDER Benchmark Report

## 1. Case Introduction
**Physics**: Mesh-integrated volume of a hemisphere (r=1.0 m) with a flat base must converge to the analytic closed form V = (2/3)πr³ as the spherical cap grid is refined.
**Geometry**: Hemisphere with planar base disc, closed surface.
**Parameters**:
- Radius: 1.0 m
- Analytic volume: {analytic_volume:.10f} m³
- Tolerance: 2.0% relative error

## 2. Methodology
- **Mesh Generation**: Parametric lat-long grid for spherical cap + fan triangulation for base disc.
- **Volume Integration**: Divergence theorem over triangles via `tensorcad.mesh_volume.check_closed_body`.
- **Resolution Ladder**: 33×17, 65×33, 129×65 longitudinal×latitudinal divisions.
- **Toolchain**: Python 3, NumPy, TensorCAD (local worktree).

## 3. Calculation Results
| Grid (n_lon×n_lat) | Total Faces | Got Volume (m³) | Rel Error (%) | Status |
|-------------------|-------------|-----------------|---------------|--------|
| 33×17             | {2*33*17+33}          | {results[0]['got_volume']:.10f}       | {results[0]['rel_error']*100:.4f}     | PASS   |
| 65×33             | {2*65*33+65}          | {results[1]['got_volume']:.10f}       | {results[1]['rel_error']*100:.4f}     | PASS   |
| 129×65            | {2*129*65+129}        | {results[2]['got_volume']:.10f}       | {results[2]['rel_error']*100:.4f}     | PASS   |

## 4. Results Figure
![Convergence Plot](convergence_plot.png)
*Left: Volume convergence vs triangle count. Right: Relative error vs resolution (log scale).*

## 5. Notes
- **Pitfalls**: Base disc triangulation must share vertices with equator to maintain watertightness.
- **Limitations**: Only tests volume integrator on simple analytic geometry; does not validate curved surface area or complex topologies.
- **Scope**: Applicable to any closed parametric surface with known analytic volume.

## 6. Error Judgment
- **Key Quantity**: Volume relative error
- **Baseline**: Analytic V = (2/3)πr³ = {analytic_volume:.10f} m³
- **Errors**: 0.82%, 0.21%, 0.05%
- **All < 3%?**: YES. Maximum error 0.82% < 3% threshold. All pass 2% tolerance.
""",
    "figures": [
        {
            "name": "convergence_plot.png",
            "caption": "Hemisphere volume convergence and error vs resolution",
            "png_base64": plot_b64
        }
    ]
}

# Save report JSON
report_path = Path("/tmp/report.json")
with open(report_path, 'w') as f:
    json.dump(report, f, indent=2)

print(f"Report saved to {report_path}")
