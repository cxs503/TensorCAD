import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import json

# Load results
with open('runs/case_cad_voxel_ellipsoid/results.json', 'r') as f:
    data = json.load(f)

resolutions = [row['resolution'] for row in data['rows']]
rel_errors = [row['rel_error_volume'] for row in data['rows']]
ref_vol = data['ref_volume_m3']
volumes = [row['volume_m3'] for row in data['rows']]

# Plot 1: Volume vs Resolution
plt.figure(figsize=(10, 5))
plt.plot(resolutions, volumes, 'o-', label='Voxel Volume')
plt.axhline(y=ref_vol, color='r', linestyle='--', label='Analytic Volume')
plt.xlabel('Resolution (N)')
plt.ylabel('Volume (m³)')
plt.title('Ellipsoid Volume Convergence')
plt.legend()
plt.grid(True)
plt.savefig('runs/case_cad_voxel_ellipsoid/convergence_volume.png')
plt.close()

# Plot 2: Relative Error vs Resolution
plt.figure(figsize=(10, 5))
plt.plot(resolutions, rel_errors, 's-', label='Rel. Error')
plt.axhline(y=0.02, color='g', linestyle='--', label='Tolerance (2%)')
plt.xlabel('Resolution (N)')
plt.ylabel('Relative Error')
plt.title('Ellipsoid Volume Relative Error')
plt.legend()
plt.grid(True)
plt.yscale('log')
plt.savefig('runs/case_cad_voxel_ellipsoid/convergence_error.png')
plt.close()

print("Plots generated.")
