# Mixed bounded and free IGES faces at design draft

The independent rectangular-prism reference is 4 m long, 2 m wide and submerged to 1 m. Its displacement is 8 m³. The [IGES input](mixed_prism.igs) describes one side in millimetres. One free type-128 surface spans x = 0–2 m. A type-143 wrapper clips a second basis spanning x = 2–6 m to x = 2–4 m. Its type-141 boundary carries both a model-space and a parameter-space type-126 spline. Reflection supplies the other side. There is no fitted model scale.

Run from the repository root with Python 3.10 or newer.

```sh
PYTHONPATH=. python tools/baseline_fleet/verify_mixed_prism.py --check
PYTHONPATH=. python -m pytest -q tests/test_mixed_iges_prism.py tests/test_iges_trim_binding.py tests/test_fleet_trim_intake.py tests/test_iges_surface_census.py
```

With 0.1 m longitudinal and vertical spacing and 120 points per waterline, the reconstructed meshes are closed and edge-manifold at 10, 20 and 40 surface samples/m. Their maximum absolute volume error is 1.78 × 10⁻¹⁵ m³. On the same bytes the parent implementation at 975946b returned 12 m³ at 10 samples/m, a 50% overestimate. Integrating the entire support of the bounded face adds a 2 m × 2 m × 1 m block. Evaluating only the bounded face would instead omit the independent forward half. The [machine-readable results](result.json) include the input digest.

The Japan Bulk Carrier workshop IGES also mixes bounded and independent patches. This analytic test verifies the import and volume computation for the supplied prism. Reassessment of the real hull displacement requires the official geometry, its digest, and the published model scale and draft. [Independent JBC entity inventory and evaluation](https://github.com/NVIDIA/cuRF/blob/b4df2e1a42620eeac9f1b89d9da7e74b19c68b2c/examples/simulation/scenarios/maritime/wake-sar/study/w9_hulls.py)
