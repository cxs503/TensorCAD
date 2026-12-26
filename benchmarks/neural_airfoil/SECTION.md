# Symmetric section handoff v1

TensorCAD owns the shape, its sensitivities, CSV and verification evidence.
TensorLBM and TensorFEM can consume the same table without importing the trainer.
This increment extends the geometry side of #1075 and #1096. The field model
and the core package API stay unchanged.

## Reproduce

From the repository root with the neural extra installed, run these commands.

```sh
python benchmarks/neural_airfoil/run.py --output ngo01-results
python benchmarks/neural_airfoil/check_section.py --weights ngo01-results/weights.safetensors --output ngo01-results/base.csv
python benchmarks/neural_airfoil/section.py --weights ngo01-results/weights.safetensors --output ngo01-results/trial.csv --t .12 --z .4
```

The first command trains the existing conditional field. The second checks the
baseline, projected derivatives, bounds, invalid controls and sampled geometry.
The last command exports one selected design. Scripts use CPU FP64 and one
Torch thread. The workflow trains from scratch and archives the new geometry,
validation, and safetensors weights. Exact reproducibility across Torch builds
or hardware is not assumed. The committed reference CSV and its SHA-256 in
`evidence/base.verification.json` identify the local design used by downstream
solvers. Check the digest before comparing exact-geometry runs.

## Geometry and units

The sidecar `<file>.csv.json` carries the schema name
`tensorcad.symmetric_section.v1`, the two controls, weight and CSV hashes, area
and maximum full thickness. The CSV has 1,025 FP64 cosine-spaced rows after the
header `x,y,dydz,dydt`. All lengths use unit chord. Use piecewise linear
interpolation of the ordered upper surface, mirror about y = 0 for the lower
surface and reverse both tangent signs on that lower surface. Join the tips
exactly once when constructing a closed polygon. The leading edge is at x = 0.
The positive x direction points downstream.

- t in [0.08, 0.16] conditions the trained field. The implicit derivative uses
  the local vertical slope at each learned crossing. The derivative is
  first order only. The code checks 33 points on each vertical bracket for
  extra sampled sign changes. Very close pairs of roots can still escape this
  test. It rejects non-finite, unbracketed and poorly conditioned roots.
- The baseline profile uses half of the predicted upper-minus-lower separation
  for x from 0.2 to 0.8. A quintic smoothstep blends that residual onto the
  analytic closed-tail NACA 00xx half-width in [0.1,0.2] and [0.8,0.9].
  Both ends use the analytic profile to guarantee closure.
- z in [-0.65, 0.65] is an explicit redistribution parameter. It multiplies
  the entire unprojected section by exp(z (2x - 1)). Positive z shifts
  material aft. A single scale factor restores the discrete trapezoidal area
  measured at t = 0.12 and z = 0 on the same grid. Both CSV tangents include
  this projection. Consequently t need not equal the final maximum thickness.
  For fixed t, a downstream solver can regenerate z variants from the z = 0
  half-width by applying the same exponential and normalizing again.

The verification checks the exported coordinates and tangents by exact CSV
round-trip. It compares the baseline to the analytic reference, interpolates
the exported polyline onto 4,097 cosine samples and compares with a fresh
evaluation there. Centered finite differences use steps of 1e-5. The
sensitivity check uses three interior designs and tests t at both z bounds.
The analytic tip blend, symmetry and projected area constrain the design
family. They leave a one-dimensional neural condition and one explicit shape
parameter. The geometry check provides no flow or drag validation.
