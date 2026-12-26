# NGO-01 / NGO-02 geometry-side CPU benchmark

Refs #1075. Unit chord closed-tail NACA 00xx, Fourier ConditionalTSDF from TensorCAD, FP64.
The one-dimensional state is normalized thickness, not a learned free-form latent space.
The label oracle calculates polygon signed distance; the prediction and root
finder use only the trained neural field. Five distinct training thicknesses,
four held-out thicknesses, 8192 independently sampled validation points.
Vertical surface root checks exclude the leading/trailing 10% of chord.

```bash
pip install -e '.[neural]'
python benchmarks/neural_airfoil/run.py --output ngo01-results
```

The run exits nonzero on failed thresholds; JSON and non-executable safetensors
weights are produced for completed runs. An initial unchunked local run was killed
(exit 137); precomputing labels in bounded chunks fixed the resource issue.
Actual local result: cpu_evidence_20261226.json, PyTorch 2.16.0+cpu, 2000 steps,
seed 42. The local run used the actual retrieved field.py and neural_geometry.py,
not a reimplementation, but is not a full checkout/package regression.

The D2Q9 check uses fluid-to-solid cut links at chord/64 and thickness .11.
Implicit dq/dt is compared with central differences on the same learned surface.
This is a sampled fixed-topology derivative test; the root bracket and non-grazing
slope do not certify unique intersections. No BFL populations, drag or time
integration run. No general SDF guarantee, continuous geometry certification, or
independent physical solver validation. The geometry-only gate must not be read
as CFD acceptance.

## Cross-repository audit (2026-12-26)

| Repository | Checked revision | Reuse | Latest commit push CI returned |
|---|---|---|---|
| TensorCAD | 4c6ce8db0e2ec5020d485df760c6b17951de3a50 | FieldConfig, ConditionalTSDF, latent decoder, #1075 constraint exchange | no runs returned |
| TensorLBM | d7ac7ff54582ebb315eb66a3d9549d10f6784b2e | BFL boundary and R40 event diagnostics | governance and CPU numerical integrity success; CI pending, model units queued |
| TensorFEM | e38faad514422edee1b4459be1741f79f8037eb6 | flow/airfoil.py body-fitted Q2 section solver | no runs returned |
| TensorFVM | 1107f61eee029561d790712405d261455885aae1 | benchmark_airfoil.py viscous benchmark (inviscid panel module is not a drag verifier) | no runs returned |
| TensorAI4S | bfaa1f3aba062a56ba0bf06b61281b6cfa001a5c | PFM-01–05 merged; airfoil code search returned no results | cylinder failed |

## Next acceptance gates

- NGO-01: full contour (tips, topology, area), multi-parameter/latent geometry family.
- NGO-02: TensorLBM common BFL kernel consumes neural q; gradient of population update
  and force, q=.5 branch, changes in link topology and upstream fluid validity.
- NGO-03: actual CPU low-Re matched CFD, time/mesh convergence, area and thickness
  constraints, held-out final drag; no claim from geometric surface area.
- NGO-04: same bounds, initial shape, solver settings and budget for analytic
  parameterized vs neural geometry; distinguish neural representation from free-form design.
- NGO-05: independent fitted FEM/FVM calculation of the SAME learned contour;
  existing FEM naca00xx_mesh accepts analytic thickness only and is not yet that adapter.
- NGO-06: only after 2D validation, SUBOFF adaptive geometry/physics, high Re and FP64 baseline.
- NGO-07: AI4S training data and independently verified acceleration after cylinder CI repair.

Independent review and PR CI required. No mock or skipped physics gate.
