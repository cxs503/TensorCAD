# Fixed-instance neural geometry from a mesh

This increment fits **one closed triangular surface** into the same conditional
Fourier MLP family used by existing neural geometry objects. The canonical result
is a safetensors weight file plus a versioned NGO manifest. The mesh supplies
training labels and independent holdout samples; it is not loaded at query time.

This is a fixed-instance experiment. It does not train a ship-family generator,
expose untrained design controls, or establish a solver-ready hull.

## Run

Install the optional runtime in the TensorCAD checkout:

~~~sh
python -m pip install -e '.[neural,test]'
python -m pytest tests/test_neural_normalization_contract.py tests/test_neural_mesh_fit.py \
  tests/test_neural_feature_samples.py tests/test_field_validity_domain.py -q
~~~

The public entry point accepts a TensorCAD Mesh with vertices in metres and an
explicit coordinate frame:

~~~python
from tensorcad.geometry import Mesh
from tensorcad.neural.mesh_fit import fit_mesh
from tensorcad.neural.objects import field_from_object
from tensorcad.geometry_field import to_mesh

reference = Mesh(vertices, faces, units="m", coordinate_frame="x_forward_y_port_z_up")
result = fit_mesh("candidate.ngo", reference, steps=2500, seed=503)
field = field_from_object(result.bundle)
print(result.passed, result.metrics)
sampled = to_mesh(field, resolution=(192, 64, 64))
candidate_mesh = sampled.mesh
~~~

The fitting function always retains the trained candidate and its measured
passed/failed field report. It refuses to overwrite a nonempty target directory.
A persisted transaction means that the candidate was saved; it does not mean
that the candidate passed.

A consuming application must check result.passed and add its own extracted-mesh
gates before accepting candidate_mesh. Failed candidates can still be reloaded,
inspected and extracted for diagnosis.

## Coordinates and compatibility

The new architecture contract is tensorcad.mlp_fourier_isotropic.v1. It uses the
same ConditionalTSDF network but declares its physical input/output transform:

- u = (x - center_m) / scale_m
- F(x) = scale_m * f(u)
- grad F(x) = grad f(u)

One positive scalar applies to all three axes. Dividing coordinates separately
by length, beam and depth would not preserve the Euclidean distance metric.

The padded domain is mapped inside [-0.8, 0.8] on its longest axis. Fourier
features are periodic outside that interval. **Only the declared physical bounds
are the validated query domain; evaluating across an arbitrarily larger fluid
domain can repeat geometry.** A future solver adapter must handle that domain
explicitly.

The architecture identifier is a compatibility guard. Older TensorCAD readers
reject it rather than ignoring the normalization and producing a wrong-sized
object. New readers reject missing, anisotropic, nonfinite or nonpositive
normalization. Existing tensorcad.mlp_fourier.v1 sphere bundles retain identity
coordinates and their radius control.

New fixed-instance bundles contain one constant conditioning value, 0.0, and
no exposed editable controls. Requesting radius or another conditioned edit
raises instead of pretending that such an edit was trained. The sphere dent
operation also rejects these objects.

## Extraction stays inside the validated domain

`GeometryField.validity_bounds()` declares an optional query domain, separately
from the geometric surface enclosure returned by `bounds()`. Its default is
`None`, preserving the padded extraction of existing analytic fields and legacy
sphere bundles. Normalized mesh-fit objects return their declared physical box.

For such objects, both `to_mesh(field, ...)` and `extract_object(...)` sample the
exact declared box. They do not expand it by margin cells or irrational grid
offsets. All actual grid samples on its six boundary faces must be finite and
strictly above the zero isovalue. A failed boundary check raises an extraction
error; no cap is invented and no disconnected component is discarded.

The lower-level equivalent is:

~~~python
extract_surface(evaluate, minimum, maximum, resolution,
                margin=0, require_positive_boundary=True)
~~~

The boundary condition concerns the sampled grid used for extraction. It is not
a proof about the continuous network between samples or outside its domain.
Topology, shape error and resolution refinement remain required downstream.

## Evidence and gates

Before sampling the oracle, the fitter checks finite vertices, integer triangle
indices, closure, edge and vertex manifoldness, consistent winding, positive
enclosed volume and a single connected component. This is not a complete
self-intersection test.

MeshSDFField uses its spatial triangle index for nearest-surface distance and
ray-parity sign. Training labels are cached once. Separate seeded random streams
generate the training corpus, held-out field queries and area-weighted surface
probes; holdout errors are not training losses.

The training corpus gives extra coverage to reference creases, selected by the
dihedral angle between adjacent triangles. Coplanar triangulation diagonals are
excluded. The default `feature_fraction=0.25` allocates half of that fraction to
length-uniform edge points with zero-distance labels, one quarter to area-uniform
samples on incident reference triangles, and the remainder to noisy nearby
signed-distance samples. Counts use integer rounding. Edge samples have weight
16, incident-face samples weight 8, and ordinary surface samples weight 4. The
incident-face sampler covers the selected triangles; it does not project points
onto a model prediction. This sampling uses only reference geometry and the
training random stream; failed validation coordinates are never inserted into
the training set.

An additional reference surface corpus supplies both zero-distance anchors and
outward-normal targets. Its size is `min(8192, training_samples)`. The requested
feature fraction is sampled by area on crease-adjacent reference triangles, and
the remaining points are sampled by area on the complete reference surface.
When no creases are selected, the entire corpus comes from the complete surface.

The default `surface_anchor_weight=4.0` penalizes squared normalized field values
at these surface points, whose reference distance is zero. Independently,
`normal_loss_weight=0.05` supervises the physical field gradient there. Because
the normalization is isotropic, the normalized network gradient equals the
physical field gradient. Its squared error is scaled by
`(truncation_m / scale_m)**2` to combine it with the normalized distance loss.
Setting either weight to zero disables that objective; setting both to zero
leaves the original sampled-distance objective. Training records keep the
distance, anchor and normal losses separate. None is an independent accuracy
measurement. Reference normals and feature edges are not dependencies of the
saved field at inference time.

The synthetic surface-supervision tests check incident-face positions, outward
normals and area probabilities against an analytic box. Real small training runs
verify that either extra objective changes the optimizer gradient, disabling
both preserves the distance-only objective, and scaling all physical lengths
together preserves the joint normalized training result. These are
implementation checks, not convergence guarantees.

`FieldConfig(width=..., layers=..., bands=...)` controls the persisted network
capacity. More optimization steps, a larger training corpus or a wider model
change the computational budget, not the acceptance tolerances. Record these
choices and retain unsuccessful runs when comparing experiments.

The field report measures:

- physical field MAE against clipped reference distances;
- normal-segment zero-root coverage, including missing, multiple, reversed and
  nonfinite segments;
- mean, p95 and sampled maximum physical normal-root displacement.

Default field gates are MAE <= 0.03 m, p95 normal displacement <= 0.02 m,
sampled maximum <= 0.05 m and normal coverage >= 0.99. These values are recorded
in validation.json. They are experiment thresholds, not universal marine-design
accuracy requirements.

A normal-ray measure is one-directional and sampled. It cannot rule out a remote
spurious component. The consuming workflow must additionally check both
surface-to-surface directions, extracted topology, boundary clearance, enclosed
volume and relevant numerical quantities. Resolution refinement and downstream
physical verification are separate evidence.

The network trains against truncated signed-distance labels. Its output is not
clamped and is not certified to be an exact or globally bounded SDF. Do not
replace actual zero-root finding with q = F / grid_spacing.

## Execution status

The [native software verification record](experiments/2026-12-08-neural-mesh/software-verification.json)
includes exact commands, runtime versions, source hashes and logs: 82 tests
passed, and the unchanged 85% neural coverage gate measured 92.45% combined
statement/branch coverage. Focused Ruff and type checks also passed. This is
local execution evidence; it does not claim that remote CI has run.

This document defines reproducible commands and acceptance behavior. It contains
no claimed ship training score or solver result. Unit tests use a small translated
box and an explicit synthetic network solely for transform/extraction checks.
A private downstream application may supply its own proprietary geometry without
publishing that geometry in TensorCAD.
