# Reflecting a conditioned scalar field across coordinate planes

The optional `tensorcad.neural.field.even_extension` evaluates one scalar per query. It leaves the model and state untouched. A consumer must supply the coordinate axes and the half-width in the field's **input units**. With a diameter-normalized model, 0.01 means one percent of a nominal diameter. No automatic unit conversion, training or mesh extraction is performed.

```python
import torch
from tensorcad.neural.field import even_extension

def field(p, state):
    return p.square().sum(1) - state.square() + 0.002 * p[:, 2]

points = torch.tensor([[0.5, 0., 0.], [0.49, 0.02, -0.001]],
                      dtype=torch.float64, requires_grad=True)
radius = torch.full((2,), 0.5, dtype=points.dtype, requires_grad=True)
value = even_extension(field, points, radius, axes=(1, 2), width=0.01)
dx, dr = torch.autograd.grad(value.sum(), (points, radius))
assert dx[0, 2] == 0 and torch.isfinite(dr).all()
```

For coordinate magnitude r, let u = min(1, r/width). The negative sample receives weight (1−u)²(1+2u)/2, the positive sample the complementary weight. Both samples coincide at zero. Opposite normal slopes cancel there. At the outer edge the negative weight and its derivative vanish. The hard fold is recovered outside the band. Repeating the operation for up to three different axes gives a tensor product and retains the field's state derivatives.

## Bounds and checks

- The callable must be finite, pointwise and continuously differentiable on all queried points, including the reflected negative band and intersections. No extrapolation beyond a field's validity domain is authorized by this helper. Models defined only in a positive orthant require separate handling. Queries outside the transition band avoid out-of-band negative samples.
- Symmetry changes the represented field if the original model contains asymmetric components. Distances, topology, surface normals and other derived quantities require independent checks. The implementation evaluates the callable up to eight times. Use it as an explicit query adapter. The original model serialization stays unchanged. Record width, axes and coordinate units alongside the weights.
- With the neural extra installed run `python -m unittest discover -s tests -p 'test_neural_reflection.py' -v`. The analytic sphere, gradient at the plane and join, reflection intersection, weight/state derivatives, malformed inputs and invalid outputs are covered. Four local tests passed.
- The TensorPapers R37 companion uses the frozen R33c sphere-family weights, axes (1,2) and width 0.01. Relative to the hard-folded network, the largest sampled radial change was 3.11624e−5 nominal diameters over 2112 directions. At one half-link event the D8 quarter lattice retained the same 70 interior sites and 294 oriented links. This sampled near-sphere example is not a topology guarantee. The flow, boundary scheme and engineering validation remain downstream responsibilities.
