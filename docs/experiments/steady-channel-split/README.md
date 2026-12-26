# Steady split with a fixed opening budget

TensorCAD owns the wall parameters, design constraint and link export. The
cross-repository check consumes the original TensorLBM D2Q9 and external BFL
interfaces through `validate_channel_links.solve`. No public API or
installed dependency changes. The small JavaScript reference is test-only.

## Problem

Two independent, fully developed, planar channels have the same uniform body
acceleration and viscosity. We change their heights to `10.3 + x` and
`10.3 - x` in base lattice units. The sum is always 20.6. Find the smallest
transfer in [0.055, 0.085] giving the first channel at least 51% of total
flux. The validation band for the offset study is [0.5100, 0.5102) in
fractional units. This is a benchmark choice. There is no junction, entrance
loss, varying pressure head or experimental calibration in this model.

The two lower walls are at 0.35, upper walls at 10.65 ± x. The base lattice
uses relaxation time 0.85, acceleration 0.00002, unit density, and
viscosity (tau - 0.5)/3. For refinement factor r we scale the wall
coordinates by r, the acceleration by 1/r³, and leave tau unchanged.
Each translation adds the same fraction of a local cell to both channels.
Flux uses trapezoidal integration through all fluid rows with zero velocity
at the two physical walls. Differentiating the final strip width matters.

## Reproduce

From the TensorCAD root, Node 22 needs no npm packages for the reference.

```sh
node examples/geometry_core/channel_split_reference.cjs > channel-split-reference.json
```

The separate Python gate needs the installed TensorCAD test and neural extras
with CPU PyTorch and a sibling TensorLBM source checkout pinned to
`ed45e78a3b1376480ed46f7191f2998481976c4f`.

```sh
python -m pytest -q tests/test_axisymmetric_field.py tests/test_implicit_links.py
export PYTHONPATH="../TensorLBM/src${PYTHONPATH:+:$PYTHONPATH}"
python examples/geometry_core/validate_channel_links.py
python examples/geometry_core/optimize_channel_split.py channel-split-reference.json
```

The workflow builds the reference afresh and uploads both reports. A missing
Python report is an unverified cross-repository run. The checked-in
[reference.json](reference.json) contains only the measured JavaScript
reference, executed in V8 with binary64 arrays. It is never used to populate
the Python solver result.

## Independent checks

1. The no-slip continuum flux is proportional to the cube of the height.
   The ideal transfer is `10.3 tanh(log(51/49)/6)`. Its derivation and
   evaluation do not use the lattice gradients.
2. The discrete reference solves the active constraint with bracketed Newton
   steps on a fixed link topology and interpolation branch. For n fluid rows
   and lower/upper wall fractions a,b, write H = n - 1 + a + b. At row i
   (zero-based) use z = (i + a)/H. The discrete velocity is the continuum
   parabola plus (1-z)S(a) + zS(b), where
   `S(q) = g [2 tau - 1 + 3 abs(q - 0.5) - q²/(2 nu)]`.
   This wall offset is specific to the forcing and BFL stencil used here.
3. To check the formula from the update equations, denote the horizontal
   population differences by h = E-W, p = NE-NW and m = SE-SW, with raw
   momentum u = h+p+m. For uniform density one, zero transverse velocity
   and x invariance, the odd moments close exactly. Their post-collision
   values are their old values times (1-1/tau), plus
   (4,1,1) times (u/tau + g)/6. The p and m moments stream one row in
   opposite directions. Reflection reverses horizontal momentum. For
   q below 1/2 the reflected moment is -2q times the outgoing moment minus
   (1-2q) times its upstream value. Otherwise it is the reverse moment
   minus the sum of outgoing and reverse moments divided by 2q.
   Substituting a quadratic velocity with curvature -g/nu into the steady
   recurrence gives the two wall offsets above. Physical velocity is u+g/2.
4. Starting from rest, march these three independent moment equations and
   their forward tangents. Stop only when the relative maximum changes of
   both profiles over 128 steps fall below 1e-12. Reject exhaustion of
   60 n² steps. Require agreement with the discrete formula to 2e-9 of
   each profile maximum. Re-converge at x ± 1e-4 and require the split
   derivative to agree with central differences within 1e-6 relative.
   The reference also exercises rejection of unbracketed targets, topology
   and interpolation changes, and early termination.
5. The Torch path optimizes from the original D2Q9 rollout on the 1x grid.
   It uses reverse differentiation of 2,304 steps from rest. The normalized
   profile drift over 256 steps and relative mass error must be below 1e-8.
   A fresh 2,560-step replay must meet the split target to 1e-9. A central
   difference from the longer runs checks the gradient to 1e-5 relative.
   The final shift must agree with the numerical reference to 1e-7 absolute,
   and both individual fluxes and slopes to 1e-6 relative. A separate batch
   checks the translated vertical link masks, q and mean derivative at the
   chosen geometry. Those columns represent independent wall offsets.
   This batch does not run a high-resolution TensorLBM flow solve.

## Measured reference

| Refinement | Shift x | Relative shift error vs continuum | Split slope error vs continuum | Tangent vs FD, relative |
| --- | ---: | ---: | ---: | ---: |
| 1x | 0.07181546 | 4.573% | 4.347% | 8.20e-12 |
| 2x | 0.07324703 | 6.658% | 6.215% | 1.56e-12 |
| 4x | 0.07022910 | 2.263% | 2.819% | 1.76e-12 |
| 8x | 0.06872347 | 0.071% | 0.835% | 1.53e-11 |

The reference shift from the continuum law is 0.06867481. The 2x grid
illustrates the effect of wall placement. Even on the original unedited
channel, the steady row-5 derivative with respect to upper wall height is
0.000375354 against a continuum value of 0.000398571 (5.825% discrepancy).
A small discrete derivative check alone cannot certify continuum accuracy.

## Offset screening and replay

At 8x, the zero-offset nominal design fails the strict lower bound at
368 of 509 translated positions. Its largest shortfall is about 0.00094
percentage points. Search in increments of 0.00001 from the lower bound
using 32 midpoint offsets within one cell. Rebuild membership at each
candidate, without differentiating across switches. The first feasible
candidate is 0.06879 after 1,380 trials. The previous tick fails twice.
The fixed heights are 10.36879 and 10.23121. The following held-out
positions use 509 midpoint offsets per grid, disjoint from the 32 used
for selection. These are discrete steady formula evaluations.

| Grid | Minimum share | Maximum share | Lower-bound misses |
| --- | ---: | ---: | ---: |
| 8x | 51.000011% | 51.011956% | 0/509 |
| 16x | 51.000861% | 51.003972% | 0/509 |
| 32x | 51.001316% | 51.002125% | 0/509 |

At the worst sampled 8x position the independent march from rest returned
51.00001136% after 158,080 and 153,984 steps respectively. The observed
slack is just 0.00001136 percentage points. Sampling is finite and there
is no guarantee for all offsets or uncertain physical inputs. The test
checks one-dimensional wall editing, with no inference about drag,
general three-dimensional geometry or engineering performance.
