# Fixed-area sections and a curved-wall flow benchmark

## What the two experiments measure

[SUBOFF sections](sections.json) use the repository's AFF-1 bare hull at
x/L = 0.08, 0.50, 0.90 and 0.985. At each position the two transverse
semiaxes are r(x) exp(t) and r(x) exp(−t). For t = 0 and 0.32, transform
the lattice endpoints back into the original section, insert the physical
axial coordinate and compare against the existing 3-D radial field and
fixed-bracket derivative. Both paths use the same radius profile. This
checks the handoff in metres, with no independent validation of the offsets.

Of 24 combinations across 80, 120 and 240 cells, 23 yield 8,716 links.
The 80-cell edited stern cap has two intersections on a fluid-fluid link.
The 120- and 240-cell versions resolve it. Across accepted cases the
maximum difference in fractional wall position is 7.49e-14, relative
squared-radius residual 6.65e-16 or less, and maximum absolute difference
in a weighted derivative 5.10e-11. The largest relative area error is
2.23e-16 or less. Discrete solid counts can differ at identical area.

The separate [flow benchmark](study.json) uses a two-dimensional square
periodic cell with a stationary obstacle. Here the long axis lies along
the stream. Stretching a transverse SUBOFF section has a different physical
meaning. **No three-dimensional hull flow or SUBOFF drag is measured.**

## Reproduction

Use Python 3.12 with a checkout of
[TensorLBM at 8c19cd1](https://github.com/cxs503/TensorLBM/commit/8c19cd148794e40f286b9d997cc0e1bd5ed8ec94)
beside TensorCAD. The CPU run used PyTorch 2.16.0+cpu in binary64.
From the TensorCAD root run the following commands. The final worker count
may be set from 1 to 4. The workflow uses two.

```bash
python -m pip install torch --index-url https://download.pytorch.org/whl/cpu
python -m pip install -e '.[test]'
export PYTHONPATH="$PWD/../TensorLBM/src"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m pytest -q tests/test_implicit_links.py tests/test_ellipse_lattice.py tests/test_ellipse_cell.py tests/test_ellipse_evidence.py
mkdir -p measured
python examples/geometry_core/suboff_ellipse_sections.py > measured/sections.json
python examples/geometry_core/run_ellipse_cell.py gradient > measured/gradient.json
python examples/geometry_core/run_ellipse_cell.py 4 > measured/study.json
python examples/geometry_core/run_ellipse_cell.py controls 4 > measured/controls.json
python examples/geometry_core/check_ellipse_cell.py measured
```

The geometry adapter tests the minimum squared radius along every
fluid-fluid segment. It rejects hidden double crossings, tangencies and
nodes on a wall. The root finder works on the quadratic in link coordinate
s in [0,1] to avoid loss of resolution in global coordinates. An independent
analytic quadratic solution checks intersections and first derivatives
for a fixed mask. This adapter handles axis-aligned ellipses only.

## Fixed flux and selection

For period n, set s = n/20, R = 0.21n, a = R exp(t), b = R exp(−t).
Run D2Q9 BGK at relaxation time 0.9 from rest for 2,400 s² steps.
Use exact-difference forcing and a feedback acceleration g to hold
mean raw x velocity plus g/2 on the open periodic cut at 0.0002/s.
This gives Re = 0.0126 using the **baseline** diameter and viscosity
(0.9 − 0.5)/3. The choice of speed followed a failed trial at 0.001
on the 20-cell grid, retained in the controls. An imposed constant drive
would largely prescribe steady total force in this periodic configuration.

The selection objective is s Fx n²(1 − π 0.21²)/M, where Fx is the
momentum-exchange force per unit depth and M the measured fluid mass.
This normalizes for changing node counts. Also compare unadjusted force and
g s³ at fixed grid and speed. Their agreement in trend is expected from the
momentum balance. The two diagnostics share one solver.

Check positive final populations, relative velocity changes below 2e-6
over one step and over 200 s² steps, cut target error below 1e-6,
mass drift below 1e-3 and residual momentum below 2e-4 of Fx.
Recompute the final bounce with the dense interface to 1e-13 absolute
and require both the paired estimator and global momentum budget to agree
within 1e-9 relative to Fx. The dense comparison precedes any optional
rest correction. For eligibility require each flux discrepancy below 1e-4.
These include the velocity spread over all columns without solid nodes,
the link mass-flux spread over neighboring clear columns, and the mean
link mass-flux deviation relative to the measured density and target.
These numerical thresholds define a reproducible benchmark.

## Results and exclusions

The centered 40 × 40 selection sweep uses the default wall stencil at
t = 0, 0.04, …, 0.32. Its best sample is t = 0.32 (axis ratio 1.8965),
at the search limit. No continuous optimum is inferred. After freezing
the sample, check the original and edited bodies at four grid translations
(0, 0), (0.5, 0.5), (0, 0.22) and (0.25, 0.22) in lattice units.
The nominal centered row is excluded from the holdout count.

| Period | Accepted holdouts | Normalized load reduction | Unadjusted force reduction |
| --- | --- | --- | --- |
| 20 | 3/4 | 24.777–26.736% | 25.642–26.736% |
| 40 | 2/3 | 26.757–26.849% | 26.849–26.863% |
| 60 | 4/4 | 26.752–26.877% | 26.750–26.940% |
| 80 | 4/4 | 26.747–26.865% | 26.812–27.053% |

Nominal reduction was 26.18332%, compared with 26.18331% at half
speed. The maximum change from 60 to 80 at matched translation was
0.09031 percentage points. This is a sampled mesh sensitivity check.
Among eligible selection and replay runs the largest absolute relative
mass drift was 2.15e-6 or less and relative momentum budget error at
most 1.69e-11. The two rejected pairs share the (0.25, 0.22) shift.
At 20 the edited wall cuts a fluid-fluid link twice. At 40 both shapes
fail velocity and mass-flux checks. The raw failure records remain in
the output. Neither pair enters the reduction ranges.

[Gradient checks](gradient.json) differentiate through 2,400 steps
including the feedback controller on the 20-cell grid at t = 0 and 0.16.
For central differences with h = 0.0002 and 0.0001 the largest relative
discrepancy was 5.48e-6 or less. Membership and interpolation branches
must stay fixed. Crossing a branch invalidates this derivative comparison.
The independent nine-point selection does not use a gradient.

[Wall controls](controls.json) compare the unchanged bounce with the optional
TensorLBM rest-population correction at identical inputs. Across ten cases
the maximum absolute relative mass drift falls from 7.47e-5 to 1.34e-12
or less, and maximum normalized link flux spread from 1.52e-3 to 9.58e-12
or less. Four original cases and six corrected cases fail at least one
flux check. All six corrected failures have excessive velocity spread.
Both centered 40-cell cases newly fail that check after correction.
At 60 cells all four corrected controls pass. The rest correction is
diagnostic only. No assumption of improved wall accuracy follows from
restoring mass conservation.

These measurements cover low-Reynolds-number periodic flow, a finite
sample of translations and geometry derivatives local to smooth branches.
Independent experimental validation, a free-stream domain, high Reynolds
numbers, GPU performance and an optimized three-dimensional hull remain
outside the experiment.
