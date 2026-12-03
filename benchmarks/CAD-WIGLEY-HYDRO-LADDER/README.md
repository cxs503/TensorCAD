# Benchmark CAD-WIGLEY-HYDRO-LADDER

**Wigley parabolic hull hydrostatics vs exact rational closed forms: 3-rung resolution ladder**

## Problem

The classic Wigley hull — the standard geometry source for wave-resistance and
seakeeping comparisons — is the surface

```
y(x, w) = (B/2) * (1 - |2x/L - 1|^n) * (1 - (w/T)^m)
```

with `w` the depth below the design waterline (`w = 0` at the waterline,
`w = T` at the keel) and the classic Wigley being `n = m = 2`. Its hydrostatic
coefficients are **exact rationals**:

| quantity | closed form | value at L=10, B=1.5, T=0.6, n=m=2 |
|---|---|---|
| displacement volume `V` | `Cb·L·B·T = 4LBT/9` | `4.0` m³ |
| waterplane area `Awp` | `L·B·n/(n+1) = 2LB/3` | `10.0` m² |
| VCB above keel | `T − T(m+1)/(2(m+2)) = 5T/8` | `0.375` m |
| block coefficient `Cb` | `n·m/((n+1)(m+1)) = 4/9` | `0.4444444444` |
| midship coefficient `Cm` | `m/(m+1) = 2/3` | `0.6666666667` |
| prismatic coefficient `Cp` | `n/(n+1) = 2/3` | `0.6666666667` |

The benchmark asks: **do the mesh-integrated hydrostatics of the generated
Wigley hull converge monotonically to these exact rationals as the
station/waterline grid is refined?** The answer must be *yes* — a mesh
integrator that does not converge to the closed form on a uniform refinement
ladder is a discretisation defect, not a tolerance matter.

## Parameters

| parameter | value | meaning |
|---|---|---|
| `L` | 10.0 m | hull length |
| `B` | 1.5 m | beam |
| `T` | 0.6 m | draft |
| `n` | 2 | longitudinal exponent (classic Wigley) |
| `m` | 2 | vertical exponent (classic Wigley) |
| grids | `[81,21]`, `[161,41]`, `[321,81]` | `[nx, nz]` station × waterline divisions (3-rung ladder) |
| `tolerance` | 0.02 | predeclared `rel_tol` (2 %) |

## Reference values (with provenance)

All six reference values are **hand-derived closed forms** in the
`tensorcad/wigley.py` module docstring (n=m=2), **pinned by
`tests/test_wigley.py`**, and **independently re-derived** by reviewer-side
2000-point Gauss–Legendre quadrature of the same surface in mission 29688
(agreement `1.0e-10` relative — exactly the 10-decimal rounding of `case.json`).
No external paper was consulted (the sandbox has no egress); the independent
source is the repo's own derivation document plus the reviewer's quadrature and
algebra.

| quantity | ref | unit | source |
|---|---|---|---|
| `displacement_volume` | 4.0 | m³ | `V = 4LBT/9` at L=10, B=1.5, T=0.6 |
| `waterplane_area` | 10.0 | m² | `Awp = 2LB/3` |
| `vertical_centre_buoyancy` | 0.375 | m | `VCB = 5T/8` above keel |
| `block_coefficient` | 0.4444444444 | – | `Cb = 4/9` |
| `midship_coefficient` | 0.6666666667 | – | `Cm = 2/3` |
| `prismatic_coefficient` | 0.6666666667 | – | `Cp = 2/3` |

## Tolerance

`rel_tol = 0.02` (2 %), applied to the **maximum absolute relative error over
all six hydrostatics at the finest rung (321×81)** — the predeclared acceptance
quantity (`spec.json` criterion `max_rel_err_321x81`). A second criterion
(`monotonic_ladder`) requires `abs(rel_err)` to **decrease rung-to-rung** for
`displacement_volume`, `waterplane_area` and `vertical_centre_buoyancy`.

## Ref vs got (measured, from `verdict.json`)

| rung | quantity | ref | got | abs rel err | vs 2 % |
|---|---|---|---|---|---|
| 81×21 | displacement_volume | 4.0 | 3.9968753906250005 | 7.812e-4 | ✓ |
| 81×21 | waterplane_area | 10.0 | 9.9984375 | 1.563e-4 | ✓ |
| 81×21 | vertical_centre_buoyancy | 0.375 | 0.37504690431519694 | 1.251e-4 | ✓ |
| 81×21 | block_coefficient | 0.4444444444 | 0.44409726562500007 | 7.812e-4 | ✓ |
| 81×21 | midship_coefficient | 0.6666666667 | 0.66625 | 6.250e-4 | ✓ |
| 81×21 | prismatic_coefficient | 0.6666666667 | 0.6665625000000001 | 1.563e-4 | ✓ |
| 161×41 | displacement_volume | 4.0 | 3.9992187744140626 | 1.953e-4 | ✓ |
| 161×41 | waterplane_area | 10.0 | 9.999609375 | 3.906e-5 | ✓ |
| 161×41 | vertical_centre_buoyancy | 0.375 | 0.3750117205813408 | 3.125e-5 | ✓ |
| 161×41 | block_coefficient | 0.4444444444 | 0.4443576416015625 | 1.953e-4 | ✓ |
| 161×41 | midship_coefficient | 0.6666666667 | 0.6665625000000002 | 1.563e-4 | ✓ |
| 161×41 | prismatic_coefficient | 0.6666666667 | 0.6666406249999999 | 3.906e-5 | ✓ |
| 321×81 | displacement_volume | 4.0 | 3.9998046890258774 | 4.883e-5 | ✓ |
| 321×81 | waterplane_area | 10.0 | 9.99990234375 | 9.766e-6 | ✓ |
| 321×81 | vertical_centre_buoyancy | 0.375 | 0.3750029298019454 | 7.813e-6 | ✓ |
| 321×81 | block_coefficient | 0.4444444444 | 0.4444227432250975 | 4.883e-5 | ✓ |
| 321×81 | midship_coefficient | 0.6666666667 | 0.666640625 | 3.906e-5 | ✓ |
| 321×81 | prismatic_coefficient | 0.6666666667 | 0.6666601562499997 | 9.766e-6 | ✓ |

**Verdict: PASS** — finest-rung max abs rel error `4.883e-05` (tolerance 0.02),
monotonicity `true`. All numbers above are read from the committed
`verdict.json` (mission m29692, round 1); no value is hand-transcribed.

## Reproduction

```bash
# from the TensorCAD repo root
python benchmarks/CAD-WIGLEY-HYDRO-LADDER/run.py --out runs/case_cad_wigley_hydro_ladder
```

Writes `result.json` (TensorBench benchmark-result schema v1.0.0) and
`results.json` (per-rung detail) into the output directory, and the committed
`verdict.json` into the benchmark directory. Exits non-zero when a gate breaks.

**Runtime:** ~5 s CPU (measured 4.9 s on the m29692 worktree, single core; the
finest 321×81 rung dominates). Well under the 10-min local-run budget — no
cluster submission needed.

## Figures

| figure | path | content |
|---|---|---|
| convergence ladder | `docs/m29688/figures/convergence_ladder.png` | all six quantities' abs rel error vs the 2 % tolerance across the 3-rung ladder |
| surface + waterplane | `docs/m29688/figures/surface_and_waterplane.png` | analytic half-breadth field with the 81×21 mesh samples on it |

Regenerate with `python benchmarks/CAD-WIGLEY-HYDRO-LADDER/make_audit_figures.py`
(see `docs/m29688_report.md`).

## Independent verification (mission 29688)

The case was **independently reviewed** (branch `agent/m29688`): the reviewer
re-derived the reference by their own 2000-point Gauss–Legendre quadrature and
re-integrated the generated mesh with their own divergence-theorem/shoelace
integrator. Library vs independent integrator agree to `8.9e-16`; declared ref
vs reviewer quadrature `1.0e-10`. A **mutation check** confirmed the PASS gate
is live: tightening tolerance to `1e-9` → FAIL, mutating the declared reference
`+2.5 %` → FAIL, making `midship_coefficient` unmeasurable → FAIL. Evidence in
`audit.json` and `docs/m29688_report.md`.

## Limitations

* **No external literature** — the sandbox has no egress (a `doi.org` request
  was blocked), so the "Wigley parabolic hull" label is the repo's name for the
  explicit `y(x,w)` equation above; the review verified the closed forms for
  *that* equation, not the historical Wigley (1934) definition.
* **VCB sign convention** — `tensorcad.hydrostatics` reports VCB relative to the
  waterline (negative); the harness converts to *above keel* via `keel_z`
  (`VCB_above_keel = VCB_waterline − keel_z`). The conversion is exercised by
  the mutation check (an unmeasurable VCB fails the rung).
* **Docstring formula** — the module docstring originally printed
  `VCB = T(m+1)/(2(m+2))` (the depth *below* the waterline, `3T/8`); the pinned
  value `5T/8 = 0.375 m` is correct and the docstring was corrected in mission
  29688 (text only, no number changed).
* **Pre-existing test failure** — `tests/test_wigley.py` has one unrelated
  failure (`test_the_smooth_form_beats_the_sine_family_on_the_same_grid` dies in
  `tensorcad/hull.py` on a stale keyword argument); it does not touch this case's
  quantities.
