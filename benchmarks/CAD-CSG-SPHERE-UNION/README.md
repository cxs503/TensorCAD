# CAD-CSG-SPHERE-UNION

**CODED** — CSG boolean union of two overlapping equal spheres (`R = 1.0 m`,
centre distance `d = 1.0 m`): divergence-theorem mesh volume converges to the
closed-form `V_union = 2*V_sphere - V_lens = 9*pi/4` = **7.0685834706 m^3**
(finest rung rel_err = 7.126e-05 ≤ rel_tol = 0.02, verdict **PASS**).

## Problem

Boolean **union** is the third CSG operator of `tensorcad.csg`; the existing CSG
benchmark cases cover intersection (spherical lens) and difference (napkin ring)
only. Two equal spheres of radius `R` with centre distance `d` are composed as
`union(SphereField(R, (0,0,0)), SphereField(R, (d,0,0)))` — the `min(a, b)`
signed-distance composition — extracted to a watertight triangle mesh by marching
tetrahedra (`tensorcad.geometry_field.to_mesh`) at three resolutions, and the mesh
volume is measured by the divergence theorem `V = (1/6) Σ a·(b×c)`. By
inclusion-exclusion the analytic union volume is `V_union = 2*V_sphere - V_lens`,
which for `R = 1, d = 1` reduces to `9*pi/4`.

## Parameters

| parameter | value | meaning |
|---|---|---|
| `R_m` | 1.0 m | sphere radius (both spheres equal) |
| `d_m` | 1.0 m | centre distance along x: centres (0,0,0) and (1.0,0,0) |
| `rungs` | 48, 96, 192 | sampling resolution ladder (cells per axis) |
| `construction` | `tensorcad.csg.union(SphereField(R, (0,0,0)), SphereField(R, (d,0,0))) -> to_mesh(resolution) -> divergence-theorem volume` | CSG field composition + extraction + volume |
| `rel_tol` | 0.02 | acceptance: abs rel error of union volume at finest rung |
| `monotonicity` | `abs(rel_err) must decrease rung to rung` | second acceptance criterion |

## Reference (provenance)

| quantity | value | source |
|---|---|---|
| `union_volume` | 7.068583470577034 m^3 | closed form inclusion-exclusion `V_union = 2*(4/3)*pi*R^3 - pi*(4R+d)*(2R-d)^2/12`, evaluated in `run.py` from the case parameters; for R=1, d=1 it equals `9*pi/4` (asserted to 1e-14) |
| `V_sphere` | 4.188790204786391 m^3 | `(4/3)*pi*R^3` |
| `V_lens` | 1.308996938995747 m^3 | `pi*(4R+d)*(2R-d)^2/12` (intersection of equal spheres, d/R=1) |

Independent re-verification (mission m32600, verdict PASS) — three
methods, none reusing the benchmark's own volume code:

* **(A) analytic-union Monte-Carlo**: 7.069884 m^3 vs closed form
  (rel 0.000184); confirms the reference is a legitimate closed form.
* **(B) independent divergence-theorem** on the same 192 mesh: 7.06808 m^3
  (rel vs ref 7.13e-05); reproduces the benchmark got.
* **(C) point-in-mesh DDA Monte-Carlo** on the 96 mesh: 7.063088 m^3
  (rel vs ref 0.000777); confirms the
  extracted mesh is the union solid (not a single sphere or the un-subtracted sum).

The `case.json` reference is asserted equal to the closed form computed from the
parameters at 1e-9 inside `run.py`; a disagreement fails the case.

## Ref vs got

| rung | resolution | got volume (m^3) | got − ref (m^3) | rel err | gate (rel_tol=0.02) | faces / vertices |
|---|---|---|---|---|---|---|
| 1 | 48³ | 7.0603697348 | -8.214e-03 | 1.162006e-03 | PASS | 72288 / 36146 |
| 2 | 96³ | 7.0665545929 | -2.029e-03 | 2.870275e-04 | PASS | 292104 / 146054 |
| 3 | 192³ | 7.0680797287 | -5.037e-04 | 7.126490e-05 | PASS | 1174576 / 587290 |

**Finest rung (192³)**: got `7.0680797287 m^3` vs ref `7.0685834706 m^3`,
rel err `7.126490e-05` — PASS (margin: rel_tol / rel_err = 281x).
Monotonicity (abs(rel_err) decreasing rung to rung): **True**.
Finest mesh: 1174576 faces. Verdict: **PASS**.

## Reproduction

```bash
python benchmarks/CAD-CSG-SPHERE-UNION/run.py --out runs/case_cad_csg_sphere_union
python benchmarks/CAD-CSG-SPHERE-UNION/make_figure.py --out runs/case_cad_csg_sphere_union
python benchmarks/CAD-CSG-SPHERE-UNION/make_readme.py --out runs/case_cad_csg_sphere_union
```

`run.py` writes `result.json` (TensorBench benchmark-result schema v1.0.0,
validated with `jsonschema`) and `results.json` (per-rung ladder) into `--out`,
and the committed `verdict.json` into both the case directory and the run
directory (byte-identical). It exits non-zero when a gate breaks.
Run id of the committed run: `cad_csg_sphere_union_20261216_022731`.

**Runtime**: 37.0 s on the benchmark workstation (the 192³ rung extracts
~1.17M triangles; the 48³ and 96³ rungs take a few seconds each). No cluster
queue was needed (< 10 min local budget).

## Figures

Generated into the run directory by `make_figure.py` (paths relative to the run
output dir; figures are not committed):

* `runs/case_cad_csg_sphere_union/figures/fig1_field.png` — z=0 slice of the CSG
  union signed-distance field (field cloud map) with the zero level set and both
  analytic sphere outlines.
* `runs/case_cad_csg_sphere_union/figures/fig2_convergence.png` — convergence
  ladder: rel_err vs resolution (log-log) with the 2% tolerance line (left) and
  rung volumes vs the `9*pi/4` closed form (right).

## Convergence / sensitivity

* **Resolution ladder**: rel_err falls 1.162e-03 (48³) →
  2.870e-04 (96³) → 7.126e-05 (192³),
  i.e. a roughly constant ratio per 2× refinement (approaching second order in
  the grid spacing, as expected for a smooth surface sampled by marching
  tetrahedra). Monotonic: True.
* **Tolerance sensitivity**: the finest-rung error is 281× below
  rel_tol = 0.02; even the coarsest rung (1.162e-03) passes.
* **Independent check sensitivity**: the reference is confirmed by three
  independent routes (A/B/C above), and the mesh-representativeness check (C)
  distinguishes the union solid from a single sphere (volume ≈ 4.19 m^3) or the
  un-subtracted sum (≈ 8.38 m^3).

## Limitations

* The benchmark measures **volume only**; CSG union surface area / watertightness
  are covered by other cases (e.g. CAD-SPHERE-VOLUME-LADDER checks watertight
  extraction on a sphere).
* `R = 1, d = 1` is the only parameter point tested. The lens term vanishes as
  `d → 2R` and the union reduces to a sphere as `d → 0`; those boundary regimes
  are not gated here.
* The `min(a, b)` SDF composition is exact as a level set (its zero set is the
  union boundary) but not an exact Euclidean distance near the seam; only the
  zero set matters for extraction, and the volume gate confirms it.
* The gate is the finest-rung volume and ladder monotonicity; the coarser rungs
  are reported as convergence evidence and are not individually gated.
