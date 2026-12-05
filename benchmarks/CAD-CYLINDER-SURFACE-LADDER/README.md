# CAD-CYLINDER-SURFACE-LADDER

## Problem

Mesh-integrated **surface area** of a closed right cylinder (radius `r = 1.0 m`,
height `h = 2.0 m`) must converge to the analytic closed form

    A = 2*pi*r*h + 2*pi*r^2  =  2*pi*r*(r+h)  =  6*pi  =  18.849555921539 m^2

on a 3-rung resolution ladder.  The two circular **rim edges** (side-cap
junctions) are the sharp-edge regime of the case: every cap triangle and every
side quad share a rim chord, so the ladder measures triangulation convergence
and robustness *at* the rim.

The mesh is an inscribed N-gonal prism with triangulated caps (all vertices lie
on the cylinder surface, the faces are chords), so the mesh-integrated area is
**below** the analytic value and the deficit must go to zero at `O(1/n_radial^2)`
as the mesh is refined — reported as an observed order, not assumed.

## Parameters

| parameter | value | meaning |
|---|---|---|
| `r_m` | 1.0 m | cylinder base radius |
| `h_m` | 2.0 m | cylinder height (extent in z, centred on z=0) |
| `grids` | [32,8], [64,16], [128,32] | `[n_radial, n_axial]` (cylinder_mesh generator signature) |
| `rel_tol` | 0.02 | acceptance: abs rel error of surface area at finest rung |

## Reference (provenance)

| quantity | value | source |
|---|---|---|
| surface_area | 18.849555921539 m^2 | `tensorcad/mesh_volume.py::analytic_cylinder_area` (`A = 2*pi*r*(r+h)`, evaluated in code, never transcribed) |
| volume | 6.283185307180 m^3 | `analytic_cylinder_volume` (`V = pi*r^2*h`) — secondary check |

The reference was independently re-derived by **four** closed-form routes
(expanded `2*pi*r*h + 2*pi*r^2`, factored `2*pi*r*(r+h)`, `6*pi`, and the
decomposition side `2*pi*r*h` + caps `2*pi*r^2`); all agree to 1e-15.  The
finest-rung mesh area was additionally cross-checked against the independent
OSS library **trimesh** (agreement 1e-15).

## Ref vs got

| rung | grid | got area (m^2) | rel err | abs rel err | got volume (m^3) | vol rel err |
|---|---|---|---|---|---|---|
| 1 | 32×8 | 18.789084266700 | -0.00320812 | 0.00320812 | 6.242890304516 | -0.00641315 |
| 2 | 64×16 | 18.834421608911 | -0.00080290 | 0.00080290 | 6.273096981092 | -0.00160561 |
| 3 | 128×32 | 18.845771317641 | -0.00020078 | 0.00020078 | 6.280662313910 | -0.00040155 |

## Verdict

**PASS** — monotonicity True; finest-rung (128×32) abs rel area
error 0.000201 ≤ 0.02; observed order of the area deficit
2.105 (second order expected-order for a piecewise-linear inscribed
prism).  All three rungs are inside the 0.02 gate (coarsest 0.003208).

## Reproduction

```bash
python benchmarks/CAD-CYLINDER-SURFACE-LADDER/run.py --out runs/case_cad_cylinder_surface_ladder
```

Writes `results.json` + `convergence.png` into the output directory and the
committed `verdict.json` into the case directory.  Runtime ~2.5 s (well under
the ~2 min estimate; the 128×32 rung is 8448 triangles).

## Limitations

* The cylinder side is a **flat-faced** prism, so the surface-area deficit is
  purely radial (the caps are exact triangles); the rim-edge regime here
  measures the *chord* triangulation at the rim, not a curved-side
  approximation.  A curved-body rim (e.g. a filleted cylinder) would need a
  different generator.
* `mean_edge_length` mixes radial chords, axial edges and cap spokes; the
  observed order is therefore a blended estimate, though both radial and axial
  divisions refine 2× per rung so the blend is uniform.
* The gate is the area at the finest rung; the coarser rungs are reported for
  convergence evidence but are not individually gated.
