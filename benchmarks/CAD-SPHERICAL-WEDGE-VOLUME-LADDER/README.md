# CAD-SPHERICAL-WEDGE-VOLUME-LADDER

**Spherical wedge (dihedral cut of a sphere) mesh volume vs `(2/3)*theta*r^3`:
3-rung resolution ladder.**

A "pizza slice" of a sphere of radius `r` bounded by two half-planes at
dihedral angle `theta` and the sphere surface. The mesh-integrated volume must
converge to `(theta/2pi)*(4/3 pi r^3) = (2/3)*theta*r^3`, and the total surface
area to `2*theta*r^2 + pi*r^2` (curved lune + two half-disk cut faces). The
body has **both curved and flat boundary components**: the curved patch is a
spherical lune triangulated on an `[n_polar, n_dihedral]` grid with single pole
vertices, and the two planar cut faces are half-disks triangulated as fans from
the sphere centre. Every vertex lies on the sphere or on a cut-face
semicircle, so the mesh is an inscribed polyhedron of a convex body: the
volume deficit and the total-area deficit are negative and shrink monotonically
at `O(h^2)`.

## Parameters

| parameter | value | meaning |
|---|---|---|
| `r_m` | 1.0 | sphere radius |
| `theta_rad` | pi/2 (1.5707963267948966) | dihedral angle |
| ladder | `[12,8]`, `[24,16]`, `[48,32]` | `[n_polar, n_dihedral]` of the curved patch (single pole vertices); the two half-disk cut faces are fans from the sphere centre |

## References (evaluated in code, never transcribed)

| quantity | closed form | value | independent re-derivation |
|---|---|---|---|
| `displacement_volume` | `(2/3)*theta*r^3` | 1.0471975511965976 m^3 | composite Simpson on sector cross-sections `(theta/2)(r^2-z^2)` (rel diff 0.0); sphere-fraction identity `(theta/2pi)*(4/3 pi r^3)` (rel diff 0.0) |
| `total_surface_area` | `2*theta*r^2 + pi*r^2` | 6.283185307179586 m^2 | curved part by 2-D Gauss-Legendre of `r^2 sin(a) da dphi` (rel diff 9.8e-15); flat part exact half-disks `pi*r^2/2` each |

The spec's reference values (proposal generator m35352) were checked against
these evaluations to `<=1e-15` before the run; they agree exactly.

## Tolerance and gates (declared before the run)

- `rel_tol = 0.02` on `displacement_volume` **and** `total_surface_area` at the
  **finest rung** (ladder-case convention, cf. CAD-SPHERE-CAP-VOLUME-AREA);
- `abs(volume rel_err)` strictly decreases rung to rung (spec
  `params.monotonicity`);
- watertight (0 open edges, no audit defects) at every rung.

## Results (ref vs got, rel error)

| rung | faces | volume got | vol rel err | total area got | area rel err |
|---|---|---|---|---|---|
| 12x8 | 200 | 1.0227549400 | -2.334e-02 | 6.2105278457 | -1.156e-02 |
| 24x16 | 784 | 1.0410438957 | -5.876e-03 | 6.2649763898 | -2.898e-03 |
| 48x32 | 3104 | 1.0456564373 | -1.472e-03 | 6.2786302853 | -7.250e-04 |

All errors negative (inscribed polyhedron), monotone, watertight at every rung.
Finest rung: max abs rel error **1.472e-03 <= 0.02**. Observed order of the
volume deficit: **2.057** (second order expected). Two summation routes
(divergence theorem vs centroid-tet) agree to `<=1e-15` at every rung.

**Verdict: PASS** (mission m35376, round 1).

## Reproduction

```bash
python benchmarks/CAD-SPHERICAL-WEDGE-VOLUME-LADDER/run.py --out runs/case_cad_spherical_wedge_volume_ladder
```

Writes `results.json` and `convergence.png` into the output directory and the
committed `verdict.json` into this directory. Exits non-zero when a gate
breaks. Runtime: ~3 s CPU on a single core.

## Implementation

- Mesh generator: `tensorcad/mesh_xval.py::spherical_wedge` (curved lune grid
  with single pole vertices + two centre-fanned half-disk cut faces sharing the
  semicircle vertices with the curved patch; outward orientation derived from
  the parameterisation and defensively re-checked by signed-volume sign).
- Measurement: `tensorcad/mesh_volume.py::check_closed_body` (divergence
  theorem + centroid-tet second route + watertightness audit) and
  `spherical_wedge_curved_area` (geometric curved/flat split by vertex norms).
- Regression tests: `tests/test_cad_spherical_wedge_volume_ladder.py`
  (closed-form identities, vertex geometry, monotone `O(h^2)` ladder, verdict
  provenance).

## Limitations

- The coarsest rung's volume deficit (-2.33 %) exceeds the 2 % line; the gate
  is therefore taken at the finest rung, as for every ladder case in this
  index. The monotonicity gate still binds the whole ladder.
- The flat cut faces are polygonal fans (inscribed in the semicircles), so the
  flat-area deficit is `O(h^2)` like the curved one; the split between curved
  and flat area is a geometric test (vertex norms), not an index convention.
