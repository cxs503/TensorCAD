# CAD-CSG-NAPKIN-RING

CSG boolean difference (sphere minus coaxial cylinder): napkin-ring volume vs
the height-only closed form, 3-rung resolution ladder.

**Physics.** A sphere of radius `R` with a coaxial cylindrical hole of radius
`a` leaves the classic *napkin ring* of full height `h = 2*sqrt(R^2 - a^2)`
whose volume is `V = (pi/6) * h^3` -- independent of `R`. For `R = 1.0`,
`a = 0.5`: `h = sqrt(3)`, `V = pi*sqrt(3)/2 = 2.7206990463513265 m^3`.

**Method.** The solid is composed as
`difference(SphereField(R), CylinderField(a, H=4.0))` with the standard
`max(a, -b)` SDF operator (`tensorcad.csg`), extracted to a watertight
triangle mesh by marching tetrahedra (`tensorcad.geometry_field.to_mesh`) at
rungs 48 / 96 / 192 cells per axis, and the mesh volume is measured by the
divergence theorem inside the extraction report.

**Gate (predeclared in case.json).** `rel_err < 0.02` at the finest rung (192)
and `abs(rel_err)` decreasing rung to rung; the mesh must be watertight at
every rung.

**Reproduce.**

    python benchmarks/CAD-CSG-NAPKIN-RING/run.py --out runs/case_cad_csg_napkin_ring

Outputs: `results.json` (per-rung ladder), `verdict.json` (PASS/FAIL),
`finest_vertices.npy` / `finest_faces.npy` (finest-rung mesh for figures).
