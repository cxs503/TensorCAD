# Mesh-Integrated Volume of a Torus Against the Pappus Closed Form: A Three-Rung Resolution Ladder

**Benchmark**: CAD-TORUS-VOLUME-LADDER · **Evidence anchor**: platform report #26905 · **Verdict**: PASS

## Abstract

The mesh-integrated volume of a torus with major radius R = 2 m and minor
radius r = 1 m is computed on a three-rung resolution ladder
(64×32, 128×64, 256×128 in (u, v) samples) and compared
against the Pappus centroid-theorem closed form V = 2π²Rr² = 4π² = 39.47841760435743 m³.
The divergence-theorem volume V = (1/6)Σ a·(b×c) decreases monotonically in
absolute relative error from 0.8008% to
0.2007% to 0.0502% as the mesh is
refined, and the finest rung (256×128, 65536 triangles)
reaches 0.0502%, far below the 2% tolerance.
A second summation route (centroid-tetrahedron sum) reproduces the
divergence-theorem values to 1e-15, and the observed convergence
order is 1.9996, consistent with the O(h²) expectation for a
piecewise-linear surface. The benchmark verdict is **PASS**.

## 1. Introduction

Volume integration over a triangulated closed surface is a foundational
capability of any CAD kernel: downstream hydrostatics, displacement and
mass-property estimates all inherit its accuracy. The standard test bodies
(sphere, icosphere) are genus-0 and, when strictly inscribed, bias the
integrated volume in one direction only. A torus is the natural next step:
it is a genus-1 closed surface, its vertices can be placed exactly **on** the
analytic surface (so the error is not structurally one-sided), and its exact
volume is known in closed form from Pappus's second centroid theorem,

    V = 2π · (2πR) · r² = 2π²Rr²,

which for R = 2 m, r = 1 m gives V = 4π² = 39.47841760435743 m³.

This paper documents the benchmark **CAD-TORUS-VOLUME-LADDER**: a three-rung
resolution ladder on which the mesh volume must (i) converge monotonically to
the Pappus value and (ii) fall within a 2% relative tolerance at
the finest rung. All numbers below are taken verbatim from platform report
#26905 (evidence snapshot: `evidence/report_26905.json`) and
cross-checked against the in-repo full-precision verdict
(`benchmarks/CAD-TORUS-VOLUME-LADDER/verdict.json`); no value was transcribed
by hand.

## 2. Methods

**Geometry.** The torus is sampled on a regular (u, v) grid with
nu×nv vertices,

    x(u,v) = ((R + r cos v) cos u, (R + r cos v) sin u, r sin v),

and regularized into 2·nu·nv triangles. Vertices lie on the analytic surface
(unlike an inscribed polyhedron), so the chord-face error may be positive or
negative; in this case it is consistently negative (chord faces cut slightly
inside the surface).

**Volume integration.** The primary quantity is the divergence-theorem form

    V = (1/6) Σ_faces a·(b×c),

evaluated by `mesh.volume()`. A second, independent summation route,
`volume_by_tet_centroid` (sum of signed tetrahedra built on face centroids),
is reported as an implementation cross-check: agreement between the two
routes certifies the integrator's bookkeeping, not independent physics.

**Resolution ladder.** Three rungs, each doubling nu and nv (halving the
characteristic spacing h): 64×32 → 128×64 →
256×128.

**Criteria.** PASS requires both (i) monotonic decrease of the absolute
relative error rung-to-rung and (ii) absolute relative error at the finest
rung ≤ 0.02 (2%). The observed convergence order is the
least-squares slope of log|err| against log h, reported without assuming a
value.

**Toolchain.** `python benchmarks/CAD-TORUS-VOLUME-LADDER/run.py --out
runs/case_cad_torus_volume_ladder`; wall time ≈ 0.5 s on a single local
core (well below the local short-test threshold, no cluster dispatch needed).

## 3. Results

Reference value (Pappus, R = 2, r = 1): **39.47841760435743 m³**
(= 4π²; cross-checked against the in-repo closed form
`tensorcad/mesh_volume.py::analytic_torus_volume`).

| Rung | Grid (nu×nv) | Triangles | Volume, divergence (m³) | Volume, centroid-tet (m³) | rel. error | abs. rel. error |
|---|---|---|---|---|---|---|
| 1 | 64×32 | 4096 | 39.16225632254800 | 39.16225632254800 | -0.8008% | 0.8008% |
| 2 | 128×64 | 16384 | 39.39920380064300 | 39.39920380064300 | -0.2007% | 0.2007% |
| 3 | 256×128 | 65536 | 39.45860329494900 | 39.45860329494900 | -0.0502% | 0.0502% |

- Monotonicity of |rel. error|: **true**
  (0.8008% → 0.2007% →
  0.0502%).
- Observed convergence order: **1.9996** (least-squares slope of
  log|err| vs log h; O(h²) expected for a piecewise-linear surface).
- Route agreement: divergence vs centroid-tet differ by ≈ 1e-15
  at every rung (implementation-level identity).
- Finest rung: 0.0502% ≤ 2% tolerance →
  **PASS**.

![convergence](convergence.png)

*Figure 1.* Absolute relative volume error of both summation routes against
the Pappus reference on the three-rung ladder, with the 2%
tolerance band. Re-rendered from the per-rung values of report #26905.

## 4. Discussion

1. **Convergence order.** The observed order 1.9996 matches the O(h²)
   expectation: for a fixed parametrization, the chord-face deviation of a
   linear triangle from the true surface scales as h², and the volume error
   inherits that order. The error ratio between successive rungs is
   3.990 and
   3.998, i.e. ≈ 4 as h halves.
2. **Error sign.** All three rungs are negatively biased (mesh volume below
   the Pappus value): the chord faces of the triangulation lie inside the
   torus surface. This contrasts with strictly inscribed bodies (e.g. the
   icosphere), where the bias is structurally one-sided by construction;
   here the sign is a property of the sampling, and the monotone decay shows
   the integrator is not hiding a systematic offset.
3. **Two routes, one integrator.** The 1e-15 agreement between the
   divergence-theorem and centroid-tet routes is evidence of correct
   bookkeeping (indexing, orientation, factor 1/6), not an independent
   physical check; the verdict is taken on the divergence route against
   Pappus.
4. **Locator correction.** The original case spec pointed at
   `analytic_solids.py` for the closed form; the torus closed form actually
   lives in `tensorcad/mesh_volume.py::analytic_torus_volume`. The correction
   was recorded in the case/verdict notes and has no numerical effect
   (both sources give 39.47841760435743 m³).
5. **Scope.** This benchmark validates the *mesh volume integrator* on a
   genus-1 closed surface. It does not cover curvature, watertightness or
   other CAD capabilities, and a wider same-family resolution scan
   (16–256) already exists in `torus_convergence_study`. The HUL-1 lesson
   ("the sampled surface must be the surface the reference integrates") is
   satisfied by construction: the mesh samples exactly the torus of the
   Pappus formula.

## 5. Conclusion

On the three-rung ladder 64×32 / 128×64 /
256×128, the mesh-integrated torus volume converges monotonically to
the Pappus closed form 39.47841760435743 m³ with observed order 1.9996 ≈ 2.
The finest rung reaches 0.0502%, below the
2% tolerance by a factor of ≈
40. **Verdict: PASS.**

## References

1. Pappus of Alexandria, *Mathematical Collection* — second centroid theorem
   (volume of a solid of revolution: V = A · 2π·d̄). Classical reference for
   V = 2π²Rr² of a torus.
2. Platform report #26905, "CAD-TORUS-VOLUME-LADDER: 环面网格体积 vs
   Pappus 闭式解 3 级分辨率阶梯（PASS）", scenario
   BENCH-CAD-TORUS-VOLUME-LADDER — primary evidence anchor for every number
   in this paper (snapshot: `evidence/report_26905.json`).
3. In-repo benchmark definition and full-precision verdict:
   `benchmarks/CAD-TORUS-VOLUME-LADDER/case.json`,
   `benchmarks/CAD-TORUS-VOLUME-LADDER/verdict.json`.
4. In-repo closed form and integrator:
   `tensorcad/mesh_volume.py` (`analytic_torus_volume`, `torus_mesh`,
   `volume_by_tet_centroid`).

## Data Availability

- Evidence snapshot (API response of report #26905):
  `docs/papers/m29739_torus_volume_ladder/evidence/report_26905.json`.
- Full-precision per-rung values:
  `benchmarks/CAD-TORUS-VOLUME-LADDER/verdict.json`.
- Reproduction: `python benchmarks/CAD-TORUS-VOLUME-LADDER/run.py --out
  runs/case_cad_torus_volume_ladder` (≈ 0.5 s, single core).
- Paper generator (this file): `gen_paper.py`; re-running it regenerates
  `paper.md`, `convergence.png` and `TRACEABILITY.md` from the snapshot
  alone.
