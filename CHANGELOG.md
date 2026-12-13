
## Unreleased

- **Discrete Gauss-Bonnet beyond genus 1: the Klein bottle, and a multi-topology verification**
  (`tensorcad/mesh_formats.py`, `tests/test_mesh_formats.py`,
  `benchmarks/cad-gauss-bonnet/{case.json,run_multi_topology.py,make_figure.py,gen_report.py,
  multi_topology_validation.json,verdict.json}`, `docs/m31854/{report.md,
  gauss_bonnet_multi_topology.png}`).  The discrete Gauss-Bonnet capability
  (`TriMesh.gauss_bonnet`) had only ever been exercised on genus 0 and 1, so the
  orientability-free part of the theorem was untested -- and a torus and a Klein bottle
  share chi = 0, so the angle-defect sum alone cannot tell the two apart.  Added
  `mesh_formats.klein_bottle()` (classical figure-8 immersion, u-direction half-twist
  seam, v-direction translation seam) and `mesh_formats.orientability_report()` (global
  orientation propagation over the face-adjacency graph).  Measured on the committed
  benchmark: sphere sum_defect = 12.56637061435859 (abs err 5.83e-13), torus -2.23e-12
  (2.23e-12), Klein bottle -9.33e-13 (9.33e-13) -- all < 1e-6; V - E + F = 2/0/0 from an
  independent connectivity census; the Klein bottle is non-orientable by both the
  propagation test and an independent orientable-double-cover test (union-find on the
  2-fold cover), which is what separates it from the torus; the reference 2*pi*chi is
  recomputed by four independent pi routes (CPython, NumPy, mpmath at 60 dps, and the
  Machin series computed from scratch in 60-digit Decimal) agreeing to 0.276 ulp, and the
  prior W81 window numbers (platform report id 31465) are reproduced bit-for-bit.
  Residuals are resolution-independent (worst 4.0e-12 over four resolutions per body).
  Caveat: the Klein bottle is a self-intersecting immersion (no embedding in R^3), so its
  signed volume is meaningless and is not reported as an oracle -- the angle-defect sum is
  a combinatorial invariant of the closed triangulation and is unaffected by the
  self-intersection.


- **Spatial index: `nearest_surface` cost bounded on thin/plate geometry, and the automatic
  resolution stops outgrowing the triangle set** (`tensorcad/spatial_index.py`,
  `tests/test_spatial_index.py`, `scripts/probe_nearest_surface_cost.py`,
  `docs/spatial_index_nearest_cost.md`, `artifacts/spatial_nearest_cost.json`).  The exact
  shell search in `TriangleGrid.nearest_surface` walks cells at a cost of
  (answer distance / cell size)^3, and `_auto_resolution` derived the cell size from the
  bounding-box *volume*: a plate or any open shell patch has a degenerate box, so the in-plane
  axes saturated the per-axis clamp (2048 x 2048 x 1 = 4.19 M cells for a 2-triangle sheet)
  while the answer distance stayed O(1).  Measured: 1.12 s per query on the 2-triangle sheet
  (two of 48 probes hit the 5 s ceiling), 1.65 ms on a 1 m x 1 m x 1 mm closed plate, and 19.9 ms
  per query on a 2 304-triangle closed hull; a first attempt that budgeted *triangle tests*
  instead of cell visits was still 67 s at `resolution=(1024, 1024, 1)` because empty cells test
  nothing.  Two changes: (1) the shell walk counts visited cells and finishes with a flat scan
  once it has visited more cells than the mesh has triangles -- every remaining cell only holds
  triangles the flat scan also tests, so answers and `band` truncation semantics are unchanged
  (0 mismatches against `brute_force_surface_distance` on all four cases), and the query is
  bounded by N cell visits plus one O(N) scan; (2) the automatic resolution is additionally
  capped at `max(64, 8 N)` cells, which binds only on degenerate boxes (explicit `resolution=`
  untouched, the quick ladder's 20 wall-clock gates and 5 scaling gates unchanged).  After:
  34 us per query on the sheet (64 cells, 0.3 ms build), 148 us on the plate, 14.4 ms on the
  2 304-triangle hull.  `TriangleGrid.last_query_cell_visits` exposes the cost of the last query.
  The evidence table in the new document is rendered from the committed JSON by the probe script
  and freshness-locked by a test.


- **Lines fairing: design-feature rows for the near-keel band of a power-law section**
  (`tensorcad/lines_fairing.py`, `tests/test_lines_fairing.py`,
  `docs/lines_fairing/lines_fairing.md`, `docs/lines_fairing/results.json`,
  `docs/lines_fairing/feature_rows.png`, `docs/lines_fairing/feature_evidence.py`).  The
  documented limitation of GAP-CAD-C3 was that on a full `zeta**(1/m)` section the near-keel
  band owns the whole fairness energy, so a max-norm deviation budget is spent there and the
  rest of the table barely moves (Series 60 went *away* from the analytic reference,
  0.00103 -> 0.00114 m at 0.8 % B/2).  `features="auto"` now detects the rows that own more than
  50 % of the `zeta`-curvature energy (measured: 99-100 % on waterline `j = 1` for Series 60 and
  the KVLCC2-class hull, <= 10 % for any row of the parabolic Wigley), drops their
  `d^n/dzeta^n` and buttock-curvature rows from the objective and leaves the `d^n/dx^n` family
  untouched; the ordinates of those rows stay free and the tolerance still bounds the whole
  table.  Measured on the same jittered tables (21x17, `results.json`, both sweeps): Series 60
  180 -> 158/134 sign flips with the reference distance improving to 0.00086/0.00090 m at
  0.4/0.8 % B/2 (plain energy: 174/172 flips and 0.00104/0.00114 m, i.e. worse than unfaired),
  Wigley bit-identical (no row detected), KVLCC2 flips 298 -> 297/291/287/275 but reference
  distance still worse than unfaired at every budget -- recorded as a limitation, not hidden.
  The study payload now carries both sweeps (`case["sweeps"]["off"|"auto"]`) and every table in
  the document is regenerated/verified by `docs/lines_fairing/feature_evidence.py --check`, which
  also corrected three stale rows (KVLCC2 302 -> the measured 298 flips, and a rejected run
  reported as accepted) left behind by hand-copying.


- **Wall-clock gate: noise-aware measurement, matched estimators, and a workload-comparability
  refusal** (`tensorcad/perf_benchmark.py`, `scripts/build_perf_baseline.py`,
  `scripts/perf_gate_noise_repro.py`, `benchmarks/perf_scale/baseline.json`,
  `benchmarks/perf_scale/artifacts/baseline_v0.3_max_of_3.json`,
  `benchmarks/perf_scale/artifacts/gate_noise_repro.json`, `docs/perf_benchmark.md` section 9,
  `docs/perf_gate_noise.md`, `tests/test_perf_gate_noise.py`). Three defects behind the v0.3
  "green only on a quiet machine" note: (a) a stored baseline taken as the *max* of 3 runs is
  inflated by exactly the load noise a single-shot measurement still carries, so the documented
  "2x = RED" contract was really "2.3x-4.2x = RED" on 21 of 28 keys; (b) the committed baseline
  was measured with 500 ray queries while the documented CI command runs 1000, a silent ~2x on
  `point_locate*` (same code, 500 vs 1000 rays: 1.89-2.13x, measured); (c) short measurements
  were judged from one shot. Now: measurements below 0.5 s repeat (best-of-N, bounded by a
  per-key time budget), the baseline is recorded `min` of N (same estimator), every query row
  carries `n_queries` and a differing count is `not_run` instead of a ratio, and a repeat set
  that straddles the threshold with spread >= 1.5x becomes the third state `noise` (never a
  pass, never a RED; CLI exit code 2, verdict `inconclusive`). Measured at load1 ~48 on the
  128-core box: single-shot 2/2 and best-of-3 2/2 runs green, 35 gates each; the noise branch was
  not triggered in situ and is covered by injected-timing unit tests (23 passed).
  An unrelated pre-existing failure set (`test_midsurface`, `test_shipd_audit`) is untouched.

- **The 10^6-10^7 complexity gate can now be measured instead of `not_run`, and rung memory is
  reported in three distinct dimensions** (`tensorcad/perf_benchmark.py`,
  `scripts/perf_scale_10m.py`, `scripts/perf_3pt_report.py`, `scripts/gen_perf_3pt_figures.py`,
  `benchmarks/perf_scale/ladder_3pt_mechanism_smoke.json`, `docs/perf_scale_10m.md` section 9).
  The exponent gate fits log(seconds) vs log(size) inside one (sub-task, body-count) group, so
  the committed 10^7 ladder -- one base rung times two body counts -- gave every group a single
  size point and every gate came out `not_run`: the band had a gate mechanism, no verdict.
  `--bases` now takes several base rungs (three sizes per group), and `FLEET_SUBTASKS` states
  which sub-tasks a multi-body rung can answer at all: `point_locate` (a star-shaped single-body
  reference) and `voxelize` (a grid-resolution ladder) are recorded once per rung as `not_run`
  with a reason instead of being attempted and reported `failed`, which read as a measurement
  accident. Verified on a local three-base ladder: 4 gates measured, `gates_not_run=0`; the
  indices there come from 10^3-10^4-triangle meshes dominated by interpreter overhead and carry
  no performance claim. Memory: `peak_rss_mb` is `ru_maxrss`, a process-wide high-water mark that
  cannot be reset per rung -- which is why the old x2/x3 rows repeated the load row's 5770 MiB,
  and the earlier "loongarch reporting granularity" suspicion is withdrawn (a 300 MB allocation
  moves the field 20.6 -> 315.4 MiB, matching `VmHWM`). Two fields are added: `rss_mb` (live
  `VmRSS` at rung end) and `mesh_mb` (sampled `sys.getsizeof` extrapolation of the mesh
  containers, load-independent). Not obtained this session: the 10^6-10^7 re-measurement itself
  (`cj3514` was still queued after 28 min on a 50-job-deep queue), so the 10^7 exponent gates
  remain an open debt and no 10^7 memory conclusion is drawn here.


- **The mesh-quality gate can now judge the solver's own mesh: OpenFOAM `polyMesh` in, the
  three `checkMesh` numbers out** (`tensorcad/meshquality/polymesh.py`,
  `docs/mesh_quality_polymesh.md`, `examples/mesh_quality/run_polymesh_benchmark.py`,
  `artifacts/mesh_quality_polymesh/`, `tests/test_meshquality_polymesh.py`). The library
  already computed OpenFOAM's internal-face non-orthogonality, but only on this
  repository's own `(points, hexes)` connectivity, so the one quantity the documentation
  compared against `checkMesh` could not be measured on a case file, and the gate could
  only judge meshes this tree had built itself. `read_polymesh`/`write_polymesh` close that
  gap (ASCII, no third-party dependency, binary rejected with the conversion command), and
  `check_polymesh` reports non-orthogonality, skewness and cell volume using OpenFOAM's own
  definitions -- face centres from the triangle fan, cell centres from the pyramid
  decomposition, skewness as `|Pi - Cf|/|d|` -- behind the existing `GateReport`, plus a
  `--polymesh` mode for the CI CLI. Verified against closed forms (uniform shear
  `atan(0.5)` = 26.565051177078022 deg, diff 3.2e-14; two stacked cells 45 deg and
  `0.5/sqrt(2)`, skew diff 0) and against the independent hex route on affine meshes
  (2.8e-14). On the repository's own hull volume mesh it answers the question that was
  open: the coarse grid (nx17/nz9, 1 layer) is within `checkMesh`'s bands (max
  non-orthogonality 48.38 deg, max skewness 1.93), while the fine grid (nx33/nz17, 3
  layers, first_layer 0.05, growth 1.2) exceeds them (94.47 deg, 11.06) with no degenerate
  cells -- a boundary-layer aspect-ratio limit, not a topology defect. The two cell-centre
  definitions disagree by 21.19 deg on that mesh, which quantifies the vertex-average
  approximation in `topology.non_orthogonality` rather than hiding it. Not run: a live
  `checkMesh` comparison (no OpenFOAM or VTK binary on loongarch64); the command is in the
  document.

- **The golden library's last unasserted metric now has an exact reference: the triaxial
  ellipsoid surface area** (`tensorcad/analytic_solids.py`, `docs/golden/analytic_reference.md`,
  `tools/golden/ellipsoid_area_evidence.py`, `artifacts/golden_ellipsoid_area/`).
  GAP-CAD-D2's suite asserted every metric of the four golden bodies except one: the
  ellipsoid area was drift-locked, because the area is an elliptic integral and therefore
  looked exempt from a closed form. Drift-locking catches a *changed* area, never a *wrong*
  one. `ellipsoid_surface_area` now integrates the exact area element
  `sin u * sqrt(a^2 b^2 cos^2 u + c^2 sin^2 u (b^2 cos^2 v + a^2 sin^2 v))` with a
  tensor Gauss-Legendre rule, doubling the order until two passes agree to 1e-11 relative
  and raising rather than returning an unconverged value; it shares no code with the mesher
  under test. It agrees with the elementary spheroid closed forms (`atanh` oblate, `asin`
  prolate) to ~1e-14 over aspect ratios 1.1-10, and with `4 pi r^2` to 1e-15. The
  `sphere_ellipsoid` case asserts its mesh area against it: 22.0667 m^2 vs 22.0767 m^2,
  **-0.045 %** inside a derived two-grid tolerance of 0.28 %, so the recorded
  `ellipsoid-area-not-asserted` limitation is lifted and `docs/golden_regression.md` §6
  records the applicability limit instead (order proportional to the axis ratio, cap 512,
  explicit refusal beyond ~10:1). Evidence tables and the cross-check figure are generated,
  not typed: `tools/golden/ellipsoid_area_evidence.py` reads the suite result back out of
  `docs/golden/results.json`.
- **Golden suite: a failing case now says so** (`tensorcad/golden.py`, `run_suite`).
  Every finding was collected into one suite-level list and `CaseResult.findings` was left
  empty, so `case.passed` was vacuously true: the suite gate was right (it read the shared
  list) while each case's column in `docs/golden/results.json` said `passed: true` even for
  a case that had failed. Findings are now attributed to the case that raised them, still
  reported once by `SuiteResult.all_findings`. Regression:
  `test_a_failing_case_reports_itself_as_failed` (a case 50 % off its blessed measurement
  must carry its own errors and report `passed: false`).

- **`tensorcad.midsurface`: the GAP-CAD-013 ledger is closed, and the evidence ships with it**
  (`docs/midsurface.md` §9, `examples/midsurface/`, `artifacts/midsurface/`, `tools/oss_inventory_cad/feature_points.json`).
  The capability (ray-cast mid-surface extraction + planar defeaturing) already landed
  incrementally; what was missing was the *bookkeeping that makes it auditable*, and a test
  that had been truncated mid-way. Now: (a) `examples/midsurface/run_example.py` states the
  anchor's acceptance criteria as named checks -- including the `face count <= 1/10`
  criterion, which was quoted in the ledger but never measured -- and renders
  `artifacts/midsurface/report.md` **from** the payload it writes to `results.json`, so the
  prose is a view of the measurement rather than a transcription of it; (b) the committed
  `artifacts/midsurface/{results.json,report.md,fig_*.png}` are the shipped provenance of the
  20 checks (plate mid-plane area error **0**, tube **+1.000 %** and sphere **+1.826 %** equal
  to the *predicted* `t/(2R)` / `t/R` translation surplus, Series 60 wall **-0.009 %** with a
  0.99 %-of-`t/2` median against the independent vertex-offset route); (c) `GAP-CAD-013` moves
  from `absent` to `closed` in `docs/oss_inventory_cad/GAP-ANCHORS.md` and `F13` from `absent`
  to `real` in the census input, with evidence paths a test resolves on disk; (d)
  `test_defeature_keeps_a_hole_region_untouched` was truncated after its "no hole yet"
  assertion, so the documented *hole-skip* path (a coplanar region with an inner loop is
  refused: `"region has 2 boundary loops; holes are not stitched"`) had no test at all -- it
  now builds a square annulus (4x4 m sheet, 1x1 m hole) and pins the refusal, the unchanged
  face count and the preserved area (15 m^2 to 1e-12). Counts quoted in the docs are pinned by
  tests, so they cannot go stale silently: `tests/test_midsurface.py` (24 tests) fails if the
  ledger regresses to `absent`, if the committed run stops being green, or if the document's
  check count drifts from `results.json`.

- **`tensorcad.nurbs_intersect`: NURBS x NURBS intersection curves and trim domains**
  (`GAP-CAD-A1-NURBS-INTERSECT`, `docs/nurbs_intersect.md`,
  `examples/nurbs_intersect/`, `tools/xcheck_occt_nurbs_intersect.py`, 18 tests).
  `surface_intersection` closed `GAP-CAD-002` for parametric-x-*implicit*; a B-rep kernel
  also needs patch-x-patch, because that is what a fillet, a hull/appendage seam or a plate
  boundary actually is, and two NURBS patches come with no signed field. The method is an
  *oriented distance* `g(u, v) = (S1(u, v) - Q).n2` (with `Q` the closest point of `S2`),
  marched with marching squares on `S1`'s own parameter rectangle so branch and loop
  structure come from the cell topology, and then **polished** on the full 4-parameter
  system `S1(u, v) = S2(s, t)` by minimum-norm Gauss-Newton on the 3x4 Jacobian. The march
  seeds, the polish supplies the accuracy: vertices land on *both* surfaces to round-off
  (`|S1 - S2|` = 1.6e-15 m on a patch scale of 8.5 m) instead of to grid precision.
  Measured against references computed inside the example (closed forms, `2 pi r`, and the
  complete elliptic integral by AGM cross-checked against a midpoint quadrature): circle
  radius **5.6e-16 R** against the `1e-8 R` acceptance bound (three sphere pairs), arc
  lengths **6.4e-06** relative (worst), a 30-degree ellipse **5.97e-06**, length
  convergence order **2.00**, and agreement with the independent implicit-field marcher to
  **2.8e-10**. Trim domains: the plane patch's kept disc to **4.7e-04** of `pi r^2`, the
  sphere's latitude band to **1.6e-03** of `4 pi R^2 - 2 pi R (R - h)`, with
  `TrimLoop.area_reliable` flagging the loops whose shoelace area is meaningless (a
  latitude line, a seam-spanning trace). Limitations are stated and tested: tangential
  contact returns no branch and is flagged `tangential_candidate` (the round-off cloud is
  collapsed and counted), coincident patches raise, a finite patch truncates the curve, and
  rank-deficient contact is Tikhonov-damped with `damped_steps` reported. **OpenCASCADE
  parity is WITHHELD**, not approximated: the OCP/pythonocc wheels are absent here, so
  `tools/xcheck_occt_nurbs_intersect.py` records `occt_available: false` and exits 2 rather
  than inventing numbers. Evidence: `artifacts/m17346/nurbs_intersect/` (`results.json`,
  three PNGs, `occt_xcheck.json`), `docs/nurbs_intersect.md`.

- **`tensorcad.elliptic_section`: a third analytic righting-arm family (m17023).**
  `righting_arm` was verified against a wall-sided box and a circular section -- the two
  cases where the `(a^2 - b^2)` coupling term of the heeled centroid is degenerate. Added
  a half-immersed prism of **elliptic** cross-section, whose immersed section is an exact
  half-ellipse at every heel, with closed forms `elliptic_kn`, `elliptic_righting_arm`,
  `elliptic_gm0` and a watertight generator `elliptic_prism_mesh`. The mesh integrator
  reproduces the closed form to 5.8e-8 (circle) / 2.5e-5 (a=1, b=0.35) with O(h^2) ring
  convergence (1.05e-3 -> 3.76e-6 m over 24 -> 384 points), so the new family is a
  working gate on the integrator rather than a second copy of it. `wall_sided_gm0` is
  reported next to the exact slope because `KB + BM - KG` is wrong for these sections:
  25% low at the circle limit (which gives `R - KG`, not `8R/3pi - KG`) and 48% low at
  a=1, b=0.6. Evidence: `artifacts/elliptic_section/`, `docs/elliptic_section.md`,
  `tests/test_elliptic_section.py` (24 cases).

- **`tensorcad.savitsky` audited and fixed (m16954, verifier seat).** The trim solve never
  solved the wetted length ratio: `λ` stayed at its 3.0 initial guess, so every
  wetted-geometry-dependent number (wetted area, friction drag, total resistance, effective
  power) was a function of a constant while being reported as an equilibrium. Added
  `equilibrium_trim`, `classic_lift_coefficient`, `center_of_pressure_ratio`,
  `speed_coefficient`, `trim_for_wetted_length` and `validity_warnings`: the two-equation
  closure (lift = weight, centre of pressure under the LCG) now solves (τ, λ) with
  residuals 4.7e-15 / 1.2e-10 m, and `planing_prediction(..., lcg_m=...)` exposes it.
  `running_trim` takes λ as an explicit input and solves the trim in closed form (the
  lift equation is invertible; the old loop ended either in a clamp or in a misleading
  "failed to converge"). The hull-length cap is announced and re-solves the trim instead
  of silently breaking lift equilibrium, the documented validity box is now evaluated and
  reported per result, and `speed_sweep(failures=[...])` records skipped speeds.
  `PlaningPrediction` gains `wetted_length_ratio_solved`, `solution_method`, `warnings`.
  Audit document: `docs/savitsky_audit_m16954.md`; evidence generator:
  `examples/savitsky_audit/run_example.py` -> `artifacts/savitsky_audit/`.
  Open evidence gap (WITHHELD): the module's lift correlation disagrees with the classical
  Cv-dependent Savitsky statement by 22-78 % and neither could be checked against the
  primary paper in this environment.

## [0.27.0] - 2026-11-12
- `tensorcad.patches`: multi-patch NURBS assembly -- `PatchNetwork`, `Seam`, `stitch`
  (index welding with a measured seam gap and dihedral), `derive_seams`,
  `bilinear_patch`, `revolve_patch`. Closes the limitation `tensorcad.edge_alignment`
  named ("multi-patch face assembly itself stays out of scope").
  Evidence: `docs/patch_network.md`, `examples/patch_network/` (box exact V=24 m3 /
  A=52 m2; 16-patch torus second-order to -1.29%/-0.020% volume; 8-patch double cone
  with two collapsed apex poles, -0.010% at 64 samples), `tests/test_patches.py` (29).

## [0.25.0] - 2026-11-13

### Added
- **`tensorcad.shell`: hollow a closed solid by an inward offset, with the wall measured**
  (`docs/shelling.md`, `examples/shelling/`, `tests/test_shell.py` + `tests/shell_oracle.py`,
  48 tests). Closes `GAP-CAD-011` in `docs/oss_inventory_cad/GAP-ANCHORS.md`, whose acceptance
  criterion is "box shelled at thickness `t` matches the analytic outer-minus-inner volume to
  2 %, and `t/L` from 0.01 to 0.1 does not fail". Every triangle carries a plane, so the offset
  vertex is the angle-weighted least-squares solution of the incident offset planes (a 3x3
  system, ridge `1e-14` for rank-deficient flat/edge vertices), and the module then *proves*
  the wall instead of assuming it: inner signed volume, per-face normal dot, and the measured
  closest approach from every inner vertex to the whole outer surface through a triangle grid.
  Measured: box inner volume matches `(1-2t)^3` to **3.0e-14** over the full sweep; a convex
  pentagon prism (facets not mutually orthogonal, so the weights matter) matches an independent
  2-D half-plane-clipping oracle to **2.5e-14**; a faceted sphere's shell volume converges to
  `4/3 pi (R^3-(R-t)^3)` at observed order **1.98 / 1.99** (6.8 % -> 1.72 % -> 0.43 %), so the
  residual is faceting, not model error; feeding the wall measurement a deliberately
  under-offset surface makes it report that smaller distance, so the number it reports for a
  correct shell is not a tautology. Failures are first-class: a plate thinner than twice the
  thickness, a collapsing taper, an open surface, an inward-oriented surface and a non-positive
  thickness all raise with a named reason. Not implemented: face removal and rim stitching
  (needs B-rep topology, `GAP-CAD-001`) -- the export is a closed double-walled body.

# Changelog

All notable changes to TensorCAD are documented here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/) and the project uses
semantic versioning.

## Unreleased

### Added
- **Multi-cell thin-walled shear flow** (`tensorcad/shear_flow_multicell.py`,
  `docs/shear_flow_multicell.md`, `examples/shear_flow_multicell/`, 16 tests +
  3 strict xfails). `tensorcad.shear_flow` refuses a section with more than one closed cell,
  which is what a double bottom, a double hull or a wing-tank box is. The new module treats
  the section as a wall graph, recovers the cells as the bounded faces of the planar
  embedding by a half-edge walk, and solves one flow constant per wall from continuity at
  every vertex but one plus Bredt's no-twist condition applied to *each* cell -- shared walls
  therefore appear in two cells' integrals and couple the cells. `V - 1 + m = E` by Euler, so
  the system is square. Measured on a 2 x 2 m x 3 m two-cell box at V = 8000 N: equilibrium
  residual 9.1e-16, transverse residual 5.3e-16, per-cell twist residual 4.6e-17, continuity
  2.6e-12 N/m, and the shear centre lands on the centroid to 4.4e-16 m in both directions
  (neither symmetry nor centroid is an input). The shared web carries flow (peak
  0.055 MPa) rather than the zero a per-cell solution would give, and an unequal 1 m / 3 m
  pair moves the shear centre 0.146 m off the centroid. Thinning the internal web reproduces
  the merged single-cell solver's side-web flow to 5.9e-11 relative at t_in = 1e-9 m (first
  order in the web thickness). Adding a circulation to one cell raises the complementary
  energy by exactly `delta^2 SUM L/t` (mismatch 1.4e-12), i.e. the no-twist condition is the
  measured stationarity of the energy. Honest open item: the pointwise reduction of the graph
  solver to the merged solver is not wired up correctly in three `TestReductions` cases,
  which are left as strict `xfail` rather than deleted.

### Added
- **Exact barge hydrostatics at combined heel *and* trim** (`tensorcad.box_inclined`,
  `docs/box_inclined_exact.md`, `examples/box_inclined/`, 29 tests). Every previous exact
  reference held one attitude: `gz`/`box_gz` heel a section (no trim), `trim` assumes upright,
  `compute_hydrostatics` cuts the mesh with a horizontal plane. The submerged body of a box is
  `box ∩ half-space`, so clipping the six faces by the waterline plane and closing the cut with
  the waterplane polygon gives the polyhedron *exactly* -- bilge emergence, deck-edge immersion
  and a corner cut are one code path. Volume/centroid by the divergence theorem, in-plane
  waterplane moments by Green's theorem, and one `GZ` expression for both attitudes. Measured
  against closed forms: upright `VCB` 3.6e-15, `BM_T` (`B^2/12T`) 3.7e-15, trim `LCB`
  (`L^2 tanτ/12T`) 2.3e-15, displacement preserved over 12 combined attitudes 5.7e-15. Inside the
  wall-sided window the arm matches the closed form to 1e-12; at 40 deg it is 0.170156 m while
  the extrapolated closed form is >0.02 m away, so the comparison is not vacuous. The trim
  closed form's own window (deck immersion past `tau = 4.6 deg` on this barge) is flagged rather
  than extrapolated, and the tests say plainly that the 2-D oracle they use is an independent
  *implementation* of the same cut, not an independent method.

### Fixed
- **`section_gz.ellipse_section` returned a polygon that was not inscribed** for side counts
  with no vertex on the keel (any `sides` not divisible by four): the `- min(z)` keel shift
  translated the boundary *through* the exact ellipse, by 3.0 % at `sides = 18`, so the
  "inscribed, known-sign chord error" the docstring promises did not hold and a convergence
  study on such a mesh would have measured a systematic datum offset. The sampling now starts
  at `-pi/2`, which guarantees a keel vertex; for side counts divisible by four the vertex set
  is identical, so no published number changes.

### Added
- **Independent re-check of `tensorcad.section_gz`** (`tests/section_gz_oracle.py`,
  `examples/section_gz_independent/`, 13 tests, `docs/section_gz_independent_review.md`). A
  second route that shares no algorithm with the module -- rotated-conic slice quadrature for
  the ellipse, exact slice integration for polygons, the wall-sided formula transcribed from
  the literature -- reproduces the merged arms to `2.7e-13 m` (ellipse) and `4.4e-16 m`
  (polygons), the waterplane `GM` to `3.7e-13 m`, and the second-order chord convergence
  against itself. The review documents one mislabelled claim (a `max` published as a `min`),
  the grid dependence of `GZ_max`, and the checks it did not run.

### Added
- **`tensorcad.section_gz`: an exact righting-arm oracle for prismatic sections**
  (`docs/section_gz_exact.md`, `examples/section_gz_exact/`, 18 tests). Large-angle `GZ(phi)`
  had two exact references and both were special: the wall-sided box (exact only while the
  waterline stays on vertical sides) and the circular "log" at half submergence, which is
  *degenerate* -- a circle is invariant under the heel rotation, so its arm is a pure sine at
  every draft and the existing test could only sample heels that are symmetry axes of the
  polygon. A prism needs no discretisation at all (volume is area x length, the buoyancy centre
  is the section centroid), so the arm is exact for any convex polygon section (half-plane clip
  plus Green's theorem) and, in closed form, for an elliptical section (affine map to the unit
  disk). `prism_mesh` extrudes a section into a closed outward-oriented prism so the mesh
  integrator can be run on the same body. Measured: the V-section prism's `GZ` agrees with
  `righting_arm_curve` at **4.1e-15 m** over 19 heels from 0 to 90 deg (including 26.565 deg,
  where the waterline sweeps across a section vertex), a hexagon rotated 17 deg -- no sampled
  heel a symmetry axis -- agrees to **3.3e-16 m**, the box reproduces the wall-sided formula to
  **1.1e-16 m** below its 26.57 deg limit and departs from it by **0.356 m** above (so the
  check is not vacuous), and an inscribed polygon mesh converges to the exact 2:1 ellipse at
  measured order **2.02 / 2.05 / 2.05 / 1.99** (32 chords: 0.45 % of the arm; 256 chords:
  0.0097 %). `dGZ/dphi(0)` on the ellipse matches the waterplane-moment `GM` to 1e-16 m/rad.
  The same run shows why the new reference earns its place: the wall-sided formula with this
  section's own `GM` and `BM` is **65.7 % wrong at 30 deg** for the 2:1 ellipse. Concave
  sections are refused (two waterline levels at one displacement), as are waterlines outside
  the section and non-finite input.

### Fixed
- **Examples start in a clean checkout** (`docs/examples_bootstrap_m16106.md`,
  `tests/test_examples_bootstrap.py`, 69 cases). 21 of the 48 `examples/*/run_*.py` entry
  points raised `ModuleNotFoundError: No module named 'tensorcad'` when run from a clone
  that had not been installed, because the repository root was never put on `sys.path`
  (43.75 % of the executable evidence in the README was dead on arrival). Each script now
  carries the same `REPO_ROOT`/`sys.path` preamble the other 27 already used, and a test
  guards it from both sides: an `ast` check that the preamble precedes the first `tensorcad`
  import, and a subprocess probe that executes each previously broken module body with
  `PYTHONPATH` stripped and the working directory outside the checkout. Two examples then
  revealed real API drift (`analytic_hydrostatics(fore_exponent=...)`,
  `ValidationReport.watertight`), recorded as open items rather than papered over.

### Added
- **`tensorcad.sketch`: 2-D sketch constraint solving with real DOF diagnostics**
  (`GAP-CAD-006`, `docs/sketch_constraints.md`, `examples/sketch_solver/`, 46 tests). The
  geometry core could validate numbers but not *solve* relations: no nonlinear constraint
  solver, no freedom report, so every sketch coordinate had to be typed in by hand. A sketch
  is a parameter vector (two per point, one per circle radius) plus residuals, solved by
  Levenberg-Marquardt on `(J^T J + lambda diag(J^T J + 1)) dx = -J^T r` with an **exact**
  Jacobian from a new forward-mode AD kernel (`tensorcad/autodiff.py`, sparse
  `{parameter: derivative}` gradients) -- a finite-difference Jacobian's truncation error is a
  floor above the 1e-10 acceptance bound. After the solve the Jacobian is row-normalised (so
  rank does not depend on drawing units) and reduced to echelon form: `dof = n - rank` with
  the null-space basis returned, consistent redundancy (`rows > rank`, residuals zero)
  reported as redundancy rather than failure, and unavoidable residuals raised as
  `InconsistentConstraintsError` naming the blocking rows. Constraints: coincident, fix /
  fix-x / fix-y, distance, horizontal, vertical, point-on-line, point-line offset, parallel,
  perpendicular, signed angle, equal length, radius, point-on-circle, line-circle tangency
  (explicit side, because an unsigned distance is not differentiable at the solution).
  Measured on 14 fixtures (1 under-constrained, 1 inconsistent, 1 redundantly
  over-constrained): worst position error **2.45e-13 m** against the `1e-10 m` criterion
  (closed-form references: law of cosines, `h/2`, `L cos 30`), residuals re-checked
  independently at the returned parameter vector (**2.03e-13 m**), 25 deterministic
  perturbed restarts per solvable fixture converge **325/325 (100 %)**, and the same
  rectangle at `1e-3`/`1`/`1e3` scale keeps DOF 0 with relative error **1.8e-18**.
  Limitations are stated: the solve is local (a mirror branch is chosen by the start), no
  inequality constraints, `dof` is the local rank at the solution.
- **`tensorcad.surface_intersection`: surface--surface intersection curves** (`GAP-CAD-002`,
  `docs/surface_intersection.md`, `examples/surface_intersection/`, `plot.png`, 24 tests).
  `intersect.py` answered the facet question and `csg.py` the implicit one, but nothing
  produced the *curve* two surfaces meet along -- the input a B-rep edge, a trimmed patch or
  a plate seam needs. The method is marching squares on `g(u, v) = f(S(u, v))` in the
  parametric surface's own rectangular domain: no seeding, no step size, branch and loop
  topology from the cell graph. `CylinderPatch`/`SpherePatch` flag their periodic `u`, which
  is the case that tears a seam-crossing loop into an open chain and loses one segment;
  clamped `NURBSSurface` patches close by position instead, since their seam is a duplicated
  row. Measured against references computed in the example (elementary closed forms, `2 pi r`,
  and the complete elliptic integral by AGM, itself cross-checked against a 2e5-point
  midpoint quadrature): meridians **exact** (8.000000000 m), 30 deg ellipse **5.98e-06**
  relative, sphere cap **1.12e-05**, cylinder x concentric sphere **1.12e-05**, NURBS
  rational cylinder x plane **1.14e-05**, the perpendicular-cylinder Viviani pair
  **5.46e-06** (two closed branches, residual **6.7e-16 m** on all 338 points, closure defect
  **0.0**), truncated quarter-circle **6.29e-06**; the acceptance bound is 3%, so this is
  ~2.5e3x inside it, and the arc length converges at measured order **2.00**. Three traps are
  documented: the seam-closing chord that a period-apart parameter pair makes worthless (it
  inflated the Viviani length 1.9x until unwrapping was fixed), tangential contact, which has
  no sign change and is honestly *not* found, and coincident surfaces, which raise instead of
  returning a cloud.
- **`tensorcad.nurbs`: piecewise (break-aware) degree elevation** (`NURBSCurve.split_at_discontinuities`, `NURBSCurve.elevate_degree_piecewise`,
  `docs/nurbs_piecewise_degree_elevation.md`, `examples/nurbs_piecewise_elevation/`,
  17 tests). Degree elevation already refused a curve with an interior knot of
  multiplicity `degree + 1` -- a break, not a `C0` join -- and told the caller to
  split the curve first, but nothing in the package could split it: a composite
  profile (polyline plus arc, a duplicated seam, two concatenated patches) could not
  reach the elevated representation at all. `split_at_discontinuities` returns the
  maximal `C0`-or-better pieces as a pure slice of the control polygon (nothing
  inserted, nothing re-solved, so the split is bit-exact and keeps every interior
  knot and rational weight; a smooth curve returns itself), and
  `elevate_degree_piecewise(times)` composes it with the exact homogeneous elevation.
  Evidence on the exact rational quarter circle plus straight segment: radius
  `2 m + 8.9e-16 m`, total length `pi + 2 sqrt 2` to `8.9e-16 m`, point deviation
  `<= 6.3e-16 m`, the 45 deg kink and the two jumps of a three-piece fixture
  preserved, control-point growth minimal.
- **`tensorcad.girder`: hull-girder elastic and plastic section properties** (`tensorcad/girder.py`,
  `docs/girder_section.md`, `examples/girder_section/`, `tools/girder_section_doc.py`, 25 tests).
  Geometry could produce a hull and the hydrostatics could say what it displaces, but nothing
  could say what the section *carries*: there was no second moment, no section modulus and no
  plastic capacity anywhere in the package, which is the whole input of a scantling check.
  `girder_section` takes one closed polygon in the `(y, z)` section plane (or a half-breadth
  table via `mirror_half_section`) and returns area, centroid, the two centroidal second
  moments, the product of inertia with its principal axes, the four elastic section moduli
  (deck/keel/port/starboard, each with its own extreme-fibre distance), the plastic neutral
  axis and plastic modulus for both axes, and `first_moment(z)` -- the static moment that is
  the numerator of `tau = V Q / I t`. `closed_cell_torsion_constant` (Bredt) and
  `open_section_torsion_constant` cover the other degree of freedom. Area and second moments
  are the exact shoelace/Euler sums, so there is no discretisation error: measured against
  closed forms, a rectangle is exact to `0.0` relative, a double-walled box to **1.2e-16**, and
  an I-beam polygon matches a sum of rectangles with Steiner terms to **1.4e-16**. The plastic
  neutral axis is the only searched quantity; for three trapezoids it lands on the closed-form
  equal-area level to **1.4e-15** relative and the plastic modulus matches a Simpson
  quadrature of the width law to **5.7e-15**. Two traps are documented: an annulus entered as a
  loop with a zero-width bridge must *not* be clipped-and-reconstructed (the reconstruction
  paired the void's chain with itself and dropped it, returning 21.33 instead of 20 for the
  box's plastic modulus -- the boundary-integral form is blind to holes and fixed it), and the
  moment potential `-min(z, z_p)^2/2` is non-zero above the cut, so the above-level half of a
  split edge must still be integrated. On the parametric hull's nine stations the section area
  agrees with `bonjean.section_properties` to **4.8e-16** relative, the symmetric loft leaves a
  product of inertia of **4.1e-12 m^4**, deck and keel moduli differ (0.1432 vs 0.0940 m^3 at
  midship) and the plastic-to-elastic ratio is **1.98** against a rectangle's 1.5.
- **`NURBSSurface.elevate_degree`: tensor-product degree elevation** (`tensorcad/nurbs.py`,
  `docs/nurbs_surface_degree_elevation.md`, `examples/nurbs_surface_degree_elevation/`,
  `tools/nurbs_surface_elevation_figure.py`, 17 tests). The curve operation landed without
  its surface half, so a degree-`(2,1)` rational cylinder could not be expressed in the
  degree-`(3,3)` space of a bicubic neighbour even though both describe the same patch.
  Each fixed-`v` column is now elevated in `u` and each fixed-`u` row in `v`, through the
  same homogeneous collocation core that `NURBSCurve.elevate_degree` was refactored onto.
  Measured: point deviation **3.56e-15 m** worst case, cylinder radius error **1.33e-15 m**,
  area errors **4.66e-15** against `2 pi R H` and **1.33e-15** against `4 pi R^2`, the two
  directions commuting to **2.22e-16 m**, a non-rational bicubic patch staying
  non-rational, and growth exactly `n + times * spans`. Documented trap: elevating the
  3-D net without the weights loses **0.3425 m** of radius (25.0 % of `R`) and **14.1 %**
  of the lateral area; a second one found here is that the solve returns uniform weights
  as `1 +/- 4e-16`, which silently flipped `NURBSSurface.rational` on, so the homogeneous
  net is rescaled to the exact constant. Trimming and stitching remain out of scope.
- **`NURBSCurve.elevate_degree`: standard degree elevation** (`tensorcad/nurbs.py`, `docs/nurbs_degree_elevation.md`, `examples/nurbs_degree_elevation/`, `tests/test_nurbs_degree_elevation.py`). A curve of degree `p` can now be represented as degree `p + times` with the same parametrisation and the same continuity: every knot multiplicity grows by `times`, the new control points are the unique coefficients in that space (Greville collocation, homogeneous for rational curves). Measured on the exact rational circle `R = 2 m`, three 120-degree arcs: degree 2 -> 5 / 7 -> 16 control points, max point deviation **1.11e-15 m**, radius deviation **1.55e-15 m**, arc-length relative error **2.83e-16** against `2 pi R`; a cubic C2 join stays C2 (measured derivative jump 0.0) with the minimal 7-point quartic, where a naive per-span Bezier route would return 9 points at C0. This is the curve-level half of the patch-degree alignment that multi-patch assembly needs; surface degree elevation, trimming and stitching remain out of scope.
- **`tensorcad.resistance`: the 1966/1978 ITTC method** (`tensorcad/resistance.py`,
  `docs/resistance.md`, `examples/resistance/`, 60 tests). Geometry alone could not say
  what a hull costs to tow; this closes the gap the verification audit listed as medium
  priority ("no resistance modules -- ITTC-57 + form factor first"). Three flat-plate
  lines (`ittc57`, `schoenherr` solved by bisection, `prandtl-schlichting`), the Prohaska
  form-factor fit with residuals and standard errors, the resistance components
  (`R_F`, `(1+k)R_F`, `R_R`, `R_T`, `P_E`) for one body at one speed, and model-to-ship
  Froude scaling with the ITTC-78 two-dimensional split
  `CT_s = (1+k) CF_s + CR + CA`. Residual resistance and correlation allowance are
  caller inputs with no invented defaults. Measured: ITTC-57 within **2.24 %** of
  Schoenherr and **2.55 %** of Prandtl-Schlichting for `Re >= 1e7` (the divergence below
  `1e6` -- 16.1 % at `1e5` -- is asserted, not hidden), mesh wetted area within
  **0.0016 %** of the analytic flank integral at 161x43, Prohaska recovering an injected
  `1 + k = 1.15` to round-off, and a 10 m -> 100 m Wigley scaling where the ship is
  **615.5x** the model, not the naive `lambda^3 = 1000x`. Documented trap: a closed
  hull's deck patch is 30.9 % of its shell area, so shell area used as wetted surface
  inflates friction by 44.8 %.

### Fixed
- **The pinned public-surface contract test had been red at HEAD for ten names**
  (`tests/test_public_surface.py`): `OffsetTable`, `apply_transform` and the eight
  parametric-hull/cross-section exports were in `tensorcad.__all__` but missing from
  `EXPECTED_API`. The list now matches the package, so the contract test can catch the
  next drift instead of failing for a pre-existing one.
- **A waterline plane that contains mesh edges is traced once, not twice**
  (`tensorcad/stability.py::_plane_segments`; `docs/freeboard_seam.md`). The seam where
  `gz.with_freeboard`'s vertical band meets the hull is a ring of edges *in* the cutting
  plane, met by both of that edge's faces; every segment was emitted twice, the doubled
  contour was read as a hole nested in itself, and the Wigley hull reported a waterplane
  area of `-13.33125 m^2` (exactly `-2 A`) instead of `6.665625 m^2`.
- **`initial_stability` measures the immersed body, not the whole closed mesh**
  (same file). A mesh carrying freeboard used to hand back its total volume as
  displacement (Wigley 81x21: `4.108733 m^3` for a `2.775608 m^3` displacement, `KB`
  +28 %, `GM` +28 %) with no warning; the banded branch now uses
  `righting_arm.heeled_displacement` at zero heel. Hulls capped at their waterline keep the
  original route bit for bit.

### Added
- **Wigley GZ verification closed** (`tests/test_wigley_gz_verification.py::
  TestFreeboardSeamWaterplane`, `examples/freeboard_seam/`): `GM` and the GZ curve are now
  measured on the same freeboarded mesh -- `GZ/sin(phi)` at 2 deg matches `GM` to 0.02 %,
  and `GM` converges to the analytic `KB + I_T/nabla - KG` at 0.114 % / 0.047 % / 0.012 %
  on 41x13 / 81x21 / 161x41.

### Added
- **`nurbs.sphere_surface` + committed anchor for a *closed* patch with singular pole
  rows** (`docs/nurbs_pole_surface.md`, `examples/nurbs_sphere/run_example.py`,
  `artifacts/nurbs_sphere/`, `tests/test_nurbs_pole_surface.py`). The surface service had
  anchors for an open tube and for a cylinder capped by hand-built fans, but none for a
  patch that pinches by itself -- the case every hull form creates at a stem, a transom
  corner or a bulb tip. One rational biquadratic patch (`7 x 5` net, degree `(2, 2)`) is
  the exact sphere: `max | |S| - R | = 5.33e-15 m` at `R = 12 m`, parametric area
  `1809.5573684677186 m^2` vs `4 pi R^2 = 1809.5573684677208 m^2` (`-1.22e-15`), and the
  tessellation alone is a watertight, outward, single-component shell with volume
  converging as `O(h^2)` to `4/3 pi R^3` (`-7.94e-04` at `192 x 64`). 27 tests.

### Fixed
- **`MeshBuilder.add_quad` reported two triangles for a quad it collapsed to one.**
  A pole quad has two coincident corners, so only `(a, c, d)` survives; returning `2`
  shifted every later `faces_per_quad` index by one and made
  `tessellation_report` compare the wrong facet and finally raise
  `IndexError: tuple index out of range` (383 indices for 336 faces on the `48 x 16`
  sphere). It now returns the number of triangles actually appended. The cylinder anchor
  could not catch this -- it has no degenerate quad.
- **A singular (pinched) parameter boundary is now welded on its control point**
  (`NURBSSurface.singular_boundary_point`). The per-sample evaluation of a pole ring
  agrees only to 1 ulp (`(a*b)/b` rounds twice), so exact-position welding left a ragged
  ring: the `48 x 16` sphere was not watertight (12 inward faces, spurious 90.4° normal)
  while `24 x 8` happened to weld. Keying the row is a fact about the control net, not a
  tolerance, so the module's no-tolerance policy is intact.
- **`tests/test_box_gz_area.py` no longer fails on a clean checkout**
  (`docs/analysis/2026-11-08-evidence-artifact-restoration.md`). The node's evidence was written
  to `artifacts/m4873/`, which the integration gate filters, so `main` carried the code, the page
  and the tests but not the artifact two of those tests open (`FileNotFoundError`, known and
  recorded in `docs/m5283_geometry_audit.md` as pre-existing debt). The evidence now lives beside
  the page it certifies, `docs/box_gz_areas/` (the convention already used by `docs/bonjean/`,
  `docs/fairness/`), and `tools/verify_box_gz_areas.py`, the test and the figure link follow.
  Regenerated from `main`'s code, not copied: the JSON and the PNG come out **byte-identical** to
  the ones produced when the node was authored (`sha256` of the json `9fa5acf0...ffa4e`, of the
  png `351a91ff...2038c`; 1415 leaf keys, 1141 numeric fields, 0 differing), and the harness'
  own rewrite of the page's tables differs only in the figure link -- so the committed numbers
  reproduce from current code. No physics changed. 293 tests over the GZ/statutory evidence chain
  pass (the two previously red ones included).

### Added
- **`tensorcad.damage`: deterministic damage stability by lost buoyancy**
  (`docs/damage_stability.md`). A box-shaped compartment open to the sea is flooded and
  the ship's new equilibrium -- sinkage, trim **and heel** -- is solved as three balances
  on one waterline plane: `V_ext - mu V_c = Delta/rho`, and the centroid of that net
  volume at the ship's `(x_G, y_G)`. Heel is an output, so an asymmetric compartment
  finds its own list. `GM = KB + I_T/(Delta/rho) - KG` uses the *net* waterplane
  (external minus `mu` times the flooded part), which is the lost-buoyancy method's
  answer to the free-surface question -- no separate correction, which would double count.
  Damped Newton with a backtracking line search; section cuts cached once per station;
  compartment ends are panel edges and each panel is three-point Gauss-Legendre, so the
  jump in `A(x)` at a compartment end is never sampled across. Measured against the
  closed forms a wall-sided barge has: midship draft `L T/(L - l)` and `mu = 0.6` draft
  `L T/(L - mu l)` to 1e-12 relative, the aft-compartment and port-half-compartment
  two-equation solutions to round-off, mirror-symmetric heel, `I_T` of the damaged
  waterplane exact, and a curved hull's intact solve against `tensorcad.hydrostatics`
  (draft 0.5 %, KB/LCB 1 %, `I_T` within 5 %). `tests/test_damage.py` (24 cases),
  `examples/damage/run_example.py` (17 claims, two figures, `docs/damage/results.json`).
  Not implemented, and said so on the page: probabilistic subdivision (SOLAS part B-1),
  progressive flooding, cross-flooding, intermediate stages, and damaged-ship `GZ`.

### Added
- **`tensorcad.geomquality`: CAD geometry-quality pipeline from file to gated hydrostatics**
  (`docs/geomquality-pipeline.md`). The chain is exchange -> topology -> declared geometry ->
  continuity -> hydrostatics -> grid convergence -> machine gate, with `CRITERIA` and
  `enforce()` so the verdict is computed and never written by hand. Exchange reads three
  routes into one B-rep: native `.brep.json`, STEP as a *topological* model (shared
  `edge_curve` identity is the shared edge), and IGES entity 128, which carries no topology
  and no orientation at all -- so the reader sews boundaries geometrically and then
  propagates a consistent orientation over the face graph (`orient_shell`) before the audit
  can say anything. The topology audit works on the edge-face adjacency graph: free edges,
  non-manifold edges, unsewn seams measured in metres and as a fraction of `L`, collapsed
  boundaries recorded as degenerate and exempt, inside-out faces caught by comparing each
  face's declared sense with the winding of its own loop. Continuity classifies every seam
  G0/G1/G2 from the normal angle and the relative curvature jump *across* the seam, with
  limits calibrated on 60 % of a labelled seam set and scored on the held-out 40 %
  (F1 = 1.000, separation 0.43 vs 8e-5); designed creases are reported as `KNUCKLE`.
  Hydrostatics integrate each face with Gauss-Legendre per knot span at an order that
  follows the patch degree -- a degree-24 vertical span under-integrates by 0.5 % at the
  default order, which is measured, not assumed. Two things worth knowing: refining
  *parameter* space is not refining *physical* space on a graded patch (equal-arc sampling
  recovers the second-order rate: observed order 2.13 instead of 1.55), and a 14-case defect
  library with repair hints runs through the same detectors (14/14 detected, zero false
  alarms on the clean hull). Measured: Wigley III displacement 2.2e-13, worst hydrostatic
  quantity 1.1e-4 across three hulls, geometry deviation 1.8e-6 L, 8.5 s for the slowest
  hull against a 10 s budget.

### Added
- **`tensorcad.geometry_audit`: hull geometry quality audit pipeline** (`docs/m5283_geometry_audit.md`).
  A machine gate between an exchanged hull model and the numbers computed from it, in the order
  a shipyard checks a lines plan: topology (free edges, seam gaps sized as the shortest distance
  between pieces, non-manifold edges, duplicate facets, winding conflicts, shell count, signed
  volume), fairness (discrete Gaussian curvature from the angle deficit over Meyer mixed areas,
  then the relative jump `|dK|/K` across every non-crease edge against a 50 % criterion, with
  designed creases excluded by dihedral angle rather than smoothed away), the declared `L/B/T/Cb`
  gate, and a two-route hydrostatic check (Simpson on a station x waterline offsets table and the
  divergence theorem on the triangles, gated at 1 %). Six injectors ship with it because a
  detector that has never seen a defect has not been tested: seam offset, hole, normal flip,
  duplicate shell, waterline-vanishing `Cb` offset, Gaussian bump. Measured on Wigley III and
  Series 60 Cb=0.70 at 161 x 41: 24/24 seam gaps found with the measured gap equal to the injected
  one, 9/9 bumps above the 50 % jump marked with no false positive on the clean hull, table versus
  mesh within 0.55 %, a +5 % `Cb` offset refused and named, and both standard hulls inside 2 % of
  their closed forms (`artifacts/m5283_geometry_audit/gates_verified.json`, 33 pytest cases).
- **`tensorcad.exchange`: geometry exchange seam for the audit** (`docs/m5283_geometry_audit.md`).
  An AP203 faceted STEP writer and reader (`FACETED_BREP` over `POLY_LOOP`, millimetres with the
  scale recorded, 17 significant digits so the round trip is exact) and a neutral patch-table JSON,
  so a seam gap survives export and re-import (measured: a 1 % L injected seam is found again at
  1.000 % L after the round trip). Analytic B-rep STEP and IGES are *refused* with the blocking
  entity names instead of being tessellated by guesswork -- auditing a tessellator's artefacts is
  worse than declining -- and the module states that the written STEP file has only been validated
  by an internal round trip, no third-party CAD kernel being available here.

### Fixed
- **`tensorcad.series60`: the vertical taper was inverted (`zeta**m` instead of `zeta**(1/m)`)**,
  and every Series 60 hull integrated ~21 times less volume than its own closed form
  (-95.3 % at 41 x 13, -95.8 % at 241 x 101, i.e. the error survived refinement). `docs/series60.md`
  had explained the discrepancy as a resolution effect; it was a formula error, found by running
  the new geometry audit on the standard hulls. With `zeta**(1/m)` and `nx=161, nz=41`,
  Cb = 0.60/0.70 land at -1.04 %/-1.14 % of the parent-form volume, first order in `1/nz`.
  `analytic_vcb_above_keel` was corrected with it to `T(m+1)/(2m+1)` (the old
  `T(m+1)/(2(m+2))` was 6.5 % low at m=24 and inside every sanity band, so only an independent
  moment recomputation catches it). Regression tests pin both, including one that reproduces the
  broken exponent.

- **`tensorcad.box_gz.box_gz_area`: the IS Code areas under a barge's righting-arm curve, all
  the way to 89 degrees** (`docs/box_gz_areas.md`, tables generated by
  `tools/verify_box_gz_areas.py` so no number on the page is transcribed). `tensorcad.statutory`
  turns a curve into the areas of MSC.267(85) part A s. 2.2 — 0-30, 0-40, 30-40 degrees — with an
  adaptive Simpson rule that states its own uncertainty, but the only *reference* it ever had was
  the closed-form antiderivative `GM0 (1-cos) + BM0/2 (sec + cos - 2)`, which stops where the
  heeled waterline reaches a bilge or a deck edge: 21.8 degrees for the doc barge, before any of
  the regulated areas is half finished. The new function integrates the exact multi-regime curve
  of `box_gz` instead, keeping `KG sin(phi)` in closed form so only `KN` is quadratured.
  The interval is cut at the regime boundaries — and at their mirror across upright — because
  `KN'(phi)` steps there: the waterplane width jumps when a deck edge enters the water, and a
  five-point Gauss-Legendre rule spanning that kink falls like `h**2.5` instead of `h**10`
  (measured on `int KN dphi` over 0-40 deg: 4.0e-8 with 8 panels and only 6.6e-12 with 256,
  against round-off with eight panels per piece, i.e. 120 section evaluations in total).
  Evidence, three barges, all claims scripted with a non-zero exit: inside the window the
  integral reproduces the antiderivative to 1.6e-13 relative; the regulated and wider windows
  (0-30, 0-40, 30-40, 0-60, 0-89) agree with `statutory.area_under_gz_curve` on the same callable
  to 3.0e-12, inside that module's own 1e-11 area tolerance, so the Simpson rule is now certified
  where no antiderivative exists; the heeled-mesh curve of `tensorcad.gz` agrees to 8.1e-6; and
  two negative controls (the wall-sided antiderivative used past its limit, which misses by 15 %
  to 330 %, and a 1 mm `KG` shift, which moves the area by 1.0e-3 relative at least) show the
  comparison can fail. `tests/test_box_gz_area.py` (50 cases) holds the integral to the
  antiderivative, to the fundamental theorem (`d/phi` of the area is the curve), to additivity
  across the breakpoints, to odd symmetry in the interval, and pins both the committed
  `artifacts/m4873/box_gz_areas.json` and the generated tables of `docs/box_gz_areas.md`.
- **`tools/intact_stability_validation.py`: the weather criterion's arithmetic checked against
  closed forms** (`docs/intact_stability.md` §6, generated by `--update-docs` so no number on
  the page is transcribed). `examples/intact_stability` already validates the mesh-to-curve
  step and the verdict flags; it *reports* `b`, `a`, `θ_2` and `θ_c` without checking them, and
  it reads the second intercept off the same interpolant the module uses. The new harness, ten
  claims, non-zero exit, compares each of them against the barge's antiderivative
  (`GM0(1-cos) + BM0/2(sec+cos-2)`) or an independent bisection of the analytic arm: the gust
  area `b` to 2.3e-4 relative, `a = lw2 (θ_2 - θ_1)` to round-off, `θ_c` to 1.3e-4 deg, the
  `b >= a` flip at the lever `b / (1.5 θ_2)` where the two areas cross, `θ_1 = θ_f` passing
  2.3.3 while `θ_1 = θ_f + 0.5 deg` fails, the flooding-angle substitution in 2.2 changing the
  area by 0.042 m rad, and the residual of `b` falling as `h^2` under grid refinement
  (ratios 3.98 / 4.00 / 4.00). The same curve through `tensorcad.statutory` lands on the same
  closed form within 7e-9 relative, i.e. the two implementations differ only by the sibling's
  trapezoidal grid error. Evidence:
  `docs/intact_stability/{intact_stability_validation.json,intact_stability_validation.png}`.
- `tests/test_intact_stability_validation.py` (9 cases) re-runs the harness, requires a
  deliberately broken claim to exit 1, and pins both the committed json and the generated
  section of `docs/intact_stability.md` to a fresh run, so the evidence cannot go stale.
- **`tensorcad.statutory`: section 2.2 of the IS Code 2008 as a rule check that carries its
  own error bars** (`tensorcad/statutory.py`, standard library only).
  `check_intact_stability(curve, ...)` returns one `CriterionCheck` per rule of
  MSC.267(85) part A s. 2.2 — areas 0-30 / 0-40 / 30-40 deg (the last two capped by the
  flooding angle `theta_f` when supplied), `GZ(30 deg)`, heel of maximum `GZ`, `GM_0` — plus
  the areas, the peak, the vanishing angle and a **three-valued** verdict: a margin inside
  the stated numerical uncertainty is `indeterminate` (`passed is None`), never rounded to a
  verdict, and a curve that stops or floods before the angle a rule needs is `not_assessed`.
  Accepts a callable `GZ(angle)`, an `(angles, levers)` pair, or either `RightingArmCurve` of
  this package. Callable curves are integrated by adaptive Simpson with the `|S2-S1|/15`
  error accumulated; tables go through monotone-Hermite (Fritsch-Carlson, no overshoot at the
  peak) with the trapezoid-vs-Hermite spread reported, plus a self-convergence error on
  `GM_0`; `gm0_from_gz_curve` reads `GM_0` off the slope by Richardson, exact for
  `GM sin(phi)`.
  `docs/statutory.md` + `tools/statutory_validation.py`: the areas reproduce the closed forms
  (`GM(1-cos)`, `GM0(1-cos) + BM0/2(sec+cos-2)`) to 1.8e-16 relative, `GM_0` to 2.5e-7, the
  mesh route (`gz.righting_arm_curve` on a box barge) to 8.9e-16 m in `GZ`, and the reported
  uncertainty bounds the true error on every ladder from 20 deg down to 1 deg.
- **The new module is cross-checked against `tensorcad.intact_stability`**, which reaches the
  same six thresholds by a different route (trapezoidal areas, caller-supplied `GM_0`): same
  thresholds, same failed-rule sets after a clause crosswalk, and areas agreeing to the
  sibling route's own `O(h^2)` grid error (1.1e-5 relative) while both are read against the
  closed form. `docs/statutory.md` s. 6 records it, including the finding that the sibling's
  `IS_CODE_2008_GENERAL` keys flatten the code's `2.2.1a/b/c` into `2.2.1-2.2.3` and shift the
  rest by one — thresholds and verdicts unaffected, clause citations in a report would be —
  left for its own change set rather than edited here.
- **IS Code 2008 part A clause 2.3.3** — *the angle of heel* `θ_1` *shall not exceed the
  flooding angle* `θ_f` — in `tensorcad.intact_stability.weather_criterion`. The call takes a
  new keyword `flooding_angle_deg`; supplying it adds the clause to the report *and* puts the
  same angle into 2.3.2's `θ_2 = min(θ_f, 50°, θ_c)`, because the code uses one `θ_f` in both
  places (`WeatherCriterionReport.clauses` names the clauses a report actually evaluated).
  Omitting it leaves 2.3.3 **not evaluated** — `flooding_angle_deg` is `None` and the verdict
  says so — rather than silently passing, which is the failure mode of an unimplemented
  clause. `θ_1` itself stays an input: clause 2.3.4's roll-period tables are still not in this
  repository.
- **An empty gust span is reported, not invented.** When `θ_1 ≥ θ_f` there is no interval
  between `θ_1` and `θ_2` to integrate, so 2.3.3 fails and `area_b_m_rad`/`area_a_m_rad` are
  `None` (serialised as `null`, rendered as "not measured"), instead of a fabricated zero that
  a reader could mistake for a measured area. Every other report is unchanged: with no
  `flooding_angle_deg` the numbers are bit-for-bit what 0.23.0 produced.
- `tests/test_intact_stability.py` grows to 47 cases (2.3.3 passing, `θ_f` capping `θ_2` and
  the gust areas against the antiderivative, the failing-and-unmeasured case, the
  not-evaluated case, and `θ_f` outside `(0, 90)`), and `examples/intact_stability` to 17
  claims, two of them on 2.3.3; `docs/intact_stability.md` §1 and §5 document the clause.

## 0.23.0 — 2026-11-06

### Added
- **IS Code 2008 part A intact-stability criteria on a measured `GZ` curve**
  (`tensorcad/intact_stability.py`, standard library only). `general_criteria` evaluates
  2.2.1-2.2.6 (areas to 30° and 40°, the 30-40° band, `GZ(30°)`, the angle of maximum `GZ`,
  `GM_0`) and `weather_criterion` evaluates 2.3.1/2.3.2 (`lw1 = P A Z/(1000 g Δ)` at
  `P = 504 Pa`, the gust factor 1.5, the 80 % deck-edge heel limit, and the `b ≥ a` gust
  areas up to `θ_2 = min(θ_downflood, 50°, θ_c)`). Both accept either curve in the package
  (`gz.RightingArmCurve`, `righting_arm.RightingArmCurve`) or a plain `(angles, gz)` pair.
  This closes the limitation `docs/gz.md` and `docs/stability.md` both named: *"nothing here
  computes a wind heeling arm, a `GZ` area criterion or an IMO/IS-Code check."*
- **The clauses carry their direction.** `Criterion.comparison` distinguishes "shall be at
  least" (2.2.1-2.2.6, 2.3.2) from "shall not exceed" (2.3.1), and `margin` is the slack in
  the passing direction, so a `>=` where the code says `<=` cannot report a ship compliant on
  the weather heel. Areas are trapezoidal on the supplied polyline with both limits
  interpolated, so the four areas the code quotes are additive to round-off.
- **Verification against an antiderivative, not only a curve.** The wall-sided barge's
  `∫GZ dφ = GM_0(1 − cos φ) + (BM_0/2)(sec φ + cos φ − 2)` gives the areas a closed form:
  `A(0,30)` agrees to `1.1e-4` relative on a 1° grid, 1.5e-4 on `A(30,40)`, and the grid error
  falls as `h²` from 2° down (ratios 4.00, 4.00). Reported attainments from the two waterline
  solvers agree to `1.6e-13`. Negative controls: loading the same barge 0.35 m deeper flips
  five clauses, and halving the passing arm fails 2.2.1, 2.2.2 and 2.2.4 on the same geometry.
- `tests/test_intact_stability.py` (39 cases), `examples/intact_stability/run_example.py`
  (15 claims, exits non-zero if one breaks, writes `docs/intact_stability/{results.json,
  report.md}` and four figures) and `docs/intact_stability.md`.
- Not implemented, and said so on the page: clause 2.3.4's roll amplitude `θ_1` is an
  **input** (the roll-period tables it needs are not in this repository), damage stability
  (part B), grain/timber-deck codes, and the 2.2 variants for special ship types.

## 0.22.0 — 2026-11-05

### Added
- **A second, independent route to `GZ(phi)`** (`tensorcad/righting_arm.py`), carried over
  from PR #40 (`agent/m3169`) and redeveloped on the current `main`: the heeled section is
  clipped face by face and integrated in the body frame (divergence theorem with no cap,
  each contribution exact for a planar triangle), and the equilibrium waterline is found by
  **bracket-and-bisect** on the monotone `V(h)` instead of `tensorcad/gz.py`'s Newton
  iteration on the projected wetted area. It adds `heeled_displacement`, `righting_arm`
  (one heel, with `lcg`), `RightingArmCurve.peak/vanishing_crossed/area_under_curve`,
  `wall_sided_validity_deg` and per-point volume residuals.
- **The overlap between the two routes is now the check.** `tools/verify_merge_m4038.py`
  puts both on the same meshes and records the agreement: `1.2e-13 m` on a wall-sided barge
  (`L=10, B=2, T=0.8 m`), `1.6e-13 m` on the `41x13` hull and `6.9e-14 m` on `81x25`
  (floated at `z=-0.47 m`), `2.8e-16 m` on a sphere of resolution 32 -- round-off, because
  both integrals are exact for the polygonal hull and only the waterline solver differs.
  A **negative control** is part of the record: shifting `gz`'s displacement target by 10 %
  moves `GZ(20 deg)` by 3.2 mm, so the comparison is capable of failing.
  Evidence: `artifacts/m4038/{merge_verification.json,merge_verification.png}` and
  `docs/m4038_pr40_merge_cure.md`.
- **Each route against its own reference on the merged tree.** The barge reproduces the
  wall-sided closed form to `1.2e-14 m` inside its validity window (21.80 deg here) and the
  formula is 9.6 cm out at 40 deg; the sphere sits within `1.3e-04 m` of `GM sin(phi)` at
  resolution 32; the hull's small-angle slope matches `KB + I_T/nabla - KG` from
  `tensorcad.stability` (a plane-section integration of the *same* mesh) to `6.8e-10`
  relative on three grids; the volume residual stays below `2.1e-12`.
- `tests/test_righting_arm.py` (46 tests: PR #40's 41 plus 5 cross-route/alias tests),
  `examples/righting_arm/run_example.py` (10 claims, exits non-zero if one breaks, writes
  `docs/righting_arm/{results.json,report.md}` and three figures), `docs/righting_arm.md`
  and `docs/righting_arm/`.

### Changed
- `tensorcad/__init__.py` exports the new route **without shadowing `gz`**: the three
  colliding names are published as `bisection_righting_arm_curve`,
  `BisectionRightingArmCurve` and `barge_wall_sided_righting_arm`, while
  `righting_arm_curve`, `RightingArmCurve` and `wall_sided_righting_arm` keep pointing at
  `tensorcad/gz.py`. `tests/test_righting_arm.py` pins both directions.
- `README.md`: the "what it does not provide" sentence still listed the righting-arm curve
  and free-surface stability as absent, and claimed no hull family has a transom; corrected
  to what the tree has done since 0.21.0 (and to what it still does not do: damage and
  flooded-compartment stability, free-trim equilibrium, class-rule criteria).

## 0.21.0 — 2026-11-04

### Added
- **Waterplane second moments on the `Hydrostatics` record** (`tensorcad/hydrostatics.py`):
  `compute_hydrostatics` now reports `transverse_waterplane_inertia` (`∫ y² dA`),
  `longitudinal_waterplane_inertia` (`∫ (x−LCF)² dA`) and `keel_z` next to the waterplane
  area. They come out of the flux identity the module already uses for the waterplane area
  (`∫_cap f dA = −∫_wetted f n_z dA` with `f` independent of `z`), so no cap has to exist
  and no waterline polygon has to be reconstructed; the per-face second moments are exact
  (`x`, `y` linear over a triangle). An open or capless surface reports `nan` rather than a
  number the shell cannot support, and `to_dict` carries all three quantities.
- `tensorcad.hull.analytic_hydrostatics` reports the same two inertias from the closed forms
  (`hydrostatics_analytic.waterplane_inertia_transverse` — gamma identity — and
  `waterplane_inertia_longitudinal` — tanh-sinh quadrature with its own convergence
  evidence), so the mesh record and the analytic reference speak the same quantities.
- `tests/test_hydrostatics_inertia.py` — the record against three independent references: a
  vertex-by-vertex rectangular barge (`L·B³/12`, `B·L³/12`, `keel_z`) exact to `1e-12` on
  three tessellations, a circular waterplane converging to `πR⁴/4` from below at the
  `O(1/n²)` rate, and the hull mesh against the closed forms at three sizes.
- **Transom-stern hull family** (`tensorcad/transom.py`): the aft body is truncated at a
  station `tau` and closed by a planar transom plate, so the parametric hull can carry
  the stern real displacement vessels have instead of a knife edge. Two parameters —
  `transom_fraction` (`tau`) and `breadth_exponent` (`p`, the sine-taper exponent) —
  turn it into a design space: `tau = 0` reproduces the pointed hull exactly (identical
  faces, LOA-based frame with the transom at `x = 0`), and
  `transom_fraction_for_area_ratio` inverts `A_t/A_m = sin(pi*tau)^p` in closed form so a
  loop can dial an immersed transom area directly. Topology is unchanged by the cut:
  watertight, edge-manifold, `V-E+F = 2`, outward, no zero-area faces for every `tau`
  tested. See `docs/transom_stern.md`.
- **Hydrostatic references that survive the truncation.** The incomplete taper integrals
  `int_tau^1 sin(pi*u)^p du` are evaluated from a `sinc^p` power series (the `p`-singular
  factor integrates exactly, the even remainder is a series in `s^2`), giving
  `V`, `A_wp`, `LCB`, `Cb`, `Cp`, `Cwp` and the immersed transom area in closed form.
  Validated three ways: against `Gamma((1+p)/2)/(sqrt(pi)*Gamma(1+p/2))` at `tau = 0`
  (2.2e-16), against the `M(0)/J(0) = 1/2` symmetry (1e-14), and against
  `tanh_sinh_quadrature` for `tau > 0` (1.1e-15). Mesh integration then lands within
  0.045–0.88 % of the reference depending on grid, monotonically converging, and the
  transom plate area converges to its analytic section (−0.71 % at `nz = 13`, −0.043 %
  at `nz = 81`).
- `examples/transom_stern/run_example.py`: reference ladder, 4 truncations × 4 grids
  convergence table, design table and three figures.


`stability.py` stopped at `GM` and said so; the backlog tracked 大倾角 GZ as missing. This
release adds the curve itself, by integrating the **heeled displacement** instead of a
waterplane moment.

- `tensorcad/gz.py`: `heeled_hydrostatics` (rotate about the keel line, cut at the waterline,
  solve the waterline that restores the displacement by Newton with the exact derivative
  `dV/dc = A(c)`; two to five iterations to a `1e-13` relative volume residual),
  `righting_arm_curve` (`GZ = KN − KG sin φ` with `KG` above the keel, matching
  `initial_stability`'s datum), `max_gz` / `angle_of_max_gz_deg` / `range_of_stability_deg`
  (interpolated) / `area_under_curve` (dynamical stability, m·rad, truncatable).
- **Verified against two closed forms**, both exact for the polygonal mesh: the box barge
  wall-sided trapezoid `GZ = sin φ (GM₀ + ½BM₀ tan²φ)` — *derived* in the module docstring,
  not quoted — agrees to `6.9e-17 m` over 0–35° on a 10×2×2 m barge, and provably stops
  agreeing past its 38.66° limit (4.0e-04 m at 45°, 1.25 m at 70°); and the half-submerged
  log `GZ = (R − KG) sin φ`, exact at all 33 symmetry-aligned heels from 0 to 90°
  (`1.1e-16 m`). Third check: `KB` (0.4830051 m) and `dGZ/dφ` at zero (0.421622996 m/rad vs
  `GM` 0.421622996 m) both reproduce `initial_stability`, which integrates the waterplane
  loops by Green's theorem instead.
- `with_freeboard`: a hull generated to its design waterline cannot be heeled (the waterline
  leaves the modelled surface on the dipping side immediately), so this removes the waterline
  cap, extrudes the boundary ring with vertical walls and closes it with a fan — watertight,
  outward, Euler-2, upright displacement unchanged to round-off.
- `free_surface_correction` / `rectangular_tank_inertia`: the flat `Σi_x/V` reduction a slack
  tank takes off every point of the curve (2.0 × 0.5 m tank in the 7.45 m³ example: 2.80 mm).
- Evidence: `docs/gz.md`, `examples/gz/run_example.py` (writes `results.json`, `report.md`,
  `plot.png`; exits non-zero if a claim breaks), `tests/test_gz.py` (26 tests; the suite
  pins the public surface, which grew by 14 names).

## 0.20.0 — 2026-11-03

- **A second hull family, and the one benchmarks use** (`tensorcad/wigley.py`): the
  parabolic Wigley `y = (B/2)(1-|2x/L-1|^n)(1-(w/T)^m)` lofted with the same
  ring-per-station topology as `tensorcad.hull`, so it is watertight, outward, Euler-2 and
  capped at the design waterline without a welding pass. `generate_wigley`,
  `wigley_analytic_hydrostatics`, `wigley_analytic_relative_errors`,
  `wigley_convergence_study` and `export_wigley` are exported; the shape exponents `n, m`
  are exposed because the closed forms hold for any `n, m >= 1`.
- **Exact hydrostatics, not a fitted reference**: `Cb = nm/((n+1)(m+1))` (= `4/9`),
  `Cp = Cwp = n/(n+1)` (= `2/3`), `Cm = m/(m+1)` (= `2/3`), `VCB = T - T(m+1)/(2(m+2))`
  (= `5T/8` above the keel), `V = Cb L B T`; only the wetted area needs quadrature, and it
  is a composite Gauss-Legendre rule on the analytic flank that reports its own
  convergence (4e-16 at `n = m = 2`).
- **Verification debt closed for the family**: on the ITTC reference proportions
  (`L/B = 10`, `B/T = 1.6`) the default 41×13 grid integrates volume 0.236 % low,
  waterplane 0.063 %, wetted area 0.020 %, and 161×41 comes down to 0.0195 %; observed
  order 2.17 / 2.58 / 2.01, every signed error negative (inscribed chords). The same 41×13
  grid is 0.88 % on the `sin^0.7 sqrt` family -- the parabolic section has a finite keel
  angle, and that is asserted as a test.
  Evidence: `docs/wigley.md`, `docs/wigley/{results.json,report.md,plot.png}`,
  `examples/wigley/run_example.py` (exits non-zero if any of its 10 claims breaks),
  `tests/test_wigley.py` (30 tests).


## 0.17.0 — 2026-11-03

An asymmetric hull, so that the longitudinal centres stop being an identity. The family
was mirror-symmetric, which made `LCB = LCF = length/2` a consequence of the symmetry: the
check validated the frame and the sign of the `x` moments and could not detect an
antisymmetric bias, because the geometry had none.

### Added
- **`HullParameters.fore_exponent` / `aft_exponent`** — the sine-taper exponent per half,
  both defaulting to the shipped `BREADTH_EXPONENT`, so the default surface is the previous
  one bit for bit (same vertices, faces and hydrostatics). Midship belongs to both halves
  and `sin(pi/2) = 1` for every exponent, so the halves meet at the requested beam without
  a step and the maximum section stays at `x = L/2`.
- **`hull.taper_integral(exponent)`**, **`hull.taper_integral_pair(fore, aft)`** — the
  closed form `Gamma((p+1)/2)/(sqrt(pi) Gamma(p/2+1))` of `int_0^1 sin(pi x)^p dx`; the
  shipped exponent returns `TAPER_INTEGRAL` verbatim so no published digit moves.
- **Analytic references now take the split**: `analytic_volume`,
  `analytic_waterplane_area`, `analytic_longitudinal_centre`, `analytic_wetted_surface_area`
  and `analytic_hydrostatics` accept `fore_exponent`/`aft_exponent`. Volume, waterplane
  area, section area, VCB and both coefficients stay closed form; LCB and LCF are
  `L*(m(p_aft) + h(p_fore) - m(p_fore))/(h(p_aft) + h(p_fore))`.
- **`hull._half_first_moment`** — `int_0^(1/2) x sin(pi x)^p dx`, the one quantity of this
  family without an elementary form, by Gauss-Legendre after `x = t^3/2`;
  **`hull._half_first_moment_exp_sinh`** recomputes it with an exponential substitution and
  a different rule. They agree to `5e-15` relative.
- `tests/test_asymmetric_hull.py` — 35 tests: bit-for-bit back-compatibility, the taper
  integral against Simpson and the half moment across two schemes, the involution on the
  reference and on the mesh, monotonicity and continuity in the exponent, mesh vs reference
  on a four-grid ladder, closedness of asymmetric meshes, parameter validation, metadata,
  refinement plumbing and the CLI.
- `examples/asymmetric_hull/run_example.py` → `docs/asymmetric_hull/{results.json,report.md,plot.png}`,
  exiting 1 if any of its 13 claims stops holding; `docs/asymmetric_hull.md`.
- CLI: `--fore-exponent`, `--aft-exponent`.

### Measured (`docs/asymmetric_hull/`)
- mesh LCB error for `(p_f, p_a) = (0.5, 0.9)`: `-7.79 mm` at 41x13, `-2.92` at 81x25,
  `-1.08` at 161x49, `-0.39` at 321x97 — one sign throughout, so a discretisation bias and
  not noise; `0.011 %` of the length at 161x49.
- the involution `LCB(p_a, p_f) = L - LCB(p_f, p_a)` holds to `1e-12 m` on the reference and
  `1e-6 m` on the mesh, while the mesh volume is unchanged to `1e-15` under the swap.
- `LCB == LCF` on an asymmetric mesh to `1e-9` — on the symmetric family that is one
  identity, here it is two different sums that have to agree.
- volume error `-0.95 %` at 41x13 and `-0.12 %` at 161x49 for `(0.5, 0.9)`; the analytic
  volume for the symmetric default is still `7.512698221250894 m^3` exactly.


## 0.16.0 — Bonjean curves: a station's immersed area against the waterline

`section_area_at` could only report the area of a station the mesh had a vertex
ring on, at the full depth of that ring; nothing in the package could answer "at
station x, how much area is under waterline z", which is the input to damage
stability and to the buoyancy curve of a still-water bending calculation.

- `tensorcad/bonjean.py`: `section_loops` (plane cut of a closed mesh, segments
  matched by shared edge key, plane nudged 1e-9 off vertex rings), `section_properties`
  (clipped area, perimeter, centroid), `bonjean_curve`, `bonjean_table` with
  `integrated_volume` (Simpson when the stations are even and odd in number,
  trapezoid otherwise), and `analytic_section_area` — the closed form
  `(2/3) B sin(pi x/L)^0.7 zeta^(3/2) / sqrt(draft)` for the parametric family.
- Verification: bit-exact on a barge; −5.31 % worst on the default 41x13 grid at the
  shallowest waterline, converging as 5.31 / 2.54 / 0.92 / 0.33 % for nz = 13/21/41/81;
  the trapezoid integral of the station areas equals the surface-flux displacement to
  1.1e-16 relative (the loft is linear in x, so the identity is exact), leaving the
  −0.16 % residual as surface sampling only.
- `docs/bonjean.md`, `docs/bonjean/{results.json,plot.png}`,
  `examples/bonjean/run_example.py`, `tests/test_bonjean.py` (37 tests).
- Additive only: no existing key, function or number changed.

## 0.14.0 — 2026-11-03

### Added
- **`tensorcad.stability` — initial stability (KM, GM) from the waterplane moments.**
  `waterplane_moments(mesh, waterline_z)` cuts the surface with the plane, chains the
  segments into closed loops on the mesh's own vertex/edge identity, and integrates the
  area and its first/second moments by Green's theorem — exact for the polygonal
  waterplane the mesh has. Sections are referred to their own centroid
  (`I_T = ∫y²dA − A·y_c²`), so asymmetric and heeled waterplanes integrate correctly;
  nested loops are detected by point-in-polygon parity and subtract.
  `initial_stability(mesh, kg=...)` returns `KB`, `BM_T`, `BM_L`, `KM` and `GM` with `KG`
  as a required loading input (no silent `KG = 0`). Free-surface corrections, `GZ(φ)`,
  trim and class rules are explicitly *not* implemented, and `basis` says `solid GM`.
- **`hydrostatics_analytic.waterplane_inertia_transverse` / `waterplane_inertia_longitudinal`** —
  the closed form `I_T = (B³L/12)·taper_integral(3e)` (note the `3e`, not `e`) and the
  quadrature `I_L = 2BL³∫₀^{1/2} u² cos(πu)^e du` with its self-convergence estimate.
- `examples/stability/run_example.py` writes `docs/stability/{results.json,report.md}` plus
  three figures and exits non-zero if one of its ten claims stops holding;
  `tests/test_stability.py` adds 19 tests; `docs/stability.md` derives the formulas, reports
  the ladder and names the limits.

### Measured
- **Box** (`10 × 2 × 0.8 m`, `KG = 0.55 m`): every waterplane and metacentric quantity
  reproduces its closed form to **2.2e-16** — one ulp — so the section integration is exact
  and the hull's residual error is the mesh's.
- **Hemisphere** (`R = 1 m`, 32×64): `KB = 0.625075 m` vs `5R/8`, `BM = 0.374624 m` vs
  `3R/8`, `KM = 0.999699 m` vs `R` (**−0.030 %**): two independent integrations summing to
  the sphere's radius.
- **Hull** (`10 × 2 × 0.8 m`, `KG = 0.6 m`): `I_T` `−0.139 %` / `−0.0086 %`, `I_L`
  `−0.604 %` / `−0.064 %`, `BM_T` `+0.748 %` / `+0.127 %`, `GM_T` `+1.99 %` / `+0.35 %` at
  `41×13` / `161×41`. Fitted order of `I_T` in the grid step: **2.01**. `I_L`'s reference is
  rule-independent: tanh-sinh vs Composite Simpson under `u = 1/2 − s²` agree to **7.8e-16**.
- **`GM` amplifies.** `rel(GM) ≈ (KM/GM)·rel(KM) ≈ 2.87·rel(KM)` at `KG = 0.6 m`, so the
  coarsest rung (`21×9`) leaves the 3 % band at `+3.47 %` while `I_T` is still inside it at
  `−0.56 %`; `GM = 0` falls at `KG = KM = 0.915360 m`, bracketed by the `GM(KG)` ladder.

## 0.13.0 — 2026-11-03

- **Closed-form hydrostatics reference** (`tensorcad/hydrostatics_analytic.py`): the
  coefficients, centres, areas and wetted surface of the analytic hull surface are now
  available as exact formulas (`analytic_hydrostatics`, `taper_integral`) instead of
  only as mesh integrals. `Cb = 2I/3`, `Cp = I`, `Cm = 2/3`, `Cw = I`, `LCB = LCF = L/2`,
  `VCB = -0.4T`, `V = B·L·T·I·2/3`, with `I = ∫₀¹ sin(πx)^0.7 dx` from the gamma
  function. The wetted area needs quadrature and uses a double-exponential rule
  (`tanh_sinh_quadrature`) that handles the `ζ^-1/2` keel edge and the `ξ^-0.3` ends;
  it reports its own convergence (`5e-13` relative).
- **Verification debt closed**: every hydrostatic quantity the mesh integrator reports
  now has an independent reference. Worst error is 0.939 % on the default 41×13 grid,
  0.169 % on 161×41 and 0.061 % on 321×81; the wetted-area reference is independently
  confirmed by a Richardson extrapolation of the mesh series to +8.8e-6.
  See `docs/hydrostatics_verification.md`; the self-checking ladder lives in
  `examples/hydrostatics_verification/run_verification.py`.
- **Release hygiene**: `tensorcad.__version__` had drifted to "0.9.0" while
  `pyproject.toml` said 0.10.0. Both now read 0.13.0, and the public-surface test pins
  the same string in one place.

## 0.12.0 — 2026-11-03

### Added
- **`tensorcad.curvature`** — the fairness check the backlog had left open (P3). Two
  independent estimates, because the question has two audiences:
  - **`principal_curvatures(field, points)`** reads the principal curvatures off the
    analytic field through the shape operator `M = P (Hess f) P / |grad f|`. `P` kills
    the normal direction, so the estimate is invariant to whether the field is a true
    signed distance or only an implicit function — which is what makes it work on the
    ellipsoid and on the learned `.ngo` fields, not just the exact primitives. The
    seven gradients per probe (point plus three axis pairs) go out in one batched call;
    measuring that was worth an order of magnitude on the AFF-8 min-union. Each sample
    is Richardson-extrapolated from `h` and `h/2` and carries its own `step_error`.
  - **`vertex_mean_curvature(mesh)`** is the cotangent-Laplacian estimate a consumer of
    the mesh can recompute, with the standard cotangent clamp against slivers.
  - **`assess_fairness(mesh, field=...)`** returns the audit: the dihedral distribution
    over interior edges, the crease count and length fraction above a threshold, the
    mesh curvature summary, and — when a field is supplied — the curvature jump across
    each interior edge, which is then a property of the geometry rather than of the
    triangulation.
- `tests/test_curvature.py` — 20 tests: the four exact primitives against their closed
  forms, the invariance to `|grad f| != 1`, input rejection, the mesh estimator's
  convergence and its integral conservation, twelve creases on a cube, a sphere with
  none, and the stdlib-only import.
- `examples/fairness/run_example.py` — writes `docs/fairness/{results.json,report.md,plot.png}`
  and exits 1 if one of its 15 claims stops holding.
- `docs/fairness.md` — the derivation, what each estimate is good for, and the limits.

### Measured
- **The analytic estimate is exact**: sphere `1/R, 1/R`, cylinder `1/R, 0`, plane
  `0, 0` (exactly zero), ellipsoid at all three poles — worst relative error
  `1.33e-14`, reported step error below
  `1.3e-06 1/m`.
- **The mesh estimate is exact in the integral and needs a conditioned mesh
  pointwise.** On a raw marching-tet sphere: pointwise median error
  `48.9 %`, but the
  area-weighted mean `1.000490 1/m`
  against the analytic `1.0` (`0.049 %`).
  The cotangent operator is a discrete divergence, so slivers cannot move the integral;
  they own the pointwise field. After `taubin_smooth` + `project_to_field` the pointwise
  median is `1.42 %`.
- **AFF-8** (22060 triangles): p50 dihedral
  `0.049°`, p95
  `11.94°`, min
  `0°` (the NACA trailing edges),
  `1171` crease edges over 15° =
  `3.04 %` of the interior edge length.
- **The parametric hull family is not G1 at its ends.** `b(x) = B/2 sin(pi x/L)^0.7` gives
  `db/dx ~ x^-0.3000` (fit over
  `x/L = 1e-2 .. 1e-7`, expected `-0.3`):
  infinite waterline slope at the stem and stern, so curvature diverges there. The keel
  line has the same problem because the section profile is `sqrt(z/T)`. Both are
  properties of the family, not of a mesher.
- **A crease threshold on a coarse mesh measures the mesh.** On the hull, p95 dihedral
  falls `26.80° -> 3.59°`
  and the crease length fraction `7.55 % -> 1.44 %`
  between `41x13` and `161x41`, while the crease *count* rises
  `232 -> 628`. Use the distribution,
  not the count.

## 0.11.0 — 2026-11-03

The sampled hull stops being its own reference. `analytic_hydrostatics` returns the
hydrostatics of the analytic surface the generator samples as the same
`Hydrostatics` record the mesh path returns, so displacement, waterplane area,
midship section area, LCB, LCF, VCB and the form coefficients get a closed-form
baseline and the mesh numbers get an error rather than a refinement trend.

### Added
- **`tensorcad.hull.analytic_hydrostatics(length, beam, draft, water_density=1025)`**
  — the surface factorises as `(B/2)*sin(pi*x/L)^0.7*sqrt((z+T)/T)`, so every
  volume integral splits and has a closed form: volume
  `L*B*T*TAPER_INTEGRAL*2/3`, waterplane area `L*B*TAPER_INTEGRAL`, midship section
  area `2/3*B*T`, LCB and LCF `L/2`, VCB `-2/5*T`, `Cb = 2/3*TAPER_INTEGRAL` and
  `Cp = TAPER_INTEGRAL`. `basis` names which values came from a formula and which
  from a quadrature.
- **`analytic_wetted_surface_area`** — the one quantity without a closed form,
  integrated with an 80-point Gauss-Legendre rule after `w = u^2` (removes the keel
  `1/sqrt(w)`) and `psi = (pi/2)*tau^3` (removes the bow/stern `x^(p-1)` tip slope)
  put both endpoints inside the rule's convergence radius. Refining to 120 nodes
  moves the value by `< 1e-9` relative. Legendre nodes are generated by Newton
  iteration, so the core stays standard-library only.
- **`analytic_relative_errors(parameters)`** — signed relative error per quantity
  for a sampled grid, plus `outside_discretisation_estimate`, the quantities whose
  true error exceeds the coarse/refined relative change that
  `estimate_discretisation_error` reports.
- **`tests/test_analytic_hydrostatics.py`** — 21 tests: the closed forms against
  independent Simpson quadratures, the wetted-area Gauss rule against a Simpson
  product rule and against node refinement, mesh-vs-closed-form error at four
  resolutions with the convergence direction and sign pinned, and input rejection.
- **`examples/analytic_hydrostatics/run_analytic_check.py`** — writes
  `docs/analytic_hydrostatics/{results.json,report.md,convergence.png}`, exits 1 if
  a claim stops holding.
- **`docs/hull_analytic_reference.md`** — the derivation, how the reference is
  itself checked, and what it does not cover.

### Measured (default grid `41x13`, all within 3 %; `161x41` within 0.2 %)
- volume `-0.880 %` / `-0.136 %`, block coefficient the same by construction;
- waterplane area `-0.175 %` / `-0.017 %`, prismatic coefficient the same;
- wetted surface area `-0.326 %` / `-0.074 %` (reference `22.9127295 m²`);
- midship section area `-0.707 %` / `-0.119 %`, the largest default-grid error;
- VCB `+0.939 %` / `+0.169 %` about its closed form `-2/5*T = -0.32 m`: the
  trapezoidal section rule is high near the keel, where the `sqrt` profile is
  steepest, so this is the one quantity that over-reports;
- LCB and LCF land on `L/2` to `1e-9 m` at every grid tested;
- the refinement estimator is optimistic at the default grid: the true error is
  `1.53x` its reported relative change for volume, `1.77x` for wetted area and
  `1.44x` for waterplane area, so it is an indicator and not a bound.

### Fixed
- The declared and runtime versions had drifted: `pyproject.toml` said `0.10.0`
  while `tensorcad.__version__` still said `0.9.0` and `tests/test_public_surface.py`
  asserted the old string. All three now read `0.11.0`, and the 0.10.0 voxel-export
  and benchmark work that shipped without a changelog entry is noted here rather
  than left silent.

## 0.9.0 — 2026-10-24

Representations stop being an argument and become a measurement. One harness runs an
analytic formula, a mesh edit, a trained neural field and an optional kernel export through
the same rays, the same closed form and the same thresholds, and writes `results.json` plus
a generated `report.md` and `plot.svg`.

### Added
- **`tensorcad.benchmark`** — `Metric` (value, unit, reference, tolerance, status ∈
  measured/imported/not_supported/not_run/failed, and a gate verdict; a missing value can
  never be `0` and never passes a gate), `RepresentationResult`, `Gate`, `CaseResult`,
  `BenchmarkResult` (`passed`, `failures`, `write_json`, `write_markdown`) and
  `run_benchmark(quick=…)`. Standard library only; the neural row imports `tensorcad.neural`
  behind an importability check.
- **Case A, `case_a_sphere_dent`** — a sphere R = 0.5 m with a Gaussian dent of depth
  0.06 m, σ = 0.22 rad, whose radius is a closed form; exact volume and area by Simpson
  quadrature, a Möller–Trumbore ray caster, and a stratified ray set (a third of the rays
  inside the edit cone so a 0.22 rad feature is actually resolved).
- **Case B, `case_b_hull_handoff`** — a displacement target → damped Newton → hull → gmsh
  round trip, measured against `hull.analytic_volume` rather than against its own mesh.
- **`examples/benchmarks/run_benchmark.py`** — writes `results.json`, `report.md` and
  `plot.svg` (standard-library SVG, surface error against wall clock), and exits 1 when any
  gate fails, so it is usable as a CI step.
- **Contract coverage** — the row IDs are the ones the merged contract defines
  (`analytic_field`, `mesh`, `neural_field`, `ocp_step`, `parametric_hull`), P95 alongside
  mean/max, query throughput and artifact bytes, and training steps/time/seed imported from
  the bundle. Peak memory is not measured; contract Case B (AFF-8 round trip) and Case C
  (real solver run) are not implemented and the document says so.

### Measured (full sampling, 512 rays, grid 80×160, in `docs/benchmarks/`)
- mesh edit: cone-mean depth error **2.3e-6 m**, dent surface error mean **4.5e-5 m**, leak
  outside the edit support **exactly 0 m**, all-ray surface error 1.0e-4 m (P95 1.8e-4 m);
- trained neural field (`.ngo`, weights `db1df71e…`, 221,620 bytes): cone-mean depth error
  **1.9e-3 m** (3.2 % of the edit depth), dent surface error mean 2.1e-3 m, imported
  parent-relative leak 1.3e-3 m (P95 3.3e-3 m), all-ray surface error 3.4e-3 m (P95 9.2e-3 m);
- the same 1 %-of-depth gate applied to both: the mesh row passes, the neural row fails, and
  the run exits 1. No looser tolerance was invented for the learned field;
- the shipped grid is 80×160 because its measured chord-sag floor (1.9e-4 m) sits below the
  6.0e-4 m gate; 40×80 happens to pass with a floor *above* the gate, which is luck;
- the bundle's own claim (2.32e-3 m) and this harness's re-measurement (2.12e-3 m) agree,
  which is why imported numbers are kept beside measured ones instead of replacing them;
- case B: 0.880 % volume error at (41, 13), residual 2.2e-16 in 6 evaluations, gmsh node
  round trip exact (0 m) and area to 6.8e-16, refinement +0.577 %.

### Fixed
- `examples/neural_geometry/edit_sphere_dent.py` wrote a bundle that verified but could not
  be evaluated: `state.json` lacked `field_state.radius` and `coordinates` lacked `bounds`,
  so `field_from_object` raised a format error. Both are now written, and re-running the
  example reproduces the same weights hash bit-for-bit.
- `at_most` / `at_least` / `equals` now record the limit they compared against, so a
  published `results.json` states the threshold that produced each verdict.

## 0.8.0 — 2026-10-24

The first release whose input is a *requirement* rather than a parameter set. 0.7.0 could
measure and hand off a surface; 0.8.0 finds the surface that meets a brief and refuses to
deliver one that does not.

### Added
- **`tensorcad.design`** — `DesignTargets` (equalities `displacement_m3`,
  `beam_to_draft`, `length_to_beam`, `draft_m`; budget `wetted_area_m2_max`),
  `DesignProblem` (damped Newton on `log` of the free dimensions, central-difference
  Jacobian, backtracking line search, bounds from the hull model's own specs) and
  `DesignSolution` (`status`, `solved`, `failed_checks`, `convergence_order`,
  `sensitivity`, `manifest`). Every iteration is kept with its hydrostatics, its
  `tensorcad.geometry.handoff/1` record and its full check list. Standard library only.
- **Measured**: recovering L = 12 m, B = 2.4 m, T = 0.9 m from its own measured
  displacement (12.063418 m³), B/T and L/B converges in 6 evaluations and 1.1 s to
  **1e-7 relative** on all three dimensions; observed contraction order **1.940**; the
  finite-difference sensitivities come out at +1.000000 / −1.000000 for a ratio and
  +1.000000 for displacement against beam and draft; a replay reproduces the mesh digest
  `814f4770b0189c58`; re-opening the design for a 15 % heavier brief converges from the
  previous answer in 5 evaluations.
- **The verdict is a conjunction.** A 200 m³ target at L = 10 m drives the residual to
  1.13e-12 and is still refused: at L/B = 0.965 the triangles fail the minimum-angle,
  aspect-ratio and sliver checks, so `solved` is `False`, `failed_checks` names all
  three, and the manifest reports `solver.status: "not_ready"`.
- **Grid sensitivity is part of the record**: the same design measures 12.063418 m³ at
  (41, 13) and 12.133078 m³ at (81, 25) — +0.577 % — so a reader can see how much of the
  answer is the sampling grid.
- **`write_solver_manifest` / `write_design_json`** — the manifest a solver reads
  (`tensorcad.design/1`: targets, every iteration, handoff, reference quantities,
  verification) and the cheap per-iteration digest an agent polls between steps.
- **`examples/design_loop/run_example.py`** — 21 acceptance checks, writes OBJ, gmsh 2.2,
  the FEM JSON and the solver manifest; in CI.

### Notes
- Displacement and wetted area are deliberately not both offered as equalities: on this
  family they both scale with beam times draft, so the pair is nearly rank deficient. The
  loop stalls at a residual of 4.0e-3 and cannot remove it. Wetted area is a budget
  instead, and the docs record the measurement.
- `solver.executed_here` is `false` in every manifest: this repository measures and hands
  off geometry, it does not run a flow or a structure solve.
- 369 tests (355 pass without the `neural` extra; 14 skip), 93.2 % line coverage, strict
  `mypy` clean, `ruff` clean, seven examples in CI.

### Still missing
- A hydrodynamic objective (resistance, stability, seakeeping), multiple hull families,
  and topology search. The loop matches the stated targets and proves the geometry; it
  does not judge whether the ship is good.

## 0.7.0 — 2026-10-24

Mesh conditioning and the two solver exits. The 0.6.0 release closed with "mesh
smoothing/decimation: 1.5–3.2 % of triangles are thinner than 2°; repairing them is the
next piece of work"; this release repairs them, measures the shape drift that repair
causes, and hands the result to TensorFEM (and to any tool that reads gmsh or STEP)
without adding a mandatory dependency.

### Added
- **`tensorcad.mesh_conditioning`** — `taubin_smooth` (λ 0.5 then μ −0.53, a band-pass so
  the body does not shrink), `project_to_field` (one Newton step per vertex along the
  field gradient, with a per-vertex step limit and a 4-step backtracking line search),
  `decimate` (quadric-error collapse under the link, orientation, duplicate-face and
  aspect-ratio guards, with every rejected collapse counted), `measure_mesh` and
  `condition_mesh`, which refuses to return a surface whose watertightness, manifolding,
  Euler characteristic, volume (0.5 %) or area (1 %) moved beyond its declared tolerance.
- **Measured on AFF-8 at `(150, 18, 26)`** (65,812 triangles, 1.664 % slivers):
  Taubin ×30 → min angle 0.0080° → 8.3202°, no slivers, volume −0.127 % of the analytic
  0.70754064 m³ in 0.4 s; + projection ×30 (53.6 s) → 3.6590°, aspect 17.6, volume
  −0.117 %, area −0.198 %, worst displacement 18.4 mm, worst residual `|f|` 0.57 mm;
  + decimation to 45,000 / 30,000 / 20,000 faces in 5.4 / 9.7 / 11.6 s → min angle
  2.70 / 2.56 / 2.40°, zero slivers, volume drift −0.12 / −0.14 / −0.21 %.
- **The decimate-first order is reported, not recommended.** `condition_mesh` at the same
  budgets reaches 2.21° (45 k) and 0.149° with 28 slivers (30 k); at 45 k faces it costs
  40 s against 5 s smoothing-first. Both pass the shape gates; the example prints both
  tables.
- **`tensorcad.adapters.fem`** — solver-neutral handoff needing no extra: node/element
  tables, boundary patches assigned by nearest analytic component, gmsh 2.2 ASCII with one
  physical tag per patch, and a JSON manifest. Round trip: worst node displacement **0.0 m**,
  worst per-patch area difference 2.2e−14 m², digest identical to the source surface.
- **`tensorcad.adapters.ocp`** — optional STEP bridge (`pip install "tensorcad[ocp]"`):
  sew → shell → solid → STEP, with the free-edge count, shell closure, `BRepCheck_Analyzer`
  verdict, kernel volume, written size and re-imported volume all reported. Measured on
  14,764 AFF-8 triangles: 12.8 s sewing, 4.4 s writing, 0 free edges, kernel volume
  0.694708267 m³ against a mesh signed volume of 0.694708267 m³ (**+5.3e−15 relative**),
  re-import −3.1e−13 relative, 37.14 MB. Detached islands are kept and counted
  (`shells`/`solids`) rather than dropped.

### Notes
- The STEP file is a **faceted solid**: one planar face per triangle (14,764 faces). That
  is what a solver-facing exchange file needs; a B-rep feature model is issue #4.
  `write_step` raises `OcpUnavailable` with the pip command when the extra is absent — it
  never writes a mesh file with a `.step` extension.
- 357 tests in the default lane (336 without the `neural` extra), plus 10 OCP tests that
  run when the wheels are installed; 93.2 % line coverage overall, with
  `tensorcad/adapters/ocp.py` at 32 % in the default lane because its tests skip there.
  Strict `mypy` clean on 22 files (OCP is an untyped import behind a documented
  override), `ruff` clean.

### Still missing
- Mesh *refinement* or remeshing to a target size field: conditioning only coarsens.
- A B-rep/STEP feature model, booleans, fillets, sweeps.

## 0.6.0 — 2026-10-24

The DARPA SUBOFF appendages (AFF-8): the sail and the four cruciform stern fins, on top
of the 0.5.0 bare hull. Both are published closed-form predicates, so they are
implemented as formulas — no boolean engine, no CAD kernel, no CSG tree. The three
solids are unioned as `min` of their fields, which is exact for the sign and the zero
set. `examples/suboff_appendages/run_example.py` enforces every claim below;
`docs/suboff_appendages.md` records the numbers.

### Added
- **`tensorcad.suboff_appendages.SuboffSailField`** — the published three-segment sail:
  entrance polynomial, parallel middle, exit polynomial, plus the elliptical cap
  (`Zmax = 0.109375 ft` half width, body top `1.507813 ft`, axial
  `[3.032986, 4.241319] ft` of the 14.291667 ft hull). The section is one radial
  coordinate `ρ = |y|` below the body top and `√(y² + (2(z − YTMP))²)` above it, so the
  cap and the body need no union. `height` (the cap apex, 0.47625 m) is a property.
- **`tensorcad.suboff_appendages.SuboffFinsField`** — the swept NACA 4-digit cruciform:
  chord `c(r) = −0.466308 r + 0.88859` ft, thickness
  `(0.2969, 0.126, 0.3516, 0.2852, 0.1045)`, span `r ∈ [0.075, 0.825] ft`, trailing edge
  at `x = 13.146284 ft`. The planform is a convex quadrilateral in `(x, r)`, whose
  distance is computed exactly (four edge distances), not as a gap.
- **`SuboffAppendagesField` and `SuboffFullField`** — the sail ∪ fins, and the whole
  AFF-8 model hull ∪ sail ∪ fins. `sail_scale` / `fin_scale` reproduce TensorLBM's
  similarity axes (sail about its footprint centre, centreplane and deck plane; fins
  about their trailing edge and root radius), so a scaled appendage stays attached.
- **Verified against the source twice.** The section values match TensorLBM's
  transcription exactly (`0.00e+00 ft` on the sail, `6.9e-18 ft` on the NACA section);
  containment matches the actual torch predicates on 18 hand-picked labels and on
  20,000 random points at each of three scales with **0 mismatches**, against a
  verbatim in-repo transcription of those predicates that CI can run.
- **An independent volume reference.** Quadrature over the published sections gives
  sail 0.00916043 m³ (46.2 % of it outside the hull), fins 0.00785718 m³, and the full
  model 0.70754064 m³ (+1.191 % over the bare hull). The exported
  `(436, 52, 76)` mesh lands at 0.707120 m³ (−0.059 %) with 569,056 triangles,
  6.350646 m² of surface, watertight, edge-manifold, genus 0.
- **The magnitude is measured, not claimed.** The cap and the thickness surface have no
  closed-form nearest point, so the fields declare `quantity = "implicit_function"` and
  report the first-order normalised gap. Along the analytic normals: sail 0.0012 mm
  median error at a 0.5 mm offset, fins 0.00001 mm; `|∇f|` is 0.996 (sail) and 1.000
  (fins) at the median, and exact on the flat faces.

### Notes
- The fins alone are a **genus-1** closed shell (`V − E + F = 0`) and that is the
  published geometry, not a meshing bug: the blades start at `r = 0.075 ft` and touch
  near the root, leaving the axis column empty. The hull fills it, so the full model is
  genus 0. Both are asserted.
- Throughput: 77 k queries/s on a 20,000-point batch for the full model (~1.6× the
  bare hull's cost).
- 314 tests (295 without the `neural` extra), 95.9 % line coverage; `suboff_appendages`
  99 %. Strict `mypy` clean on 19 files, `ruff` clean.

### Still missing
- Mesh smoothing/decimation: 1.5–3.2 % of the triangles are thinner than 2°, on the
  NACA knife edges. Reported as warnings; repairing them is the next piece of work.
- The AFF-2/3/4/7 appendage layouts, explicit intersection curves, and therefore STEP.

## 0.5.0 — 2026-10-24

The first real hull form on the geometry core: the DARPA SUBOFF bare hull (AFF-1) as an
analytic signed-distance field, with its offset-table provenance, an analytic reference,
anisotropic meshing, and a measured export. `examples/suboff/run_example.py` enforces
every claim below; `docs/suboff.md` records the numbers.

### Added
- **`tensorcad.suboff.SuboffHullField`** — the four-segment DARPA offset table (bow
  polynomial, parallel midbody, sextic stern taper, elliptical stern cap) in its
  published feet, carried as a true signed distance in metres. `L = 4.356100 m`,
  `R = 0.254000 m`, `L/D = 8.575`, bow at `x = 0`, stern at `x = length`.
  `|s|` matches a brute-force 400,001-sample meridian to `2.4e-08 m` (0.09 ppm of R);
  the gradient is the exact unit normal (`1.000000`, agreeing with central differences
  to `1.7e-08`).
- **Provenance in the record, not in a document.** `parameters()` / `provenance()`
  carry the source (Groves, Huang & Chang 1989, DTRC/SHD-1298-01), the transcription
  (TensorLBM `suboff_cad.suboff_radius_profile`), the unit convention, the axial origin
  and the profile description. The profile agrees with that transcription to
  `0.00e+00` at every station tested.
- **`suboff_reference_geometry()`** — analytic volume, wetted area, midship area and
  prismatic coefficient by quadrature, reported at two resolutions with their
  difference (volume 0.000 ppm, area 0.005 ppm between 10⁵ and 10⁶ samples).
  `V = 0.699211 m³`, `A = 5.988264 m²`, `Cp = 0.79194`.
- **Anisotropic export.** `to_mesh` and `extract_surface` now accept three cell counts
  per axis, and `sample_grid` marches a non-cubic grid. A 8.575:1 hull at
  `(218, 26, 26)` (147,368 cells) reaches −0.138 % volume / −0.066 % wetted-area
  error with 4.3 % slivers, where an isotropic `64³` (262,144 cells) reaches
  −0.089 % / −0.080 % with 10.0 % slivers and 64 stations along the hull.

### Fixed
- **`test_public_surface` poisoned the interpreter.** It deleted `numpy` from
  `sys.modules` and reloaded `tensorcad` to prove the core needs no third-party stack,
  which left torch's numpy bridge broken for every later test in the session — a
  real order-dependent failure, observed when the file was run before
  `test_geometry_field.py`. The check now runs in a fresh interpreter, like the
  neighbouring opt-in tests.
- **A scale-dependent "degenerate face" criterion.** 0.4.0 counted faces with an area
  below 10⁻¹² m², which is a different geometric claim on a 0.3 m cylinder and a
  4.4 m hull. Tests and benchmarks now use area below 10⁻⁶ of the longest edge
  squared. The corrected 0.4.0 record: the cylinder at 40 cells emitted 8,108 faces
  below 10⁻¹² m² (12.4 %), 2,936 of them with an aspect ratio above 10⁶ — not, as
  0.4.0's notes said, "exactly zero area".

### Notes
- 281 tests (262 without the `neural` extra), 95 % line coverage.
- TensorLBM's `r_over_l` default is `1/(2·8.57) = 0.058343` (`R = 0.254148 m`); the
  offset table gives `0.058310` (`R = 0.254000 m`). This module uses the table, which
  makes its wetted area 0.060 % smaller than TensorLBM's published value. At
  TensorLBM's radius the two implementations agree to `+0.00000 %`, so the whole
  difference is the radius convention.
- Mesh quality is reported, not repaired: at `(218, 26, 26)` 4.3 % of triangles are
  thinner than 2°, concentrated at the two tips where the meridian slope is infinite.
  There is no smoothing or decimation yet.

## 0.4.0 — 2026-10-24

The continuous geometry core (CGC v0.1): analytic and learned geometry now answer the
same questions, so they can be interchanged, compared and handed to a solver without
each consumer learning a second API. Everything here is measured by
`examples/geometry_core/run_benchmark.py`, which fails the build if a claim stops
being true; see `docs/geometry-core.md` for the protocol and the numbers.

### Added
- **One protocol for every representation.** `tensorcad.geometry_field.GeometryField`
  defines batch `signed_distance`, `gradient`, `bounds`, editable `state`/`with_state`,
  `parameters`, `provenance`, `metadata`, `contains`, `numerical_gradient` and an
  optional `numpy_callable` fast path. Declared per field, not assumed: `kind`,
  `quantity`, `inside_sign`, `surface_isovalue`, `units`, `coordinate_frame`.
- **Four exact primitives** — `PlaneField`, `SphereField`, `CylinderField` (capped,
  arbitrary axis), `EllipsoidField`. Measured against independently recomputed closed
  forms, the difference is `0.00e+00` in double precision. Gradients are analytic and
  match central differences to `2.7e-11 … 2.0e-10`. `EllipsoidField` declares
  `quantity="implicit_function"`: its zero set is exact, its magnitude is not a distance.
- **Edits that provably do not drift.** `with_state` returns a new field and leaves the
  original untouched. Measured: sphere radius 0.5 → 0.65 moves the surface 0.150000 m in
  all 24 probe directions with the centre unchanged; a cylinder height edit leaves the
  barrel value bit-identical; an ellipsoid axis edit leaves the other two axes alone;
  unknown controls raise `FieldError` instead of being ignored.
- **`to_mesh(field, resolution)`** — field → closed mesh → the existing hull acceptance
  pipeline. At 40 cells per axis: sphere −0.129 %, capped cylinder −0.167 %, ellipsoid
  −0.134 % volume error; all watertight, edge-manifold, `V − E + F = 2`, no hard errors.
- **`inspect_mesh_quality`** — smallest interior angle, worst aspect ratio and sliver
  share as *warnings*: a closed solid can still be a poor discretisation.
- **`SampledField.handoff()` and `mesh_digest()`** — a self-describing record (schema,
  mesh SHA-256 over float64 bits, units, frame, counts, topology, volume, area, bounds,
  validation, quality) for the TensorFEM handoff.
- **`surface_point(field, direction)`** — ray-bisected surface position, so
  representations are compared by where their surfaces are rather than by field values
  that are not comparable.
- **`NeuralGeometryField` / `field_from_object`** — a published `.ngo` revision behind
  the same protocol, with `quantity="truncated_signed_distance"`, autograd gradients and
  conditioned edits. Measured on the committed bundle: surface 3.98 mm mean / 9.33 mm
  worst from the analytic sphere away from the dent; dent axis 441.73 mm against a
  440.00 mm target; conditioned radius 0.45/0.55/0.60 reproduced within 0.33/0.08/0.01 %.

### Fixed
- **Squashed triangles from grid-vertex coincidence.** A radius-0.3 cylinder in a ±0.3
  box is exactly 20 cells across, so the level set passed through grid vertices and
  marching tetrahedra emitted 8,108 faces with an area below 10⁻¹² m² (12.4 % of
  65,144), 2,936 of them with an aspect ratio above 10⁶, and a 22.4 % sliver share.
  `to_mesh` now offsets the sampling box by an irrational fraction of a cell per axis:
  every count → 0, sliver share → 2.3 %, volume error unchanged at −0.17 %.
- **Finite differences are the wrong derivative for a float32 field.** At `step=1e-6`
  a central difference of the network is dominated by rounding (0.023 disagreement with
  autograd); at `1e-4` it agrees to `3e-4`. `NeuralGeometryField.gradient` now uses
  torch autograd, and `numerical_gradient`'s docstring states the step requirement.

### Notes
- The learned field's `|∇f|` ranges 0.65–1.39, i.e. it is not a metric: distance queries
  must read the field value and surface queries the zero set. Beyond the truncation band
  the outward cosine drops from 0.983 to 0.721 — the truncation caveat, measured.
- The bundle's recorded `dent_peak_measured_m = 0.052690` is parent-relative; re-measuring
  against the analytic sphere gives 0.058268 m. Both are correct and both are printed
  side by side; the difference is the parent's own 5.58 mm axis error.
- 262 tests (245 without the `neural` extra), 95 % line / 91 % branch coverage.

## 0.3.1 — 2026-10-24

The review of 0.3.0 found four defects that could crash a legal model, corrupt an
active bundle or delete an export. They are fixed here, with regression tests that
fail on the old behaviour; nothing was re-thresholded to make a gate pass.

### Fixed
- **Convergence estimate crashed on a legal model.** `estimate_discretisation_error`
  guarded the requested grid (`nx*nz`), then built the *refined* parameters, which
  could exceed the `4001 x 513` limits (`nx=2002, nz=3` raised
  `nx must be <= 4001 stations, got 4003`). It now reports `skipped` with the
  refined grid in the reason. The refined parameter set also keeps
  `water_density` instead of silently falling back to 1025.
- **Half-written export on failure.** `export_hull` wrote the OBJ and CSV before
  the metadata, so a failure during reporting left a directory with a mesh and no
  record of the parameters that produced it. The metadata document is now built
  first and all three files are written afterwards.
- **`tensorcad-hull` had a half-open error boundary.** Only `generate_hull` was
  inside a `try`; export and metadata failures escaped as tracebacks. Every phase
  now reports `stage` + `error` (JSON on stdout under `--json`, human text on
  stderr) and exits 2. The CLI also computes the metadata document once instead of
  generating the refined grid twice.
- **`tensorcad-neural verify` required torch.** The `build_field` import sat
  outside the error boundary, so a torch-free environment got a `ModuleNotFoundError`
  traceback even though the manifest, hash and history checks need no neural
  extra. Those checks now run everywhere, `field_query` reports `skipped` when the
  extra is absent, and `verify` gained derived-artifact integrity checks
  (presence, SHA-256, size) as warnings.
- **Derived meshes could be written into the live bundle before publishing.**
  `apply_dent_edit` extracted straight into `bundle/derived/` and then committed,
  so a rejected or failed commit left files behind that no manifest described.
  Extraction now happens in a scratch directory and travels inside the staged
  bundle.
- **Extraction was invisible and destructible.** `extract_object` wrote
  `derived/surface.obj|stl` without registering them, and the next commit -- which
  swaps the whole bundle directory -- deleted them silently. Extraction into the
  object now publishes its own revision (`lineage.operation = "extract"`, weights
  untouched) and registers the records; an edit carries the parent's registered
  artifacts forward, marked with `source_revision`. `extract --output DIR` remains
  an unregistered export, which is now stated in the docstring.
- **`parse_manifest` did not validate `derived[]`.** Readers accepted an escaping
  `../../../../etc/passwd` path, a non-hex digest or a negative size, so `info`
  would print them. Records are now validated exactly like the writer builds them.
  `ObjectStore.history()` also rejects `NaN`/`Infinity` instead of accepting the
  tokens this project refuses to write.
- **`max_section_area` was quadratic on non-grid meshes.** It re-scanned every
  vertex per station, which is invisible on a lofted hull and ruinous on an
  extracted implicit surface: 14.1 s of a 14.1 s `compute_hydrostatics` at 64^3.
  One bucketing pass makes it `O(V + stations)`; the same call now takes 0.34 s and
  returns the identical numbers (a test pins it against the old definition).

### Added
- Coarse-grid warning: `generate_hull` compares the mesh-integrated volume against
  the analytic volume of the generating functions and warns above 2 % (`nx=3, nz=3`
  is -35.7 % and used to report `warnings == []`). `analytic_volume` is public, and
  the benchmark example now imports it instead of duplicating the formula.
- `tensorcad/py.typed`, so the strict typing this package is developed under is
  actually visible to PEP 561 consumers.
- Regression tests for every item above, including a parametrised overflow matrix
  and a "derived files survive an edit" test.

### Changed
- Test suite: 194 tests without the neural extra, 213 with it (was 175 / 189);
  96 % branch coverage.
- Corpus bundles: `verify` reports recorded-but-absent derived meshes as warnings.
  The committed experiment bundle intentionally omits the 20 MB exports, so it now
  shows two warnings -- which is the honest description of what is in the repo.

## 0.3.0 — 2026-10-24

Geometry can now be stored as an object rather than a mesh: a learned continuous
field plus the metadata, versioning and transactions needed to trust it. STL/OBJ
become derived exports instead of the source of truth.

### Added
- `tensorcad.neural_geometry` (standard library only) — the NGO v0.2 bundle format:
  manifest with lineage, field semantics, state, training, validation, provenance
  and derived-artifact records; SHA-256 verification; path-escape rejection;
  `history.json`; `ObjectStore` with stage → validate → commit/rollback, atomic
  directory swaps, optimistic concurrency (`expected_parent`), and JSON-safe
  history records for failed attempts.
- `tensorcad.neural` (optional `neural` extra) — `ConditionalTSDF` field runtime,
  base training, replay-protected local edits, measurement of dent peak / dent-region
  error / protected-region mean, P95, P99, max, and a marching-tetrahedra
  `extract_surface` that emits an already-outward-oriented, watertight mesh.
- `tensorcad.cli_neural` / `tensorcad-neural` — `fit`, `edit`, `extract`, `info`,
  `verify`; every command prints measured numbers, supports `--json`, and exits
  non-zero when a gate fails (a rolled-back edit exits 1, not 0).
- `write_stl` (binary STL) for derived meshes, alongside the existing OBJ writer.
- `examples/neural_geometry/run_object_pipeline.py` — the end-to-end benchmark:
  fit → edit → extract → verify → deliberate rejection, with assertions.
- `schemas/neural-geometry-manifest-v0.2.schema.json` and
  `docs/neural-geometry-format.md` describing what the format stores, what it
  replaces, and what it does not.
- Coverage gate (`fail_under = 90`, currently 96 %) and a torch-free `neural`
  CLI help check in the default test job.

### Changed
- Manifest v0.2 keeps the 0.1 top-level file keys, so older bundles still load;
  unknown fields are preserved rather than dropped.
- Protected-region gates now include P99 and max, not only the mean, and failed
  edits report `failed_checks` instead of a single generic reason.
- The dent metrics are split into `dent_peak_*` (on the axis) and
  `dent_region_error_mean_m` (inside the cone), so a peak target is never compared
  against a region average.
- The dent cone is always sampled with a deterministic stratified grid, so the
  dent metrics do not silently become infinite when few random rays land in it.
- Torch↔NumPy conversion falls back to list conversion when the installed wheels
  have mismatched ABIs (torch 2.2 with NumPy 2.x) rather than failing a run.
- Test suite: 189 tests (from 142), 96 % branch coverage on the measured modules.

### Known limits
- The only fitted shape family is the sphere (with radial state and local dents);
  ellipsoids, cylinders and hulls are not wired into the object layer yet.
- Field accuracy is about 3 % of the radius at 0.5 m; extraction at 96³ takes
  several seconds on CPU.

## 0.2.0 — 2026-10-24

The exported surface becomes a solid a solver can actually use, and the checks
that matter are now enforced rather than documented.

### Fixed
- **Inverted winding.** The port half of the hull was lofted with the same face
  order as the starboard half, so its normals pointed inward and the mesh's
  signed volume cancelled to exactly zero. Solved structurally: one closed
  section ring per station, plus a generic `orient_outward` pass, instead of two
  mirrored sheets.
- **Tolerance welding artefacts.** Merging the two mirrored sheets by a floating
  point tolerance produced coincident duplicates along the keel and one
  non-manifold edge. Vertices are now shared by exact position at build time.
- **Open, unclosed hull.** The surface ended at the waterline with no deck face;
  it is now capped, closed, edge-manifold, and has Euler characteristic V-E+F = 2.
- **Non-exact waterline plane.** `z = -draft + draft * (nz-1)/(nz-1)` left the
  waterline vertices about 1e-16 off the plane, breaking coplanarity assumptions;
  the mapping is now `z = -draft * (1 - fraction)`, which is exact.
- **Public API.** `export_hull` was not importable from `tensorcad` although it was
  the documented entry point; it is re-exported with the rest of the API.
- **OBJ precision silently altered the model.** Files were written with 9
  significant digits; export now uses 17 so `read_obj(write_obj(mesh))` returns the
  identical vertex table (a test locks this in).

### Added
- `tensorcad.geometry` / `tensorcad.mesh` / `tensorcad.parameters` /
  `tensorcad.validation` / `tensorcad.export` / `tensorcad.hydrostatics` /
  `tensorcad.adapters` — the module boundaries the README promised in 0.1 are now
  real, with generic mesh algorithms kept out of the ship-specific model.
- Validity checks that a geometry foundation has to provide: watertightness, edge
  and vertex manifoldness, outward orientation, zero-area faces, Euler
  characteristic, volume-bounded-by-bbox, and realised-versus-requested L/B/T.
  `generate_hull` raises instead of returning a model that fails them.
- Hydrostatics integrated from the mesh with the divergence theorem: displaced
  volume, displacement mass, wetted surface, waterplane area, LCB, LCF, VCB, Cb,
  Cp, and maximum section area — all reported in `metadata.json`.
- Measured discretisation evidence: `estimate_discretisation_error` regenerates on
  a refined grid and records the relative change (default grid: 0.88 % under the
  analytic volume, 0.14 % at nx=161/nz=41).
- Dimensionless ratio checks (`L/B`, `B/T`, `T/L`) reported as warnings, and hard
  bounds on `nx`/`nz` so an accidental `1e8` fails fast instead of allocating.
- Explicit `nx` parity reporting: with an even station count no station lands on
  midship, so the realised beam falls short; that is now a named warning instead of
  a silent ~1 % dimensional error.
- CLI: `--density`, `--json`, `--no-export`, `--no-convergence`, non-zero exit
  codes with the full validation list on stderr.
- `examples/parametric_hull/run_example.py`: a runnable benchmark that verifies
  closure, orientation, dimensional fidelity, hydrostatics against the analytic
  value, and a resolution study — and exits non-zero if a claim fails.
- `LICENSE` (Apache-2.0 text was declared in `pyproject.toml` but absent),
  `CHANGELOG.md`, `.gitignore`, ruff + mypy (strict) + coverage (90 % gate, currently 99 %)
  configuration, and a Python 3.13 CI matrix entry with a byte-identical
  reproducibility check.
- 129 tests, up from 8.

### Changed
- `HullModel` holds a `Mesh` (`vertices`/`faces` remain as accessors), plus
  `validation` and `hydrostatics`; `metadata()` no longer re-runs validation on every
  call.
- Face indices in the API are 0-based; the OBJ writer applies the 1-based offset.
- `validate_hull(model)` keeps its signature and returns the list of error strings.
- `metadata.json` schema version is `2.0`.

## 0.1.0 — 2026-10-23

- Initial package: deterministic parametric sampled hull surface, OBJ/CSV/JSON
  export, CLI entry point, structural validation, and CI.

## Unreleased

Export becomes a verified step instead of a dump.

### Added
- **`tensorcad.gate`** — `gate_mesh` / `enforce_gate` / `MeshGateReport` / `MeshGateError`:
  a hard-fail gate over closed, edge- and vertex-manifold, single-component,
  `V - E + F = 2`, outward-oriented, finite, zero-area-free meshes, plus optional
  reference-volume, facet-count and sliver limits. Every reference is external to the mesh
  (analytic displacement, requested component count, genus-0 topology).
- **`tensorcad.hull.resolve_resolution`** — `ResolutionPlan`: the coarsest grid whose
  integrated displacement is within a requested relative error of `hull.analytic_volume`,
  with an honest `accepted = False` when the generator caps or a triangle budget is reached.
- **`export_hull(..., stl=True, target_volume_error=..., gate=...)`** — resolves the grid,
  regenerates, gates, writes `hull.stl`, reads it back and re-runs the gate on the recovered
  soup; the plan, gate evidence and read-back volume error land in `metadata.json`.
- **`tensorcad.export.read_stl`** — binary STL reader that rebuilds shared vertices by exact
  float32 welding, so an exported soup can be checked for watertightness; ASCII STL and
  truncated/non-finite files are rejected with explicit messages.
- **`examples/hull_stl_export/run_example.py`** — resolution ladder against the analytic
  volume, a rejected 178-triangle export, a resolution-controlled STL export and its
  read-back gate; exits non-zero if any claim fails.
- **CLI** — `--stl`, `--gate`, `--target-volume-error`.

### Measured (reference hull, `L = 10 m`, `B = 2 m`, `T = 0.8 m`; analytic 7.512698 m³)
- 11×5 / 178 triangles: −5.290 % (gate rejects at the default 2 % tolerance);
- 41×13 / 1998 triangles: −0.880 %; 161×41 / 25 918 triangles: −0.136 %;
- `target_volume_error = 0.002` from an 11×5 request resolves to 161×65 / 41 278 triangles,
  −0.0759 %;
- STL round trip: watertight, `V - E + F = 2`, volume error **2.4e-8** relative (float32).

### Fixed
- The STL header no longer claims every STL came from a neural object.
### Added — waterplane second moments, and the transom-stern hull family
### Added — large-angle stability: the righting-arm curve, and two exact benchmarks
### Large-angle stability: the righting-arm curve, and two exact benchmarks
