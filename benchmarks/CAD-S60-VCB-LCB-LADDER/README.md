# Benchmark CAD-S60-VCB-LCB-LADDER

**Series 60 centre of buoyancy (VCB/LCB) vs analytic closed forms: 3-rung resolution ladder**

## Case

The Series 60 (Todd 1951) Cb = 0.70 parent hull (`tensorcad.series60`,
L = 10 m, B = 1.5 m, T = 0.6 m) is generated on a 3-rung station/waterline grid
ladder `[81×21, 161×41, 321×81]`.  The mesh-integrated **vertical centre of
buoyancy (above keel)** and **longitudinal centre of buoyancy** must converge
monotonically to the module's analytic closed forms:

* `VCB/T = (m+1)/(2m+1)` at T = 0.6, m = 46.6667 (Cb = 0.70 parent) →
  `VCB = 0.30318021201413425 m` (`analytic_vcb_above_keel`, pinned by
  `tests/test_series60.py`);
* `LCB = L/2 = 5.0 m` exactly, by fore/aft symmetry of the single-exponent
  family (`analytic_series60_hydrostatics`, pinned by
  `tests/test_series60.py::test_lcb_at_midship`).

## Method

For each rung the hull is generated (`generate_series60`) and its hydrostatics
integrated off the closed mesh (`compute_hydrostatics`, z = 0 at the design
waterline).  The mesh's `vertical_centre_buoyancy` is measured **down from the
waterline**, so the above-keel value is `T + vertical_centre_buoyancy` — the
frame pairing is the one `MEASURED_TO_ANALYTIC` in `tensorcad/series60.py`
documents (pairing the z-frame measurement with the above-keel closed form
would report ~-193 % on every hull).  `longitudinal_centre_buoyancy` is read
directly.

Error measure: `rel_error = (got - ref) / ref`, `abs_rel_error = |rel_error|`.
Verdict is **PASS** iff (a) `abs_rel_error` for VCB above keel decreases
rung-to-rung (monotonicity, per case spec) and (b) the max `abs_rel_error` over
VCB/LCB at the finest rung (321×81) is ≤ the predeclared `rel_tol = 0.02`.

## Run

```bash
python benchmarks/CAD-S60-VCB-LCB-LADDER/run.py --out runs/case_cad_s60_vcb_lcb_ladder
python benchmarks/CAD-S60-VCB-LCB-LADDER/gen_figures.py   # convergence.png
```

~6 s CPU (well under the 10-min local threshold; no cluster needed).  Produces
`verdict.json` (PASS/FAIL + ref/got/rel_error tables) and
`runs/case_cad_s60_vcb_lcb_ladder/results.json` + `convergence.png`.

## Result (2026-12-03, mission 29819)

**PASS** — VCB above keel converges monotonically to the analytic closed form;
finest-grid max abs rel error over VCB/LCB = 0.557 % ≤ 2 % bar.

| rung | grid | VCB above keel [m] | rel err | LCB [m] | rel err |
|---|---|---|---|---|---|
| 1 | 81×21 | 0.31007914358568744 | +2.2755 % | 5.0 | 0.0 |
| 2 | 161×41 | 0.3065982563505967 | +1.1274 % | 5.000000000000001 | +1.8e-16 |
| 3 | 321×81 | 0.3048689986874221 | +0.5570 % | 4.999999999999999 | -1.8e-16 |

* VCB monotonicity: **True** (2.2755 % → 1.1274 % → 0.5570 %, rung-to-rung
  decreasing).
* LCB is a fore/aft-symmetry-conserved quantity: the mesh value is 5.0 m at
  every rung to machine precision (~1e-16), so its abs rel error is ~0 and the
  monotonicity criterion (specified for VCB only) is not meaningful for it.
* Observed VCB convergence order ~1.02 — consistent with the piecewise-linear
  mesh's O(h) centroid error on the steep `zeta^(1/m)` vertical taper
  (m = 46.67), the same first-order loft discretisation the sibling
  CAD-S60-MESH-CLOSEDFORM-LADDER case reports for volume.

## Limitations

* The reference is the module's **own** analytic closed form (same-source
  closure), not an external Todd 1951 offset table — the family is an
  "integral-property-correct analytic stand-in" and does not reproduce Todd
  station offsets (see `docs/series60_anchor_acceptance.md`, external shape
  anchor WITHHELD).  This case verifies the mesh-integration **convergence** to
  the closed form, which is the benchmark's declared scope.
* LCB monotonicity is reported as `false` in `verdict.json` only because the
  machine-precision errors (0 → 1.8e-16 → 1.8e-16) are not strictly decreasing;
  this is floating-point noise around an exactly-conserved symmetry value and
  does not affect the PASS (the case spec's monotonicity clause is VCB-only).
