# Benchmark CAD-S60-PARENTS-TODD1951

**Series 60 five-Cb parent forms vs the published Todd 1951 coefficient table**

## Case

The parametric Series 60 generator (`tensorcad.series60`) must reproduce the five
published parent-form coefficients (Cb, Cm, Cp, Cwp, LCB/L) for Cb = 0.60..0.80 at
L = 10 m, B = 1.5 m, T = 0.6 m.  The published table is the Todd (1951) Series 60
methodical series parent-form particulars, tabulated in
`docs/data/series60_published_parents.json` (provenance chain documented in that
file; its sha256 is recorded in every artifact so an edit to the reference is
visible).

## Method

For each of the five parent Cb values, the generator is run with the published
`cwp` and `lcb` as *targets* (the same fidelity closure the m17252 audit used).
Two measurements are taken per parent:

* **closed form** — the coefficients the generator's resolved station law intends
  (`analytic_series60_hydrostatics`).  This is the primary comparison and the one
  the m17252 audit's "+0.38 % worst (Cm @ Cb=0.80)" refers to.
* **mesh** — the coefficients actually measured off the generated 161×41 hull
  (`model.hydrostatics`).  This is the secondary check; it carries the known
  first-order discretisation error of the `zeta^(1/m)` loft.

Error measure: `rel_error = |got - ref| / |ref|` per the case spec.  Verdict is
PASS iff all 25 closed-form comparisons **and** all 25 mesh comparisons are within
the predeclared 3 % bar (`TOLERANCE = 0.03`, matching
`tools/series60_family/audit.py`).

## Run

```bash
python benchmarks/CAD-S60-PARENTS-TODD1951/run.py --out runs/case_cad_s60_parents_todd1951
```

~10 s CPU.  Produces `verdict.json` (PASS/FAIL + ref/got/rel_error tables),
`results.json` (full per-row detail) and `figures/s60_parents_vs_todd1951.png`.

## Result (2026-12-02, mission 28985)

**PASS** — all 25 closed-form and all 25 mesh comparisons within 3 %.

| | worst closed-form | worst mesh |
|---|---|---|
| deviation | +0.38 % (Cm @ Cb=0.80) | +1.23 % (Cm @ Cb=0.70) |
| vs 3 % bar | inside | inside |

The +0.38 % closed-form residual is the source table's own `Cb = Cp × Cm`
inconsistency (0.80/0.805 = 0.9938 vs the tabulated 0.990), not an implementation
error — the generator's `Cwp`/`LCB`/`Cb` targets close at round-off.  The mesh
residual is the known first-order loft discretisation, reported rather than tuned.
