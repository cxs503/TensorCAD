# CAD-WIGLEY-HYDRO-LADDER — independent review (mission 29688)

**Verdict: PASS** — the reviewed round's numbers reproduce exactly, the reference values are
independently re-derived, and the PASS gate was shown to be live by mutation testing.
Six defects were found in the harness and fixed here; one pre-existing defect was found
outside the reviewed scope and is reported, not fixed.

* reviewed round: mission 29666, branch `agent/m29666`, commit `6039cbc95`
* baseline: `origin/main` = `7e12d711f`
* reviewer code: `benchmarks/CAD-WIGLEY-HYDRO-LADDER/audit_independent.py`,
  `mutation_check.py`, `make_audit_figures.py`
* reviewer artifacts: `runs/case_cad_wigley_hydro_ladder/{verdict,results,audit_independent,mutation_check}.json`
  (the `runs/` tree is git-ignored), `benchmarks/CAD-WIGLEY-HYDRO-LADDER/audit.json`

---

## 1. Case: what is being verified

The Wigley parabolic hull is the standard geometry source for wave-resistance and seakeeping
comparisons because its hydrostatics are **exact rationals**: a mesh integrator can be tested
against algebra instead of against another mesh. The surface (as published in `docs/wigley.md`
and in the `tensorcad/wigley.py` module docstring) is

```
y(x, w) = (B/2) * (1 - |2x/L - 1|**n) * (1 - (w/T)**m)
```

with `w` the depth below the design waterline (`w = 0` at the waterline, `w = T` at the keel),
`x` measured from the stern, and the classic case `n = m = 2`. The two factors separate, so
every hydrostatic moment is a product of one-dimensional integrals:

| integral | general | at `n = m = 2` |
|---|---|---|
| `int_0^L taper dx` | `L n/(n+1)` | `2L/3` |
| `int_0^T section dw` | `T m/(m+1)` | `2T/3` |
| `int_0^T w section dw` | `T^2 m/(2(m+2))` | `T^2/4` |

which gives `V = 4LBT/9`, `Awp = 2LB/3`, `Am = 2BT/3`, `Cb = 4/9`, `Cm = 2/3`, `Cp = 2/3` and a
VCB `5T/8` above the keel.

### Parameter table (case configuration, unchanged by this review)

| parameter | value |
|---|---|
| L (length overall) | 10.0 m |
| B (moulded beam) | 1.5 m |
| T (draft to design waterline) | 0.6 m |
| longitudinal exponent n | 2 |
| vertical exponent m | 2 |
| resolution ladder (stations x waterlines) | 81x21, 161x41, 321x81 |
| declared tolerance | 2% relative, metric = max abs rel error over the six hydrostatic quantities at 321x81 |

### Reference table: declared value vs the reviewer's own quadrature

The reviewer's quadrature is a 2000-point Gauss-Legendre rule applied directly to the surface
equation above; it shares no code with `tensorcad.wigley.analytic_*`.

| quantity | closed form | declared in `case.json` | reviewer's quadrature | rel. difference |
|---|---|---|---|---|
| displacement volume V [m3] | 4LBT/9 | 4 | 4 | 3.3e-14 |
| waterplane area Awp [m2] | 2LB/3 | 10 | 9.99999999919 | 8.1e-11 |
| VCB above keel [m] | 5T/8 | 0.375 | 0.375 | 1.2e-14 |
| block coefficient Cb [-] | 4/9 | 0.4444444444 | 0.444444444444 | 1.0e-10 |
| midship coefficient Cm [-] | 2/3 | 0.6666666667 | 0.666666666667 | 5.0e-11 |
| prismatic coefficient Cp [-] | 2/3 | 0.6666666667 | 0.666666666667 | 5.0e-11 |

The residual is the ten-decimal rounding of `case.json`, not a modelling difference.

---

## 2. How the review was done

1. **Handover.** `git merge --no-edit agent/m29666` (clean, no conflict). The previous worktree
   `/root/tp-agent/work/m29666` was read only.
2. **Re-run.** The reviewed harness was re-run with the command the case documents
   (`python benchmarks/CAD-WIGLEY-HYDRO-LADDER/run.py --out runs/case_cad_wigley_hydro_ladder`)
   and the output compared byte-for-byte with the previous round's artifact.
3. **Independent recomputation** (`audit_independent.py`): the reference was re-derived by the
   reviewer's own quadrature, and the measured quantities were re-integrated from the generated
   mesh with the reviewer's own code — divergence theorem over the triangles for volume and its
   centroid, shoelace on the waterline ring and on the midship station for the two areas.
   `tensorcad.hydrostatics` is used only as the *quantity under test*, never as the source of
   the reviewer's numbers.
4. **Reference provenance.** The closed-form table in `docs/wigley.md` — a document separate from
   the module docstring the case cites — was parsed and evaluated programmatically and compared
   with the declared reference.
5. **Tamper check.** `git diff origin/main...agent/m29666` (files, tests, reference values,
   tolerance, hard-coded numbers) plus a search of the harness for hard-coded `got` values.
6. **Mutation check** (`mutation_check.py`): five deliberate defects injected into a *copy* of the
   benchmark, each of which must flip the verdict to FAIL.
7. **Figures** (`make_audit_figures.py`), report published to the platform, artifacts committed.

Toolchain: Python 3.11, `numpy` 2.4.6 (quadrature only), `matplotlib` 3.10.8 (figures), `pytest`
for the repository's own pinning tests. The heavy path was not needed: the whole review runs in
seconds on one core; the one cluster job (`cj7096`, full-suite baseline) was submitted through the
compute gate because it exceeded the local limit.

---

## 3. Results

### 3.1 Re-run of the reviewed harness

`runs/case_cad_wigley_hydro_ladder/verdict.json` -> **PASS**, tolerance
2%, monotonicity True, reference source
`case.json`, reference consistency
True.
The `measured` block of `results.json` is byte-identical to the previous round's artifact.

### 3.2 Measured vs reference, rung by rung

`got` is the reviewer's own integration of the mesh; the library column is
`tensorcad.hydrostatics` on the same mesh (the two agree to
8.9e-16, i.e. round-off).

| grid | quantity | got (independent) | ref | rel. error (independent) | rel. error (library) | <= 2%? |
|---|---|---|---|---|---|---|
| 81x21 | displacement volume V [m3] | 3.99687539 | 4 | 7.81e-04 | 7.81e-04 | PASS |
| 81x21 | waterplane area Awp [m2] | 9.9984375 | 10 | 1.56e-04 | 1.56e-04 | PASS |
| 81x21 | VCB above keel [m] | 0.375046904 | 0.375 | 1.25e-04 | 1.25e-04 | PASS |
| 81x21 | block coefficient Cb [-] | 0.444097266 | 0.4444444444 | 7.81e-04 | 7.81e-04 | PASS |
| 81x21 | midship coefficient Cm [-] | 0.66625 | 0.6666666667 | 6.25e-04 | 6.25e-04 | PASS |
| 81x21 | prismatic coefficient Cp [-] | 0.6665625 | 0.6666666667 | 1.56e-04 | 1.56e-04 | PASS |
| 161x41 | displacement volume V [m3] | 3.99921877 | 4 | 1.95e-04 | 1.95e-04 | PASS |
| 161x41 | waterplane area Awp [m2] | 9.99960938 | 10 | 3.91e-05 | 3.91e-05 | PASS |
| 161x41 | VCB above keel [m] | 0.375011721 | 0.375 | 3.13e-05 | 3.13e-05 | PASS |
| 161x41 | block coefficient Cb [-] | 0.444357642 | 0.4444444444 | 1.95e-04 | 1.95e-04 | PASS |
| 161x41 | midship coefficient Cm [-] | 0.6665625 | 0.6666666667 | 1.56e-04 | 1.56e-04 | PASS |
| 161x41 | prismatic coefficient Cp [-] | 0.666640625 | 0.6666666667 | 3.91e-05 | 3.91e-05 | PASS |
| 321x81 | displacement volume V [m3] | 3.99980469 | 4 | 4.88e-05 | 4.88e-05 | PASS |
| 321x81 | waterplane area Awp [m2] | 9.99990234 | 10 | 9.77e-06 | 9.77e-06 | PASS |
| 321x81 | VCB above keel [m] | 0.37500293 | 0.375 | 7.81e-06 | 7.81e-06 | PASS |
| 321x81 | block coefficient Cb [-] | 0.444422743 | 0.4444444444 | 4.88e-05 | 4.88e-05 | PASS |
| 321x81 | midship coefficient Cm [-] | 0.666640625 | 0.6666666667 | 3.91e-05 | 3.91e-05 | PASS |
| 321x81 | prismatic coefficient Cp [-] | 0.666660156 | 0.6666666667 | 9.77e-06 | 9.77e-06 | PASS |

### 3.3 Mutation check — is the PASS gate live?

| injected defect | verdict | expected | outcome |
|---|---|---|---|
| none (control) | PASS | PASS | as expected |
| tolerance 2e-2 -> 1e-9 | FAIL | FAIL | as expected |
| declared reference displacement_volume +2.5 % | FAIL | FAIL | as expected |
| harness closed form volume x1.05 | FAIL | FAIL | as expected |
| midship coefficient unmeasurable | FAIL | FAIL | as expected |
| measured displacement volume x1.05 | FAIL | FAIL | as expected |

Before this review's hardening, the second row of this table (a reference value moved by 2.5 %)
returned **PASS**: the harness never read the reference it was supposed to check against.

---

## 4. Figures

![convergence ladder](figures/convergence_ladder.png)

*Figure 1 — resolution ladder.* Relative error of all six pinned quantities against the
station count (log-log), with the declared 2 % tolerance drawn in. Every quantity converges
monotonically and the finest rung sits 4.88e-05 relative — 410 times
inside the tolerance. The curves are straight lines of slope ≈ 2, as a chord-based loft with
second-order height integration should be.

![surface and waterplane](figures/surface_and_waterplane.png)

*Figure 2 — what the integrator actually saw.* (a) The analytic half-breadth field
`y(x,w)` with the 81x21 mesh samples overlaid on it: the generator samples the documented
surface, not an approximation of it. (b) The waterplane outline of the 321x81 mesh against the
analytic waterline `y = (B/2)(1-|2x/L-1|^n)`, whose area is the pinned `2LB/3 = 10.000 m2`.

---

## 5. Notes, pitfalls and limits

* **The reference source had a self-contradictory formula.** The module docstring (the locator the
  case cites) printed `VCB = T (m+1)/(2 (m+2))` under the label "above the keel, 5T/8". That
  expression is the depth *below* the waterline (3T/8 = 0.225 m at `m = 2`); the pinned value
  `5T/8 = 0.375 m` is correct, and `docs/wigley.md` had it right all along. The docstring and
  `docs/wigley_stability_verification.md` now print `T - T(m+1)/(2(m+2))` — text only, no number
  changed. *Pitfall for future cases:* a reference annotation copied out of a docstring can carry
  its formula but lose its qualifier; always re-derive before pinning.
* **The declared reference was dead data.** `run.py` compared the mesh against closed forms
  hard-coded in the harness and never read `case["ref"]`, so a wrong declared reference could not
  fail the benchmark. It also skipped unmeasurable quantities instead of failing, and its
  `--out` handling meant the documented command wrote to a directory literally named `--out`.
  All three are fixed here; the mutation table is the proof.
* **No external literature was reachable.** This sandbox has no egress (a request to `doi.org`
  was blocked by the security policy), so the independent source is the repository's own
  derivation document `docs/wigley.md` plus the reviewer's own quadrature and algebra. The name
  "Wigley parabolic hull" is the repository's label for the explicit equation above; the review
  verified the closed forms *for that equation*, not the historical Wigley (1934) definition.
* **Out of scope, but found:** the sine-family hull (`tensorcad.hull`) has a pre-existing
  regression. The `m25776` / PR #876 refactor renamed the parameter of
  `waterplane_inertia_transverse/longitudinal` from `breadth_exponent` to `taper` but left three
  call sites behind, so `tensorcad.hull.analytic_hydrostatics` raises `TypeError`
  (1 failing test in `tests/test_wigley.py`, 9 in `tests/test_hydrostatics_inertia.py`). The same
  function additionally integrates `(1/12)((beam/2) sin^taper)^3` instead of
  `(1/12)(beam sin^taper)^3` — the half breadth where the full breadth belongs — and therefore
  returns exactly **1/8** of the transverse waterplane inertia
  (0.4088406793 vs 3.2707254343 m4 at L=10, B=2, taper=0.7). Every
  BM/GM closed form of that family inherits the factor 8. The repository's own stability
  derivation corroborates the correct convention: `docs/wigley_stability_verification.md`
  computes `I_T = int (2/3) b^3 dx` with `b` the half breadth, i.e. `(1/12)(2b)^3`, so the
  library's `(1/12)b^3` is short by exactly that factor 8. Not fixed here: the reviewed benchmark
  does not touch it and the convention has to be settled by the hull-family owner. Registered as
  negative knowledge.
* **Rounding of the declared reference.** `case.json` stores the coefficients to ten decimals
  (1e-10 relative). Harmless against a 2 % tolerance; a future case that tightens the tolerance
  below 1e-9 must widen the declared digits.
* **Limits of this review.** The wetted-surface quadrature, the GZ/stability path and the
  sine-family hull were not audited. The full-repository test suite (6402 tests collected) could
  not be run as a baseline: the local command cap is 120 s and the cluster job `cj7096` aborted
  during collection (missing optional dependency `safetensors`, `PermissionError` on the staged
  copy). The failures quoted here come from the two test files that were run locally.

---

## 6. Error verdict

Metric declared by the case: **max absolute relative error over the six hydrostatic quantities
at the finest rung 321x81, tolerance 2%**.

| quantity | rel. error at 321x81 (independent) | rel. error at 321x81 (library) | < 3 %? | < 2%? |
|---|---|---|---|---|
| displacement volume V [m3] | 4.88e-05 | 4.88e-05 | yes | yes |
| waterplane area Awp [m2] | 9.77e-06 | 9.77e-06 | yes | yes |
| VCB above keel [m] | 7.81e-06 | 7.81e-06 | yes | yes |
| block coefficient Cb [-] | 4.88e-05 | 4.88e-05 | yes | yes |
| midship coefficient Cm [-] | 3.91e-05 | 3.91e-05 | yes | yes |
| prismatic coefficient Cp [-] | 9.77e-06 | 9.77e-06 | yes | yes |

**Answer: yes — every one of the six quantities is below 3 %, and below the declared
2% tolerance.** The worst quantity is displacement volume V [m3] at
4.88e-05 relative, i.e.
0.244 % of the tolerance budget; the tightest is
7.81e-06.

**Benchmark verdict: PASS.** The reviewed round's numbers are reproduced bit-for-bit, the
reference values are independently re-derived from two directions (the repository's own
derivation document and the reviewer's own quadrature), no tolerance or reference value was
touched, no measured number is hard-coded, and the gate demonstrably fails when it should.
