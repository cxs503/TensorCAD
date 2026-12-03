# CAD-WIGLEY-HYDRO-LADDER: a resolution-ladder verification of mesh-integrated Wigley hydrostatics against exact rational closed forms

**TensorCAD benchmark paper** | mission `m29738` | evidence anchor: platform report `26926` (mission `29692`)

## Abstract

We verify the hydrostatic integrator of the TensorCAD geometry kernel against a hull form
whose hydrostatics are *exact rational numbers*, so that the reference is algebra rather than
a second mesh. The classic Wigley parabolic hull ($n = m = 2$, $L = 10.0$ m, $B = 1.5$ m,
$T = 0.6$ m) is integrated on a three-rung uniform resolution ladder
($81×21 → 161×41 → 321×81$ stations × waterlines) and six classical quantities -- displacement volume
$V$, waterplane area $A_{wp}$, the vertical centre of buoyancy (VCB) above the keel, and the
form coefficients $C_b$, $C_m$, $C_p$ -- are compared with their closed forms
$V = 4LBT/9$, $A_{wp} = 2LB/3$, $\mathrm{VCB} = 5T/8$, $C_b = 4/9$, $C_m = 2/3$, $C_p = 2/3$.
At the finest rung the largest absolute relative error over all six quantities is
**4.883e-05** (attained by the displacement volume), which is 409.6x smaller than the
predeclared 2% acceptance gate and far below the 3 % acceptance threshold used by this
platform; the error decreases monotonically from rung to rung for every quantity, and each
doubling of the station count removes a factor of approximately 4 of it. The reference values were
re-derived independently by a 2000-point Gauss-Legendre quadrature of the published surface
equation and agree with the declared values to 1.000e-10 relative; a reviewer-written mesh
integrator agrees with the production integrator to 8.882e-16. Finally, 6 deliberate
mutations of the harness (tightened gate, displaced reference, corrupted closed form,
unmeasurable quantity, corrupted measurement) each flip the verdict from PASS to FAIL, so
the gate is falsifiable rather than decorative. Every number in this paper is emitted
programmatically from the benchmark artefacts and cross-checked, at the printed precision,
against platform report `26926`; none is transcribed by hand.

**Keywords:** naval architecture; hull hydrostatics; mesh integration; verification and
validation; benchmark; Wigley hull; convergence analysis.

## 1. Introduction

A geometry kernel that builds hull surfaces is only useful downstream if the quantities it
integrates over those surfaces are right. The difficulty is that hydrostatics are usually
validated against *another implementation*: a reference hull, a reference solver, a
published table. Such a reference shares the failure modes of the code under test -- a
mis-signed normal, a clipped station, a wrong waterplane -- and agreement between two
programs that make the same mistake is not evidence.

The classical Wigley parabolic hull removes that difficulty. Its hydrostatics are exact
rational functions of the principal dimensions, derivable in closed form by elementary
integration, with no reference solver and no measurement uncertainty anywhere in the
comparison. The point of the family is therefore not that it resembles a ship; it is that a
mesh integrator can be tested against *algebra*. That makes the form simultaneously a
hull-form generator and a verification case for a hydrostatic integrator, and it is the
reason the benchmark exists.

The benchmark `CAD-WIGLEY-HYDRO-LADDER` asks a single, sharp question: **does the
mesh-integrated hydrostatics of the Wigley hull converge to the exact rational closed forms
as the station/waterline grid is refined, and does it do so monotonically?** The
predeclared acceptance criteria are (i) every quantity within a declared relative tolerance
of its exact value at the finest rung, and (ii) the absolute relative error decreasing
rung-to-rung for the three directly integrated quantities. Criterion (ii) matters as much
as (i): a mesh-integrated quantity that wanders instead of converging is a discretisation
defect, not a tolerance matter, and a benchmark that only checks a final tolerance would
score such a defect as a pass.

The contribution of this paper is not the benchmark itself -- the case library, the harness
and the independent review were delivered earlier (reports `26895` and `26896`, and the
formal case `26926`) -- but a consolidated, fully traceable account of it: the
geometry and the derivation of the reference values, the discretisation and the integration
path, the predeclared gate, the independent cross-checks, the falsification evidence, and
the numerical results, with every figure in the tables traceable to a machine-readable
artefact and to the platform report that anchors this mission.

## 2. Methods

### 2.1 Geometry and the closed forms

The hull surface is parameterised by the longitudinal coordinate $x \in [0, L]$ and the
depth below the design waterline $w \in [0, T]$:

$$ y(x, w) = \frac{B}{2}\left(1 - \left|\frac{2x}{L} - 1\right|^{n}\right)
                    \left(1 - \left(\frac{w}{T}\right)^{m}\right) \tag{1} $$

where $y$ is the half breadth, $w = 0$ at the design waterline and $w = T$ at the keel. The
classic Wigley form is $n = m = 2$ (this benchmark: n = m = 2). Because the two factors
separate, every hydrostatic moment factorises into two one-dimensional integrals, which is
what makes the reference values exact rather than numerical:

| integral | value | at $n = m = 2$ |
|---|---|---|
| $\int_0^L \mathrm{taper}(x)\,dx$ | $L n/(n+1)$ | $2L/3$ |
| $\int_0^T \mathrm{section}(w)\,dw$ | $T m/(m+1)$ | $2T/3$ |
| $\int_0^T w\,\mathrm{section}(w)\,dw$ | $T^2 m/(2(m+2))$ | $T^2/4$ |

Substituting into $V = 2\int_0^L\int_0^T \frac{B}{2}\,\mathrm{taper}(x)\,\mathrm{section}(w)\,dw\,dx$
and the analogous expressions for the area and moment integrals yields the six reference
values of Table 1. The same algebra is recorded independently in the repository derivation
note `docs/wigley.md` and in the module docstring of `tensorcad/wigley.py`, and it is pinned
by `tests/test_wigley.py`; the benchmark additionally re-derives it numerically
(Section 2.4).

The benchmark geometry is:

| parameter | symbol | value | note |
|---|---|---:|---|
| length | $L$ | 10.0 m | model length |
| beam | $B$ | 1.5 m | maximal breadth at the design waterline |
| draft | $T$ | 0.6 m | keel depth below the design waterline |
| longitudinal exponent | $n$ | 2 | classic Wigley |
| vertical exponent | $m$ | 2 | classic Wigley |
| resolution ladder | $n_x \times n_z$ | 81x21 / 161x41 / 321x81 | uniform refinement, $n_z \approx (n_x+1)/4$ |
| predeclared gate | -- | 0.02 | maximum absolute relative error per quantity |

These proportions are *not* the ITTC reference proportions of the module's own worked
example ($L/B = 10$, $B/T = 1.6$): the benchmark case uses $L/B = 6.667$ and
$B/T = 2.5$. The benchmark therefore exercises the same closed-form algebra at a
different aspect ratio from the module's example; the reason for that choice is not
recorded in the case file, and the consequence is listed as a limitation in Section 4.3.

### 2.2 Discretisation and integration path

The measurement path is deliberately short and is the code under test:

1. `tensorcad.wigley.generate_wigley(WigleyParameters(...))` samples Equation (1) on an
   $n_x \times n_z$ grid of stations and waterlines and lofts a closed surface mesh;
2. `tensorcad.hydrostatics.compute_hydrostatics(mesh)` integrates that mesh and returns
   the displacement volume, the waterplane area, the centre of buoyancy and the three
   form coefficients.

The VCB is reported by the integrator *relative to the waterline* (negative downwards);
the benchmark's reference convention is *above the keel*, so the harness converts with
$z_{\mathrm{keel}}$ before comparing. The conversion is part of the measured path and is
covered by the mutation testing of Section 2.5.

### 2.3 The resolution ladder and the predeclared gate

The workload is a uniform refinement ladder, 81×21 → 161×41 → 321×81 stations × waterlines, with
$n_z \approx (n_x + 1)/4$ (rounded up) so that the surface resolution is refined in both
directions at once.
The gate was fixed in `case.json` *before* the run and is not tuned afterwards:

* **criterion `max_rel_err_321x81`** -- the maximum absolute relative error over all six
  quantities at the finest rung must not exceed the declared tolerance 0.02 (2%);
* **criterion `monotonic_ladder`** -- the absolute relative error of the displacement
  volume, the waterplane area and the VCB must not increase from one rung to the next.

Two further properties are enforced by the harness itself rather than by the criteria. A
quantity the harness cannot measure is a FAIL, not a silently skipped row -- otherwise a
rung could pass while measuring nothing. And the declared reference values are themselves
checked against the closed form of Section 2.1 to a relative band of 1e-08 before the
run, so a case cannot pass by declaring a reference that the hull does not have.

The benchmark is deterministic: the workload contains no stochastic element, so a single
repetition per rung is the complete sample. Repeating it would measure the reproducibility
of the arithmetic, not the correctness of the integrator.

### 2.4 Independent verification

Agreement with a closed form that was copied from the same document as the code would be
circular, so the reference values were re-derived by a route that shares nothing with the
implementation:

* **Reference re-derivation.** A 2000-point Gauss-Legendre quadrature of Equation (1),
  written by the reviewer, was evaluated for the six quantities and compared with the
  declared reference values. The largest relative deviation is 1.000e-10 -- which is the
  rounding of `case.json` to the precision at which it prints those values, not a
  modelling difference.
* **Measurement re-derivation.** A second integrator, written by the reviewer from the
  divergence theorem and the shoelace formula and sharing no code with
  `tensorcad.hydrostatics`, was run on the same meshes. Its agreement with the production
  integrator is 8.882e-16 in relative terms.

The first check attacks the *reference*, the second attacks the *measurement*; both are
needed, because a benchmark whose reference is wrong fails everything and a benchmark whose
measurement is wrong passes everything.

### 2.5 Falsification: mutation testing

A tolerance gate that no code path can trip proves nothing. The harness is therefore
subjected to 6 deliberate mutations, each of which must flip the verdict from PASS
to FAIL (Table 4). They cover every way in which a benchmark of this kind can be hollow:
the gate itself, the declared reference, the closed form used for the consistency check,
a quantity that becomes unmeasurable, and the measurement itself. The control mutation (no
change) must still PASS. Table 4 quotes each mutation verbatim as the harness defines it.

### 2.6 Reproducibility and provenance

* Benchmark: `tensorbench.geometry.wigley_hydro_ladder` v1.0.0, workload `wigley_hydro_ladder`.
* Command: `python3 benchmarks/CAD-WIGLEY-HYDRO-LADDER/run.py --out runs/case_cad_wigley_hydro_ladder`.
* Artefact revision: `dbdad1a5c34fff3578d1de84f5641d1088f421b6`; this document was generated from the repository tree
  at commit `dbdad1a5c34fff3578d1de84f5641d1088f421b6`.
* Environment: Python 3.11.6, Linux-6.6.52-1.7.lns23.loongarch64-loongarch64-with-glibc2.38; benchmark wall time 4.30967 s.
* The build is deterministic; no random seed is required because no random number is drawn.
* The evidence anchor of this paper is platform report `26926` ("Benchmark CAD-WIGLEY-HYDRO-LADDER 正式案例入库（Wigley 水静力 vs 精确有理闭式，3 级收敛梯）",
  mission 29692), retrieved from the platform API (live-api).
* Provenance of the reference values, as recorded in the benchmark contract:
  tensorcad/wigley.py module docstring (hand-derived closed forms, n=m=2); pinned by tests/test_wigley.py; independently re-derived by reviewer-side 2000-point Gauss-Legendre quadrature in mission 29688 (agreement 1.0e-10 relative).

## 3. Results

### 3.1 The resolution ladder

Table 1 is the core result: every quantity, at every rung, against its exact value.

| rung ($n_x\times n_z$) | quantity | exact | mesh-integrated | rel. error | within gate |
|---|---|---:|---:|---:|:--:|
| 81x21 | displacement volume | 4 | 3.99688 | 7.812e-04 | yes |
| 81x21 | waterplane area | 10 | 9.99844 | 1.563e-04 | yes |
| 81x21 | vertical centre of buoyancy (above keel) | 0.375 | 0.375047 | 1.251e-04 | yes |
| 81x21 | block coefficient | 0.444444 | 0.444097 | 7.812e-04 | yes |
| 81x21 | midship coefficient | 0.666667 | 0.66625 | 6.250e-04 | yes |
| 81x21 | prismatic coefficient | 0.666667 | 0.666563 | 1.563e-04 | yes |
| 161x41 | displacement volume | 4 | 3.99922 | 1.953e-04 | yes |
| 161x41 | waterplane area | 10 | 9.99961 | 3.906e-05 | yes |
| 161x41 | vertical centre of buoyancy (above keel) | 0.375 | 0.375012 | 3.125e-05 | yes |
| 161x41 | block coefficient | 0.444444 | 0.444358 | 1.953e-04 | yes |
| 161x41 | midship coefficient | 0.666667 | 0.666563 | 1.563e-04 | yes |
| 161x41 | prismatic coefficient | 0.666667 | 0.666641 | 3.906e-05 | yes |
| 321x81 | displacement volume | 4 | 3.9998 | 4.883e-05 | yes |
| 321x81 | waterplane area | 10 | 9.9999 | 9.766e-06 | yes |
| 321x81 | vertical centre of buoyancy (above keel) | 0.375 | 0.375003 | 7.813e-06 | yes |
| 321x81 | block coefficient | 0.444444 | 0.444423 | 4.883e-05 | yes |
| 321x81 | midship coefficient | 0.666667 | 0.666641 | 3.906e-05 | yes |
| 321x81 | prismatic coefficient | 0.666667 | 0.66666 | 9.766e-06 | yes |

The verdict is **PASS**. The finest rung reproduces every reference value to a maximum
absolute relative error of 4.883e-05, attained by the displacement volume; the coarsest rung
already sits at 7.812e-04. The error decreases monotonically from rung to rung for
the three quantities the gate checks (true) and in fact for all six (true), and
the finest-rung error is 15.9981x smaller than the
coarsest-rung error (two ladder steps), i.e. a factor of approximately 4 per
doubling of the station count.

![Figure 1 - resolution ladder](figures/fig1_convergence.png)

**Figure 1.** Relative error of all six quantities against the station count $n_x$ (log-log),
with the predeclared 2% gate and a second-order guide line. Every series falls
monotonically and stays more than 2 orders of magnitude below the gate at the
finest rung.

### 3.2 What the integrator actually saw

![Figure 2 - form and waterplane](figures/fig2_form_and_waterplane.png)

**Figure 2.** (a) The analytic half-breadth field of Equation (1) with the sampled mesh
points of the coarsest rung overlaid -- the integrator sees a chordal sampling of this
surface, which is why the discretisation error is systematic and one-sided. (b) The
waterline ring of the mesh against the analytic waterline, whose exact area is
$A_{wp} = 2LB/3$.

### 3.3 Recovery of the form coefficients

Table 2 isolates the six quantities at the finest rung against the exact forms.

| quantity | exact form | value | mesh-integrated (321x81) | rel. error |
|---|---|---:|---:|---:|
| displacement volume $V$ | $V = 4LBT/9$ | 4 | 3.9998 | 4.883e-05 |
| waterplane area $A_{wp}$ | $A_{wp} = 2LB/3$ | 10 | 9.9999 | 9.766e-06 |
| VCB above keel | $VCB = 5T/8$ | 0.375 | 0.375003 | 7.813e-06 |
| block coefficient $C_b$ | $C_b = 4/9$ | 0.444444 | 0.444423 | 4.883e-05 |
| midship coefficient $C_m$ | $C_m = 2/3$ | 0.666667 | 0.666641 | 3.906e-05 |
| prismatic coefficient $C_p$ | $C_p = 2/3$ | 0.666667 | 0.66666 | 9.766e-06 |

The three form coefficients are recovered to the same order as the dimensional
quantities, which is expected: they are ratios of the same integrals, so their absolute
errors inherit the relative errors of numerator and denominator.

![Figure 3 - coefficients](figures/fig3_coefficients.png)

**Figure 3.** The three form coefficients and the VCB as a function of station count,
against their exact values (dashed). The convergence is visibly monotone and the
approach to the asymptote is quadratic in the grid spacing.

### 3.4 Independence of the measurement

| quantity | library | reviewer integrator | abs. deviation | rel. deviation |
|---|---:|---:|---:|---:|
| displacement volume | 3.9998 | 3.9998 | 0 | 0 |
| waterplane area | 9.9999 | 9.9999 | 1.776e-15 | 1.776e-16 |
| vertical centre of buoyancy (above keel) | 0.375003 | 0.375003 | 3.331e-16 | 8.882e-16 |
| block coefficient | 0.444423 | 0.444423 | 0 | 0 |
| midship coefficient | 0.666641 | 0.666641 | 3.331e-16 | 4.996e-16 |
| prismatic coefficient | 0.66666 | 0.66666 | 2.220e-16 | 3.331e-16 |

The production integrator and the reviewer-written integrator agree to 8.882e-16 in
relative terms on every quantity at the finest rung. This is the strongest available
evidence that the *implementation* is not the source of the residual error: the residual is
discretisation, and it will not go away by changing the integrator.

![Figure 4 - independence and mutation](figures/fig4_independence_mutation.png)

**Figure 4.** (a) The relative deviation between the production integrator and the
reviewer-written integrator, per quantity and per rung (logarithmic scale). (b) The
outcome of every injected mutation; green means the mutated harness behaved as required.

### 3.5 Falsification evidence

| # | injected mutation | expected | observed | as expected |
|---:|---|---|---|:--:|
| 1 | none (control) | PASS | PASS | yes |
| 2 | tolerance 2e-2 -> 1e-9 | FAIL | FAIL | yes |
| 3 | declared reference displacement_volume +2.5 % | FAIL | FAIL | yes |
| 4 | harness closed form volume x1.05 | FAIL | FAIL | yes |
| 5 | midship coefficient unmeasurable | FAIL | FAIL | yes |
| 6 | measured displacement volume x1.05 | FAIL | FAIL | yes |

All 6 mutations behave as expected: the control passes, and every injected defect
flips the verdict to FAIL. A benchmark whose gate cannot be tripped by a deliberately
broken harness is not evidence of anything, and this table is the evidence that the gate
is live.

### 3.6 Observed convergence order

Fitting $\mathrm{rel.err.} \sim C\,h^{p}$ with $h \propto 1/n_x$ between consecutive rungs
gives:

| quantity | rung pair | rel. error reduction | fitted order $p$ |
|---|---|---:|---:|
| displacement volume | 81x21 -> 161x41 | 3.99962x | 2.018 |
| displacement volume | 161x41 -> 321x81 | 3.99991x | 2.009 |
| waterplane area | 81x21 -> 161x41 | 4x | 2.018 |
| waterplane area | 161x41 -> 321x81 | 4x | 2.009 |
| vertical centre of buoyancy (above keel) | 81x21 -> 161x41 | 4.00188x | 2.019 |
| vertical centre of buoyancy (above keel) | 161x41 -> 321x81 | 4.00047x | 2.009 |
| block coefficient | 81x21 -> 161x41 | 3.99963x | 2.018 |
| block coefficient | 161x41 -> 321x81 | 3.99991x | 2.009 |
| midship coefficient | 81x21 -> 161x41 | 4x | 2.018 |
| midship coefficient | 161x41 -> 321x81 | 4x | 2.009 |
| prismatic coefficient | 81x21 -> 161x41 | 4x | 2.018 |
| prismatic coefficient | 161x41 -> 321x81 | 3.99998x | 2.009 |

The observed order is close to two for every quantity, consistent with a chordal loft whose
dominant error is a second-order surface term. This is the expected behaviour for a
uniform refinement of a smooth surface and it confirms that the ladder is refining the
geometry rather than merely resampling it.

## 4. Discussion

### 4.1 What this benchmark does and does not establish

Established: for the classic Wigley form, the TensorCAD mesh generator reproduces the
analytic surface, and the hydrostatic integrator returns the exact rational hydrostatics
to a maximum relative error of 4.883e-05 at the finest rung, monotonically in the grid
refinement, with an observed order of approximately two, independently confirmed against a
second integrator.

Not established: nothing about appendages, skegs, rudders, propeller apertures or
transoms; nothing about the longitudinal moment integrator, since the fore-aft symmetric
Wigley form has $LCB = LCF = L/2$ identically and therefore cannot exercise it; nothing
about stability, resistance, structural loads or rule compliance, which are out of scope
of the geometry package; and nothing about non-classic exponent pairs beyond the fact that
the closed-form algebra of Section 2.1 holds for any $n, m \geq 1$.

### 4.2 Why the gate is set at 2% and not tighter

The observed error is 4.883e-05 at the finest rung, 409.6x inside the declared
gate. A gate set at the observed error would be a gate fitted to the
answer, and would fail the first time the integrator changes; the 2% gate was fixed in
the case file before the run for exactly that reason. The gate is instead set at the level
of a *production* grid that a downstream user would actually run: the error that a
moderate-resolution loft would carry into a resistance or seakeeping study. The wide gap
between observed and declared error is reported here as a property of the case, not as
evidence about the tolerance.

### 4.3 Threats to validity

* **Reference provenance.** The closed forms are exact for the explicit Equation (1). The
  name "Wigley hull" in this repository denotes that explicit equation; the independent
  review of the case recorded that the sandbox has no network egress, so no external
  publication could be consulted and the label was *not* verified against the historical
  definition of the form. The verification in this paper is therefore a verification of
  Equation (1) and of the algebra of Section 2.1, and no external reference value is used
  anywhere in the comparison.
* **Sign convention.** The VCB is compared above the keel while the integrator reports it
  relative to the waterline; the conversion is explicit in the harness and is covered by
  the mutation testing, but a reader comparing to a different convention should expect the
  sign to differ.
* **Systematic, one-sided error.** The discretisation error is negative throughout (the
  chordal loft cuts inside the analytic surface). This is a property of the generator, not
  an artefact of the benchmark, and it makes the convergence test meaningful: a sign flip
  would indicate that the generator stopped sampling the documented surface.
* **One geometry.** The ladder is run at a single set of principal dimensions and a
  single exponent pair. The convergence *order* is a property of the generator's
  discretisation, but the error *magnitude* at a given rung also depends on the
  proportions; a second aspect ratio would be needed to claim generality over the family.
* **Pre-existing unrelated failure.** The repository's `tests/test_wigley.py` contains one
  pre-existing failure (`test_the_smooth_form_beats_the_sine_family_on_the_same_grid`,
  caused by a stale keyword argument in `tensorcad/hull.py`) that is unrelated to this
  benchmark and to every quantity measured here. It is reported for completeness; it does
  not affect the results above.

### 4.4 Applicability

The case is a *verification* instrument, not a design tool. Its recommended uses are
(a) regression testing of the hydrostatic integrator, (b) validating a new integration
method against an exact algebraic target before it is used on real hulls, and (c)
calibrating the resolution budget of a downstream mesh consumer. Its limitations are those
of Section 4.3: smooth appendage-free hull forms, hydrostatics only, one aspect ratio.

## 5. Conclusions

The resolution ladder `CAD-WIGLEY-HYDRO-LADDER` passes. Mesh-integrated hydrostatics of the
classic Wigley hull converge monotonically to their exact rational closed forms, reaching
a maximum absolute relative error of 4.883e-05 at the finest rung -- 409.6x below
the predeclared 2% gate -- with an observed convergence order of approximately two. The
reference values were re-derived independently to 1.000e-10 and the measurement was
re-derived independently to 8.882e-16, so neither the target nor the measurement is
self-certified. All 6 deliberate defects in the harness flip the verdict to FAIL,
which is the property that makes the PASS meaningful.

For the TensorCAD kernel the practical conclusion is that the hydrostatic integrator can
be trusted against algebra to five significant figures on a production grid, and that the
remaining error is discretisation rather than implementation.

## References

1. TensorCAD, `tensorcad/wigley.py` -- module docstring: the surface equation (1), the
   hand-derived closed forms and the generation path. Repository, TensorCAD, mission
   `m29738` snapshot (commit `dbdad1a5c34fff3578d1de84f5641d1088f421b6`).
2. TensorCAD, `docs/wigley.md` -- derivation note: the separation of the surface factors,
   the integral table and the closed-form table used as the cross-checked reference
   document for Section 2.1.
3. TensorCAD, `tests/test_wigley.py` -- the test suite that pins the closed forms
   (including the identity $C_b = C_p C_m$).
4. TensorCAD, `benchmarks/CAD-WIGLEY-HYDRO-LADDER/` -- the benchmark case: `case.json`
   (geometry, declared reference, predeclared tolerance), `spec.json` (TensorBench
   contract, benchmark id `tensorbench.geometry.wigley_hydro_ladder`), `run.py` (harness), `README.md`, `verdict.json`.
5. Independent review of the case, platform reports `26895` and `26896`
   (mission 29688): reviewer-written Gauss-Legendre quadrature,
   reviewer-written divergence-theorem integrator, defect list and mutation testing.
6. Formal case registration, platform report `26926` (mission 29692,
   scenario `BENCH-CAD-WIGLEY-HYDRO-LADDER`): the evidence anchor of this paper; its
   result table is the object of the cell-by-cell traceability check of Section 3.
7. *Bibliographic caveat.* The hull form is commonly attributed in the literature to
   M. C. Wigley (1934). **The bibliographic details of that work could not be verified in
   this environment** -- the sandbox has no network egress and requests to external
   resolvers were blocked by policy -- and this paper therefore does not use it as a
   numerical reference or cite it for any value. The form verified here is the explicit
   equation (1) of Section 2.1, which is the repository's own definition of the family.

## Data Availability

All artefacts are regenerable from the repository; no external data are used.

* **Case definition** -- `benchmarks/CAD-WIGLEY-HYDRO-LADDER/case.json` (geometry,
  declared reference values, predeclared tolerance) and `spec.json` (TensorBench contract,
  benchmark id `tensorbench.geometry.wigley_hydro_ladder`, acceptance criteria with rationale).
* **Run artefacts** -- `runs/case_cad_wigley_hydro_ladder/`: `result.json` (schema-aligned
  run record with environment, revision and per-rung samples), `results.json` (per-rung
  measured values and relative errors), `verdict.json` (verdict, reference consistency
  check, monotonicity). The `runs/` tree is not committed; identical copies are stored
  under `docs/m29738/evidence/`.
* **Independent recomputation** -- `docs/m29738/evidence/audit_independent.json`
  (reviewer quadrature, reviewer integrator, per-rung agreement).
* **Mutation testing** -- `docs/m29738/evidence/mutation_check_m29738.json`.
* **Test-suite evidence** -- `docs/m29738/evidence/test_run_m29738.json` (the pytest run
  behind every test-suite claim in this paper).
* **Literal-number audit** -- `docs/m29738/literal_numbers.json`: the complete list of
  numbers typed by hand into this document's template, each with its provenance. The
  generator refuses to build if the template contains a number that is not on that list.
* **Evidence anchor** -- `docs/m29738/evidence/report_26926.json`, the verbatim snapshot of
  platform report `26926` (mission 29692) against which every cell of
  Table 1 was cross-checked; retrieval provenance is recorded in
  `docs/m29738/traceability.json`.
* **Traceability matrix** -- `docs/m29738/traceability.json` maps every table cell of this
  paper to its source artefact and to the corresponding row of report `26926`, with
  the rounding band within which the two agree.
* **Figures** -- `docs/m29738/figures/`, regenerated by `python docs/m29738/make_figures.py`.
* **This document** -- regenerated end to end by `python docs/m29738/make_paper.py`
  (built 2026-12-03T07:32:59+00:00).
