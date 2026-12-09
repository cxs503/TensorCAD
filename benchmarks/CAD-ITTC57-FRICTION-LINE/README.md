# Benchmark CAD-ITTC57-FRICTION-LINE

**ITTC-1957 friction line vs the standard formula at model/ship Reynolds numbers**

## Case

The resistance module (`tensorcad.resistance`) must reproduce the published 1957
ITTC friction line `Cf = 0.075 / (log10 Re - 2)^2` at the model (`Re = 1e6`) and
ship (`Re = 1e7`, `1e8`) Reynolds numbers. This is the first resistance-domain
correctness benchmark in the CAD suite: the reference is the *exact standard
formula* (the source the spec cites), so a correct implementation lands within
floating-point round-off of the reference, and any regression of the module's
line shows up as a relative error against it.

## Method

For each of the three declared Reynolds numbers, the module's
`ittc57_friction_coefficient(Re)` is evaluated and compared against the exact
standard-formula value. Error measure: `rel_error = |got - ref| / |ref|`.
Verdict is PASS iff all three comparisons are within the predeclared 2 % bar
(`REL_TOL = 0.02`, matching `case.json`).

**Cross-check (independent route, not part of the PASS/FAIL bar).** Schoenherr's
(1932) implicit line `0.242/sqrt(Cf) = log10(Re Cf)` is solved by a bisection
re-implemented *in `run.py`* (independent of the module's own solver) and
compared against (a) the module's `schoenherr_friction_coefficient` and
(b) the values tabulated in `docs/resistance.md` (0.004409 / 0.002934 /
0.002072). The 1957 line is expected to sit within a few percent of Schoenherr
over the ship range — a property of the published lines, not of this
implementation.

## Reference provenance

The spec's printed references (0.0046875 / 0.003 / 0.0020833) agree with the
exact formula to five significant figures; `0.0020833` is the five-decimal
rounding of `0.075/36 = 0.00208333...`. The exact value is used as the
reference, so the only "error" a correct implementation can show is
floating-point round-off.

## Reproduce

```
python benchmarks/CAD-ITTC57-FRICTION-LINE/run.py --out runs/case_cad_ittc57
```

Writes `runs/case_cad_ittc57/results.json` (machine-readable detail),
`runs/case_cad_ittc57/figures/ittc57_friction_line.png` (comparison figure), and
the canonical `benchmarks/CAD-ITTC57-FRICTION-LINE/verdict.json`.
