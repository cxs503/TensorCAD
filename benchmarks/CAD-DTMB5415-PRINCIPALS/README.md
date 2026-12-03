# CAD-DTMB5415-PRINCIPALS

DTMB 5415 parametric reconstruction vs the design-space dataset's published
principal particulars (Lpp / B / T / displacement volume / Cb).

## Problem

The parametric DTMB 5415 reconstruction at its reference configuration
(`v = 0` of the 27-variable design space, `tensorcad/dtmb5415.py`) must
reproduce the dataset's published principal particulars at full scale within
the predeclared 3 % band.  This is the *geometry-before-physics* gate for the
hull: a generator that has not been checked against the reference particulars
cannot be used to claim anything else.

## Parameters

| parameter | value | note |
|---|---|---|
| configuration | `v = 0` | reference hull of the 27-variable design space |
| Lpp (reference) | 142.0 m | full scale, dataset `geometry_scale` |
| scale lambda | 24.825174825174827 | = 142 / 5.720 |
| waterline | 6.156643356643357 m | README draft 0.248 m scaled to full size (`DRAFT_M`), **not** back-solved from a target displacement |
| tolerance | 0.03 | predeclared 3 % band = `README_PARTICULARS_TOLERANCE` |

## Reference (provenance)

All references are computed in code by `tensorcad.dtmb5415.readme_reference()`
from the dataset README model-scale table (Lpp 5.720 m, B 0.760 m, T 0.248 m,
0.549 t at rho = 998.5 kg/m^3) scaled by `lambda = 142 / 5.720`.  Nothing is
transcribed by hand; `run.py` cross-checks `case.json` against it and aborts on
any mismatch.  `Cb` is derived from `V/(L*B*T)`, not quoted independently.

| quantity | reference | unit | source |
|---|---|---|---|
| Lpp | 142.0 | m | README Lpp 5.720 m x lambda |
| beam (moulded) | 18.86713286713287 | m | README B 0.760 m x lambda |
| draft (design) | 6.156643356643357 | m | README T 0.248 m x lambda |
| displacement volume | 8412.037925248767 | m^3 | README 0.549 t / 998.5 kg/m^3 x lambda^3 |
| block coefficient | 0.509991541742904 | - | derived V/(L*B*T) |

## Tolerance

`rel_tol = 0.03` on `max_abs_rel_error_over_principal_particulars` (the
predeclared 3 % band, `README_PARTICULARS_TOLERANCE`).  PASS requires **all**
five quantities within the band.

## Reference vs measured

Measured by `DTMB5415Space.hydrostatics(None)` at the README design draft.
Lpp proxy = girth-mean station span (transom -> stem, end-station means), which
excludes the bulbous-bow tip and rudder overhang that push the raw point-cloud
span to 151.9 m.

| quantity | reference | got | rel error | within 3% |
|---|---|---|---|---|
| Lpp | 142.0 | 143.26495 | 0.89% | yes |
| beam | 18.86713 | 19.09066 | 1.18% | yes |
| draft | 6.15664 | 6.15664 | 0.00% | yes |
| displacement volume | 8412.03793 | 8452.75781 | 0.48% | yes |
| block coefficient | 0.50999 | 0.50199 | 1.57% | yes |

**Max abs rel error = 1.57% <= 3% -> PASS.**

## Reproduction

```bash
python benchmarks/CAD-DTMB5415-PRINCIPALS/run.py --out runs/case_cad_dtmb5415_principals
```

Writes `result.json` + `principals.png` into the output directory and the
committed `verdict.json` into this directory.  Exits non-zero when a gate
breaks.  Runtime ~1 s CPU (single process, no cluster needed).

## Figures

- `runs/case_cad_dtmb5415_principals/principals.png` -- left: ref-vs-got bars
  with the 3 % band; right: displaced volume vs waterline (the volume is
  measured at the design draft, not tuned).

## Limitations

- The Lpp proxy is the girth-mean station span, a reasonable stand-in for the
  length between perpendiculars but not a perpendicular-to-perpendicular
  measurement; it is within 0.89 % of the reference Lpp.
- The displacement volume is the waterline-clipped shell volume (the
  non-differentiated functional); the analytic derivative chain stops at the
  waterline clip by design.
- The reference is a four-significant-figure particulars table, not an
  experiment, hence the 3 % (not 15 %) band.
