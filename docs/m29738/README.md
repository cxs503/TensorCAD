# m29738 — the Wigley hydrostatic benchmark paper

Deliverables of the paper mission for the `CAD-WIGLEY-HYDRO-LADDER` benchmark.

| artefact | what it is |
|---|---|
| `paper.md` | the paper (Abstract / Introduction / Methods / Results / Discussion / Conclusions / References / Data Availability). **Generated** — see below. |
| `traceability.json` | the cell-by-cell traceability matrix: every result cell of the paper → its source artefact → the corresponding row of platform report #26926, with the rounding band inside which the two agree. |
| `literal_numbers.json` | the complete list of numbers typed by hand into the paper template, each with its provenance. The generator refuses to build if the template contains an undeclared literal. |
| `figures/` | the four figures of the paper, drawn from the benchmark artefacts by matplotlib. |
| `evidence/` | the benchmark artefacts the paper is built from (run output, per-rung results, verdict, the independent review, the mutation test, the pytest run, and the verbatim snapshot of platform report #26926). |
| `make_paper.py` | builds `paper.md`, `traceability.json` and `literal_numbers.json`. |
| `make_figures.py` | builds `figures/`. |
| `make_report.py` | builds and publishes the platform report (six elements). |
| `collect_test_evidence.py` | runs the relevant pytest files and records the outcome in `evidence/test_run_m29738.json`. |

## Reproduce

```bash
python3 benchmarks/CAD-WIGLEY-HYDRO-LADDER/run.py --out runs/case_cad_wigley_hydro_ladder
python3 benchmarks/CAD-WIGLEY-HYDRO-LADDER/audit_independent.py
python3 benchmarks/CAD-WIGLEY-HYDRO-LADDER/mutation_check.py
python3 docs/m29738/make_figures.py
python3 docs/m29738/collect_test_evidence.py
python3 docs/m29738/make_paper.py
python3 docs/m29738/make_report.py --post
python3 -m pytest tests/test_wigley_benchmark_paper.py -q
```

## How the zero-hand-transcription claim is enforced

1. `make_paper.py` builds every result number from `evidence/` — nothing is typed in.
2. Each of the 54 result cells is compared with the value printed in platform report
   #26926 inside the rounding band implied by the digits that report printed
   (half an ULP). A cell that does not trace aborts the build.
3. Every numeric literal left in the paper *template* is declared in
   `LITERAL_PROVENANCE` (make_paper.py) with its provenance; an undeclared literal aborts
   the build. `literal_numbers.json` is the published copy of that list.
4. `tests/test_wigley_benchmark_paper.py` re-generates the paper from the committed
   evidence and requires it to equal the committed `paper.md` (modulo the commit hash and
   the build timestamp), so the paper cannot drift away from its sources.
