# Japan Bulk Carrier design and model-scale reference

This benchmark checks the scale and hydrostatic reference values passed to the JBC reconstruction. The fleet manifest configures the Japan Bulk Carrier at 1:40, with a full-scale design draft of 16.5 m. Its archived CFD Letters excerpt explicitly gives “Scale λ 40”. The SCSE excerpt tabulates both full- and model-scale dimensions. Both repeat particulars from the NMRI workshop. Their tabulated numbers provide an independent check on the unit conversion.

| Quantity | Full scale | Conversion divisor | Calculated model | Published model |
|---|---:|---:|---:|---:|
| Waterline beam | 45 m | 40 | 1.125 m | 1.125 m |
| Draft | 16.5 m | 40 | 0.4125 m | 0.4125 m |
| Displacement volume | 178369.9 m³ | 64000 | 2.7870296875 m³ | 2.7870 m³ |

The model volume differs by 0.0000296875 m³ (about 29.7 mL), within half the final displayed decimal place. Using the independent NMRI displacement with the full-scale perpendicular length of 280 m gives a block coefficient of 0.85796008, which rounds to the reported 0.858.

The [historical fleet result](../../../benchmarks/verified/baseline_fleet/result.json) records 145769.0490 m³ and a withheld verdict. Directly recomputing its signed deviation gives −18.27710%. Rebuilding the current hull requires the original IGES with SHA-256 `2de08d290e98cc58842faa126f8245024615851fe849de0a49c0c3b74d61e9ab`. The offline check uses the archived table excerpts and numerical baseline. A current mesh and design-draft volume still require a separate geometry run.

Run from the repository root. The archived result includes the external source URLs, document digests, extracted text, input file digests and numerical differences. A clean checkout can verify all three conversions and the archived volume error.

```bash
python tools/baseline_fleet/verify_jbc_design_scale.py --check-against docs/benchmarks/jbc-design-scale/reference.json
python -m pytest -q tests/test_fleet_frame_scale_closure.py -k loader_carries_scale
```

[Machine-readable reference](reference.json) · [NMRI particulars](https://www.t2015.nmri.go.jp/jbc_gc.html) · [CFD Letters table](https://semarakilmu.com.my/journals/index.php/CFD_Letters/article/download/897/940) · [SCSE model and full-scale table](https://scienpg.com/scs/index.php/engineering/article/download/scse.2025.3.22/pdf)

## Regenerated fleet specifications and historical volume sensitivity

The fleet builder now reads the archived scale comparison. Its explicit statement of λ = 40 (p. 7) agrees with the full/model lengths of 280/7 m (Table 3). A metadata-only regression constructs a temporary publisher cache and verifies that rebuilding the specification produces a scale of 40 at a draft of 16.5 m. The historical scale-adoption command also respects the published reference when given a current manifest. [Source article](https://doi.org/10.21203/rs.3.rs-7594251/v1) · [Archived excerpts and comparison](../../../benchmarks/verified/fleet_refs/model_scale.json)

Uniformly scaling the previously immersed geometry from 39.72849599 to 40 multiplies its volume by (40 / 39.72849599)³. This projects 145769.0490 m³ to 148778.0705 m³, an error of −16.59015% against 178369.9 m³. The improvement is 1.68696 percentage points. Recutting the rescaled hull at a fixed physical draft changes the immersed region and requires a separate geometry run.

```bash
python tools/baseline_fleet/adopt_derived_scale.py --check
python tools/baseline_fleet/verify_jbc_scale_impact.py --check-against docs/benchmarks/jbc-design-scale/uniform-volume-scale.json
python -m pytest -q tests/test_jbc_scale_adoption.py
```

[Archived sensitivity result](uniform-volume-scale.json)

[公开船体型值的设计水线、缺测区域和排水积分范围](OFFSET-COVERAGE.md)
