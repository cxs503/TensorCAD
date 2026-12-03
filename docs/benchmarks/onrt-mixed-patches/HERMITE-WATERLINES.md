# Shape-preserving cubic waterlines on the Tokyo 2015 ONRT

Use the same scaled IGES, 5.494 m draft, sampling, surfaces, lattice bounds, and four rotating holdout folds as in the [linear study](HELD-OUT-WATERLINES.md). Fill bracketed gaps with cubic Hermite segments using endpoint secants and weighted harmonic slopes on monotone intervals. At a change of slope sign use a zero derivative. Select this method with `field_from_points(..., interpolation="hermite")`. The default is linear.

Record half-breadth RMS against withheld original IGES samples. Compare displacement of the independently reconstructed watertight mesh against NMRI (8299.5 m³) and SIMMAN (8507 m³). The two percentage columns give signed deviations for the cubic method. Δz is Δx/4. The analytic regression checks a turning point, an affine waterline, and unbracketed endpoints. Two cubic replays agree byte for byte and the default route reproduces the archived linear record.

| Samples/m | Max Δx (m) | Surface | Scored | Linear RMS (m) | Cubic RMS (m) | Linear volume (m³) | Cubic volume (m³) | NMRI bias | SIMMAN bias |
|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|
| 2 | 1.0 | complete | 2073 | 0.3548 | 0.3579 | 8602.36 | 8715.68 | +5.015% | +2.453% |
| 2 | 1.0 | bare_shell | 1689 | 0.1091 | 0.1111 | 7946.17 | 8066.87 | -2.803% | -5.174% |
| 2 | 0.5 | complete | 4868 | 0.4650 | 0.4714 | 8194.87 | 8337.09 | +0.453% | -1.997% |
| 2 | 0.5 | bare_shell | 3713 | 0.1042 | 0.1144 | 7622.26 | 7776.94 | -6.296% | -8.582% |
| 8 | 1.0 | complete | 3365 | 0.3327 | 0.3303 | 9355.54 | 9354.77 | +12.715% | +9.966% |
| 8 | 1.0 | bare_shell | 2904 | 0.0551 | 0.0552 | 8622.52 | 8622.59 | +3.893% | +1.359% |
| 8 | 0.5 | complete | 11482 | 0.3039 | 0.3027 | 9104.82 | 9108.50 | +9.748% | +7.071% |
| 8 | 0.5 | bare_shell | 9655 | 0.0471 | 0.0486 | 8437.39 | 8442.69 | +1.725% | -0.756% |

Cubic interpolation reduces held-out half-breadth RMS in 2 of 8 comparisons. On the finest complete-hull grid it changes the mesh volume by +3.69 m³; the original linear volume already exceeds the NMRI reference by 805.32 m³. This change in the waterline rule leaves most of that displacement discrepancy unresolved.

[Raw results](hermite-waterlines.json) · [Tokyo workshop geometry](https://www.t2015.nmri.go.jp/onrt_gc.html)

```sh
PYTHONPATH=. python -m pytest -q tests/test_fleet_iges_field_integration.py tests/test_statutory.py
PYTHONPATH=. python tools/baseline_fleet/verify_onrt_bare_shell.py /path/to/onrt.igs --holdouts --check
PYTHONPATH=. python tools/baseline_fleet/verify_onrt_bare_shell.py /path/to/onrt.igs --hermite --check
```
