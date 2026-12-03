# Cross-validation of longitudinal interpolation on sampled ONRT half-breadths

Use the same pinned Tokyo 2015 IGES, waterplane and two sets of sheets as in the [volume budget](FILL-VOLUME.md). At each elevation, the directly measured ordinate at a lattice node is the largest sampled absolute half-breadth assigned to it. Divide the longitudinal grid indices into four folds by remainder modulo four. Remove every observation in one fold, execute the production linear gap fill on the retained observations, and compare each withheld ordinate against its prediction at the same elevation. Each direct observation is withheld exactly once. Exclude and count held-out points without measured neighbours on both sides. As a control, also predict from the nearer retained endpoint (the left endpoint on ties).

For the analytic ordinates b(x,z) = 1 + x² + z sampled every metre on x = 0,…,8 and z = 0,1 m, each withheld internal node has neighbours at x±1. Linear interpolation overestimates every internal ordinate by exactly 1 m. The regression recovers that signed error and RMS on 14 ordinates and counts the four unbracketed ends.

| Samples/m | Max dx/dz (m) | Sheets | Scored | Unbracketed | Linear RMS (m) | Nearest RMS (m) | Mean signed (m) | Peak absolute (m) |
|---:|---|---|---:|---:|---:|---:|---:|---:|
| 2 | 1.0/0.25 | Full | 2073 | 48 | 0.3548 | 0.5045 | -0.0022 | 3.9817 |
| 2 | 1.0/0.25 | Side sheets | 1689 | 48 | 0.1091 | 0.2302 | -0.0081 | 0.7439 |
| 2 | 0.5/0.125 | Full | 4868 | 100 | 0.4650 | 0.5584 | +0.0005 | 5.2441 |
| 2 | 0.5/0.125 | Side sheets | 3713 | 95 | 0.1042 | 0.1927 | -0.0033 | 0.7997 |
| 8 | 1.0/0.25 | Full | 3365 | 46 | 0.3327 | 0.4646 | -0.0017 | 4.4384 |
| 8 | 1.0/0.25 | Side sheets | 2904 | 46 | 0.0551 | 0.1813 | -0.0049 | 0.7310 |
| 8 | 0.5/0.125 | Full | 11482 | 90 | 0.3039 | 0.4021 | -0.0001 | 5.7756 |
| 8 | 0.5/0.125 | Side sheets | 9655 | 90 | 0.0471 | 0.1188 | -0.0018 | 0.6832 |

The errors describe reconstruction of sampled half-breadths under systematic column removal. The true surface in originally unsampled regions is unavailable from this experiment. The displacement references and volume budgets are retained for all eight configurations in the [raw record](held-out-waterlines.json). Obtain the original IGES file from the [Tokyo workshop](https://www.t2015.nmri.go.jp/onrt_gc.html); the regression verifies its SHA-256.

```sh
PYTHONPATH=. python -m pytest -q tests/test_fleet_iges_field_integration.py
PYTHONPATH=. python tools/baseline_fleet/verify_onrt_bare_shell.py /path/to/onrt.igs --holdouts --check
```
