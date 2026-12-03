# ONRT waterline corroboration on declared bare side sheets

The fleet specification names the original bounded hull basis pointers 2211 and 2373. The public hull builder samples those trimmed side sheets, measures their lowest underwater elevation before clipping at the nominal keel, and compares the resulting depth against the published 5.494 m draft with the existing 2% frame tolerance. The prior widest-band depth remains available as a diagnostic. Other geometry continues to use the full hull for the displacement calculation.

Use 2 surface samples/m, a 1 m longitudinal grid, 0.25 m vertical grid and 120 points per waterline. At the published datum compare against the [independently isolated side-sheet geometry](BARE-SHELL.md). Then displace the declared plane up or down by 0.02 file units, or 3.08 m. At fixed keel elevation the immersion changes by exactly the plane shift. A rectangular-prism control verifies that moving the waterline above the upper face reports the true depth and rejects the incorrect frame.

| Plane shift (m) | Expected depth (m) | Measured depth (m) | Depth of widest band (m) | Difference from design draft | Frame admitted |
|---:|---:|---:|---:|---:|---|
| +0.00 | 5.51272 | 5.51272 | 0.86706 | +0.341% | True |
| -3.08 | 2.43272 | 2.43272 | 0.24926 | -55.720% | False |
| +3.08 | 8.59272 | 8.59272 | 3.94706 | +56.402% | False |

At the design waterline the full mesh volume remains 8602.363 m³. The separate displacement gate reports WITHHELD. The 2% depth tolerance applies to the datum check. [Raw records](waterline.json) · [Independent dimensional references and material-basis conflict](README.md)

```sh
PYTHONPATH=. python tools/baseline_fleet/verify_onrt_waterline.py /path/to/onrt.igs --check
PYTHONPATH=. python -m pytest -q tests/test_mixed_iges_prism.py
```
