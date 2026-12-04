# Bounded and independent sheets in the ONRT volume envelope

Use the Tokyo 2015 appended geometry at the declared draft of 5.494 m. Hold the waterline, physical scale, full model's longitudinal bounds, linear waterline fill and 120-point rings fixed. First reconstruct the two trimmed side sheets; next include all 80 bounded faces with their UV boundaries; finally include the 52 independently represented free surfaces. Integrate the signed volume change at each inclusion. In every longitudinal quarter and height band the two changes must sum to the previously measured complete-minus-side-sheet result. Envelope increments depend on inclusion order. The [archive](bounded-sheets.json) also records absolute mesh volumes, the difference from both independent displacement references, and mesh topology for all three selections.

Check the mixed-face IGES rectangular prism independently. The bounded side spans x=2–4 m, and the free side spans x=0–2 m. With reflection the exact added volume is 4 m³. The measured nodal increment on a shared mesh is 4−Δx in SI units because the seam station belongs to both sets and the x=0 station has half weight. The analytical test checks 0.1 and 0.05 m spacings and verifies zero increment on the high-x half of this prism.

| Samples/m | Max Δx (m) | Increment | Field ΔV (m³) | Highest x-quarter (m³) | Mesh ΔV (m³) |
|---:|---:|---|---:|---:|---:|
| 2 | 1.0 | Add remaining bounded sheets | +522.30 | +315.87 | +515.00 |
| 2 | 1.0 | Then add independent free sheets | +137.19 | +136.07 | +141.19 |
| 2 | 0.5 | Add remaining bounded sheets | +500.77 | +311.30 | +495.67 |
| 2 | 0.5 | Then add independent free sheets | +75.54 | +74.91 | +76.94 |
| 8 | 1.0 | Add remaining bounded sheets | +464.14 | +261.54 | +456.47 |
| 8 | 1.0 | Then add independent free sheets | +277.86 | +276.11 | +276.55 |
| 8 | 0.5 | Add remaining bounded sheets | +387.98 | +205.97 | +384.64 |
| 8 | 0.5 | Then add independent free sheets | +279.17 | +274.95 | +282.79 |

On the finest complete-hull lattice the largest-x quarter acquires +205.97 m³ from additional bounded faces and +274.95 m³ from the subsequent free faces. [Previous regional partition](REGIONAL-ENVELOPE.md) · [Tokyo geometry](https://www.t2015.nmri.go.jp/onrt_gc.html)

```sh
PYTHONPATH=. python -m pytest -q tests/test_mixed_iges_prism.py tests/test_fleet_iges_field_integration.py
PYTHONPATH=. python tools/baseline_fleet/verify_onrt_bare_shell.py /path/to/onrt.igs --sheet-groups --check
```
