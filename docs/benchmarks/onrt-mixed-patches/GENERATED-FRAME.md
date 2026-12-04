# Regenerating the ONRT coordinate frame

The fleet generator matches the normalized ONRT IGES by SHA-256 before adopting its measured length and design waterline. One file unit represents 154 m. The independent workshop towing-tank model scale is 48.9355. The generator carries a zero waterline and the two immersed side-sheet basis pointers, 2211 and 2373, into the ship specification. A changed archive is recorded as skipped until its frame is measured.

The regression reconstructs four NMRI table rows from the cached published cells and calls the ordinary fleet specification builder. It reads the matching actual IGES, samples twice per metre at maximum longitudinal/vertical spacing of 1 m/0.25 m, and uses 120 ring points. Two complete runs produced identical JSON. The waterline passes the frame check with a depth of 5.512723 m against 5.494 m and a beam of 18.789382 m against 18.78 m.

| Quantity | Computed | Independent reference | Relative error |
|---|---:|---:|---:|
| Displaced volume, NMRI | 8602.3631 m³ | 8299.5 m³ | +3.64917% |
| Displaced volume, SIMMAN | 8602.3631 m³ | 8507.0 m³ | +1.12100% |

Both comparisons exceed the 1% volume criterion. The selected waterline and shell reproduce the previously measured geometry. The volume verdict remains WITHHELD.

```bash
export PYTHONPATH=. OPENBLAS_NUM_THREADS=1
python tools/baseline_fleet/verify_onrt_generated_frame.py /path/to/onrt.igs --check
python -m pytest -q tests/test_onrt_generated_frame.py
```

[Machine-readable result](generated-frame.json) · [Independent references and coarse geometry control](BARE-SHELL.md) · [Waterline offsets](WATERLINE-DATUM.md)
