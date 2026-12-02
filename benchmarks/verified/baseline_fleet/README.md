# Benchmarks / baseline_fleet — published geometry vs reconstructed displacement

Case: `GAP-CAD-T1-BASELINE-FLEET`. Documentation: `docs/baseline_fleet_build.md`.

## What is compared

| hull | ref (published ∇, m³) | got (mesh ∇, m³) | rel. error | watertight | verdict |
|---|---|---|---|---|---|
| KCS | 52 030 | 52 187.98 | **+0.304 %** | yes | VERIFIED |
| JBC | 178 369.9 | 145 769.05 | **−18.277 %** | yes | WITHHELD (outside the 1% volume tolerance) |
| ONRT | 8 500.8 (from published Cb·Lwl·Bwl·T) | — | — | — | WITHHELD (model-scale coordinates, no scale factor obtained) |
| KVLCC2 | no published table reachable | — | — | — | WITHHELD (no reference) |
| DTC | — | — | — | — | NOT SUPPORTED (no official geometry located) |
| Series 60 | — | — | — | — | NOT SUPPORTED (no official IGES; only the analytic generator in `tensorcad/series60.py`) |

Reference definition: the publisher's own displacement from the workshop page cached
under `artifacts/baseline_fleet/raw/pages/`; every value carries the page SHA-256 and the
matched snippet in `artifacts/baseline_fleet/fleet_specs.json` (nothing is hand-typed).

The [JBC build record](result.json) reports a closed, edge-manifold mesh with 75,840 triangles. The [input census](geometry_diagnostics.json) records millimetre units, 45 usable type-128 surfaces and zero quarantined surfaces. Its SHA-256 is `2de08d290e98cc58842faa126f8245024615851fe849de0a49c0c3b74d61e9ab`. The [current specification](fleet_specs.json) sets the full-scale draft to 16.5 m and model-to-full-scale length factor to 40. The archived result omits its applied scale, so attributing that historical error to the current scale requires a fresh build. New build reports record the digest of the bytes actually parsed alongside the applied unit and scale decisions.

An offline regression sends a generated millimetre IGES panel through the same half-breadth, loft and hydrostatics code. The mirrored 4 m × 2 m × 1 m prism has exact volume 8 m³. Before the waterline closure fix, the coarse mesh (0.1 m bins in x and z, 120 ring points, 15 samples/m) measured 7.79773 m³. Refining to 0.025 m longitudinal bins, 0.05 m vertical bins, 480 ring points and 50 samples/m gave 7.94986 m³. The loft dropped the port corners at stations where the waterline ended with positive half-breadth. Preserving those corners gives a closed 8.00000 m³ mesh at both resolutions. On this rectangular case the arc-length samples coincide with the corners.

A second check requests 0.3 m bins in both directions. Truncating the grid at the last whole bin used to place the last stations at x = 3.9 m and z = 0.9 m, yielding 7.01805 m³ even after the transom fix. The IGES loft now divides each span into uniform intervals no larger than the requested spacing. The field report records the resulting spacing. With 14 longitudinal and four vertical intervals the prism spans its full 4 m length and 1 m draft and measures 8.00000 m³. Run `python -m pytest -q tests/test_iges_surface_census.py` for the analytic volume and byte-identity checks. This verifies the import path independently of the unavailable JBC archive.

Secondary published checks on KCS (same page): Cb 0.6505 (got 0.6516, +0.17 %),
LCB −1.48 % Lpp (got −1.48 %), LWL 232.5 m (cut at the design waterline: 230.25 m).

## Reproduce

```bash
python tools/baseline_fleet/fetch_sources.py --out artifacts/baseline_fleet   # network, records SHA-256
python tools/baseline_fleet/build_fleet.py --samples-per-metre 6              # rebuild + benchmark
python -m pytest tests/test_iges_baseline.py -q                               # 4 passed, 1 xfail
```

`result.json` is the machine-readable copy of `artifacts/baseline_fleet/benchmark.json`
produced by the run above (2026-11-13, `--samples-per-metre 6`, dx = 0.5 m, dz = 0.1 m,
240 ring points).
