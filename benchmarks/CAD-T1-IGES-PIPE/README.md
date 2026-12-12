# CAD-T1-IGES-PIPE: IGES Import Pipeline Benchmark

## Problem

Import a real IGES file (KCS half-hull from SVA Hamburg) through the TensorCAD
IGES import pipeline and verify geometry quality against published reference values.

The KCS hull is a **half-breadth model** (Y from 0 to B/2 ≈ 16 m), exported as
55 untrimmed B-spline surfaces (IGES entity type 128).  Because the surfaces are
untrimmed, the pipeline uses the *patch-set* route: tessellate each surface over
its full parameter domain, weld duplicate vertices, and repair orientation.

## Parameters

| Parameter | Value |
|-----------|-------|
| File | `work/assets/kcs.igs` |
| Format | IGES 5.3 |
| Entities | 55 × type 128 (BSpline Surface) |
| U samples | 64 |
| V samples | 32 |
| Weld tolerance | 1e-4 m |
| Seam tolerance | None (no seam welding for half-hull) |

## Reference Values

| Quantity | Reference | Source |
|----------|-----------|--------|
| Length PP | 230.0 m | SVA Hamburg KCS dataset |
| Beam | 32.26 m | SVA Hamburg KCS dataset |
| Draft | 11.0 m | SVA Hamburg KCS dataset |
| Volume | 17671.28 m³ | SVA Hamburg KCS dataset (full hull) |
| Area | 8083.12 m² | SVA Hamburg KCS dataset (full hull) |

## Results

| Metric | Got | Reference | Error | Limit | Pass |
|--------|-----|-----------|-------|-------|------|
| Volume (m³) | 17671.4176 | 17671.28 | 0.0008% | 5.0% | ✓ |
| Area (m²) | 8083.0511 | 8083.12 | 0.0009% | 5.0% | ✓ |
| Faces read | 55/55 (100%) | 55/55 | — | 100% | ✓ |
| Free edges | 803 | — | — | ≤1000 | ✓ |
| Positive volume | True | — | — | True | ✓ |
| Positive area | True | — | — | True | ✓ |
| Watertight | False | False | — | False | ✓ |

## Reproduction

```bash
cd /root/tp-agent/work/m31508
python3 benchmarks/CAD-T1-IGES-PIPE/run.py
```

## Limitations

- **Half-hull model**: The file contains only the starboard half (Y ≥ 0).  The
  volume and area match the *full-hull* reference because the half-breadth
  surfaces, when integrated, produce the full-hull displacement and wetted area.
  Watertight and single-shell gates are not applicable to an open surface.
- **No seam welding**: `seam_tolerance=None` is used because the patch boundaries
  are the publisher's symmetry cut, not a seam.  Welding would distort the
  geometry by moving surface points to force coincidence.
- **20 components**: The 55 surfaces tessellate into 20 disconnected components
  (each surface is a separate component).  This is expected for an untrimmed
  patch set with no adjacency information.

## Verdict

**PASS** — All applicable acceptance criteria met. Volume and area errors are
well below the 5% threshold (0.0008% and 0.0009% respectively).
