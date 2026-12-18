# CAD-SINE-SPINDLE-VOLUME-LADDER

Sine-spindle body of revolution `r(x) = R*sin(pi*x/L)` (`L=2.0 m`, `R=1.0 m`):
mesh-integrated volume of the watertight triangle solid built by
`tensorcad.volume_xval.solid_of_revolution` vs the exact closed form
`V = pi*R^2*L/2 = pi` on the 3-rung ladder `[stations, segments] =
(16,32) -> (32,64) -> (64,128)`. The sine profile is transcendental, so the
azimuthal inscribed-polygon deficit is measured on a surface no
polynomial-radius case covers.

## Verdict (m33012, round 2): **PASS**

Round 1 (m33005) FAILed at mesh construction: the case **as specified** could
not be run because in floating point `r(L) = sin(pi) = 1.2246467991473532e-16
!= 0`, so the stern tip ring never collapsed to a pole and the solid was left
open (28 / 54 / 102 boundary edges at the three rungs, all at `x = L`). That
was a solver pole-handling robustness defect (the `r -> 0` tips only closed
when the tip radius was *exactly* zero), not an integration error — the m33005
snapped-tip diagnostic showed the integration machinery healthy (watertight,
all errors negative, monotonic, observed order 2.04, finest-rung abs rel error
1.29e-3 <= 0.02).

**m33012 fix:** `tensorcad.volume_xval.solid_of_revolution` now snaps tip radii
below a scale-relative pole tolerance (`pole_eps = 1e-12 * max(axis_height,
1.0)`, the same "a station is a point" rule `_breadth_tolerance` applies to the
half-breadth loft) to exactly `0` before meshing, so the transcendental tip
closes as a deduplicated apex. The volume change is O(1e-32) — a topology
repair, not a volume edit. The case **as specified** now runs and passes every
gate:

| rung | mesh volume (m^3) | rel err vs pi | abs rel err |
|---|---|---|---|
| 16x32 | 3.073020017438 | -2.18e-2 | 2.18e-2 |
| 32x64 | 3.125061736075 | -5.26e-3 | 5.26e-3 |
| 64x128 | 3.137541236090 | -1.29e-3 | 1.29e-3 |

All errors negative (inscribed), monotone decreasing, watertight at every rung,
finest-rung abs rel err 1.29e-3 <= 0.02, observed order ~2.0 (O(h^2)). The
`run.py` diagnostic is kept as a consistency check: the solver's internal pole
snap reproduces the m33005 caller-side snap bit-for-bit.

## Reproduce

```
python benchmarks/CAD-SINE-SPINDLE-VOLUME-LADDER/run.py --out runs/case_cad_sine_spindle_volume_ladder
```

Writes `results.json` + `convergence.png` to the output dir and `verdict.json`
here. Exits 0 on PASS, 1 on FAIL.

## Files

- `case.json` — machine-injected case spec (single source of truth)
- `run.py` — one-shot runner (raw case + pole-snap consistency check)
- `verdict.json` — committed verdict artifact
- `diagnose_boundary.py` — locates the boundary edges (all at x=L; m33005)
- `diagnose_snapped.py` — raw vs snapped ladder comparison (m33005)
