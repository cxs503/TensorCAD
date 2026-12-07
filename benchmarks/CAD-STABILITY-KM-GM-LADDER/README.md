# Benchmark CAD-STABILITY-KM-GM-LADDER

**Metacentric height (KM/GM) of box and hemisphere vs analytic closed forms: 3-rung resolution ladder**

## Case

Initial stability `KM = KB + BM` (`BM = I_T/∇`, waterplane second moment) is
integrated off the closed mesh (`tensorcad.stability.initial_stability`) for
three bodies and compared against analytic closed forms:

1. **Box** (10 × 2 × 0.8 m, `KG = 0.55 m`), an *exact* 12-triangle
   triangulation. The waterplane integration is exact arithmetic on the section
   it is given, so `GM = T/2 + B²/(12T) − KG = 4/15 = 0.266667 m` must be
   reproduced to round-off (worst rel err 2.2e-16, one ulp).
2. **Hemisphere** (R = 1 m, `n_lat = 32`, `n_lon = 64`), where `KB` (from the
   volume integration, `5R/8`) and `BM` (from the waterplane moment,
   `I/∇ = (πR⁴/4)/(2πR³/3) = 3R/8`) are computed by *different code paths* and
   must sum to `KM = R` — the transverse metacentre of a hemisphere sits at the
   centre of the sphere.
3. **Parametric sine-taper hull** (10 × 2 × 0.8 m, breadth taper
   `sin(πx/L)^0.7`, `KG = 0.6 m`) on a 3-rung grid ladder
   `[21×9, 41×13, 81×25]`. The analytic `I_T = (B³L/12)·taper_integral(3e)`
   (e = 0.7, so the Beta integral carries `3e = 2.1`) and `KB = 0.6T` give
   `GM = 0.315360 m`; the mesh must converge to it.

`GM` is the difference of two nearly equal numbers (`KM` and `KG`), so its
relative error is amplified by the `KM/GM` ratio — the case's distinct
error-analysis regime.

## Reference (provenance)

| quantity | value | source |
|---|---|---|
| `box_GM_T` | 0.266667 m | closed form `T/2 + B²/(12T) − KG` = 0.4 + 0.416667 − 0.55 = 4/15; `docs/stability.md` §The box (worst rel err 2.2e-16) |
| `hemisphere_KM_T` | 1.0 m | `KM = R` (KB = 5R/8 = 0.625, BM = 3R/8 = 0.375); `docs/stability.md` §The hemisphere (KM_T = 0.999699, −0.03 %) |
| `hull_GM_T_finest` | 0.315360 m | analytic `KM_T − KG` = 0.915360 − 0.6; `docs/stability.md` §The hull (GM_T = 0.3177 m at 81×25, +0.74 %) |

All three are independently re-derived in the harness closed form
(`REF_CONSISTENCY_TOL = 1e-4`): the box GM is `4/15` exactly, the hemisphere
KM is `R` exactly, and the hull GM follows from the Beta-integral `I_T` and
`KB = 0.6T`.

## Method

For each body the mesh is built (`box` / `hemisphere` / `generate_hull`) and
`initial_stability(mesh, kg=...)` integrates the waterplane section (Green's
theorem on the plane cut, exact for the polygonal waterplane) and the immersed
volume. Error measure: `rel_error = (got − ref)/ref`, `abs_rel_error = |rel_error|`.

Verdict is **PASS** iff (a) `abs_rel_error` for `box_GM_T`, `hemisphere_KM_T`
and `hull_GM_T_finest` (the finest rung, 81×25) is each ≤ the predeclared
`rel_tol = 0.02`, and (b) the hull ladder's `|GM error|` decreases rung-to-rung
(monotonic convergence).

## Run

```bash
python benchmarks/CAD-STABILITY-KM-GM-LADDER/run.py --out runs/case_cad_stability_km_gm
```

~6 s CPU (well under the 10-min local threshold; no cluster needed). Produces
`verdict.json` (PASS/FAIL + ref/got/rel_error tables) and
`runs/case_cad_stability_km_gm/result.json` + `results.json`.

## Result (2026-12-07, mission 30551)

**PASS** — box GM is exact (rel err 0.0), hemisphere KM at 32×64 is −0.030 %,
and the hull GM converges monotonically to the analytic closed form
(+3.47 % → +1.99 % → +0.74 % on the 3-rung ladder). Max abs rel error of
KM/GM at the finest rung = **0.74 %** ≤ 2 % bar.

| body | measured | reference | rel error |
|---|---|---|---|
| box `GM_T` | 0.266666667 m | 0.266667 m | 0.0 |
| hemisphere `KM_T` | 0.999699046 m | 1.0 m | −0.030 % |
| hull 21×9 `GM_T` | 0.326311 m | 0.315360 m | +3.47 % |
| hull 41×13 `GM_T` | 0.321623 m | 0.315360 m | +1.99 % |
| hull 81×25 `GM_T` | 0.317680 m | 0.315360 m | +0.74 % |

## Limitations

- `GM` here is the *solid* GM (no free-surface correction); a slack tank
  contributes `Σ(ρ·i_x)/Δ` which the caller must subtract.
- `KG` is an input (a loading condition), not a property of the shape.
- The coarse hull rung (21×9) sits at +3.47 %, outside the 3 % band — a design
  that needs `GM` to 3 % near `KG → KM` should be run on the fine grid.
- No large-angle stability: `GM` is the slope of `GZ(φ)` at `φ = 0`.
