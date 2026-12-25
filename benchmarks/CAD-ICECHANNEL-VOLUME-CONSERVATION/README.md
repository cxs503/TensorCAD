# CAD-ICECHANNEL-VOLUME-CONSERVATION

**Status: PASS** (mission m35147, round 3; all numbers below are injected from `verdict.json` / `results.json` — zero hand-transcription)

## 1. Case (physical background / geometry / parameters)

The mitered ice-channel corridor solid (great-circle centreline, walls offset
width/2 and mitered at turns), built as a 3-D closed triangle mesh, must have a
signed mesh volume that conserves with the 2-D plan (polygon-area x depth)
volume to machine precision. The two are **independent integration paths**
(3-D divergence theorem vs 2-D planar quadrature); their agreement is a
conservation invariant of the corridor builder
(`tensorcad/icechannel.py::build_channel_mesh`).

| parameter | value | unit |
|---|---|---|
| route | DE_LONG_PEVEK_ROUTE (default) | — |
| width | 250.0 | m |
| depth | 11.0 | m |
| great-circle centreline length | 1061.791177 | km |
| plan (projected) polyline length | 1,062,039.030 | m |
| mesh | 32 vertices / 60 triangles | — |

## 2. Method & implementation

Three volume routes over the same corridor:

1. **3-D mesh route** — divergence theorem over the closed triangle mesh
   (`tensorcad.mesh.total_signed_volume`, origin-based tetrahedral sum).
2. **2-D plan route A (closed form)** — mitered plan formula
   `plan_length x width x depth`.
3. **2-D plan route B (quadrature)** — shoelace formula over the corridor
   polygon (left wall forward + right wall reversed) x depth.

The case reference is the 2-D plan integration declared in `case.json`
(`volume_from_plan_m3`); the 3-D mesh volume is the measurement. Gates
(predeclared in `spec.json` before this round's numbers were computed):
mesh-vs-plan rel err <= 1e-06, plan-route agreement <= 1e-9, watertight
topology (Euler chi = 2, no open/non-manifold edges, no winding conflicts),
rigid-motion invariance <= 1e-9, falsification control (1 % vertex perturbation
must move the volume by > 1e-06).

Toolchain: `tensorcad.icechannel` (geometry), `tensorcad.mesh` (integration),
`tensorcad.geometry_audit` (topology audit), matplotlib (figures).

## 3. Results (ref vs got)

| quantity | ref (m^3) | got (m^3) | abs rel error | within rel_tol 1e-06 |
|---|---|---|---|---|
| 2-D plan volume (case reference, formula route) | 2,920,607,332.310435 | 2,920,607,332.310435 | 0.0 (identity) | — |
| 2-D plan volume (shoelace quadrature route) | 2,920,607,332.310435 | 2,920,607,332.310299 | 4.637e-14 | yes (bar 1e-9) |
| **3-D mesh volume (divergence theorem)** | 2,920,607,332.310435 | **2,920,607,332.311238** | **3.213e-13** | **yes** |

Verdict: **PASS** — mesh volume conserves with the 2-D plan
volume to 3.21e-13 relative error.

Acceptance criteria (from `verdict.json`):

| criterion | value | bar | state |
|---|---|---|---|
| `volume_within_tol` | 3.213e-13 | 1e-06 | PASS |
| `ref_check_ok` | 0.000e+00 | 1e-09 | PASS |
| `plan_route_agreement` | 4.637e-14 | 1e-09 | PASS |

**Error judgement vs the 3 % report bar: is the key quantity within 3 % of the
reference?** Yes — 3.21e-11 % , i.e. ~13 orders of magnitude below 3 % and
~6 orders below the predeclared 1e-06 bar.

## 4. Convergence / sensitivity (two independent axes)

**(a) Resolution ladder — the invariant is exact, not asymptotic.** Densifying
the route polyline (same path, more vertices) must leave the conservation error
at round-off for *every* k, while the volume itself converges as the polyline
smooths (geometric effect, separate axis):

| rung | route points | triangles | mesh volume (m^3) | plan volume (m^3) | rel conservation | within 1e-9 |
|---|---|---|---|---|---|---|
| k=1 | 8 | 60 | 2,920,607,332.311 | 2,920,607,332.310 | 3.21e-13 | yes |
| k=2 | 15 | 116 | 2,921,674,133.975 | 2,921,674,133.974 | 2.68e-13 | yes |
| k=4 | 29 | 228 | 2,921,940,927.646 | 2,921,940,927.645 | 5.78e-14 | yes |
| k=8 | 57 | 452 | 2,922,007,631.891 | 2,922,007,631.891 | 1.98e-13 | yes |
| k=16 | 113 | 900 | 2,922,024,308.317 | 2,922,024,308.315 | 6.25e-13 | yes |
| k=32 | 225 | 1796 | 2,922,028,477.447 | 2,922,028,477.447 | 1.88e-13 | yes |

**(b) Parameter sensitivity.** Conservation holds across widths/depths
(w=100/d=5: 5.95e-13; w=400/d=15.5: 1.55e-14; w=63.7/d=3.3: 2.29e-13 — from
`audit.json`), across a perturbed route (2.16e-13) and across a 90-degree-turn
route with an active miter cap (4.89e-15). Depth scaling is exactly linear
(V(11)/V(5) = 2.2000000000005455 vs 2.2, rel dev 2.5e-13).

## 5. Notes & limitations

- The corridor is a prism: the exact invariant (mesh volume = plan area x
  depth) holds because the builder emits vertical walls and flat caps from
  exact plan coordinates; any leak, winding flip or offset error shows up
  orders of magnitude above the 1e-6 bar (falsification control: 1 % vertex
  move -> 2.87e-04).
- Rigid-motion invariance is checked at 100-300 m offsets; very large
  translations lose digits through floating-point cancellation (~1e-7 at 1e6 m)
  — a property of the origin-based tetrahedral sum, not of the geometry.
- The azimuthal-equidistant projection keeps radial distances exact; the
  corridor width (250 m) is far below the projection scale, so width-direction
  distortion is second-order (~1.5e-9) and does not enter the invariant (both
  routes use the same projected plan).
- Single-run deterministic case (no RNG, no time stepping); repetitions = 1 is
  sufficient because the rung-to-rung spread observed across the ladder
  (5.8e-14 .. 6.3e-13) is the float-noise floor itself.

## 6. Failure modes & artifacts

- **Failure modes**: self-intersecting or too-sharp turns are rejected by the
  builder guards (`MIN_SEGMENT_KM`, miter-excursion limit); a non-watertight or
  inconsistently wound mesh fails the topology gate before the volume gate.
- **Regression tests**: `tests/test_icechannel_volume_conservation.py`
  (8 tests: conservation, plan-route agreement, watertightness, rigid-motion
  invariance, falsification, per-cell divergence re-integration, winding
  consistency, densification invariance).
- **Artifacts**: `runs/case_cad_icechannel_volume_conservation/` (`results.json`,
  `result.json` TensorBench schema v1.0.0, `figures/*.png`);
  `benchmarks/CAD-ICECHANNEL-VOLUME-CONSERVATION/` (`verdict.json`, `audit.json`,
  `spec.json`).
- **Reproduce**:
  `python3 benchmarks/CAD-ICECHANNEL-VOLUME-CONSERVATION/run.py --out runs/case_cad_icechannel_volume_conservation`
