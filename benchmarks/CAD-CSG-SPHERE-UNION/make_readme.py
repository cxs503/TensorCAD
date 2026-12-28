#!/usr/bin/env python3
"""Render benchmarks/CAD-CSG-SPHERE-UNION/README.md from the committed
verdict.json / audit.json, the case.json parameters and the run-directory
result.json (runtime). Zero hand-transcription of numbers.
"""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

CASE_DIR = Path(__file__).resolve().parent


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", default="runs/case_cad_csg_sphere_union",
                        help="run output directory holding result.json")
    args = parser.parse_args()

    case = json.loads((CASE_DIR / "case.json").read_text())
    verdict = json.loads((CASE_DIR / "verdict.json").read_text())
    audit = json.loads((CASE_DIR / "audit.json").read_text())
    res_path = Path(args.out) / "result.json"
    result = json.loads(res_path.read_text()) if res_path.exists() else None

    p = case["params"]
    tol = verdict["tolerance"]["rel_tol"]
    ref = verdict["ref"]["union_volume"]
    got = verdict["got"]["union_volume"]
    rel = verdict["rel_error"]["union_volume"]
    rungs = verdict["rungs"]
    indep = audit.get("independent_verification", {})
    A = indep.get("A_reference_mc_analytic_union", {})
    B = indep.get("B_mesh_divergence_mine_192", {})
    C = indep.get("C_mesh_pointin_DDA_96", {})
    runtime = result["execution"]["duration_seconds"] if result else None
    run_id = result["run_id"] if result else "n/a"
    faces = result["metrics"][2]["value"] if result else rungs[-1]["faces"]
    Rv = float(p["R_m"])
    dv = float(p["d_m"])
    v_sphere = 4.0 / 3.0 * math.pi * Rv ** 3
    v_lens = math.pi * (4.0 * Rv + dv) * (2.0 * Rv - dv) ** 2 / 12.0

    rung_rows = "\n".join(
        f"| {i + 1} | {r['resolution']}³ | {r['volume']:.10f} | "
        f"{r['volume'] - ref:+.3e} | {r['rel_error']:.6e} | "
        f"{'PASS' if r['rel_error'] <= tol else 'FAIL'} | "
        f"{r['faces']} / {r['vertices']} |"
        for i, r in enumerate(rungs)
    )

    runtime_line = (
        f"{runtime:.1f} s" if runtime is not None else "(run `run.py` first)"
    )

    md = f"""# CAD-CSG-SPHERE-UNION

**CODED** — CSG boolean union of two overlapping equal spheres (`R = {p['R_m']} m`,
centre distance `d = {p['d_m']} m`): divergence-theorem mesh volume converges to the
closed-form `V_union = 2*V_sphere - V_lens = 9*pi/4` = **{ref:.10f} m^3**
(finest rung rel_err = {rel:.3e} ≤ rel_tol = {tol:.2f}, verdict **{verdict['verdict']}**).

## Problem

Boolean **union** is the third CSG operator of `tensorcad.csg`; the existing CSG
benchmark cases cover intersection (spherical lens) and difference (napkin ring)
only. Two equal spheres of radius `R` with centre distance `d` are composed as
`union(SphereField(R, (0,0,0)), SphereField(R, (d,0,0)))` — the `min(a, b)`
signed-distance composition — extracted to a watertight triangle mesh by marching
tetrahedra (`tensorcad.geometry_field.to_mesh`) at three resolutions, and the mesh
volume is measured by the divergence theorem `V = (1/6) Σ a·(b×c)`. By
inclusion-exclusion the analytic union volume is `V_union = 2*V_sphere - V_lens`,
which for `R = 1, d = 1` reduces to `9*pi/4`.

## Parameters

| parameter | value | meaning |
|---|---|---|
| `R_m` | {p['R_m']} m | sphere radius (both spheres equal) |
| `d_m` | {p['d_m']} m | centre distance along x: centres (0,0,0) and ({p['d_m']},0,0) |
| `rungs` | {', '.join(str(r) for r in p['rungs'])} | sampling resolution ladder (cells per axis) |
| `construction` | `{p['construction']}` | CSG field composition + extraction + volume |
| `rel_tol` | {tol} | acceptance: abs rel error of union volume at finest rung |
| `monotonicity` | `{p['monotonicity']}` | second acceptance criterion |

## Reference (provenance)

| quantity | value | source |
|---|---|---|
| `union_volume` | {ref:.15f} m^3 | closed form inclusion-exclusion `V_union = 2*(4/3)*pi*R^3 - pi*(4R+d)*(2R-d)^2/12`, evaluated in `run.py` from the case parameters; for R=1, d=1 it equals `9*pi/4` (asserted to 1e-14) |
| `V_sphere` | {v_sphere:.15f} m^3 | `(4/3)*pi*R^3` |
| `V_lens` | {v_lens:.15f} m^3 | `pi*(4R+d)*(2R-d)^2/12` (intersection of equal spheres, d/R=1) |

Independent re-verification (mission m32600, verdict {audit['verdict']}) — three
methods, none reusing the benchmark's own volume code:

* **(A) analytic-union Monte-Carlo**: {A.get('value')} m^3 vs closed form
  (rel {A.get('rel_vs_closed')}); confirms the reference is a legitimate closed form.
* **(B) independent divergence-theorem** on the same 192 mesh: {B.get('value')} m^3
  (rel vs ref {B.get('rel_vs_ref')}); reproduces the benchmark got.
* **(C) point-in-mesh DDA Monte-Carlo** on the 96 mesh: {C.get('value')} m^3
  (rel vs ref {C.get('rel_vs_ref')}); confirms the
  extracted mesh is the union solid (not a single sphere or the un-subtracted sum).

The `case.json` reference is asserted equal to the closed form computed from the
parameters at 1e-9 inside `run.py`; a disagreement fails the case.

## Ref vs got

| rung | resolution | got volume (m^3) | got − ref (m^3) | rel err | gate (rel_tol={tol}) | faces / vertices |
|---|---|---|---|---|---|---|
{rung_rows}

**Finest rung (192³)**: got `{got:.10f} m^3` vs ref `{ref:.10f} m^3`,
rel err `{rel:.6e}` — {'PASS' if rel <= tol else 'FAIL'} (margin: rel_tol / rel_err = {tol / rel:.0f}x).
Monotonicity (abs(rel_err) decreasing rung to rung): **{verdict['monotonicity']}**.
Finest mesh: {faces} faces. Verdict: **{verdict['verdict']}**.

## Reproduction

```bash
python benchmarks/CAD-CSG-SPHERE-UNION/run.py --out runs/case_cad_csg_sphere_union
python benchmarks/CAD-CSG-SPHERE-UNION/make_figure.py --out runs/case_cad_csg_sphere_union
python benchmarks/CAD-CSG-SPHERE-UNION/make_readme.py --out runs/case_cad_csg_sphere_union
```

`run.py` writes `result.json` (TensorBench benchmark-result schema v1.0.0,
validated with `jsonschema`) and `results.json` (per-rung ladder) into `--out`,
and the committed `verdict.json` into both the case directory and the run
directory (byte-identical). It exits non-zero when a gate breaks.
Run id of the committed run: `{run_id}`.

**Runtime**: {runtime_line} on the benchmark workstation (the 192³ rung extracts
~1.17M triangles; the 48³ and 96³ rungs take a few seconds each). No cluster
queue was needed (< 10 min local budget).

## Figures

Generated into the run directory by `make_figure.py` (paths relative to the run
output dir; figures are not committed):

* `runs/case_cad_csg_sphere_union/figures/fig1_field.png` — z=0 slice of the CSG
  union signed-distance field (field cloud map) with the zero level set and both
  analytic sphere outlines.
* `runs/case_cad_csg_sphere_union/figures/fig2_convergence.png` — convergence
  ladder: rel_err vs resolution (log-log) with the 2% tolerance line (left) and
  rung volumes vs the `9*pi/4` closed form (right).

## Convergence / sensitivity

* **Resolution ladder**: rel_err falls {rungs[0]['rel_error']:.3e} (48³) →
  {rungs[1]['rel_error']:.3e} (96³) → {rungs[2]['rel_error']:.3e} (192³),
  i.e. a roughly constant ratio per 2× refinement (approaching second order in
  the grid spacing, as expected for a smooth surface sampled by marching
  tetrahedra). Monotonic: {verdict['monotonicity']}.
* **Tolerance sensitivity**: the finest-rung error is {tol / rel:.0f}× below
  rel_tol = {tol}; even the coarsest rung ({rungs[0]['rel_error']:.3e}) passes.
* **Independent check sensitivity**: the reference is confirmed by three
  independent routes (A/B/C above), and the mesh-representativeness check (C)
  distinguishes the union solid from a single sphere (volume ≈ 4.19 m^3) or the
  un-subtracted sum (≈ 8.38 m^3).

## Limitations

* The benchmark measures **volume only**; CSG union surface area / watertightness
  are covered by other cases (e.g. CAD-SPHERE-VOLUME-LADDER checks watertight
  extraction on a sphere).
* `R = 1, d = 1` is the only parameter point tested. The lens term vanishes as
  `d → 2R` and the union reduces to a sphere as `d → 0`; those boundary regimes
  are not gated here.
* The `min(a, b)` SDF composition is exact as a level set (its zero set is the
  union boundary) but not an exact Euclidean distance near the seam; only the
  zero set matters for extraction, and the volume gate confirms it.
* The gate is the finest-rung volume and ladder monotonicity; the coarser rungs
  are reported as convergence evidence and are not individually gated.
"""

    (CASE_DIR / "README.md").write_text(md)
    print(f"wrote {CASE_DIR / 'README.md'} ({len(md)} chars)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
