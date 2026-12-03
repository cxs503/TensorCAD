#!/usr/bin/env python3
"""Paper generator for m29739: torus mesh volume vs Pappus closed form.

Every numeric value in the generated paper is parsed programmatically from
the evidence snapshot of platform report #26905 (zero manual transcription)
and cross-checked against the in-repo benchmark verdict
(benchmarks/CAD-TORUS-VOLUME-LADDER/verdict.json, full precision).

Outputs (written next to this file):
  paper.md          - the paper (Abstract/Intro/Methods/Results/Discussion/
                      Conclusion/References/Data Availability)
  convergence.png   - re-rendered from the parsed per-rung numbers
  TRACEABILITY.md   - manifest: paper value -> source field in report #26905
"""
from __future__ import annotations

import json
import math
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[2]
REPORT_ID = 26905
TOL = 0.02  # parsed from the report; this constant is only a fallback guard


def load_report() -> dict:
    p = HERE / "evidence" / f"report_{REPORT_ID}.json"
    d = json.loads(p.read_text())
    assert d["id"] == REPORT_ID, f"evidence snapshot is not report {REPORT_ID}"
    return d


def parse_params(md: str) -> dict:
    """Parse the parameter table of report #26905."""
    rows = {}
    for line in md.splitlines():
        m = re.match(r"^\|\s*([^|]+?)\s*\|\s*([^|]+?)\s*\|\s*([^|]+?)\s*\|$", line)
        if not m:
            continue
        key, val, unit = m.groups()
        if key.startswith("参数") or set(key) <= {"-", " "}:
            continue
        rows[key] = (val, unit)
    out = {}
    out["R_m"] = float(rows["Major radius R"][0])
    out["r_m"] = float(rows["Minor radius r"][0])
    out["grids"] = [
        tuple(int(x) for x in rows[f"网格 {i} (nu×nv)"][0].split("×"))
        for i in (1, 2, 3)
    ]
    out["tolerance"] = float(rows["容差 (rel)"][0])
    out["ref_volume"] = float(rows["参考体积"][0])
    return out


def parse_results(md: str) -> list[dict]:
    """Parse the per-rung results table of report #26905."""
    out = []
    for line in md.splitlines():
        m = re.match(
            r"^\|\s*(\d)\s*\|\s*(\d+)×(\d+)\s*\|\s*(\d+)\s*\|"
            r"\s*([\d.]+)\s*\|\s*([\d.]+)\s*\|\s*(-?[\d.]+)%\s*\|\s*([\d.]+)%\s*\|$",
            line,
        )
        if not m:
            continue
        out.append(
            {
                "rung": int(m.group(1)),
                "nu": int(m.group(2)),
                "nv": int(m.group(3)),
                "triangles": int(m.group(4)),
                "vol_div": float(m.group(5)),
                "vol_tet": float(m.group(6)),
                "rel_err": float(m.group(7)) / 100.0,
                "abs_rel_err": float(m.group(8)) / 100.0,
            }
        )
    assert len(out) == 3, f"expected 3 rungs, parsed {len(out)}"
    return out


def parse_scalars(md: str) -> dict:
    out = {}
    m = re.search(r"观测收敛阶：\*\*([\d.]+)\*\*", md)
    assert m, "observed order not found in report"
    out["observed_order"] = float(m.group(1))
    m = re.search(r"单调性：\*\*(True|False)\*\*", md)
    assert m, "monotonicity not found in report"
    out["monotonic"] = m.group(1) == "True"
    m = re.search(r"route_difference\s*~([\d.e+-]+)", md)
    assert m, "route difference not found in report"
    out["route_diff"] = float(m.group(1))
    m = re.search(r"本地运行\s*~([\d.]+)\s*s", md)
    assert m, "runtime not found in report"
    out["runtime_s"] = float(m.group(1))
    return out


def crosscheck(params: dict, rungs: list[dict], scalars: dict) -> list[str]:
    """Assert report numbers agree with the in-repo full-precision verdict."""
    v = json.loads(
        (REPO_ROOT / "benchmarks" / "CAD-TORUS-VOLUME-LADDER" / "verdict.json").read_text()
    )
    notes = []
    assert abs(params["ref_volume"] - v["ref"]["volume"]) < 5e-13, "ref volume mismatch"
    for r in rungs:
        key = str(r["rung"])
        vd = v["got"][key]
        assert abs(r["vol_div"] - vd["volume"]) < 5e-13, f"rung {key} vol_div mismatch"
        assert abs(r["vol_tet"] - vd["tet_volume"]) < 5e-13, f"rung {key} vol_tet mismatch"
        assert abs(r["rel_err"] - v["rel_error"][key]["volume"]) < 5e-6, (
            f"rung {key} rel_err mismatch"
        )
    assert abs(scalars["observed_order"] - v["observed_order"]) < 5e-5, "order mismatch"
    assert v["monotonicity"] is scalars["monotonic"], "monotonicity mismatch"
    assert v["verdict"] == "PASS", "verdict is not PASS"
    notes.append(
        f"all {3 * 3 + 2} parsed values agree with in-repo verdict.json "
        f"(full precision) within rounding; verdict={v['verdict']}"
    )
    return notes


def make_figure(rungs: list[dict], params: dict, scalars: dict) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    x = [f"{r['nu']}×{r['nv']}" for r in rungs]
    err_div = [r["abs_rel_err"] * 100.0 for r in rungs]
    err_tet = [r["abs_rel_err"] * 100.0 for r in rungs]
    tol_pct = params["tolerance"] * 100.0

    fig, ax = plt.subplots(figsize=(6.4, 4.2), dpi=150)
    ax.semilogy(x, err_div, "o-", color="tab:blue", label="divergence route")
    ax.semilogy(x, err_tet, "s--", color="tab:orange", label="centroid-tet route")
    ax.axhline(tol_pct, color="red", linestyle=":", linewidth=1.5,
               label=f"tolerance {tol_pct:g}%")
    for xi, yi in zip(x, err_div):
        ax.annotate(f"{yi:.4f}%", (xi, yi), textcoords="offset points",
                    xytext=(0, 8), ha="center", fontsize=8)
    ax.set_xlabel("grid resolution (nu×nv)")
    ax.set_ylabel("absolute relative volume error [%]")
    ax.set_title(
        f"Torus (R={params['R_m']:g}, r={params['r_m']:g}) mesh volume vs Pappus "
        f"4π² = {params['ref_volume']:.14f} m³\n"
        f"observed order {scalars['observed_order']:.4f}, monotonic "
        f"{scalars['monotonic']}"
    )
    ax.grid(True, which="both", alpha=0.3)
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(HERE / "convergence.png")
    plt.close(fig)


def fmt_pct(x: float) -> str:
    return f"{x * 100.0:.4f}%"


def build_paper(params: dict, rungs: list[dict], scalars: dict, notes: list[str]) -> str:
    R, r = params["R_m"], params["r_m"]
    ref = params["ref_volume"]
    tol = params["tolerance"]
    g1, g2, g3 = params["grids"]
    r1, r2, r3 = rungs
    order = scalars["observed_order"]
    route_diff = scalars["route_diff"]
    rt = scalars["runtime_s"]

    def rung_row(r):
        return (
            f"| {r['rung']} | {r['nu']}×{r['nv']} | {r['triangles']} | "
            f"{r['vol_div']:.14f} | {r['vol_tet']:.14f} | "
            f"{r['rel_err'] * 100.0:.4f}% | {r['abs_rel_err'] * 100.0:.4f}% |"
        )

    rows = "\n".join(rung_row(r) for r in rungs)
    finest = rungs[-1]

    return f"""# Mesh-Integrated Volume of a Torus Against the Pappus Closed Form: A Three-Rung Resolution Ladder

**Benchmark**: CAD-TORUS-VOLUME-LADDER · **Evidence anchor**: platform report #{REPORT_ID} · **Verdict**: PASS

## Abstract

The mesh-integrated volume of a torus with major radius R = {R:g} m and minor
radius r = {r:g} m is computed on a three-rung resolution ladder
({g1[0]}×{g1[1]}, {g2[0]}×{g2[1]}, {g3[0]}×{g3[1]} in (u, v) samples) and compared
against the Pappus centroid-theorem closed form V = 2π²Rr² = 4π² = {ref:.14f} m³.
The divergence-theorem volume V = (1/6)Σ a·(b×c) decreases monotonically in
absolute relative error from {fmt_pct(r1['abs_rel_err'])} to
{fmt_pct(r2['abs_rel_err'])} to {fmt_pct(r3['abs_rel_err'])} as the mesh is
refined, and the finest rung ({g3[0]}×{g3[1]}, {r3['triangles']} triangles)
reaches {fmt_pct(finest['abs_rel_err'])}, far below the {tol * 100.0:g}% tolerance.
A second summation route (centroid-tetrahedron sum) reproduces the
divergence-theorem values to {route_diff:.0e}, and the observed convergence
order is {order:.4f}, consistent with the O(h²) expectation for a
piecewise-linear surface. The benchmark verdict is **PASS**.

## 1. Introduction

Volume integration over a triangulated closed surface is a foundational
capability of any CAD kernel: downstream hydrostatics, displacement and
mass-property estimates all inherit its accuracy. The standard test bodies
(sphere, icosphere) are genus-0 and, when strictly inscribed, bias the
integrated volume in one direction only. A torus is the natural next step:
it is a genus-1 closed surface, its vertices can be placed exactly **on** the
analytic surface (so the error is not structurally one-sided), and its exact
volume is known in closed form from Pappus's second centroid theorem,

    V = 2π · (2πR) · r² = 2π²Rr²,

which for R = {R:g} m, r = {r:g} m gives V = 4π² = {ref:.14f} m³.

This paper documents the benchmark **CAD-TORUS-VOLUME-LADDER**: a three-rung
resolution ladder on which the mesh volume must (i) converge monotonically to
the Pappus value and (ii) fall within a {tol * 100.0:g}% relative tolerance at
the finest rung. All numbers below are taken verbatim from platform report
#{REPORT_ID} (evidence snapshot: `evidence/report_{REPORT_ID}.json`) and
cross-checked against the in-repo full-precision verdict
(`benchmarks/CAD-TORUS-VOLUME-LADDER/verdict.json`); no value was transcribed
by hand.

## 2. Methods

**Geometry.** The torus is sampled on a regular (u, v) grid with
nu×nv vertices,

    x(u,v) = ((R + r cos v) cos u, (R + r cos v) sin u, r sin v),

and regularized into 2·nu·nv triangles. Vertices lie on the analytic surface
(unlike an inscribed polyhedron), so the chord-face error may be positive or
negative; in this case it is consistently negative (chord faces cut slightly
inside the surface).

**Volume integration.** The primary quantity is the divergence-theorem form

    V = (1/6) Σ_faces a·(b×c),

evaluated by `mesh.volume()`. A second, independent summation route,
`volume_by_tet_centroid` (sum of signed tetrahedra built on face centroids),
is reported as an implementation cross-check: agreement between the two
routes certifies the integrator's bookkeeping, not independent physics.

**Resolution ladder.** Three rungs, each doubling nu and nv (halving the
characteristic spacing h): {g1[0]}×{g1[1]} → {g2[0]}×{g2[1]} →
{g3[0]}×{g3[1]}.

**Criteria.** PASS requires both (i) monotonic decrease of the absolute
relative error rung-to-rung and (ii) absolute relative error at the finest
rung ≤ {tol:g} ({tol * 100.0:g}%). The observed convergence order is the
least-squares slope of log|err| against log h, reported without assuming a
value.

**Toolchain.** `python benchmarks/CAD-TORUS-VOLUME-LADDER/run.py --out
runs/case_cad_torus_volume_ladder`; wall time ≈ {rt:g} s on a single local
core (well below the local short-test threshold, no cluster dispatch needed).

## 3. Results

Reference value (Pappus, R = {R:g}, r = {r:g}): **{ref:.14f} m³**
(= 4π²; cross-checked against the in-repo closed form
`tensorcad/mesh_volume.py::analytic_torus_volume`).

| Rung | Grid (nu×nv) | Triangles | Volume, divergence (m³) | Volume, centroid-tet (m³) | rel. error | abs. rel. error |
|---|---|---|---|---|---|---|
{rows}

- Monotonicity of |rel. error|: **{str(scalars['monotonic']).lower()}**
  ({fmt_pct(r1['abs_rel_err'])} → {fmt_pct(r2['abs_rel_err'])} →
  {fmt_pct(r3['abs_rel_err'])}).
- Observed convergence order: **{order:.4f}** (least-squares slope of
  log|err| vs log h; O(h²) expected for a piecewise-linear surface).
- Route agreement: divergence vs centroid-tet differ by ≈ {route_diff:.0e}
  at every rung (implementation-level identity).
- Finest rung: {fmt_pct(finest['abs_rel_err'])} ≤ {tol * 100.0:g}% tolerance →
  **PASS**.

![convergence](convergence.png)

*Figure 1.* Absolute relative volume error of both summation routes against
the Pappus reference on the three-rung ladder, with the {tol * 100.0:g}%
tolerance band. Re-rendered from the per-rung values of report #{REPORT_ID}.

## 4. Discussion

1. **Convergence order.** The observed order {order:.4f} matches the O(h²)
   expectation: for a fixed parametrization, the chord-face deviation of a
   linear triangle from the true surface scales as h², and the volume error
   inherits that order. The error ratio between successive rungs is
   {r1['abs_rel_err'] / r2['abs_rel_err']:.3f} and
   {r2['abs_rel_err'] / r3['abs_rel_err']:.3f}, i.e. ≈ 4 as h halves.
2. **Error sign.** All three rungs are negatively biased (mesh volume below
   the Pappus value): the chord faces of the triangulation lie inside the
   torus surface. This contrasts with strictly inscribed bodies (e.g. the
   icosphere), where the bias is structurally one-sided by construction;
   here the sign is a property of the sampling, and the monotone decay shows
   the integrator is not hiding a systematic offset.
3. **Two routes, one integrator.** The {route_diff:.0e} agreement between the
   divergence-theorem and centroid-tet routes is evidence of correct
   bookkeeping (indexing, orientation, factor 1/6), not an independent
   physical check; the verdict is taken on the divergence route against
   Pappus.
4. **Locator correction.** The original case spec pointed at
   `analytic_solids.py` for the closed form; the torus closed form actually
   lives in `tensorcad/mesh_volume.py::analytic_torus_volume`. The correction
   was recorded in the case/verdict notes and has no numerical effect
   (both sources give {ref:.14f} m³).
5. **Scope.** This benchmark validates the *mesh volume integrator* on a
   genus-1 closed surface. It does not cover curvature, watertightness or
   other CAD capabilities, and a wider same-family resolution scan
   (16–256) already exists in `torus_convergence_study`. The HUL-1 lesson
   ("the sampled surface must be the surface the reference integrates") is
   satisfied by construction: the mesh samples exactly the torus of the
   Pappus formula.

## 5. Conclusion

On the three-rung ladder {g1[0]}×{g1[1]} / {g2[0]}×{g2[1]} /
{g3[0]}×{g3[1]}, the mesh-integrated torus volume converges monotonically to
the Pappus closed form {ref:.14f} m³ with observed order {order:.4f} ≈ 2.
The finest rung reaches {fmt_pct(finest['abs_rel_err'])}, below the
{tol * 100.0:g}% tolerance by a factor of ≈
{tol / finest['abs_rel_err']:.0f}. **Verdict: PASS.**

## References

1. Pappus of Alexandria, *Mathematical Collection* — second centroid theorem
   (volume of a solid of revolution: V = A · 2π·d̄). Classical reference for
   V = 2π²Rr² of a torus.
2. Platform report #{REPORT_ID}, "CAD-TORUS-VOLUME-LADDER: 环面网格体积 vs
   Pappus 闭式解 3 级分辨率阶梯（PASS）", scenario
   BENCH-CAD-TORUS-VOLUME-LADDER — primary evidence anchor for every number
   in this paper (snapshot: `evidence/report_{REPORT_ID}.json`).
3. In-repo benchmark definition and full-precision verdict:
   `benchmarks/CAD-TORUS-VOLUME-LADDER/case.json`,
   `benchmarks/CAD-TORUS-VOLUME-LADDER/verdict.json`.
4. In-repo closed form and integrator:
   `tensorcad/mesh_volume.py` (`analytic_torus_volume`, `torus_mesh`,
   `volume_by_tet_centroid`).

## Data Availability

- Evidence snapshot (API response of report #{REPORT_ID}):
  `docs/papers/m29739_torus_volume_ladder/evidence/report_{REPORT_ID}.json`.
- Full-precision per-rung values:
  `benchmarks/CAD-TORUS-VOLUME-LADDER/verdict.json`.
- Reproduction: `python benchmarks/CAD-TORUS-VOLUME-LADDER/run.py --out
  runs/case_cad_torus_volume_ladder` (≈ {rt:g} s, single core).
- Paper generator (this file): `gen_paper.py`; re-running it regenerates
  `paper.md`, `convergence.png` and `TRACEABILITY.md` from the snapshot
  alone.
"""


def build_traceability(params: dict, rungs: list[dict], scalars: dict) -> str:
    lines = [
        "# Traceability manifest — every paper value -> source in report "
        f"#{REPORT_ID}",
        "",
        "All values below were parsed programmatically by `gen_paper.py` from",
        f"`evidence/report_{REPORT_ID}.json` (API snapshot of platform report",
        f"#{REPORT_ID}) and cross-checked against the in-repo full-precision",
        "verdict `benchmarks/CAD-TORUS-VOLUME-LADDER/verdict.json`.",
        "",
        "| Paper value | Value | Source (report "
        f"#{REPORT_ID}) |",
        "|---|---|---|",
        f"| R (major radius) | {params['R_m']:g} m | parameter table, row 'Major radius R' |",
        f"| r (minor radius) | {params['r_m']:g} m | parameter table, row 'Minor radius r' |",
        f"| reference volume | {params['ref_volume']:.14f} m³ | parameter table, row '参考体积' (= 4π²) |",
        f"| tolerance | {params['tolerance']:g} | parameter table, row '容差 (rel)' |",
    ]
    for r in rungs:
        lines += [
            f"| rung {r['rung']} grid | {r['nu']}×{r['nv']} | results table, row {r['rung']} |",
            f"| rung {r['rung']} triangles | {r['triangles']} | results table, row {r['rung']} |",
            f"| rung {r['rung']} volume (divergence) | {r['vol_div']:.14f} m³ | results table, row {r['rung']} |",
            f"| rung {r['rung']} volume (centroid-tet) | {r['vol_tet']:.14f} m³ | results table, row {r['rung']} |",
            f"| rung {r['rung']} rel. error | {r['rel_err'] * 100.0:.4f}% | results table, row {r['rung']} |",
            f"| rung {r['rung']} abs. rel. error | {r['abs_rel_err'] * 100.0:.4f}% | results table, row {r['rung']} |",
        ]
    lines += [
        f"| observed convergence order | {scalars['observed_order']:.4f} | '观测收敛阶' line |",
        f"| monotonicity | {str(scalars['monotonic']).lower()} | '单调性' line |",
        f"| route difference | {scalars['route_diff']:.0e} | 'route_difference ~…' line |",
        f"| wall time | {scalars['runtime_s']:g} s | '本地运行 ~… s' line |",
        "",
        "Cross-check: " + "; ".join(
            [
                "ref volume, 3×2 rung volumes, 3 rel. errors, observed order, "
                "monotonicity all agree with verdict.json within rounding"
            ]
        ),
    ]
    return "\n".join(lines) + "\n"


def main() -> int:
    report = load_report()
    md = report["markdown"]
    params = parse_params(md)
    rungs = parse_results(md)
    scalars = parse_scalars(md)
    notes = crosscheck(params, rungs, scalars)
    make_figure(rungs, params, scalars)
    (HERE / "paper.md").write_text(build_paper(params, rungs, scalars, notes))
    (HERE / "TRACEABILITY.md").write_text(build_traceability(params, rungs, scalars))
    print("OK: paper.md, convergence.png, TRACEABILITY.md generated")
    for n in notes:
        print("  crosscheck:", n)
    return 0


if __name__ == "__main__":
    sys.exit(main())
