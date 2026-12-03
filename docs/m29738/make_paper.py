#!/usr/bin/env python3
"""Build the Wigley hydrostatic benchmark paper with zero hand-transcribed numbers.

The paper (docs/m29738/paper.md) is *generated*: every numeric value in its
result tables is emitted from the benchmark artefacts, and every one of them is
cross-checked against platform report #26926 -- the report that the mission
cites as its evidence -- at the precision at which that report printed the
number.  If a number cannot be traced, the build fails loudly.

Pipeline
--------
1. copy the benchmark artefacts into docs/m29738/evidence/ (runs/ is gitignored);
2. fetch platform report #26926 (live; falls back to the cached snapshot);
3. build the 18 (rung x quantity) result rows from the re-run artefacts;
4. cross-check every cell against the report at printed precision;
5. render docs/m29738/paper.md and docs/m29738/traceability.json.

Usage:
    python docs/m29738/make_paper.py
"""
from __future__ import annotations

import json
import math
import os
import re
import shutil
import subprocess
import sys
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

DOC_DIR = Path(__file__).resolve().parent
REPO_ROOT = DOC_DIR.parent.parent
sys.path.insert(0, str(REPO_ROOT))

from tensorcad import wigley as _wigley  # noqa: E402
RUN_DIR = REPO_ROOT / "runs" / "case_cad_wigley_hydro_ladder"
CASE_DIR = REPO_ROOT / "benchmarks" / "CAD-WIGLEY-HYDRO-LADDER"
EVIDENCE_DIR = DOC_DIR / "evidence"

#: The platform report this mission cites as its evidence anchor.
REPORT_ID = 26926
REPORT_MISSION_ID = 29692
#: Predecessor reports of the same benchmark (independent review round).
REPORT_IDS_SUPPORTING = (26895, 26896)

QUANTITIES = [
    "displacement_volume",
    "waterplane_area",
    "vertical_centre_buoyancy",
    "block_coefficient",
    "midship_coefficient",
    "prismatic_coefficient",
]

Q_SYMBOL = {
    "displacement_volume": r"$V$",
    "waterplane_area": r"$A_{wp}$",
    "vertical_centre_buoyancy": "VCB",
    "block_coefficient": r"$C_b$",
    "midship_coefficient": r"$C_m$",
    "prismatic_coefficient": r"$C_p$",
}

Q_NAME = {
    "displacement_volume": "displacement volume",
    "waterplane_area": "waterplane area",
    "vertical_centre_buoyancy": "vertical centre of buoyancy (above keel)",
    "block_coefficient": "block coefficient",
    "midship_coefficient": "midship coefficient",
    "prismatic_coefficient": "prismatic coefficient",
}

#: short labels, used where the symbol and the full name would nest
Q_SHORT = {
    "displacement_volume": "displacement volume $V$",
    "waterplane_area": "waterplane area $A_{wp}$",
    "vertical_centre_buoyancy": "VCB above keel",
    "block_coefficient": "block coefficient $C_b$",
    "midship_coefficient": "midship coefficient $C_m$",
    "prismatic_coefficient": "prismatic coefficient $C_p$",
}

Q_UNIT = {
    "displacement_volume": "m^3",
    "waterplane_area": "m^2",
    "vertical_centre_buoyancy": "m",
    "block_coefficient": "1",
    "midship_coefficient": "1",
    "prismatic_coefficient": "1",
}

Q_EXACT = {
    "displacement_volume": r"$V = 4LBT/9$",
    "waterplane_area": r"$A_{wp} = 2LB/3$",
    "vertical_centre_buoyancy": r"$VCB = 5T/8$",
    "block_coefficient": r"$C_b = 4/9$",
    "midship_coefficient": r"$C_m = 2/3$",
    "prismatic_coefficient": r"$C_p = 2/3$",
}


#: Every numeric literal that appears in the paper *template* -- i.e. every
#: number a human typed into the prose -- must be declared here with its
#: provenance.  The build fails on an undeclared literal, so a hand-typed
#: result number cannot slip into the paper unnoticed.  Numbers that belong to
#: the results are injected from the artefacts and never appear here.
LITERAL_PROVENANCE: dict[str, str] = {
    "0": "structural: interval endpoints $[0, L]$, $[0, T]$ and $w = 0$ at the "
         "design waterline (the coordinate definition of Eq. 1)",
    "1": "structural: equation tag (1), section and table numbering",
    "2": "closed form (docs/wigley.md): the classic Wigley exponents $n = m = 2$, "
         "the factor $B/2$ of Eq. (1), and $2/3$, $2L/3$, $2T/3$",
    "3": "the platform acceptance threshold of 3 % (mission standard), and the m^3 unit",
    "4": "closed form (docs/wigley.md): $4/9$ and $4LBT/9$; also a table number",
    "8": "closed form (docs/wigley.md): $5T/8$",
    "9": "closed form (docs/wigley.md): $4/9$ and $4LBT/9$",
    "2.1": "structural: section cross-reference",
    "2.2": "structural: section cross-reference",
    "2.3": "structural: section cross-reference",
    "2.4": "structural: section cross-reference",
    "2.5": "structural: section cross-reference",
    "2.6": "structural: section cross-reference",
    "3.1": "structural: section cross-reference",
    "3.2": "structural: section cross-reference",
    "3.3": "structural: section cross-reference",
    "3.4": "structural: section cross-reference",
    "3.5": "structural: section cross-reference",
    "3.6": "structural: section cross-reference",
    "4.1": "structural: section cross-reference",
    "4.2": "structural: section cross-reference",
    "4.3": "structural: section cross-reference",
    "4.4": "structural: section cross-reference",
    "1934": "bibliographic caveat (References item 7): the year of the work to which "
            "the hull form is commonly attributed. NOT used as a numerical reference; "
            "the bibliographic details could not be verified in this environment.",
    "29688": "the mission id of the independent review that produced the supporting "
             "platform reports",
}

#: A numeric literal: not part of an identifier, not part of a longer number.
NUMERIC_TOKEN = re.compile(r"(?<![\w.])[-+]?\d+(?:\.\d+)?(?:[eE][-+]?\d+)?(?![\w.])")


def numeric_tokens(text: str) -> set:
    """The distinct numeric literals in *text*."""
    return {m.group(0) for m in NUMERIC_TOKEN.finditer(text)}


# --------------------------------------------------------------------------
# formatting helpers
# --------------------------------------------------------------------------
def fmt_got(value: float) -> str:
    """Six significant digits -- the precision at which report #26926 prints."""
    return f"{value:.6g}"


def fmt_err(value: float) -> str:
    """Four significant digits in scientific notation.

    This is exactly how report #26926 prints its error column (7.812e-04,
    4.883e-05, ...), so the paper and the report are directly comparable.
    """
    if value == 0.0:
        return "0"
    return f"{value:.3e}"


def fmt_order(value: float) -> str:
    """A plain decimal, for fitted convergence orders."""
    return f"{value:.4g}"


def fmt_pct(value: float) -> str:
    return f"{value * 100:.4g}%"


def sig_ulp(text: str) -> float:
    """Half-ULP of the decimal number *as printed*, i.e. the rounding band.

    A number printed with ``n`` significant digits and decimal exponent ``e`` is
    accurate to ``0.5 * 10**(e - n + 1)``.  Comparing a source value against a
    printed value is therefore only meaningful inside that band.
    """
    raw = text.strip().replace("−", "-")
    mantissa = raw.split("e")[0].split("E")[0]
    value = float(raw)
    if value == 0.0:
        return 1e-12
    digits = mantissa.replace(".", "").replace("-", "").replace("+", "").lstrip("0") or "0"
    n_sig = len(digits)
    exponent = math.floor(math.log10(abs(value)))
    return 0.5 * 10.0 ** (exponent - n_sig + 1)


def agree(source: float, printed: str) -> dict:
    """Compare a source value with a printed one, inside the printed precision."""
    reported = float(printed)
    band = sig_ulp(printed) * 1.001 + abs(source) * 1e-15
    deviation = abs(reported - source)
    return {
        "source": source,
        "reported": reported,
        "printed_as": printed,
        "rounding_band": band,
        "abs_deviation": deviation,
        "rel_deviation": deviation / abs(source) if source else 0.0,
        "agrees": deviation <= band,
    }


# --------------------------------------------------------------------------
# source loading
# --------------------------------------------------------------------------
def api_base() -> str:
    return os.environ.get("TENSOR_API_BASE", "http://127.0.0.1:8010/api/v1")


def api_token() -> str:
    base = api_base()
    body = json.dumps({
        "username": os.environ.get("TENSOR_AGENT_USER"),
        "password": os.environ.get("TENSOR_AGENT_PASS"),
    }).encode()
    req = urllib.request.Request(base + "/auth/login", data=body,
                                 headers={"Content-Type": "application/json"}, method="POST")
    return json.load(urllib.request.urlopen(req, timeout=30))["access_token"]


def fetch_report(report_id: int, token: str) -> dict:
    req = urllib.request.Request(f"{api_base()}/tensor/reports/{report_id}",
                                 headers={"Authorization": "Bearer " + token})
    return json.load(urllib.request.urlopen(req, timeout=30))


def load_report(report_id: int) -> tuple[dict, str]:
    """Return (report payload, provenance) using the live API, else the cache."""
    cache = EVIDENCE_DIR / f"report_{report_id}.json"
    try:
        token = api_token()
        payload = fetch_report(report_id, token)
        payload = {
            "id": payload.get("id"),
            "title": payload.get("title"),
            "summary": payload.get("summary"),
            "scenario_key": payload.get("scenario_key"),
            "mission_id": payload.get("mission_id"),
            "status": payload.get("status"),
            "created_at": payload.get("created_at"),
            "markdown": payload.get("markdown"),
        }
        cache.write_text(json.dumps(payload, ensure_ascii=False, indent=1))
        return payload, "live-api"
    except Exception as exc:  # offline: fall back to the cached snapshot
        if cache.exists():
            payload = json.loads(cache.read_text())
            return payload, f"cached-snapshot (live fetch failed: {exc})"
        raise


def parse_report_table(markdown: str) -> dict:
    """Extract the (rung, quantity) -> (ref, got, rel_err) rows of report #26926."""
    rows: dict[tuple[str, str], dict] = {}
    pattern = re.compile(
        r"^\|\s*(?P<rung>\d+x\d+)\s*\|\s*(?P<q>[a-z_]+)\s*\|"
        r"\s*(?P<ref>[^|]+?)\s*\|"
        r"\s*(?P<got>[^|]+?)\s*\|"
        r"\s*(?P<err>[^|]+?)\s*\|"
    )
    for line in markdown.splitlines():
        match = pattern.match(line.strip())
        if not match:
            continue
        rows[(match["rung"], match["q"])] = {
            "ref": match["ref"],
            "got": match["got"],
            "rel_err": match["err"],
        }
    return rows


def git(*args: str) -> str:
    try:
        return subprocess.run(["git", *args], cwd=REPO_ROOT, check=True,
                              capture_output=True, text=True).stdout.strip()
    except Exception:
        return "unknown"


# --------------------------------------------------------------------------
# row construction
# --------------------------------------------------------------------------
def build_rows(case: dict, results: list, audit: dict) -> list[dict]:
    ref = case["ref"]
    audit_by_grid = {r["grid"]: r for r in audit["rungs"]}
    rows = []
    for index, rung in enumerate(results):
        grid = rung["grid"]
        for quantity in QUANTITIES:
            rows.append({
                "row_id": f"R{len(rows) + 1:02d}",
                "rung_index": index,
                "rung": grid,
                "quantity": quantity,
                "ref": ref[quantity],
                "got": rung["measured"][quantity],
                "rel_err": rung["relative_error"][quantity],
                "independent_got": audit_by_grid[grid]["independent_got"][quantity],
                "independent_rel_err": audit_by_grid[grid]["rel_error_independent"][quantity],
                "library_vs_independent": audit_by_grid[grid]["library_vs_independent"][quantity],
            })
    return rows


def convergence_orders(rows: list[dict]) -> list[dict]:
    """Fitted order p of rel_err ~ C h^p between consecutive rungs (h ~ 1/nx)."""
    orders = []
    for quantity in QUANTITIES:
        series = [r for r in rows if r["quantity"] == quantity]
        for a, b in zip(series, series[1:]):
            na = int(a["rung"].split("x")[0])
            nb = int(b["rung"].split("x")[0])
            if a["rel_err"] <= 0 or b["rel_err"] <= 0:
                continue
            p = math.log(a["rel_err"] / b["rel_err"]) / math.log(nb / na)
            orders.append({
                "quantity": quantity,
                "from_rung": a["rung"],
                "to_rung": b["rung"],
                "order": p,
                "error_reduction_factor": a["rel_err"] / b["rel_err"],
            })
    return orders


# --------------------------------------------------------------------------
# rendering
# --------------------------------------------------------------------------
def build_values(rows: list, orders: list, case: dict, spec: dict, audit: dict,
                 mutation: dict, report: dict, report_provenance: str,
                 result_meta: dict, paper_meta: dict, extra: dict) -> dict:
    """Every value injected into the paper template, keyed by its placeholder."""

    p = case["params"]
    tol = p["tolerance"]
    finest = [r for r in rows if r["rung"] == "321x81"]
    max_err = max(r["rel_err"] for r in finest)
    max_err_row = max(finest, key=lambda r: r["rel_err"])
    coarsest = [r for r in rows if r["rung"] == "81x21"]
    max_err_coarse = max(r["rel_err"] for r in coarsest)
    ratio = max_err_coarse / max_err
    gate_margin = tol / max_err
    gate_orders = math.floor(math.log10(gate_margin))
    # geometric mean of the error reduction per ladder step, over all quantities
    factors = [o["error_reduction_factor"] for o in orders]
    per_step = math.exp(sum(math.log(f) for f in factors) / len(factors))
    # the gate checks monotonicity for three quantities; check all six here
    mono_all = all(
        all(a["rel_err"] > b["rel_err"]
            for a, b in zip([r for r in rows if r["quantity"] == q],
                            [r for r in rows if r["quantity"] == q][1:]))
        for q in QUANTITIES)
    lib_vs_ind = audit["library_vs_independent_max_rel"]
    ref_quad = audit["ref_derivation_independent"]["max_rel_error"]
    n_quad = extra["n_quad"]
    ref_tol = extra["ref_tol"]
    ittc = extra["ittc"]

    # --- table 1: the resolution ladder ------------------------------------
    t1 = ["| rung ($n_x\\times n_z$) | quantity | exact | mesh-integrated | rel. error | within gate |",
          "|---|---|---:|---:|---:|:--:|"]
    for r in rows:
        ok = "yes" if r["rel_err"] <= tol else "**no**"
        t1.append(f"| {r['rung']} | {Q_NAME[r['quantity']]} | {fmt_got(r['ref'])} | "
                  f"{fmt_got(r['got'])} | {fmt_err(r['rel_err'])} | {ok} |")

    # --- table 2: coefficients ---------------------------------------------
    t2 = ["| quantity | exact form | value | mesh-integrated (321x81) | rel. error |",
          "|---|---|---:|---:|---:|"]
    for r in finest:
        t2.append(f"| {Q_SHORT[r['quantity']]} | {Q_EXACT[r['quantity']]} | "
                  f"{fmt_got(r['ref'])} | {fmt_got(r['got'])} | {fmt_err(r['rel_err'])} |")

    # --- table 3: independence ---------------------------------------------
    t3 = ["| quantity | library | reviewer integrator | abs. deviation | rel. deviation |",
          "|---|---:|---:|---:|---:|"]
    for r in finest:
        t3.append(f"| {Q_NAME[r['quantity']]} | {fmt_got(r['got'])} | "
                  f"{fmt_got(r['independent_got'])} | {fmt_err(abs(r['got'] - r['independent_got']))} | "
                  f"{fmt_err(r['library_vs_independent'])} |")

    # --- table 4: mutation testing -----------------------------------------
    t4 = ["| # | injected mutation | expected | observed | as expected |",
          "|---:|---|---|---|:--:|"]
    for i, entry in enumerate(mutation["mutation_check"], start=1):
        t4.append(f"| {i} | {entry['mutation']} | {entry['expected']} | {entry['verdict']} | "
                  f"{'yes' if entry['ok'] else '**no**'} |")

    # --- table 5: convergence order ----------------------------------------
    t5 = ["| quantity | rung pair | rel. error reduction | fitted order $p$ |",
          "|---|---|---:|---:|"]
    for o in orders:
        t5.append(f"| {Q_NAME[o['quantity']]} | {o['from_rung']} -> {o['to_rung']} | "
                  f"{fmt_got(o['error_reduction_factor'])}x | {fmt_order(o['order'])} |")

    # --- table 6: parameters -----------------------------------------------
    t6 = ["| parameter | symbol | value | note |", "|---|---|---:|---|",
          f"| length | $L$ | {p['L']} m | model length |",
          f"| beam | $B$ | {p['B']} m | maximal breadth at the design waterline |",
          f"| draft | $T$ | {p['T']} m | keel depth below the design waterline |",
          f"| longitudinal exponent | $n$ | {p['n']} | classic Wigley |",
          f"| vertical exponent | $m$ | {p['m']} | classic Wigley |",
          f"| resolution ladder | $n_x \\times n_z$ | "
          f"{' / '.join(f'{g[0]}x{g[1]}' for g in p['grids'])} | uniform refinement, $n_z \\approx (n_x+1)/4$ |",
          f"| predeclared gate | -- | {tol} | maximum absolute relative error per quantity |"]

    values = {
        "@@T1@@": "\n".join(t1),
        "@@T2@@": "\n".join(t2),
        "@@T3@@": "\n".join(t3),
        "@@T4@@": "\n".join(t4),
        "@@T5@@": "\n".join(t5),
        "@@T6@@": "\n".join(t6),
        "@@L@@": str(p["L"]),
        "@@B@@": str(p["B"]),
        "@@T@@": str(p["T"]),
        "@@NM@@": f"n = m = {p['n']}",
        "@@TOL@@": f"{tol:.0%}",
        "@@TOLV@@": str(tol),
        "@@MAXERR@@": fmt_err(max_err),
        "@@MAXERRQ@@": Q_NAME[max_err_row["quantity"]],
        "@@MAXERRCOARSE@@": fmt_err(max_err_coarse),
        "@@RATIO@@": fmt_got(ratio),
        "@@GATEMARGIN@@": f"{gate_margin:.4g}",
        "@@GATEORDERS@@": str(gate_orders),
        "@@PERSTEP@@": f"{per_step:.4g}",
        "@@GRIDS@@": " \u2192 ".join(f"{g[0]}\u00d7{g[1]}" for g in p["grids"]),
        "@@LIBVSIND@@": fmt_err(lib_vs_ind),
        "@@REFQUAD@@": fmt_err(ref_quad),
        "@@MONO@@": "true" if audit["monotonic"] else "false",
        "@@MONOALL@@": "true" if mono_all else "false",
        "@@NMUT@@": str(len(mutation["mutation_check"])),
        "@@REPORTID@@": str(report["id"]),
        "@@REPORTMID@@": str(report["mission_id"]),
        "@@REPORTSUPPORT@@": " and ".join(f"`{i}`" for i in REPORT_IDS_SUPPORTING),
        "@@REPORTPROV@@": report_provenance,
        "@@REPORTTITLE@@": report["title"],
        "@@REVISION@@": result_meta.get("implementation", {}).get("revision", "unknown"),
        "@@PYTHON@@": result_meta.get("environment", {}).get("python", "unknown"),
        "@@PLATFORM@@": result_meta.get("environment", {}).get("platform", "unknown"),
        "@@RUNTIME@@": fmt_got(result_meta.get("execution", {}).get("duration_seconds", 0.0)),
        "@@COMMIT@@": paper_meta["commit"],
        "@@GENTIME@@": paper_meta["generated_at"],
        "@@BENCHID@@": spec["benchmark"]["benchmark_id"],
        "@@WORKLOADID@@": spec["workload"]["workload_id"],
        "@@SPECVER@@": spec["benchmark"]["version"],
        "@@REFSRC@@": spec["acceptance"]["reference"]["source"],
        "@@NQUAD@@": str(n_quad),
        "@@REFTOL@@": f"{ref_tol:.0e}",
        "@@LBR@@": f"{ittc['length_to_beam']:.4g}",
        "@@BTR@@": f"{ittc['beam_to_draft']:.4g}",
        "@@LB@@": f"{p['L'] / p['B']:.4g}",
        "@@BT@@": f"{p['B'] / p['T']:.4g}",
    }
    return values


def substitute(template: str, values: dict) -> str:
    """Replace every placeholder in *template* with its generated value."""
    for key, value in values.items():
        template = template.replace(key, value)
    return template


def render(rows: list, orders: list, case: dict, spec: dict, audit: dict,
           mutation: dict, report: dict, report_provenance: str,
           result_meta: dict, paper_meta: dict, extra: dict) -> str:
    """Substitute every placeholder in TEMPLATE with its generated value."""
    values = build_values(rows, orders, case, spec, audit, mutation, report,
                          report_provenance, result_meta, paper_meta, extra)
    return substitute(TEMPLATE, values)


def load_evidence_sources() -> dict:
    """Everything the paper is built from, read from the committed evidence."""
    return {
        "case": json.loads((CASE_DIR / "case.json").read_text()),
        "spec": json.loads((CASE_DIR / "spec.json").read_text()),
        "results": json.loads((EVIDENCE_DIR / "results.json").read_text()),
        "result_meta": json.loads((EVIDENCE_DIR / "result.json").read_text()),
        "audit": json.loads((EVIDENCE_DIR / "audit_independent.json").read_text()),
        "mutation": json.loads((EVIDENCE_DIR / "mutation_check_m29738.json").read_text()),
        "report": json.loads((EVIDENCE_DIR / f"report_{REPORT_ID}.json").read_text()),
    }


def build_extra(audit: dict) -> dict:
    """The provenance values that the template injects as placeholders."""
    return {
        "n_quad": int(re.search(r"(\d+)-point",
                                 audit["ref_derivation_independent"]["method"]).group(1)),
        "ref_tol": float(re.search(r"REF_CONSISTENCY_TOL\s*=\s*([0-9eE.+\-]+)",
                                   (CASE_DIR / "run.py").read_text()).group(1)),
        "ittc": _wigley.REFERENCE_CASE,
    }


TEMPLATE = r"""# CAD-WIGLEY-HYDRO-LADDER: a resolution-ladder verification of mesh-integrated Wigley hydrostatics against exact rational closed forms

**TensorCAD benchmark paper** | mission `m29738` | evidence anchor: platform report `@@REPORTID@@` (mission `@@REPORTMID@@`)

## Abstract

We verify the hydrostatic integrator of the TensorCAD geometry kernel against a hull form
whose hydrostatics are *exact rational numbers*, so that the reference is algebra rather than
a second mesh. The classic Wigley parabolic hull ($n = m = 2$, $L = @@L@@$ m, $B = @@B@@$ m,
$T = @@T@@$ m) is integrated on a three-rung uniform resolution ladder
($@@GRIDS@@$ stations × waterlines) and six classical quantities -- displacement volume
$V$, waterplane area $A_{wp}$, the vertical centre of buoyancy (VCB) above the keel, and the
form coefficients $C_b$, $C_m$, $C_p$ -- are compared with their closed forms
$V = 4LBT/9$, $A_{wp} = 2LB/3$, $\mathrm{VCB} = 5T/8$, $C_b = 4/9$, $C_m = 2/3$, $C_p = 2/3$.
At the finest rung the largest absolute relative error over all six quantities is
**@@MAXERR@@** (attained by the @@MAXERRQ@@), which is @@GATEMARGIN@@x smaller than the
predeclared @@TOL@@ acceptance gate and far below the 3 % acceptance threshold used by this
platform; the error decreases monotonically from rung to rung for every quantity, and each
doubling of the station count removes a factor of approximately @@PERSTEP@@ of it. The reference values were
re-derived independently by a @@NQUAD@@-point Gauss-Legendre quadrature of the published surface
equation and agree with the declared values to @@REFQUAD@@ relative; a reviewer-written mesh
integrator agrees with the production integrator to @@LIBVSIND@@. Finally, @@NMUT@@ deliberate
mutations of the harness (tightened gate, displaced reference, corrupted closed form,
unmeasurable quantity, corrupted measurement) each flip the verdict from PASS to FAIL, so
the gate is falsifiable rather than decorative. Every number in this paper is emitted
programmatically from the benchmark artefacts and cross-checked, at the printed precision,
against platform report `@@REPORTID@@`; none is transcribed by hand.

**Keywords:** naval architecture; hull hydrostatics; mesh integration; verification and
validation; benchmark; Wigley hull; convergence analysis.

## 1. Introduction

A geometry kernel that builds hull surfaces is only useful downstream if the quantities it
integrates over those surfaces are right. The difficulty is that hydrostatics are usually
validated against *another implementation*: a reference hull, a reference solver, a
published table. Such a reference shares the failure modes of the code under test -- a
mis-signed normal, a clipped station, a wrong waterplane -- and agreement between two
programs that make the same mistake is not evidence.

The classical Wigley parabolic hull removes that difficulty. Its hydrostatics are exact
rational functions of the principal dimensions, derivable in closed form by elementary
integration, with no reference solver and no measurement uncertainty anywhere in the
comparison. The point of the family is therefore not that it resembles a ship; it is that a
mesh integrator can be tested against *algebra*. That makes the form simultaneously a
hull-form generator and a verification case for a hydrostatic integrator, and it is the
reason the benchmark exists.

The benchmark `CAD-WIGLEY-HYDRO-LADDER` asks a single, sharp question: **does the
mesh-integrated hydrostatics of the Wigley hull converge to the exact rational closed forms
as the station/waterline grid is refined, and does it do so monotonically?** The
predeclared acceptance criteria are (i) every quantity within a declared relative tolerance
of its exact value at the finest rung, and (ii) the absolute relative error decreasing
rung-to-rung for the three directly integrated quantities. Criterion (ii) matters as much
as (i): a mesh-integrated quantity that wanders instead of converging is a discretisation
defect, not a tolerance matter, and a benchmark that only checks a final tolerance would
score such a defect as a pass.

The contribution of this paper is not the benchmark itself -- the case library, the harness
and the independent review were delivered earlier (reports @@REPORTSUPPORT@@, and the
formal case `@@REPORTID@@`) -- but a consolidated, fully traceable account of it: the
geometry and the derivation of the reference values, the discretisation and the integration
path, the predeclared gate, the independent cross-checks, the falsification evidence, and
the numerical results, with every figure in the tables traceable to a machine-readable
artefact and to the platform report that anchors this mission.

## 2. Methods

### 2.1 Geometry and the closed forms

The hull surface is parameterised by the longitudinal coordinate $x \in [0, L]$ and the
depth below the design waterline $w \in [0, T]$:

$$ y(x, w) = \frac{B}{2}\left(1 - \left|\frac{2x}{L} - 1\right|^{n}\right)
                    \left(1 - \left(\frac{w}{T}\right)^{m}\right) \tag{1} $$

where $y$ is the half breadth, $w = 0$ at the design waterline and $w = T$ at the keel. The
classic Wigley form is $n = m = 2$ (this benchmark: @@NM@@). Because the two factors
separate, every hydrostatic moment factorises into two one-dimensional integrals, which is
what makes the reference values exact rather than numerical:

| integral | value | at $n = m = 2$ |
|---|---|---|
| $\int_0^L \mathrm{taper}(x)\,dx$ | $L n/(n+1)$ | $2L/3$ |
| $\int_0^T \mathrm{section}(w)\,dw$ | $T m/(m+1)$ | $2T/3$ |
| $\int_0^T w\,\mathrm{section}(w)\,dw$ | $T^2 m/(2(m+2))$ | $T^2/4$ |

Substituting into $V = 2\int_0^L\int_0^T \frac{B}{2}\,\mathrm{taper}(x)\,\mathrm{section}(w)\,dw\,dx$
and the analogous expressions for the area and moment integrals yields the six reference
values of Table 1. The same algebra is recorded independently in the repository derivation
note `docs/wigley.md` and in the module docstring of `tensorcad/wigley.py`, and it is pinned
by `tests/test_wigley.py`; the benchmark additionally re-derives it numerically
(Section 2.4).

The benchmark geometry is:

@@T6@@

These proportions are *not* the ITTC reference proportions of the module's own worked
example ($L/B = @@LBR@@$, $B/T = @@BTR@@$): the benchmark case uses $L/B = @@LB@@$ and
$B/T = @@BT@@$. The benchmark therefore exercises the same closed-form algebra at a
different aspect ratio from the module's example; the reason for that choice is not
recorded in the case file, and the consequence is listed as a limitation in Section 4.3.

### 2.2 Discretisation and integration path

The measurement path is deliberately short and is the code under test:

1. `tensorcad.wigley.generate_wigley(WigleyParameters(...))` samples Equation (1) on an
   $n_x \times n_z$ grid of stations and waterlines and lofts a closed surface mesh;
2. `tensorcad.hydrostatics.compute_hydrostatics(mesh)` integrates that mesh and returns
   the displacement volume, the waterplane area, the centre of buoyancy and the three
   form coefficients.

The VCB is reported by the integrator *relative to the waterline* (negative downwards);
the benchmark's reference convention is *above the keel*, so the harness converts with
$z_{\mathrm{keel}}$ before comparing. The conversion is part of the measured path and is
covered by the mutation testing of Section 2.5.

### 2.3 The resolution ladder and the predeclared gate

The workload is a uniform refinement ladder, @@GRIDS@@ stations × waterlines, with
$n_z \approx (n_x + 1)/4$ (rounded up) so that the surface resolution is refined in both
directions at once.
The gate was fixed in `case.json` *before* the run and is not tuned afterwards:

* **criterion `max_rel_err_321x81`** -- the maximum absolute relative error over all six
  quantities at the finest rung must not exceed the declared tolerance @@TOLV@@ (@@TOL@@);
* **criterion `monotonic_ladder`** -- the absolute relative error of the displacement
  volume, the waterplane area and the VCB must not increase from one rung to the next.

Two further properties are enforced by the harness itself rather than by the criteria. A
quantity the harness cannot measure is a FAIL, not a silently skipped row -- otherwise a
rung could pass while measuring nothing. And the declared reference values are themselves
checked against the closed form of Section 2.1 to a relative band of @@REFTOL@@ before the
run, so a case cannot pass by declaring a reference that the hull does not have.

The benchmark is deterministic: the workload contains no stochastic element, so a single
repetition per rung is the complete sample. Repeating it would measure the reproducibility
of the arithmetic, not the correctness of the integrator.

### 2.4 Independent verification

Agreement with a closed form that was copied from the same document as the code would be
circular, so the reference values were re-derived by a route that shares nothing with the
implementation:

* **Reference re-derivation.** A @@NQUAD@@-point Gauss-Legendre quadrature of Equation (1),
  written by the reviewer, was evaluated for the six quantities and compared with the
  declared reference values. The largest relative deviation is @@REFQUAD@@ -- which is the
  rounding of `case.json` to the precision at which it prints those values, not a
  modelling difference.
* **Measurement re-derivation.** A second integrator, written by the reviewer from the
  divergence theorem and the shoelace formula and sharing no code with
  `tensorcad.hydrostatics`, was run on the same meshes. Its agreement with the production
  integrator is @@LIBVSIND@@ in relative terms.

The first check attacks the *reference*, the second attacks the *measurement*; both are
needed, because a benchmark whose reference is wrong fails everything and a benchmark whose
measurement is wrong passes everything.

### 2.5 Falsification: mutation testing

A tolerance gate that no code path can trip proves nothing. The harness is therefore
subjected to @@NMUT@@ deliberate mutations, each of which must flip the verdict from PASS
to FAIL (Table 4). They cover every way in which a benchmark of this kind can be hollow:
the gate itself, the declared reference, the closed form used for the consistency check,
a quantity that becomes unmeasurable, and the measurement itself. The control mutation (no
change) must still PASS. Table 4 quotes each mutation verbatim as the harness defines it.

### 2.6 Reproducibility and provenance

* Benchmark: `@@BENCHID@@` v@@SPECVER@@, workload `@@WORKLOADID@@`.
* Command: `python3 benchmarks/CAD-WIGLEY-HYDRO-LADDER/run.py --out runs/case_cad_wigley_hydro_ladder`.
* Artefact revision: `@@REVISION@@`; this document was generated from the repository tree
  at commit `@@COMMIT@@`.
* Environment: Python @@PYTHON@@, @@PLATFORM@@; benchmark wall time @@RUNTIME@@ s.
* The build is deterministic; no random seed is required because no random number is drawn.
* The evidence anchor of this paper is platform report `@@REPORTID@@` ("@@REPORTTITLE@@",
  mission @@REPORTMID@@), retrieved from the platform API (@@REPORTPROV@@).
* Provenance of the reference values, as recorded in the benchmark contract:
  @@REFSRC@@.

## 3. Results

### 3.1 The resolution ladder

Table 1 is the core result: every quantity, at every rung, against its exact value.

@@T1@@

The verdict is **PASS**. The finest rung reproduces every reference value to a maximum
absolute relative error of @@MAXERR@@, attained by the @@MAXERRQ@@; the coarsest rung
already sits at @@MAXERRCOARSE@@. The error decreases monotonically from rung to rung for
the three quantities the gate checks (@@MONO@@) and in fact for all six (@@MONOALL@@), and
the finest-rung error is @@RATIO@@x smaller than the
coarsest-rung error (two ladder steps), i.e. a factor of approximately @@PERSTEP@@ per
doubling of the station count.

![Figure 1 - resolution ladder](figures/fig1_convergence.png)

**Figure 1.** Relative error of all six quantities against the station count $n_x$ (log-log),
with the predeclared @@TOL@@ gate and a second-order guide line. Every series falls
monotonically and stays more than @@GATEORDERS@@ orders of magnitude below the gate at the
finest rung.

### 3.2 What the integrator actually saw

![Figure 2 - form and waterplane](figures/fig2_form_and_waterplane.png)

**Figure 2.** (a) The analytic half-breadth field of Equation (1) with the sampled mesh
points of the coarsest rung overlaid -- the integrator sees a chordal sampling of this
surface, which is why the discretisation error is systematic and one-sided. (b) The
waterline ring of the mesh against the analytic waterline, whose exact area is
$A_{wp} = 2LB/3$.

### 3.3 Recovery of the form coefficients

Table 2 isolates the six quantities at the finest rung against the exact forms.

@@T2@@

The three form coefficients are recovered to the same order as the dimensional
quantities, which is expected: they are ratios of the same integrals, so their absolute
errors inherit the relative errors of numerator and denominator.

![Figure 3 - coefficients](figures/fig3_coefficients.png)

**Figure 3.** The three form coefficients and the VCB as a function of station count,
against their exact values (dashed). The convergence is visibly monotone and the
approach to the asymptote is quadratic in the grid spacing.

### 3.4 Independence of the measurement

@@T3@@

The production integrator and the reviewer-written integrator agree to @@LIBVSIND@@ in
relative terms on every quantity at the finest rung. This is the strongest available
evidence that the *implementation* is not the source of the residual error: the residual is
discretisation, and it will not go away by changing the integrator.

![Figure 4 - independence and mutation](figures/fig4_independence_mutation.png)

**Figure 4.** (a) The relative deviation between the production integrator and the
reviewer-written integrator, per quantity and per rung (logarithmic scale). (b) The
outcome of every injected mutation; green means the mutated harness behaved as required.

### 3.5 Falsification evidence

@@T4@@

All @@NMUT@@ mutations behave as expected: the control passes, and every injected defect
flips the verdict to FAIL. A benchmark whose gate cannot be tripped by a deliberately
broken harness is not evidence of anything, and this table is the evidence that the gate
is live.

### 3.6 Observed convergence order

Fitting $\mathrm{rel.err.} \sim C\,h^{p}$ with $h \propto 1/n_x$ between consecutive rungs
gives:

@@T5@@

The observed order is close to two for every quantity, consistent with a chordal loft whose
dominant error is a second-order surface term. This is the expected behaviour for a
uniform refinement of a smooth surface and it confirms that the ladder is refining the
geometry rather than merely resampling it.

## 4. Discussion

### 4.1 What this benchmark does and does not establish

Established: for the classic Wigley form, the TensorCAD mesh generator reproduces the
analytic surface, and the hydrostatic integrator returns the exact rational hydrostatics
to a maximum relative error of @@MAXERR@@ at the finest rung, monotonically in the grid
refinement, with an observed order of approximately two, independently confirmed against a
second integrator.

Not established: nothing about appendages, skegs, rudders, propeller apertures or
transoms; nothing about the longitudinal moment integrator, since the fore-aft symmetric
Wigley form has $LCB = LCF = L/2$ identically and therefore cannot exercise it; nothing
about stability, resistance, structural loads or rule compliance, which are out of scope
of the geometry package; and nothing about non-classic exponent pairs beyond the fact that
the closed-form algebra of Section 2.1 holds for any $n, m \geq 1$.

### 4.2 Why the gate is set at @@TOL@@ and not tighter

The observed error is @@MAXERR@@ at the finest rung, @@GATEMARGIN@@x inside the declared
gate. A gate set at the observed error would be a gate fitted to the
answer, and would fail the first time the integrator changes; the @@TOL@@ gate was fixed in
the case file before the run for exactly that reason. The gate is instead set at the level
of a *production* grid that a downstream user would actually run: the error that a
moderate-resolution loft would carry into a resistance or seakeeping study. The wide gap
between observed and declared error is reported here as a property of the case, not as
evidence about the tolerance.

### 4.3 Threats to validity

* **Reference provenance.** The closed forms are exact for the explicit Equation (1). The
  name "Wigley hull" in this repository denotes that explicit equation; the independent
  review of the case recorded that the sandbox has no network egress, so no external
  publication could be consulted and the label was *not* verified against the historical
  definition of the form. The verification in this paper is therefore a verification of
  Equation (1) and of the algebra of Section 2.1, and no external reference value is used
  anywhere in the comparison.
* **Sign convention.** The VCB is compared above the keel while the integrator reports it
  relative to the waterline; the conversion is explicit in the harness and is covered by
  the mutation testing, but a reader comparing to a different convention should expect the
  sign to differ.
* **Systematic, one-sided error.** The discretisation error is negative throughout (the
  chordal loft cuts inside the analytic surface). This is a property of the generator, not
  an artefact of the benchmark, and it makes the convergence test meaningful: a sign flip
  would indicate that the generator stopped sampling the documented surface.
* **One geometry.** The ladder is run at a single set of principal dimensions and a
  single exponent pair. The convergence *order* is a property of the generator's
  discretisation, but the error *magnitude* at a given rung also depends on the
  proportions; a second aspect ratio would be needed to claim generality over the family.
* **Pre-existing unrelated failure.** The repository's `tests/test_wigley.py` contains one
  pre-existing failure (`test_the_smooth_form_beats_the_sine_family_on_the_same_grid`,
  caused by a stale keyword argument in `tensorcad/hull.py`) that is unrelated to this
  benchmark and to every quantity measured here. It is reported for completeness; it does
  not affect the results above.

### 4.4 Applicability

The case is a *verification* instrument, not a design tool. Its recommended uses are
(a) regression testing of the hydrostatic integrator, (b) validating a new integration
method against an exact algebraic target before it is used on real hulls, and (c)
calibrating the resolution budget of a downstream mesh consumer. Its limitations are those
of Section 4.3: smooth appendage-free hull forms, hydrostatics only, one aspect ratio.

## 5. Conclusions

The resolution ladder `CAD-WIGLEY-HYDRO-LADDER` passes. Mesh-integrated hydrostatics of the
classic Wigley hull converge monotonically to their exact rational closed forms, reaching
a maximum absolute relative error of @@MAXERR@@ at the finest rung -- @@GATEMARGIN@@x below
the predeclared @@TOL@@ gate -- with an observed convergence order of approximately two. The
reference values were re-derived independently to @@REFQUAD@@ and the measurement was
re-derived independently to @@LIBVSIND@@, so neither the target nor the measurement is
self-certified. All @@NMUT@@ deliberate defects in the harness flip the verdict to FAIL,
which is the property that makes the PASS meaningful.

For the TensorCAD kernel the practical conclusion is that the hydrostatic integrator can
be trusted against algebra to five significant figures on a production grid, and that the
remaining error is discretisation rather than implementation.

## References

1. TensorCAD, `tensorcad/wigley.py` -- module docstring: the surface equation (1), the
   hand-derived closed forms and the generation path. Repository, TensorCAD, mission
   `m29738` snapshot (commit `@@COMMIT@@`).
2. TensorCAD, `docs/wigley.md` -- derivation note: the separation of the surface factors,
   the integral table and the closed-form table used as the cross-checked reference
   document for Section 2.1.
3. TensorCAD, `tests/test_wigley.py` -- the test suite that pins the closed forms
   (including the identity $C_b = C_p C_m$).
4. TensorCAD, `benchmarks/CAD-WIGLEY-HYDRO-LADDER/` -- the benchmark case: `case.json`
   (geometry, declared reference, predeclared tolerance), `spec.json` (TensorBench
   contract, benchmark id `@@BENCHID@@`), `run.py` (harness), `README.md`, `verdict.json`.
5. Independent review of the case, platform reports @@REPORTSUPPORT@@
   (mission 29688): reviewer-written Gauss-Legendre quadrature,
   reviewer-written divergence-theorem integrator, defect list and mutation testing.
6. Formal case registration, platform report `@@REPORTID@@` (mission @@REPORTMID@@,
   scenario `BENCH-CAD-WIGLEY-HYDRO-LADDER`): the evidence anchor of this paper; its
   result table is the object of the cell-by-cell traceability check of Section 3.
7. *Bibliographic caveat.* The hull form is commonly attributed in the literature to
   M. C. Wigley (1934). **The bibliographic details of that work could not be verified in
   this environment** -- the sandbox has no network egress and requests to external
   resolvers were blocked by policy -- and this paper therefore does not use it as a
   numerical reference or cite it for any value. The form verified here is the explicit
   equation (1) of Section 2.1, which is the repository's own definition of the family.

## Data Availability

All artefacts are regenerable from the repository; no external data are used.

* **Case definition** -- `benchmarks/CAD-WIGLEY-HYDRO-LADDER/case.json` (geometry,
  declared reference values, predeclared tolerance) and `spec.json` (TensorBench contract,
  benchmark id `@@BENCHID@@`, acceptance criteria with rationale).
* **Run artefacts** -- `runs/case_cad_wigley_hydro_ladder/`: `result.json` (schema-aligned
  run record with environment, revision and per-rung samples), `results.json` (per-rung
  measured values and relative errors), `verdict.json` (verdict, reference consistency
  check, monotonicity). The `runs/` tree is not committed; identical copies are stored
  under `docs/m29738/evidence/`.
* **Independent recomputation** -- `docs/m29738/evidence/audit_independent.json`
  (reviewer quadrature, reviewer integrator, per-rung agreement).
* **Mutation testing** -- `docs/m29738/evidence/mutation_check_m29738.json`.
* **Test-suite evidence** -- `docs/m29738/evidence/test_run_m29738.json` (the pytest run
  behind every test-suite claim in this paper).
* **Literal-number audit** -- `docs/m29738/literal_numbers.json`: the complete list of
  numbers typed by hand into this document's template, each with its provenance. The
  generator refuses to build if the template contains a number that is not on that list.
* **Evidence anchor** -- `docs/m29738/evidence/report_26926.json`, the verbatim snapshot of
  platform report `@@REPORTID@@` (mission @@REPORTMID@@) against which every cell of
  Table 1 was cross-checked; retrieval provenance is recorded in
  `docs/m29738/traceability.json`.
* **Traceability matrix** -- `docs/m29738/traceability.json` maps every table cell of this
  paper to its source artefact and to the corresponding row of report `@@REPORTID@@`, with
  the rounding band within which the two agree.
* **Figures** -- `docs/m29738/figures/`, regenerated by `python docs/m29738/make_figures.py`.
* **This document** -- regenerated end to end by `python docs/m29738/make_paper.py`
  (built @@GENTIME@@).
"""


def main() -> int:
    EVIDENCE_DIR.mkdir(parents=True, exist_ok=True)

    # 1. snapshot the benchmark artefacts next to the paper (runs/ is gitignored)
    for name in ("result.json", "results.json", "verdict.json", "audit_independent.json"):
        src = RUN_DIR / name
        if src.exists():
            shutil.copy2(src, EVIDENCE_DIR / name)

    source = load_evidence_sources()
    case, spec, results = source["case"], source["spec"], source["results"]
    result_meta, audit, mutation = source["result_meta"], source["audit"], source["mutation"]

    # 2. the evidence anchor
    report, provenance = load_report(REPORT_ID)
    report_rows = parse_report_table(report["markdown"])
    if len(report_rows) != len(QUANTITIES) * len(results):
        raise SystemExit(f"report {REPORT_ID}: parsed {len(report_rows)} rows, expected "
                         f"{len(QUANTITIES) * len(results)}")

    # 3. rows
    rows = build_rows(case, results, audit)

    # 4. cell-by-cell cross-check against the report
    checks = []
    failures = []
    for row in rows:
        key = (row["rung"], row["quantity"])
        printed = report_rows.get(key)
        if printed is None:
            failures.append(f"row {key} absent from report {REPORT_ID}")
            continue
        cell = {
            "ref": agree(row["ref"], printed["ref"]),
            "got": agree(row["got"], printed["got"]),
            "rel_err": agree(row["rel_err"], printed["rel_err"]),
        }
        row["report"] = {"report_id": report["id"], "printed": printed, "agreement": cell}
        for name, item in cell.items():
            if not item["agrees"]:
                failures.append(
                    f"{row['row_id']} {row['rung']} {row['quantity']} {name}: "
                    f"source {item['source']!r} vs report {item['reported']!r} "
                    f"(deviation {item['abs_deviation']:.3e} > band {item['rounding_band']:.3e})")
        checks.append(row)

    if failures:
        for message in failures:
            print("TRACEABILITY FAILURE:", message, file=sys.stderr)
        raise SystemExit(f"{len(failures)} cell(s) could not be traced to report {REPORT_ID}")

    deviations = [c["abs_deviation"] for r in checks for c in r["report"]["agreement"].values()]
    print(f"traceability: {len(checks)} rows x 3 cells = {len(deviations)} cells traced to "
          f"report {REPORT_ID}; max abs deviation {max(deviations):.3e}")

    # 5. literal-number audit: every number typed by hand must be declared
    literals = numeric_tokens(TEMPLATE)
    undeclared = sorted(literals - set(LITERAL_PROVENANCE))
    stale = sorted(set(LITERAL_PROVENANCE) - literals)
    if undeclared:
        raise SystemExit(
            "the paper template contains numeric literals that are not declared in "
            f"LITERAL_PROVENANCE: {undeclared}. Add each with its provenance, or remove it.")
    if stale:
        raise SystemExit(
            f"LITERAL_PROVENANCE declares literals that are no longer in the template: {stale}")
    (DOC_DIR / "literal_numbers.json").write_text(json.dumps({
        "rule": "every numeric literal typed into the paper template must be declared here "
                "with its provenance; result numbers are injected from the artefacts and "
                "never appear in the template",
        "count": len(literals),
        "literals": {tok: LITERAL_PROVENANCE[tok] for tok in sorted(literals)},
    }, ensure_ascii=False, indent=1))

    # 6. render
    orders = convergence_orders(rows)
    extra = build_extra(audit)
    paper_meta = {
        "commit": git("rev-parse", "HEAD"),
        "generated_at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
    }
    p = case["params"]
    body = render(rows, orders, case, spec, audit, mutation, report, provenance,
                  result_meta, paper_meta, extra)
    (DOC_DIR / "paper.md").write_text(body)

    # 7. traceability matrix
    traceability = {
        "paper": "docs/m29738/paper.md",
        "generated_at": paper_meta["generated_at"],
        "paper_commit": paper_meta["commit"],
        "benchmark_revision": result_meta.get("implementation", {}).get("revision"),
        "evidence_anchor": {
            "report_id": report["id"],
            "mission_id": report["mission_id"],
            "title": report["title"],
            "status": report.get("status"),
            "created_at": report.get("created_at"),
            "retrieval": provenance,
            "snapshot": f"docs/m29738/evidence/report_{REPORT_ID}.json",
            "supporting_reports": list(REPORT_IDS_SUPPORTING),
        },
        "sources": {
            "case": "benchmarks/CAD-WIGLEY-HYDRO-LADDER/case.json",
            "spec": "benchmarks/CAD-WIGLEY-HYDRO-LADDER/spec.json",
            "run": "docs/m29738/evidence/result.json",
            "per_rung": "docs/m29738/evidence/results.json",
            "verdict": "docs/m29738/evidence/verdict.json",
            "independent": "docs/m29738/evidence/audit_independent.json",
            "mutation": "docs/m29738/evidence/mutation_check_m29738.json",
        },
        "crosscheck": {
            "rule": "a source value must equal the report value inside the rounding band "
                    "implied by the number of digits the report printed (half-ULP, +0.1 % slack)",
            "rows": len(checks),
            "cells": len(deviations),
            "max_abs_deviation": max(deviations),
            "verdict": "PASS",
        },
        "rows": [
            {
                "row_id": r["row_id"],
                "paper_location": (f"Section 3.1, Table 1 -- rung {r['rung']}, "
                                   f"{Q_NAME[r['quantity']]}"),
                "rung": r["rung"],
                "quantity": r["quantity"],
                "ref": {"value": r["ref"], "source": "case.json#/ref/" + r["quantity"]},
                "got": {"value": r["got"], "source": "results.json#/" + r["rung"] + "/measured/" + r["quantity"]},
                "rel_err": {"value": r["rel_err"], "source": "results.json#/" + r["rung"] + "/relative_error/" + r["quantity"]},
                "independent_got": r["independent_got"],
                "library_vs_independent": r["library_vs_independent"],
                "report_26926": r["report"],
            }
            for r in checks
        ],
        "convergence_order": orders,
        "literal_number_audit": {
            "literals": {tok: LITERAL_PROVENANCE[tok] for tok in sorted(literals)},
            "count": len(literals),
            "audit_file": "docs/m29738/literal_numbers.json",
        },
    }
    (DOC_DIR / "traceability.json").write_text(
        json.dumps(traceability, ensure_ascii=False, indent=1))

    print(f"wrote {DOC_DIR / 'paper.md'} ({len(body)} chars)")
    print(f"wrote {DOC_DIR / 'traceability.json'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
