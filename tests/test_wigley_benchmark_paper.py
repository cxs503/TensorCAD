"""Regression tests for the Wigley hydrostatic benchmark paper (mission m29738).

The paper in ``docs/m29738/paper.md`` is *generated*: every result number in it
comes from the benchmark artefacts and is cross-checked, at the precision at
which the platform report prints it, against platform report #26926.  These
tests lock that property in:

* the paper carries every section the mission asks for;
* every row of the result table equals the corresponding traceability row;
* every traceability row agrees with the cached snapshot of report #26926;
* every numeric literal typed into the paper *template* is declared with a
  provenance, so a hand-typed result number cannot slip in unnoticed;
* the committed paper is exactly what the generator produces from the committed
  evidence (modulo the commit hash and the build timestamp).
"""
from __future__ import annotations

import importlib.util
import json
import re
import sys
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parent.parent
DOC_DIR = REPO_ROOT / "docs" / "m29738"
PAPER = DOC_DIR / "paper.md"
TRACEABILITY = DOC_DIR / "traceability.json"


def _load_generator():
    spec = importlib.util.spec_from_file_location(
        "make_paper_m29738", DOC_DIR / "make_paper.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


mp = _load_generator()


@pytest.fixture(scope="module")
def paper() -> str:
    assert PAPER.exists(), "docs/m29738/paper.md is missing"
    return PAPER.read_text()


@pytest.fixture(scope="module")
def traceability() -> dict:
    return json.loads(TRACEABILITY.read_text())


@pytest.fixture(scope="module")
def sources() -> dict:
    return mp.load_evidence_sources()


# --------------------------------------------------------------------------
# structure
# --------------------------------------------------------------------------
REQUIRED_SECTIONS = [
    "## Abstract",
    "## 1. Introduction",
    "## 2. Methods",
    "## 3. Results",
    "## 4. Discussion",
    "## 5. Conclusions",
    "## References",
    "## Data Availability",
]


@pytest.mark.parametrize("heading", REQUIRED_SECTIONS)
def test_paper_has_required_section(paper: str, heading: str) -> None:
    assert heading in paper, f"the paper is missing the section {heading!r}"


def test_paper_is_not_a_stub(paper: str) -> None:
    assert len(paper) > 15000, "the paper is far shorter than a paper"
    assert paper.count("|") > 100, "the paper carries no result tables"


def test_figures_exist() -> None:
    for name in ("fig1_convergence.png", "fig2_form_and_waterplane.png",
                 "fig3_coefficients.png", "fig4_independence_mutation.png"):
        path = DOC_DIR / "figures" / name
        assert path.exists(), f"missing figure {name}"
        assert path.stat().st_size > 5000, f"figure {name} looks empty"


# --------------------------------------------------------------------------
# the result table is the traceability matrix, cell for cell
# --------------------------------------------------------------------------
def test_result_table_matches_traceability(paper: str, traceability: dict) -> None:
    rows = traceability["rows"]
    assert len(rows) == 18, "expected 3 rungs x 6 quantities"
    for row in rows:
        expected = (f"| {row['rung']} | {mp.Q_NAME[row['quantity']]} | "
                    f"{mp.fmt_got(row['ref']['value'])} | "
                    f"{mp.fmt_got(row['got']['value'])} | "
                    f"{mp.fmt_err(row['rel_err']['value'])} | yes |")
        assert expected in paper, f"the paper does not carry the row {expected!r}"


def test_result_table_has_no_extra_rows(paper: str, traceability: dict) -> None:
    """Every data row of Table 1 is a traceability row -- no hand-typed row."""
    header = "| rung ($n_x\\times n_z$) | quantity | exact | mesh-integrated | rel. error | within gate |"
    assert header in paper
    start = paper.index(header)
    block = paper[start:].split("\n\n", 1)[0]
    data_rows = [line for line in block.splitlines()[2:] if line.startswith("| ")]
    assert len(data_rows) == len(traceability["rows"]) == 18


def test_headline_error_is_the_traced_maximum(paper: str, traceability: dict) -> None:
    finest = [r for r in traceability["rows"] if r["rung"] == "321x81"]
    worst = max(finest, key=lambda r: r["rel_err"]["value"])
    assert mp.fmt_err(worst["rel_err"]["value"]) in paper
    assert mp.fmt_err(worst["rel_err"]["value"]) == "4.883e-05"


# --------------------------------------------------------------------------
# traceability to the platform report
# --------------------------------------------------------------------------
def test_every_row_traced_to_the_report(traceability: dict) -> None:
    assert traceability["evidence_anchor"]["report_id"] == 26926
    assert traceability["evidence_anchor"]["mission_id"] == 29692
    assert traceability["crosscheck"]["verdict"] == "PASS"
    assert traceability["crosscheck"]["cells"] == 54
    for row in traceability["rows"]:
        assert row["report_26926"]["report_id"] == 26926
        for cell, item in row["report_26926"]["agreement"].items():
            assert item["agrees"], (
                f"{row['row_id']} {cell}: source {item['source']!r} does not match the "
                f"report value {item['reported']!r} inside the printed band "
                f"{item['rounding_band']:.3e} (deviation {item['abs_deviation']:.3e})")


def test_report_snapshot_agrees_with_the_matrix(traceability: dict, sources: dict) -> None:
    """Re-derive the cross-check from the cached report, offline."""
    report_rows = mp.parse_report_table(sources["report"]["markdown"])
    assert len(report_rows) == 18
    for row in traceability["rows"]:
        printed = report_rows[(row["rung"], row["quantity"])]
        for cell, key in (("ref", "ref"), ("got", "got"), ("rel_err", "rel_err")):
            source_value = row[cell]["value"]
            assert mp.agree(source_value, printed[key])["agrees"], (
                f"{row['row_id']} {cell}: {source_value!r} vs report {printed[key]!r}")


def test_benchmark_verdict_is_pass(sources: dict) -> None:
    verdict = json.loads((mp.EVIDENCE_DIR / "verdict.json").read_text())
    assert verdict["verdict"] == "PASS"
    assert verdict["monotonicity"] is True
    assert verdict["reference_consistency"]["consistent"] is True
    assert verdict["unmeasured"] == []


def test_mutation_testing_falsifies_the_gate(sources: dict) -> None:
    mutations = sources["mutation"]["mutation_check"]
    assert len(mutations) == 6
    assert mutations[0]["mutation"] == "none (control)"
    assert mutations[0]["verdict"] == "PASS"
    for entry in mutations[1:]:
        assert entry["verdict"] == "FAIL", f"{entry['mutation']} did not flip the verdict"
        assert entry["ok"] is True


# --------------------------------------------------------------------------
# zero hand-transcription
# --------------------------------------------------------------------------
def test_template_literals_are_all_declared() -> None:
    literals = mp.numeric_tokens(mp.TEMPLATE)
    assert literals == set(mp.LITERAL_PROVENANCE), (
        f"undeclared literals: {sorted(literals - set(mp.LITERAL_PROVENANCE))}; "
        f"stale declarations: {sorted(set(mp.LITERAL_PROVENANCE) - literals)}")


def test_literal_audit_file_is_current() -> None:
    audit = json.loads((DOC_DIR / "literal_numbers.json").read_text())
    assert audit["count"] == len(mp.numeric_tokens(mp.TEMPLATE))
    assert set(audit["literals"]) == set(mp.LITERAL_PROVENANCE)


def _normalise(text: str) -> str:
    text = re.sub(r"\b[0-9a-f]{40}\b", "<COMMIT>", text)
    text = re.sub(r"\d{4}-\d{2}-\d{2}T\d{2}:\d{2}:\d{2}\+00:00", "<TIME>", text)
    return text


def test_committed_paper_is_exactly_what_the_generator_produces(paper: str, sources: dict,
                                                                 traceability: dict) -> None:
    """No hand editing: the committed paper is the generator's output."""
    rows = mp.build_rows(sources["case"], sources["results"], sources["audit"])
    orders = mp.convergence_orders(rows)
    extra = mp.build_extra(sources["audit"])
    values = mp.build_values(rows, orders, sources["case"], sources["spec"], sources["audit"],
                              sources["mutation"], sources["report"],
                              traceability["evidence_anchor"]["retrieval"],
                              sources["result_meta"],
                              {"commit": "<COMMIT>", "generated_at": "<TIME>"}, extra)
    regenerated = mp.substitute(mp.TEMPLATE, values)
    assert _normalise(regenerated) == _normalise(paper), (
        "the committed paper differs from a fresh generation -- regenerate it with "
        "python docs/m29738/make_paper.py")


def test_every_number_in_the_paper_is_generated_or_declared(paper: str, sources: dict,
                                                             traceability: dict) -> None:
    """No number in the paper may be neither injected nor a declared literal."""
    rows = mp.build_rows(sources["case"], sources["results"], sources["audit"])
    orders = mp.convergence_orders(rows)
    extra = mp.build_extra(sources["audit"])
    values = mp.build_values(rows, orders, sources["case"], sources["spec"], sources["audit"],
                              sources["mutation"], sources["report"],
                              traceability["evidence_anchor"]["retrieval"],
                              sources["result_meta"],
                              {"commit": "<COMMIT>", "generated_at": "<TIME>"}, extra)
    injected = mp.numeric_tokens(" ".join(str(v) for v in values.values()))
    allowed = injected | set(mp.LITERAL_PROVENANCE)
    unexplained = sorted(mp.numeric_tokens(_normalise(paper)) - allowed)
    assert not unexplained, f"numbers in the paper with no provenance: {unexplained}"
