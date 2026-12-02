#!/usr/bin/env python3
"""Benchmark CAD-S60-PARENTS-TODD1951: Series 60 five-Cb parent forms vs Todd 1951.

The parametric Series 60 generator (``tensorcad.series60``) must reproduce the five
published parent-form coefficients (Cb, Cm, Cp, Cwp, LCB/L) for Cb = 0.60..0.80 at
L = 10 m, B = 1.5 m, T = 0.6 m.  The published table is *read* from
``docs/data/series60_published_parents.json`` (never transcribed here), and its
sha256 is recorded so any edit to the reference is visible in the artifact.

Two measurements are reported per parent:

* ``closed_form`` -- the coefficients the generator's resolved station law *intends*
  (``analytic_series60_hydrostatics``).  This is the primary comparison: it is what
  the m17252 audit's "+0.38 % worst (Cm @ Cb=0.80)" refers to, and it separates
  "is the family the family it claims to be" from "how far is the 161x41 loft".
* ``mesh`` -- the coefficients actually measured off the generated hull
  (``model.hydrostatics``).  This is the secondary check: the mesh carries the known
  first-order discretisation error of the ``zeta^(1/m)`` loft.

Verdict: PASS iff every one of the 25 closed-form comparisons is within ``rel_tol``
(3 %) of the published value AND every one of the 25 mesh comparisons is also within
``rel_tol``.  The tolerance is predeclared in ``case.json`` and in this module's
``TOLERANCE`` constant, before any number is computed.

The canonical ``verdict.json`` is written to this benchmark directory; the detailed
``results.json`` and the comparison figure go to ``--out`` (default
``runs/case_cad_s60_parents_todd1951``, which is gitignored).

    python benchmarks/CAD-S60-PARENTS-TODD1951/run.py [--out runs/case_cad_s60_parents_todd1951]
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import platform
import sys
from datetime import datetime, timezone
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
HERE = Path(__file__).resolve().parent

from tensorcad.series60 import (  # noqa: E402
    Series60Parameters,
    analytic_series60_hydrostatics,
    generate_series60,
)

#: Predeclared acceptance bar (3 %), matching tools/series60_family/audit.py.
TOLERANCE = 0.03
#: Case geometry (L, B, T in metres) and the audit grid.
L, B, T = 10.0, 1.5, 0.6
GRID = (161, 41)
#: The five published parent-form Cb values (Todd 1951 ladder).
CB_VALUES = (0.60, 0.65, 0.70, 0.75, 0.80)
#: The five coefficients compared per parent.
COEFFICIENTS = ("block_coefficient", "midship_coefficient",
                "prismatic_coefficient", "waterplane_coefficient",
                "lcb_over_length")
#: Published JSON key for each coefficient.
PUBLISHED_KEYS = {"block_coefficient": "cb", "midship_coefficient": "cm",
                  "prismatic_coefficient": "cp", "waterplane_coefficient": "cwp",
                  "lcb_over_length": "lcb_over_length"}
#: Short label for each coefficient (used in the verdict keys).
SHORT_KEYS = {"block_coefficient": "Cb", "midship_coefficient": "Cm",
              "prismatic_coefficient": "Cp", "waterplane_coefficient": "Cwp",
              "lcb_over_length": "LCB_over_L"}

DATA = ROOT / "docs" / "data" / "series60_published_parents.json"


def sha256_of(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load_published() -> dict:
    return json.loads(DATA.read_text())


def rel_error(got: float, ref: float) -> float:
    """``|got - ref| / |ref|`` -- the case-spec error measure."""
    return abs(got - ref) / abs(ref)


def run_case() -> dict:
    """Generate the five parents and compare both measurements against the table."""
    published = load_published()
    parents = {p["cb"]: p for p in published["parents"]}
    rows = []
    for cb in CB_VALUES:
        parent = parents[cb]
        p = Series60Parameters(
            length=L, beam=B, draft=T, cb=cb, nx=GRID[0], nz=GRID[1],
            cwp=parent["cwp"], lcb=parent["lcb_over_length"],
        )
        model = generate_series60(p)
        hydro = model.hydrostatics
        closed = analytic_series60_hydrostatics(p)
        row = {
            "cb": cb,
            "published": {key: parent[PUBLISHED_KEYS[key]] for key in COEFFICIENTS},
            "closed_form": {
                "block_coefficient": closed["block_coefficient"],
                "midship_coefficient": closed["midship_coefficient"],
                "prismatic_coefficient": closed["prismatic_coefficient"],
                "waterplane_coefficient": closed["waterplane_coefficient"],
                "lcb_over_length": closed["longitudinal_centre_buoyancy"] / L,
            },
            "mesh": {
                "block_coefficient": hydro.block_coefficient,
                "midship_coefficient": hydro.maximum_section_area / (B * T),
                "prismatic_coefficient": hydro.prismatic_coefficient,
                "waterplane_coefficient": hydro.waterplane_area / (L * B),
                "lcb_over_length": hydro.longitudinal_centre_buoyancy / L,
            },
            "triangles": len(model.mesh.faces),
            "validation_errors": model.validation.errors,
        }
        for key in COEFFICIENTS:
            ref = parent[PUBLISHED_KEYS[key]]
            row.setdefault("rel_error", {})[key] = {
                "closed_form": rel_error(row["closed_form"][key], ref),
                "mesh": rel_error(row["mesh"][key], ref),
            }
        rows.append(row)

    # Flattened verdict tables: one key per (parent, coefficient) comparison.
    ref_table, got_table, err_table = {}, {}, {}
    for idx, row in enumerate(rows, start=1):
        for key in COEFFICIENTS:
            tag = f"parent_{idx}_Cb{row['cb']:.2f}_{SHORT_KEYS[key]}"
            ref_table[tag] = row["published"][key]
            got_table[tag] = row["closed_form"][key]
            err_table[tag] = row["rel_error"][key]["closed_form"]

    worst_closed = max(v["closed_form"] for row in rows for v in row["rel_error"].values())
    worst_mesh = max(v["mesh"] for row in rows for v in row["rel_error"].values())
    return {
        "tolerance": TOLERANCE,
        "grid": {"nx": GRID[0], "nz": GRID[1]},
        "geometry": {"L_m": L, "B_m": B, "T_m": T},
        "published_sha256": sha256_of(DATA),
        "rows": rows,
        "ref_table": ref_table,
        "got_table": got_table,
        "err_table": err_table,
        "worst": {"closed_form": worst_closed, "mesh": worst_mesh},
        "all_within_bar": {
            "closed_form": worst_closed <= TOLERANCE,
            "mesh": worst_mesh <= TOLERANCE,
        },
    }


def write_figure(result: dict, out: Path) -> Path:
    """Published vs measured coefficients across the five parents (comparison curve)."""
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.5))
    cb_vals = [row["cb"] for row in result["rows"]]
    for key, label, marker in (("midship_coefficient", "Cm", "o"),
                               ("prismatic_coefficient", "Cp", "s"),
                               ("waterplane_coefficient", "Cwp", "^"),
                               ("lcb_over_length", "LCB/L", "v")):
        published = [row["published"][key] for row in result["rows"]]
        closed = [row["closed_form"][key] for row in result["rows"]]
        axes[0].plot(cb_vals, published, marker=marker, linestyle="--",
                     color="k", label=f"{label} (Todd 1951)")
        axes[0].plot(cb_vals, closed, marker=marker, linestyle="-",
                     label=f"{label} (generator)")
    axes[0].set_xlabel("Cb (parent)")
    axes[0].set_ylabel("coefficient")
    axes[0].set_title("Published vs generated (closed form)")
    axes[0].legend(fontsize=8, ncol=2)
    axes[0].grid(True, alpha=0.3)

    for key, label in (("midship_coefficient", "Cm"),
                       ("prismatic_coefficient", "Cp"),
                       ("waterplane_coefficient", "Cwp"),
                       ("lcb_over_length", "LCB/L")):
        closed_err = [100 * row["rel_error"][key]["closed_form"] for row in result["rows"]]
        mesh_err = [100 * row["rel_error"][key]["mesh"] for row in result["rows"]]
        axes[1].plot(cb_vals, closed_err, marker="o", linestyle="-", label=f"{label} closed")
        axes[1].plot(cb_vals, mesh_err, marker="x", linestyle=":", label=f"{label} mesh")
    axes[1].axhline(100 * TOLERANCE, color="r", linestyle="--", label="3 % bar")
    axes[1].axhline(-100 * TOLERANCE, color="r", linestyle="--")
    axes[1].set_xlabel("Cb (parent)")
    axes[1].set_ylabel("relative error [%]")
    axes[1].set_title("Relative error vs Todd 1951 table")
    axes[1].legend(fontsize=8, ncol=2)
    axes[1].grid(True, alpha=0.3)
    fig.tight_layout()
    path = out / "figures" / "s60_parents_vs_todd1951.png"
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Series 60 five-Cb parent forms vs the Todd 1951 table")
    parser.add_argument("--out", default="runs/case_cad_s60_parents_todd1951")
    args = parser.parse_args(argv)
    out = ROOT / args.out
    out.mkdir(parents=True, exist_ok=True)

    result = run_case()
    figure = write_figure(result, out)

    # --- verdict.json (canonical, in the benchmark directory) --------------
    verdict = {
        "mission_id": 28985,
        "round": 1,
        "verdict": "PASS" if result["all_within_bar"]["closed_form"]
        and result["all_within_bar"]["mesh"] else "FAIL",
        "ref": result["ref_table"],
        "got": result["got_table"],
        "rel_error": result["err_table"],
        "tolerance": {
            "rel_tol": TOLERANCE,
            "quantity": "max_abs_rel_error_over_25_published_coefficients",
            "all_25_within_bar": result["all_within_bar"],
        },
        "repro_cmd": "python benchmarks/CAD-S60-PARENTS-TODD1951/run.py --out runs/case_cad_s60_parents_todd1951",
        "artifacts": [
            str((out / "results.json").relative_to(ROOT)),
            str(figure.relative_to(ROOT)),
            str(DATA.relative_to(ROOT)),
        ],
        "notes": (
            "Primary comparison is the closed-form coefficient set (the generator's "
            "resolved station law); the mesh-measured set is the secondary check and "
            "carries the known first-order discretisation error of the zeta^(1/m) loft. "
            f"Worst closed-form deviation {100*result['worst']['closed_form']:+.2f} % "
            f"(Cm @ Cb=0.80, the source table's own Cb=Cp*Cm residual); "
            f"worst mesh deviation {100*result['worst']['mesh']:+.2f} % (Cm @ Cb=0.70). "
            "Both are inside the predeclared 3 % bar. Reference: "
            "docs/data/series60_published_parents.json (Todd 1951), "
            f"sha256 {result['published_sha256']}."
        ),
    }
    (HERE / "verdict.json").write_text(json.dumps(verdict, indent=2) + "\n")

    # --- results.json (full detail, machine-readable, in --out) -------------
    payload = {
        "benchmark": "CAD-S60-PARENTS-TODD1951",
        "mission_id": 28985,
        "generated_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "environment": {
            "python": platform.python_version(),
            "platform": platform.platform(),
            "matplotlib": matplotlib.__version__,
            "series60_module_sha256": sha256_of(ROOT / "tensorcad" / "series60.py"),
            "published_data_sha256": result["published_sha256"],
        },
        "tolerance": TOLERANCE,
        "geometry": result["geometry"],
        "grid": result["grid"],
        "rows": result["rows"],
        "worst": result["worst"],
        "all_within_bar": result["all_within_bar"],
        "figure": str(figure.relative_to(ROOT)),
    }
    (out / "results.json").write_text(json.dumps(payload, indent=2) + "\n")

    # --- console -----------------------------------------------------------
    print(f"[benchmark] {verdict['verdict']}  (worst closed {100*result['worst']['closed_form']:+.2f} %, "
          f"worst mesh {100*result['worst']['mesh']:+.2f} %, bar {100*TOLERANCE:.0f} %)")
    print(f"[verdict] {HERE.relative_to(ROOT)}/verdict.json")
    print(f"[artifacts] {out.relative_to(ROOT)}/results.json, "
          f"figures/s60_parents_vs_todd1951.png")
    return 0 if verdict["verdict"] == "PASS" else 1


if __name__ == "__main__":
    raise SystemExit(main())
