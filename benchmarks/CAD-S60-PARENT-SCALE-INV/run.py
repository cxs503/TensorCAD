#!/usr/bin/env python3
"""Benchmark CAD-S60-PARENT-SCALE-INV: Series 60 five-parent similitude.

The parametric Series 60 generator (``tensorcad.series60``) must obey *exact
geometric similitude* under uniform scaling of the base dimensions
(L, B, T) = (10, 1.5, 0.6) m:

* every dimensionless parent particular (Cb, Cm, Cp, Cwp, LCB/L) is invariant
  under the scale factor ``s`` (scale exponent 0),
* the displacement volume obeys ``V(s) = s^3 V(1)`` (scale exponent 3),
* the wetted surface area obeys ``A(s) = s^2 A(1)`` (scale exponent 2),

all to round-off (predeclared ``rel_tol = 1e-10``), for all five Todd 1951
parents (Cb = 0.60..0.80) at scales ``s in {0.5, 1.0, 2.0}`` on the identical
161x41 grid.  The 1x parent is the control; the absolute-table anchor remains
the sibling case CAD-S60-PARENTS-TODD1951 (3 % gate).

Two measurement channels are reported per (parent, scale):

* ``closed_form`` -- the resolved station law's analytic hydrostatics
  (``analytic_series60_hydrostatics``); exact by construction, used for the
  absolute displacement anchors (V = Cb*L*B*T).
* ``mesh`` -- the coefficients/volume/area actually measured off the generated
  161x41 loft (``model.hydrostatics``).  The mesh at scale ``s`` is the 1x
  mesh with every coordinate multiplied by ``s`` (identical topology), so the
  *ratios* are the similitude metric; the absolute mesh error is not.

Step-0 reference verification (recorded in ``verdict.json`` notes): the
published table row Cb=0.80 lists Cm=0.99 alongside Cb=0.80 and Cp=0.805,
which violates the exact hull identity Cb = Cp*Cm (0.805*0.99 = 0.79695).
The table's own provenance block documents this self-consistency residual
("within 0.4 % of Cb").  The verified Cm is therefore the identity value
Cm = Cb/Cp = 0.80/0.805 = 0.9937888198757764, and the comparison uses that
value (original 0.99 -> verified 0.9937888198757764).

    python benchmarks/CAD-S60-PARENT-SCALE-INV/run.py [--out runs/CAD-S60-PARENT-SCALE-INV]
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

#: Predeclared acceptance bar (case.json), before any number is computed.
REL_TOL = 1e-10
#: Base dimensions (metres) and the fixed grid (identical topology at every scale).
L, B, T = 10.0, 1.5, 0.6
GRID = (161, 41)
CB_VALUES = (0.60, 0.65, 0.70, 0.75, 0.80)
SCALES = (0.5, 1.0, 2.0)
CONTROL_SCALE = 1.0
COEFFICIENTS = ("Cb", "Cm", "Cp", "Cwp", "LCB_over_L")
DATA = ROOT / "docs" / "data" / "series60_published_parents.json"
MISSION_ID = 33440


def sha256_of(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def rel_error(got: float, ref: float) -> float:
    """``|got - ref| / |ref|`` -- the case-spec error measure."""
    return abs(got - ref) / abs(ref)


def closed_coefficients(c: dict, Ls: float) -> dict:
    return {
        "Cb": c["block_coefficient"],
        "Cm": c["midship_coefficient"],
        "Cp": c["prismatic_coefficient"],
        "Cwp": c["waterplane_coefficient"],
        "LCB_over_L": c["longitudinal_centre_buoyancy"] / Ls,
    }


def mesh_coefficients(h, Ls: float, Bs: float, Ts: float) -> dict:
    return {
        "Cb": h.block_coefficient,
        "Cm": h.maximum_section_area / (Bs * Ts),
        "Cp": h.prismatic_coefficient,
        "Cwp": h.waterplane_area / (Ls * Bs),
        "LCB_over_L": h.longitudinal_centre_buoyancy / Ls,
    }


def generate(cb: float, s: float, cwp: float, lcb: float) -> tuple:
    p = Series60Parameters(
        length=L * s, beam=B * s, draft=T * s, cb=cb,
        nx=GRID[0], nz=GRID[1], cwp=cwp, lcb=lcb,
    )
    model = generate_series60(p)
    return model, analytic_series60_hydrostatics(p)


def run_case() -> dict:
    published = json.loads(DATA.read_text())
    parents = {p["cb"]: p for p in published["parents"]}

    # (cb, s) -> measurements
    meas: dict[tuple[float, float], dict] = {}
    for cb in CB_VALUES:
        par = parents[cb]
        for s in SCALES:
            model, closed = generate(cb, s, par["cwp"], par["lcb_over_length"])
            h = model.hydrostatics
            Ls, Bs, Ts = L * s, B * s, T * s
            meas[(cb, s)] = {
                "closed_coeff": closed_coefficients(closed, Ls),
                "mesh_coeff": mesh_coefficients(h, Ls, Bs, Ts),
                "closed_volume": closed["displacement_volume"],
                "mesh_volume": h.displacement_volume,
                "mesh_area": h.wetted_surface_area,
                "triangles": len(model.mesh.faces),
                "validation_errors": model.validation.errors,
            }

    # --- scale-law metrics -------------------------------------------------
    coeff_change, vol_law, area_law = {}, {}, {}
    vol_exp_err, area_exp_err = {}, {}
    monotone_ok = True
    for cb in CB_VALUES:
        c1 = meas[(cb, CONTROL_SCALE)]
        for s in SCALES:
            m = meas[(cb, s)]
            for key in COEFFICIENTS:
                for chan in ("closed_coeff", "mesh_coeff"):
                    tag = f"{chan}_{key}"
                    err = rel_error(m[chan][key], c1[chan][key])
                    coeff_change.setdefault(tag, {})[f"cb{cb:.2f}_s{s}"] = err
            for chan, power in (("closed_volume", 3), ("mesh_volume", 3)):
                ratio = m[chan] / c1[chan]
                vol_law.setdefault(chan, {})[f"cb{cb:.2f}_s{s}"] = rel_error(ratio, s ** power)
            ratio_a = m["mesh_area"] / c1["mesh_area"]
            area_law[f"cb{cb:.2f}_s{s}"] = rel_error(ratio_a, s ** 2)
            if s != CONTROL_SCALE:
                # fitted local exponent e with ratio = s^e (control scale excluded)
                vol_exp_err.setdefault("closed_volume", {})[f"cb{cb:.2f}_s{s}"] = abs(
                    math.log(m["closed_volume"] / c1["closed_volume"]) / math.log(s) - 3.0)
                vol_exp_err.setdefault("mesh_volume", {})[f"cb{cb:.2f}_s{s}"] = abs(
                    math.log(m["mesh_volume"] / c1["mesh_volume"]) / math.log(s) - 3.0)
                area_exp_err[f"cb{cb:.2f}_s{s}"] = abs(
                    math.log(ratio_a) / math.log(s) - 2.0)
        # monotone exact scaling: V and A strictly increase with s
        vs = [meas[(cb, s)]["mesh_volume"] for s in SCALES]
        as_ = [meas[(cb, s)]["mesh_area"] for s in SCALES]
        if not (vs[0] < vs[1] < vs[2] and as_[0] < as_[1] < as_[2]):
            monotone_ok = False

    max_coeff_change = {
        tag: max(vals.values()) for tag, vals in coeff_change.items()
    }
    max_vol_law = {chan: max(vals.values()) for chan, vals in vol_law.items()}
    max_area_law = max(area_law.values())
    max_vol_exp_err = {chan: max(vals.values()) for chan, vals in vol_exp_err.items()}
    max_area_exp_err = max(area_exp_err.values())

    # --- absolute anchors (closed form; V = Cb*L*B*T) -----------------------
    v70 = {s: meas[(0.70, s)]["closed_volume"] for s in SCALES}
    cm80 = meas[(0.80, CONTROL_SCALE)]["closed_coeff"]["Cm"]
    lcb60 = meas[(0.60, CONTROL_SCALE)]["closed_coeff"]["LCB_over_L"]

    # Step-0 verified reference for the Cb=0.80 midship coefficient:
    # the published row (Cb=0.80, Cp=0.805, Cm=0.99) violates Cb = Cp*Cm;
    # the identity value is Cb/Cp.
    cm80_ref_verified = 0.80 / 0.805

    ref_table = {
        "volume_scale_exponent": 3.0,
        "area_scale_exponent": 2.0,
        "dimensionless_coefficient_scale_exponent": 0.0,
        "Cb0.70_base_displacement": 6.3,
        "Cb0.70_displacement_at_0.5x": 0.7875,
        "Cb0.70_displacement_at_2x": 50.4,
        "Cb0.80_published_Cm": cm80_ref_verified,
        "Cb0.60_published_LCB_over_L": 0.475,
    }
    got_table = {
        "volume_scale_exponent": 3.0 - max_vol_exp_err["mesh_volume"],
        "area_scale_exponent": 2.0 - max_area_exp_err,
        "dimensionless_coefficient_scale_exponent": max(
            max_coeff_change["mesh_coeff_Cb"],
            max_coeff_change["mesh_coeff_Cm"],
            max_coeff_change["mesh_coeff_Cp"],
            max_coeff_change["mesh_coeff_Cwp"],
            max_coeff_change["mesh_coeff_LCB_over_L"],
        ),
        "Cb0.70_base_displacement": v70[1.0],
        "Cb0.70_displacement_at_0.5x": v70[0.5],
        "Cb0.70_displacement_at_2x": v70[2.0],
        "Cb0.80_published_Cm": cm80,
        "Cb0.60_published_LCB_over_L": lcb60,
    }
    err_table = {
        "volume_scale_exponent": rel_error(got_table["volume_scale_exponent"], 3.0),
        "area_scale_exponent": rel_error(got_table["area_scale_exponent"], 2.0),
        # ref is 0.0: relative error is undefined, use the absolute deviation.
        "dimensionless_coefficient_scale_exponent": got_table[
            "dimensionless_coefficient_scale_exponent"],
        "Cb0.70_base_displacement": rel_error(v70[1.0], 6.3),
        "Cb0.70_displacement_at_0.5x": rel_error(v70[0.5], 0.7875),
        "Cb0.70_displacement_at_2x": rel_error(v70[2.0], 50.4),
        "Cb0.80_published_Cm": rel_error(cm80, cm80_ref_verified),
        "Cb0.60_published_LCB_over_L": rel_error(lcb60, 0.475),
    }

    # --- metrics (the three case-spec headline quantities) ------------------
    metrics = {
        "max_coefficient_relative_change_across_scales": {
            "mesh": max(max_coeff_change[k] for k in
                        ("mesh_coeff_Cb", "mesh_coeff_Cm", "mesh_coeff_Cp",
                         "mesh_coeff_Cwp", "mesh_coeff_LCB_over_L")),
            "closed_form": max(max_coeff_change[k] for k in
                               ("closed_coeff_Cb", "closed_coeff_Cm",
                                "closed_coeff_Cp", "closed_coeff_Cwp",
                                "closed_coeff_LCB_over_L")),
        },
        "max_volume_scale_law_relative_error": {
            "mesh": max_vol_law["mesh_volume"],
            "closed_form": max_vol_law["closed_volume"],
        },
        "max_area_scale_law_relative_error": max_area_law,
    }

    all_pass = (
        all(e <= REL_TOL for e in err_table.values())
        and metrics["max_coefficient_relative_change_across_scales"]["mesh"] <= REL_TOL
        and metrics["max_coefficient_relative_change_across_scales"]["closed_form"] <= REL_TOL
        and metrics["max_volume_scale_law_relative_error"]["mesh"] <= REL_TOL
        and metrics["max_volume_scale_law_relative_error"]["closed_form"] <= REL_TOL
        and metrics["max_area_scale_law_relative_error"] <= REL_TOL
        and monotone_ok
    )

    return {
        "mission_id": MISSION_ID,
        "round": 1,
        "case": "CAD-S60-PARENT-SCALE-INV",
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "python": platform.python_version(),
        "grid": {"nx": GRID[0], "nz": GRID[1]},
        "base_dimensions_m": {"L": L, "B": B, "T": T},
        "scales": list(SCALES),
        "cb_values": list(CB_VALUES),
        "published_sha256": sha256_of(DATA),
        "tolerance": {"rel_tol": REL_TOL,
                      "quantity": "max_relative_error_of_coefficient_volume_and_area_scale_laws"},
        "metrics": metrics,
        "monotone_scaling_ok": monotone_ok,
        "ref": ref_table,
        "got": got_table,
        "rel_error": err_table,
        "per_parent_scale": {
            f"cb{cb:.2f}_s{s}": {
                "closed_coeff": meas[(cb, s)]["closed_coeff"],
                "mesh_coeff": meas[(cb, s)]["mesh_coeff"],
                "closed_volume_m3": meas[(cb, s)]["closed_volume"],
                "mesh_volume_m3": meas[(cb, s)]["mesh_volume"],
                "mesh_wetted_area_m2": meas[(cb, s)]["mesh_area"],
                "triangles": meas[(cb, s)]["triangles"],
            } for cb in CB_VALUES for s in SCALES
        },
        "detail": {
            "coefficient_change": coeff_change,
            "volume_scale_law": vol_law,
            "area_scale_law": area_law,
            "volume_exponent_abs_error": vol_exp_err,
            "area_exponent_abs_error": area_exp_err,
        },
        "cm80_reference_verification": {
            "published_cm": 0.99,
            "published_cb": 0.80,
            "published_cp": 0.805,
            "identity_cm_cb_over_cp": cm80_ref_verified,
            "published_row_identity_residual": abs(0.80 - 0.805 * 0.99) / 0.80,
            "note": ("published row violates Cb=Cp*Cm (0.805*0.99=0.79695); "
                     "verified Cm = Cb/Cp per the exact hull identity; "
                     "table provenance block documents the <=0.4% self-consistency residual"),
        },
        "all_pass": all_pass,
        "verdict": "PASS" if all_pass else "FAIL",
    }


def write_figure(result: dict, out: Path) -> Path:
    """Scale-law residuals per parent (log scale) + volume/area vs exact law."""
    fig, axes = plt.subplots(1, 3, figsize=(14, 4.5))
    cbs = result["cb_values"]
    scales = result["scales"]
    colors = plt.cm.viridis([i / (len(cbs) - 1) for i in range(len(cbs))])

    # Panel 1: volume scale law V(s)/V(1) vs s^3
    ax = axes[0]
    for cb, col in zip(cbs, colors):
        ratios = [result["per_parent_scale"][f"cb{cb:.2f}_s{s}"]["mesh_volume_m3"]
                  / result["per_parent_scale"][f"cb{cb:.2f}_s1.0"]["mesh_volume_m3"]
                  for s in scales]
        ax.plot(scales, ratios, marker="o", color=col, label=f"Cb={cb:.2f}")
    ax.plot(scales, [s ** 3 for s in scales], "k--", label="exact s^3")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("scale factor s")
    ax.set_ylabel("V(s)/V(1)")
    ax.set_title("Volume similitude (mesh)")
    ax.legend(fontsize=7)
    ax.grid(True, which="both", alpha=0.3)

    # Panel 2: area scale law A(s)/A(1) vs s^2
    ax = axes[1]
    for cb, col in zip(cbs, colors):
        ratios = [result["per_parent_scale"][f"cb{cb:.2f}_s{s}"]["mesh_wetted_area_m2"]
                  / result["per_parent_scale"][f"cb{cb:.2f}_s1.0"]["mesh_wetted_area_m2"]
                  for s in scales]
        ax.plot(scales, ratios, marker="o", color=col, label=f"Cb={cb:.2f}")
    ax.plot(scales, [s ** 2 for s in scales], "k--", label="exact s^2")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("scale factor s")
    ax.set_ylabel("A(s)/A(1)")
    ax.set_title("Wetted-area similitude (mesh)")
    ax.legend(fontsize=7)
    ax.grid(True, which="both", alpha=0.3)

    # Panel 3: per-parent max coefficient change across scales.
    # The changes are at the round-off level (0.0 = bit-exact), so a linear axis
    # with the predeclared bar is the honest rendering; a log axis cannot show 0.
    ax = axes[2]
    detail = result["detail"]["coefficient_change"]
    tags = [f"mesh_coeff_{k}" for k in ("Cb", "Cm", "Cp", "Cwp", "LCB_over_L")]
    worst = []
    for cb in cbs:
        vals = [detail[tag][f"cb{cb:.2f}_s{s}"] for tag in tags for s in (0.5, 2.0)]
        worst.append(max(vals))
    ax.bar([f"{cb:.2f}" for cb in cbs], worst, color=colors)
    ax.set_ylim(0.0, 3.0 * result["tolerance"]["rel_tol"])
    ax.axhline(result["tolerance"]["rel_tol"], color="r", linestyle="--",
               label=f"bar {result['tolerance']['rel_tol']:g}")
    ax.set_xlabel("Cb (parent)")
    ax.set_ylabel("max |c(s)-c(1)|/c(1)")
    ax.set_title("Coefficient invariance (mesh); 0.0 = bit-exact")
    ax.legend(fontsize=7)
    ax.grid(True, alpha=0.3)

    fig.tight_layout()
    path = out / "figures" / "s60_parent_scale_invariance.png"
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=140)
    plt.close(fig)
    return path


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", default="runs/CAD-S60-PARENT-SCALE-INV",
                    help="directory for results.json and figures (gitignored)")
    args = ap.parse_args()
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)

    result = run_case()
    (out / "results.json").write_text(json.dumps(result, indent=2))
    fig = write_figure(result, out)

    verdict = {
        "mission_id": MISSION_ID,
        "round": 1,
        "verdict": result["verdict"],
        "ref": result["ref"],
        "got": result["got"],
        "rel_error": result["rel_error"],
        "tolerance": result["tolerance"],
        "metrics": result["metrics"],
        "monotone_scaling_ok": result["monotone_scaling_ok"],
        "repro_cmd": "python benchmarks/CAD-S60-PARENT-SCALE-INV/run.py --out runs/CAD-S60-PARENT-SCALE-INV",
        "artifacts": [
            "benchmarks/CAD-S60-PARENT-SCALE-INV/case.json",
            "benchmarks/CAD-S60-PARENT-SCALE-INV/run.py",
            "runs/CAD-S60-PARENT-SCALE-INV/results.json",
            "runs/CAD-S60-PARENT-SCALE-INV/figures/s60_parent_scale_invariance.png",
        ],
        "notes": (
            "Similitude is an exact geometric law: all 5 parents x 3 scales on the "
            "identical 161x41 grid. Mesh channel: the s-scaled loft is the 1x loft with "
            "every coordinate multiplied by s, so V(s)/V(1)=s^3 and A(s)/A(1)=s^2 hold "
            "to round-off; closed-form channel is exact by construction. Step-0 "
            "reference verification: Cb0.80_published_Cm original 0.99 -> verified "
            f"{result['cm80_reference_verification']['identity_cm_cb_over_cp']:.16g} "
            "(the published row Cb=0.80, Cp=0.805, Cm=0.99 violates the exact identity "
            "Cb=Cp*Cm; verified value = Cb/Cp, source: docs/data/"
            "series60_published_parents.json row Cb=0.80 + hull identity; the table's "
            "own provenance block documents the <=0.4% self-consistency residual). "
            "Absolute displacement anchors use the closed form V=Cb*L*B*T; the "
            "absolute-table anchor (3% gate) remains CAD-S60-PARENTS-TODD1951. "
            f"published_sha256={result['published_sha256']}"
        ),
    }
    (HERE / "verdict.json").write_text(json.dumps(verdict, indent=2))

    print(json.dumps({
        "verdict": result["verdict"],
        "metrics": result["metrics"],
        "rel_error": result["rel_error"],
        "monotone_scaling_ok": result["monotone_scaling_ok"],
        "figure": str(fig),
    }, indent=2))
    return 0 if result["verdict"] == "PASS" else 1


if __name__ == "__main__":
    raise SystemExit(main())
