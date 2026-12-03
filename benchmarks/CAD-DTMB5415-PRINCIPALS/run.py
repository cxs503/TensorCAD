#!/usr/bin/env python3
"""Benchmark runner for CAD-DTMB5415-PRINCIPALS.

The parametric DTMB 5415 reconstruction at its reference configuration
(``v = 0`` of the 27-variable design space) must reproduce the design-space
dataset's published principal particulars -- Lpp, moulded beam, design draft,
displacement volume and block coefficient -- at full scale, within the
predeclared 3 % band (``README_PARTICULARS_TOLERANCE``).

Everything reuses existing TensorCAD capability, no new solver:

* reference values are computed **in code** by
  :func:`tensorcad.dtmb5415.readme_reference` from the dataset's own README
  model-scale table (Lpp 5.720 m, B 0.760 m, T 0.248 m, 0.549 t at
  rho = 998.5 kg/m^3) scaled by ``lambda = 142 / 5.720`` -- nothing is
  transcribed by hand, and the ``case.json`` reference block is cross-checked
  against it (a mismatch aborts the run);
* the waterline is the README draft scaled to full size (``DRAFT_M``),
  *not* a plane back-solved from a target displacement (that made round 0
  circular);
* the measured particulars come from
  :meth:`tensorcad.dtmb5415.DTMB5415Space.hydrostatics` at ``v = 0``:
  displacement volume by trapezoidal integration of the waterline-clipped
  half-section areas, beam as the waterline breadth, and the Lpp proxy as the
  girth-mean station span (transom -> stem, end-station means), which excludes
  the bulbous-bow tip and rudder overhang that push the raw point-cloud span
  to 151.9 m.

    python benchmarks/CAD-DTMB5415-PRINCIPALS/run.py --out runs/case_cad_dtmb5415_principals

Writes ``result.json`` and ``principals.png`` into the output directory and the
``verdict.json`` into the benchmark directory (the committed artifact).  Prints
the verdict and exits non-zero when a gate breaks.
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

_REPO_ROOT = Path(__file__).resolve().parents[2]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))

from tensorcad.dtmb5415 import (  # noqa: E402
    DRAFT_M,
    README_PARTICULARS_TOLERANCE,
    WATERLINE_Z,
    DTMB5415Space,
    readme_reference,
)

#: case.json quantity key -> (hydrostatics key, readme_reference key)
QUANTITIES = {
    "length_between_perpendiculars": ("length_stations_m", "Lpp_m"),
    "beam_moulded": ("beam_waterline_m", "beam_m"),
    "draft_design": ("draft_m", "draft_m"),
    "displacement_volume": ("displacement_volume_m3", "displacement_volume_m3"),
    "block_coefficient": ("cb", "cb"),
}


def run_benchmark(out_dir: str) -> dict:
    t0 = time.time()
    bench_dir = Path(__file__).resolve().parent
    case = json.loads((bench_dir / "case.json").read_text())
    out_path = Path(out_dir)
    out_path.mkdir(parents=True, exist_ok=True)

    # -- reference: computed in code, then cross-checked against case.json ----
    ref = readme_reference()
    for entry in case["ref"]:
        key = entry["quantity"]
        if key not in QUANTITIES:
            raise ValueError(f"case.json references unknown quantity {key!r}")
        _, ref_key = QUANTITIES[key]
        code_val = float(ref[ref_key])
        if abs(code_val - float(entry["value"])) > 1e-9 * max(1.0, abs(code_val)):
            raise RuntimeError(
                f"case.json reference for {key} ({entry['value']}) disagrees with "
                f"readme_reference() ({code_val}) -- do not trust the case file"
            )
    tol = float(case["tolerance"]["rel_tol"])
    if abs(tol - README_PARTICULARS_TOLERANCE) > 1e-12:
        raise RuntimeError(
            f"case.json tolerance {tol} != predeclared README_PARTICULARS_TOLERANCE "
            f"{README_PARTICULARS_TOLERANCE} -- the band was declared before the run"
        )

    # -- measurement: v = 0 reference hull at the README design draft ---------
    space = DTMB5415Space()
    hydro = space.hydrostatics(None)  # waterline_z defaults to WATERLINE_Z = DRAFT_M

    got, rel_error, rows = {}, {}, []
    for key, (hydro_key, ref_key) in QUANTITIES.items():
        g, r = float(hydro[hydro_key]), float(ref[ref_key])
        e = abs(g - r) / abs(r)
        got[key] = g
        rel_error[key] = e
        rows.append({
            "quantity": key,
            "reference": r,
            "got": g,
            "rel_error": e,
            "pass": e <= tol,
        })

    max_err = max(rel_error.values())
    verdict = "PASS" if max_err <= tol else "FAIL"

    # internal consistency: Cb * L * B * T must reproduce the integrated volume
    identity = float(hydro["cb"] * hydro["length_stations_m"]
                     * hydro["beam_waterline_m"] * hydro["draft_m"])
    identity_rel = abs(identity - hydro["displacement_volume_m3"]) / hydro["displacement_volume_m3"]

    # waterline sensitivity: the volume is measured at the README draft, not tuned
    import numpy as np
    sweep = []
    for dz in (-0.15, -0.075, 0.0, 0.075, 0.15):
        h = space.hydrostatics(None, waterline_z=float(WATERLINE_Z + dz))
        sweep.append({
            "waterline_z_m": float(h["waterline_z_m"]),
            "displacement_volume_m3": h["displacement_volume_m3"],
            "cb": h["cb"],
            "beam_m": h["beam_waterline_m"],
        })

    output = {
        "mission_id": "m29821",
        "round": 1,
        "verdict": verdict,
        "ref": {k: float(ref[QUANTITIES[k][1]]) for k in QUANTITIES},
        "got": got,
        "rel_error": rel_error,
        "tolerance": {
            "rel_tol": tol,
            "quantity": "max_abs_rel_error_over_principal_particulars (predeclared 3% band, README_PARTICULARS_TOLERANCE)",
        },
        "table": rows,
        "cb_identity": {
            "cb_L_B_T_m3": identity,
            "integrated_m3": hydro["displacement_volume_m3"],
            "rel_diff": identity_rel,
            "pass": identity_rel < 1e-6,
        },
        "waterline": {
            "used_m": float(WATERLINE_Z),
            "derivation": "0.248 m (README) * 142 / 5.720 = DRAFT_M; not back-solved from a target volume",
            "sweep": sweep,
        },
        "repro_cmd": f"python {bench_dir.relative_to(_REPO_ROOT) / 'run.py'} --out {out_path}",
        "artifacts": [
            str(out_path / "result.json"),
            str((bench_dir / "verdict.json").relative_to(_REPO_ROOT)),
            str(out_path / "principals.png"),
        ],
        "notes": (
            f"Verdict: {verdict}. v=0 reference hull at the README design draft "
            f"({WATERLINE_Z:.4f} m). Max abs rel error {max_err:.4%} over the five "
            f"principal particulars vs the predeclared {tol:.0%} band. Lpp proxy = "
            f"girth-mean station span (excludes bulb/rudder overhang; raw cloud span "
            f"151.9 m). Cb*L*B*T identity rel diff {identity_rel:.1e}."
        ),
        "wall_clock_s": round(time.time() - t0, 1),
    }

    with open(out_path / "result.json", "w") as f:
        json.dump(output, f, indent=2)
    with open(bench_dir / "verdict.json", "w") as f:
        json.dump(output, f, indent=2)

    # -- figure: ref-vs-got bars + waterline sensitivity ----------------------
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
        keys = list(QUANTITIES)
        lbl = ["Lpp", "B", "T", "Vol", "Cb"]
        refv = np.array([float(ref[QUANTITIES[k][1]]) for k in keys])
        gotv = np.array([got[k] for k in keys])
        pct = 100.0 * (gotv - refv) / refv
        bars = ax[0].bar(lbl, pct, color=["#2f855a" if abs(p) < tol * 100 else "#c53030"
                                          for p in pct])
        ax[0].axhline(tol * 100, ls=":", color="k")
        ax[0].axhline(-tol * 100, ls=":", color="k")
        ax[0].set_ylabel("rebuilt vs README-scaled reference (%)")
        ax[0].set_title(f"principal particulars: max |err| = {max(abs(p) for p in pct):.2f}% (band {tol * 100:.0f}%)")
        for b, p in zip(bars, pct):
            ax[0].text(b.get_x() + b.get_width() / 2, p + (0.1 if p >= 0 else -0.35),
                       f"{p:+.2f}%", ha="center", fontsize=8)
        ax[0].set_ylim(-4, 4)
        zs = [s["waterline_z_m"] for s in sweep]
        vs = [s["displacement_volume_m3"] for s in sweep]
        ax[1].plot(zs, vs, "o-", color="#2b6cb0", label="rebuilt hull V(z)")
        ax[1].axhline(ref["displacement_volume_m3"], color="#c53030", ls="--",
                     label="README-scaled volume")
        ax[1].axvline(WATERLINE_Z, color="k", ls=":", label=f"design draft {WATERLINE_Z:.3f} m")
        ax[1].set_xlabel("waterline z (m)")
        ax[1].set_ylabel("displaced volume (m$^3$)")
        ax[1].legend(fontsize=7)
        ax[1].set_title("volume is measured at the design draft, not tuned")
        fig.tight_layout()
        fig.savefig(out_path / "principals.png", dpi=140)
        plt.close(fig)
    except Exception as exc:  # figure is a nicety, not a gate
        print(f"[warn] figure not written: {exc}", file=sys.stderr)

    print(json.dumps({
        "verdict": verdict,
        "table": [{"q": r["quantity"], "ref": round(r["reference"], 5),
                   "got": round(r["got"], 5), "rel_err": round(r["rel_error"], 6),
                   "pass": r["pass"]} for r in rows],
        "max_abs_rel_error": max_err,
        "tolerance": tol,
        "wall_clock_s": output["wall_clock_s"],
    }, indent=2))
    return output


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=str, default="runs/case_cad_dtmb5415_principals")
    args = parser.parse_args()
    result = run_benchmark(args.out)
    sys.exit(0 if result["verdict"] == "PASS" else 1)
