#!/usr/bin/env python3
"""Benchmark runner for CAD-TORUS-VOLUME-LADDER.

Mesh-integrated volume of a torus (R=2.0, r=1.0) at three grid resolutions
(64x32, 128x64, 256x128) must converge monotonically to the Pappus
centroid-theorem value V = 2*pi^2*R*r^2 = 4*pi^2 = 39.48 m^3.

Two independent summation routes are reported per rung:
  * divergence-theorem form  ``mesh.volume()``   (V = 1/6 sum a.(b x c))
  * centroid-tet form        ``volume_by_tet_centroid`` (V = sum det(a-C,b-C,c-C)/6)
Their agreement is implementation evidence, not independent physics; the
benchmark verdict is taken on the divergence-theorem route against Pappus.
"""
from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# Ensure the work tree is on sys.path so `tensorcad` imports correctly.
ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from tensorcad.mesh_volume import (
    analytic_torus_volume,
    torus_mesh,
    volume_by_tet_centroid,
    mean_edge_length,
)


def run_benchmark(out_dir: str) -> dict:
    out_path = Path(out_dir)
    out_path.mkdir(parents=True, exist_ok=True)

    # Load case config
    case_path = Path(__file__).parent / "case.json"
    with open(case_path) as f:
        case = json.load(f)

    params = case["params"]
    ref = case["ref"][0]
    R = float(params["R_m"])
    r = float(params["r_m"])
    grids = params["grids"]
    rel_tol = float(case["tolerance"]["rel_tol"])

    # Analytic reference (Pappus centroid theorem)
    ref_volume = analytic_torus_volume(R, r)
    assert abs(ref_volume - float(ref["value"])) < 1e-12, (
        f"in-repo closed form {ref_volume} disagrees with case ref {ref['value']}"
    )

    results = []
    for i, (nu, nv) in enumerate(grids):
        mesh = torus_mesh(R, r, nu=nu, nv=nv)
        measured = mesh.volume()                 # divergence-theorem route
        tet = volume_by_tet_centroid(mesh)       # centroid-tet cross-check route
        rel_err = (measured - ref_volume) / ref_volume
        tet_rel_err = (tet - ref_volume) / ref_volume
        h = mean_edge_length(mesh)
        result = {
            "rung": i + 1,
            "grid": {"nu": nu, "nv": nv},
            "triangles": len(mesh.faces),
            "vertices": len(mesh.points),
            "mean_edge_length": h,
            "mesh_values": {
                "volume": measured,
                "tet_volume": tet,
            },
            "rel_errors": {
                "volume": rel_err,
                "tet_volume": tet_rel_err,
            },
            "abs_rel_errors": {
                "volume": abs(rel_err),
                "tet_volume": abs(tet_rel_err),
            },
            "route_difference": abs(measured - tet) / abs(ref_volume),
        }
        results.append(result)

    # Monotonicity: abs(rel_err) must decrease rung-to-rung for volume
    vol_errors = [res["abs_rel_errors"]["volume"] for res in results]
    monotonic = all(
        vol_errors[j] > vol_errors[j + 1] for j in range(len(vol_errors) - 1)
    )

    # Tolerance at finest rung
    finest = results[-1]
    vol_err_finest = finest["abs_rel_errors"]["volume"]
    pass_tol = vol_err_finest <= rel_tol

    verdict = "PASS" if (monotonic and pass_tol) else "FAIL"

    # Observed convergence order (least-squares slope of log|err| vs log h)
    hs = np.log([res["mean_edge_length"] for res in results])
    es = np.log([res["abs_rel_errors"]["volume"] for res in results])
    order = float(np.polyfit(hs, es, 1)[0])

    output = {
        "mission_id": "m29654",
        "round": 1,
        "verdict": verdict,
        "ref": {"volume": ref_volume},
        "got": {res["rung"]: res["mesh_values"] for res in results},
        "rel_error": {res["rung"]: res["rel_errors"] for res in results},
        "abs_rel_error": {res["rung"]: res["abs_rel_errors"] for res in results},
        "tolerance": {"rel_tol": rel_tol, "quantity": case["tolerance"]["quantity"]},
        "monotonicity": monotonic,
        "observed_order": order,
        "repro_cmd": f"python {Path(__file__).relative_to(ROOT)} --out {out_dir}",
        "artifacts": [
            str(out_path / "results.json"),
            str(out_path / "verdict.json"),
            str(out_path / "convergence.png"),
        ],
        "notes": (
            f"Verdict: {verdict}. Monotonicity: {monotonic}. "
            f"Finest rung (256x128) abs rel volume error = {vol_err_finest:.6f} "
            f"(< {rel_tol:.2f} tolerance). Observed convergence order ~ {order:.2f} "
            f"(O(h^2) expected for piecewise-linear surface). "
            f"Cross-check: in-repo analytic_torus_volume(2,1) = {ref_volume:.12f} "
            f"matches case ref exactly; the spec locator 'analytic_solids.py' is "
            f"corrected to tensorcad/mesh_volume.py (the torus closed form lives there)."
        ),
    }

    # Save results
    with open(out_path / "results.json", "w") as f:
        json.dump(output, f, indent=2)
    # Verdict file (benchmark contract: overwrite any stale file from a prior round)
    with open(Path(__file__).parent / "verdict.json", "w") as f:
        json.dump(output, f, indent=2)

    # Convergence figure: |rel err| vs rung, with the 2% tolerance band
    fig, ax = plt.subplots(figsize=(6, 4))
    rungs = [res["rung"] for res in results]
    ax.semilogy(rungs, vol_errors, "o-", label="|rel err| volume (divergence route)")
    ax.semilogy(rungs, [res["abs_rel_errors"]["tet_volume"] for res in results],
                "s--", label="|rel err| volume (centroid-tet route)")
    ax.axhline(rel_tol, color="r", ls=":", label=f"tolerance {rel_tol:.2f}")
    ax.set_xlabel("rung (nu x nv)")
    ax.set_xticks(rungs)
    ax.set_xticklabels([f"{g[0]}x{g[1]}" for g in grids])
    ax.set_ylabel("abs relative volume error")
    ax.set_title("CAD-TORUS-VOLUME-LADDER: torus volume vs Pappus 4*pi^2")
    ax.legend()
    ax.grid(True, which="both", alpha=0.3)
    fig.tight_layout()
    fig.savefig(out_path / "convergence.png", dpi=150)

    print(json.dumps(output, indent=2))
    return output


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=str, default="runs/case_cad_torus_volume_ladder")
    args = parser.parse_args()
    run_benchmark(args.out)
