#!/usr/bin/env python3
"""Benchmark runner for CAD-CSG-NAPKIN-RING.

Composes the napkin-ring solid as a CSG boolean difference
``difference(SphereField(R), CylinderField(a, H))`` with the standard
``max(a, -b)`` SDF operator from :mod:`tensorcad.csg`, extracts a watertight
triangle mesh at three resolution rungs with :func:`tensorcad.geometry_field.to_mesh`
(marching tetrahedra over the composed field), and compares the mesh volume
against the classic height-only closed form of the napkin-ring problem:

    h = 2*sqrt(R^2 - a^2),   V = (pi/6) * h^3   (independent of R)

All reference numbers are computed in-repo from the case parameters
(zero hand-copy). The gate is predeclared in case.json:
``rel_err < rel_tol`` at the finest rung (192) and ``abs(rel_err)``
decreasing rung to rung.

Usage:
    python benchmarks/CAD-CSG-NAPKIN-RING/run.py --out runs/case_cad_csg_napkin_ring
"""
from __future__ import annotations

import argparse
import json
import math
import sys
import time
from pathlib import Path

import numpy as np

from tensorcad.csg import difference
from tensorcad.geometry_field import CylinderField, SphereField, to_mesh

HERE = Path(__file__).resolve().parent


def napkin_ring_reference(R: float, a: float) -> tuple[float, float]:
    """Closed form of the napkin-ring problem, evaluated in-repo.

    Returns ``(h, V)`` with ``h = 2*sqrt(R^2 - a^2)`` and ``V = (pi/6) h^3``.
    The volume is independent of the sphere radius -- the classic result.
    """
    if a >= R:
        raise ValueError("hole radius must be smaller than sphere radius")
    h = 2.0 * math.sqrt(R * R - a * a)
    return h, math.pi / 6.0 * h ** 3


def main() -> int:
    parser = argparse.ArgumentParser(description="CAD-CSG-NAPKIN-RING benchmark")
    parser.add_argument("--out", type=str, default="runs/case_cad_csg_napkin_ring",
                        help="Output directory")
    parser.add_argument("--mission-id", type=str, default="m31751",
                        help="Mission id stamped into verdict.json")
    parser.add_argument("--round", type=int, default=1,
                        help="Benchmark round stamped into verdict.json")
    args = parser.parse_args()

    case = json.loads((HERE / "case.json").read_text())
    p = case["params"]
    R, a, H = p["R_m"], p["a_m"], p["cylinder_height_m"]
    rungs = list(p["rungs"])
    rel_tol = case["tolerance"]["rel_tol"]
    out_dir = Path(args.out)
    out_dir.mkdir(parents=True, exist_ok=True)

    # Reference, computed in-repo (zero hand-copy).
    h_ref, V_ref = napkin_ring_reference(R, a)
    spec_ref = case["ref"][0]["value"]
    ref_check = math.isclose(V_ref, spec_ref, rel_tol=0.0, abs_tol=1e-12)

    # The composed solid: sphere minus coaxial cylinder (tall enough to pierce).
    sphere = SphereField(radius=R, center=(0.0, 0.0, 0.0))
    cylinder = CylinderField(radius=a, height=H, center=(0.0, 0.0, 0.0), axis=(0.0, 0.0, 1.0))
    field = difference(sphere, cylinder)

    results = []
    rel_errors = []
    all_watertight = True
    t0 = time.time()
    for rung in rungs:
        t_rung = time.time()
        sampled = to_mesh(field, resolution=rung)
        mesh = sampled.mesh
        signed_volume = float(sampled.report.signed_volume)
        volume = abs(signed_volume)
        watertight = bool(sampled.report.watertight)
        all_watertight = all_watertight and watertight
        rel_err = abs(volume - V_ref) / abs(V_ref)
        rel_errors.append(rel_err)
        results.append({
            "rung": rung,
            "n_vertices": len(mesh.vertices),
            "n_faces": len(mesh.faces),
            "signed_volume_m3": signed_volume,
            "volume_m3": volume,
            "rel_error": rel_err,
            "watertight": watertight,
            "edge_manifold": bool(sampled.report.edge_manifold),
            "euler_characteristic": int(sampled.report.euler_characteristic),
            "seconds": round(time.time() - t_rung, 3),
        })
        # Keep the finest mesh for the report figure.
        if rung == rungs[-1]:
            np.save(out_dir / "finest_vertices.npy",
                    np.asarray(mesh.vertices, dtype=np.float64))
            np.save(out_dir / "finest_faces.npy",
                    np.asarray(mesh.faces, dtype=np.int64))

    # Predeclared gates (case.json): finest-rung gate + rung-to-rung monotonicity.
    finest_err = rel_errors[-1]
    gate_finest = finest_err < rel_tol
    monotonic = all(b < a_ for a_, b in zip(rel_errors, rel_errors[1:]))
    verdict = "PASS" if (gate_finest and monotonic and all_watertight) else "FAIL"

    verdict_data = {
        "mission_id": args.mission_id,
        "round": args.round,
        "verdict": verdict,
        "ref": {
            "napkin_ring_volume": V_ref,
            "ring_height": h_ref,
            "spec_ref_value": spec_ref,
            "spec_ref_matches_inrepo": ref_check,
            "source": case["ref"][0]["source"],
        },
        "got": {
            "napkin_ring_volume": results[-1]["volume_m3"],
            "rung": rungs[-1],
        },
        "rel_error": {
            "napkin_ring_volume": finest_err,
        },
        "tolerance": case["tolerance"],
        "gates": {
            "finest_rung_rel_err_lt_rel_tol": gate_finest,
            "monotonic_decrease": monotonic,
            "watertight_all_rungs": all_watertight,
        },
        "ladder": results,
        "repro_cmd": f"python benchmarks/CAD-CSG-NAPKIN-RING/run.py --out {out_dir}",
        "artifacts": [
            str(out_dir / "results.json"),
            str(out_dir / "verdict.json"),
            str(out_dir / "finest_vertices.npy"),
            str(out_dir / "finest_faces.npy"),
        ],
        "notes": (
            f"CSG difference(SphereField(R={R}), CylinderField(a={a}, H={H})) extracted by "
            f"marching tetrahedra at rungs {rungs}; in-repo ref V=(pi/6)h^3, h=2*sqrt(R^2-a^2)="
            f"{h_ref:.15f} (matches spec ref: {ref_check}); finest rel_err={finest_err:.6e} "
            f"{'<' if gate_finest else '>='} {rel_tol}; monotonic={'YES' if monotonic else 'NO'}; "
            f"watertight={'YES' if all_watertight else 'NO'}; total {time.time() - t0:.1f} s"
        ),
    }

    (out_dir / "results.json").write_text(json.dumps(results, indent=2))
    (out_dir / "verdict.json").write_text(json.dumps(verdict_data, indent=2))
    # Canonical verdict lives with the case (overwrites any relayed stale file).
    (HERE / "verdict.json").write_text(json.dumps(verdict_data, indent=2))
    print(json.dumps(verdict_data, indent=2))
    return 0 if verdict == "PASS" else 1


if __name__ == "__main__":
    sys.exit(main())
