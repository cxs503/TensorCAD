"""DTMB5415 gold round trip: gold STL -> NURBS loft -> IGES -> import -> measure.

Companion to ``benchmarks/verified/iges_import/run_benchmark.py`` for the one specimen
that needs the platform gold mesh, which cluster nodes cannot read (the data tree is
control-plane only).  Runs locally in ~1 minute.  Every number in the output JSON is read
back from the run it just performed.

Reproduce (from the repository root, where the gold mesh is readable)::

    python tools/measure_iges_pipe_gold.py --out-dir runs/gap_t1_iges
"""
from __future__ import annotations

import argparse
import hashlib
import json
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "benchmarks" / "verified" / "iges_import"))

import numpy as np  # noqa: E402

from gold_loft import loft_gold_hull, read_stl, section_polyline  # noqa: E402
from tensorcad.geomquality.io import write_iges  # noqa: E402
from tensorcad.geometry import load_cad_geometry  # noqa: E402

GOLD = Path("/root/ship-performance-platform/backend/data/geometry/ships/DTMB5415_Hull_exact.stl")
TOLERANCE = 3.0  # per-cent, the acceptance threshold of the anchor


def _mesh_volume(vertices, faces) -> float:
    points = np.asarray(vertices, dtype=float)
    triangles = points[np.asarray(faces, dtype=int)]
    cross = np.cross(triangles[:, 1] - triangles[:, 0], triangles[:, 2] - triangles[:, 0])
    return float(np.einsum("ij,ij->i", triangles[:, 0], cross).sum() / 6.0)


def _resample(points: np.ndarray, count: int) -> np.ndarray:
    steps = np.linalg.norm(np.diff(points, axis=0), axis=1)
    total = steps.sum()
    if total <= 0:
        return points
    cumulative = np.concatenate([[0.0], np.cumsum(steps)]) / total
    targets = np.linspace(0.0, 1.0, count)
    return np.stack([np.interp(targets, cumulative, points[:, axis]) for axis in range(3)], axis=1)


def _section_deviation(gold_triangles, vertices, faces, *, stations: int = 15) -> dict:
    points = np.asarray(vertices, dtype=float)
    triangles = points[np.asarray(faces, dtype=int)]
    x_min = max(gold_triangles[:, :, 0].min(), triangles[:, :, 0].min())
    x_max = min(gold_triangles[:, :, 0].max(), triangles[:, :, 0].max())
    length = x_max - x_min
    distances: list[float] = []
    for fraction in np.linspace(0.05, 0.95, stations):
        x0 = x_min + fraction * length
        gold_chains = section_polyline(gold_triangles, float(x0))
        mesh_chains = section_polyline(triangles, float(x0))
        if not gold_chains or not mesh_chains:
            continue
        gold = max(gold_chains, key=lambda c: np.ptp(c[:, 1]))
        mesh = max(mesh_chains, key=lambda c: np.ptp(c[:, 1]))
        z_limit = min(gold[:, 2].max(), mesh[:, 2].max()) - 0.02
        gold = gold[gold[:, 2] <= z_limit]
        mesh = mesh[mesh[:, 2] <= z_limit]
        if len(gold) < 4 or len(mesh) < 4:
            continue
        gold_s = _resample(gold, 240)
        mesh_s = _resample(mesh, 240)
        # (G,1,2) - (1,M,2) -> (G,M,2): per-gold-point distance to the nearest mesh point
        # in (y, z).  The earlier (G,2,1) - (1,M,2) form did not broadcast (2 vs M).
        delta = gold_s[:, None, 1:] - mesh_s[None, :, 1:]
        distances.extend(np.sqrt((delta ** 2).sum(axis=2)).min(axis=1).tolist())
    if not distances:
        return {"mean": None, "max": None, "pct_L": None, "stations": 0}
    values = np.asarray(distances)
    return {"mean": float(values.mean()), "max": float(values.max()),
            "pct_L": float(100.0 * values.mean() / length), "stations": stations}


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--out-dir", default="runs/gap_t1_iges")
    args = parser.parse_args(argv)
    if not GOLD.exists():
        print(f"gold mesh not readable: {GOLD}")
        return 2

    out = ROOT / args.out_dir
    out.mkdir(parents=True, exist_ok=True)
    inputs = ROOT / "artifacts" / "gap_t1_iges" / "inputs"
    inputs.mkdir(parents=True, exist_ok=True)

    started = time.time()
    gold_triangles = read_stl(GOLD)
    brep, info = loft_gold_hull(gold_triangles, stations=41, girth_samples=41)
    target = inputs / "DTMB5415_gold_loft.iges"
    write_iges(target, brep)

    clock = time.time()
    mesh, report = load_cad_geometry(target)
    seconds = time.time() - clock
    volume = _mesh_volume(mesh.vertices, mesh.faces)
    after = report["after_repair"]
    deviation = _section_deviation(gold_triangles, mesh.vertices, mesh.faces)

    # Reference = the gold mesh's own signed volume (divergence theorem over its triangles,
    # independent of the triangulation the pipeline produces); the deviation is measured on
    # transverse sections.
    tri = gold_triangles  # (N, 3, 3): N triangles x 3 corners x 3 coords
    ref_volume = float(np.einsum("ij,ij->i", tri[:, 0],
                                 np.cross(tri[:, 1] - tri[:, 0], tri[:, 2] - tri[:, 0])).sum() / 6.0)

    record = {
        "name": "DTMB5415_gold_loft",
        "input": str(target.relative_to(ROOT)),
        "input_sha256": hashlib.sha256(target.read_bytes()).hexdigest(),
        "gold_sha256": hashlib.sha256(GOLD.read_bytes()).hexdigest(),
        "gold_faces": int(len(gold_triangles)),
        "loft": info,
        "seconds": round(seconds, 2),
        "triangles": int(after["triangles"]),
        "watertight": bool(after["watertight"]),
        "components": int(after["components"]),
        "closed_components": int(after["closed_components"]),
        "gates": {k: bool(v["passed"]) for k, v in report["gates"].items()},
        "gates_passed": all(v["passed"] for v in report["gates"].values()),
        "ref_volume_gold_stl": ref_volume,
        "got_volume_mesh": volume,
        "volume_error_pct": 100.0 * (volume - ref_volume) / ref_volume,
        "within_3pct": bool(abs(100.0 * (volume - ref_volume) / ref_volume) < TOLERANCE),
        "deviation_vs_gold": deviation,
    }
    (out / "DTMB5415_gold_loft.report.json").write_text(
        json.dumps(report, indent=2, default=str))
    (out / "DTMB5415_gold_evidence.json").write_text(
        json.dumps({"anchor": "GAP-CAD-T1-IGES-PIPE", "tolerance_pct": TOLERANCE,
                    "elapsed_seconds": round(time.time() - started, 1),
                    "file": record}, indent=2, default=str))
    print(json.dumps({k: record.get(k) for k in
                      ("triangles", "watertight", "gates_passed", "volume_error_pct",
                       "within_3pct", "deviation_vs_gold")}, indent=1, default=str))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
