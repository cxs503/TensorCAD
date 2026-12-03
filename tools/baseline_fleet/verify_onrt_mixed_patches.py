"""Replay the mixed-sheet ONRT geometry against both published displacement bases."""
import argparse
from dataclasses import fields
import json
import math
from pathlib import Path

from tensorcad.fleet_baseline import ShipSpec, build_ship


ROOT = Path(__file__).resolve().parents[2]
SPEC = ROOT / "benchmarks/verified/baseline_fleet/fleet_specs.json"
RECORD = ROOT / "docs/benchmarks/onrt-mixed-patches/result.json"


def summarize(result, density, references):
    source = result["source"]
    trim = source["trim_sampling"]
    volume = result["derived"]["volume_m3"]
    return {
        "samples_per_metre": density,
        "bounded_used": trim["patches_used"],
        "free_used": trim["independent_free_surfaces"],
        "interval_sampled_basis_de": [row["surface_de"] for row in trim["patches"]
                                      if row.get("interval_interior_samples", 0)],
        "mesh_volume_m3": volume,
        "field_volume_m3": result["derived"]["field_volume_m3"],
        "watertight": result["checks"]["watertight"],
        "edge_manifold": result["checks"]["edge_manifold"],
        "error_percent": {k: 100 * (volume / v - 1) for k, v in references.items()},
    }


def measure(path):
    ships = json.loads(SPEC.read_text())["ships"]
    raw = next(row for row in ships if row["name"] == "ONRT")
    spec = ShipSpec(**{field.name: raw[field.name] for field in fields(ShipSpec) if field.name in raw})
    spec.iges_path = str(path)
    refs = {r["family"]: r["value"] for r in raw["published_references"]["displacement_volume"]["values"]}
    runs = []
    for density in (0.5, 1, 2, 4, 8):
        _, result = build_ship(spec, dx=1.0, dz=0.25, ring_points=120, samples_per_metre=density)
        row = summarize(result, density, refs)
        if (row["bounded_used"], row["free_used"]) != (80, 52) or not (row["watertight"] and row["edge_manifold"]):
            raise ValueError(f"incomplete mixed-sheet reconstruction at density {density}")
        runs.append(row)
    return dict(iges_sha256=spec.iges_sha256, metres_per_file_unit=result["source"]["unit_scale_to_metres"],
                draft_m=spec.draft, reference_m3=refs, runs=runs)


def check(actual, expected):
    for a, e in zip(actual["runs"], expected["runs"], strict=True):
        for key in ("mesh_volume_m3", "field_volume_m3"):
            if not math.isclose(a[key], e[key], rel_tol=1e-9):
                raise ValueError(f"{key} at density {a['samples_per_metre']} differs from archive")
            e[key] = a[key]
        for family in expected["reference_m3"]:
            if not math.isclose(a["error_percent"][family], e["error_percent"][family], abs_tol=1e-7):
                raise ValueError(f"{family} displacement error differs from archive")
            e["error_percent"][family] = a["error_percent"][family]
    if actual != expected:
        raise ValueError("source, sampling, topology or independent reference changed")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("iges", type=Path)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    report = measure(args.iges)
    if args.check:
        check(report, json.loads(RECORD.read_text()))
    print(json.dumps(report, indent=2, allow_nan=False))
