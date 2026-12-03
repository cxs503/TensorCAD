"""Reconstruct the mixed bounded/free IGES prism and compare to L * B * T."""
import argparse
import json
from pathlib import Path

from tensorcad.fleet_baseline import ShipSpec, build_ship


CASE = Path(__file__).resolve().parents[2] / "docs/benchmarks/mixed-iges-prism"
REFERENCE_VOLUME = 4.0 * 2.0 * 1.0


def measure():
    spec = ShipSpec(name="Mixed bounded/free prism", draft=1.0, length_pp=4.0,
                    beam=2.0, published_volume_m3=REFERENCE_VOLUME,
                    iges_path=str(CASE / "mixed_prism.igs"))
    runs = []
    for density in (10, 20, 40):
        _, result = build_ship(spec, dx=0.1, dz=0.1, ring_points=120,
                               samples_per_metre=density)
        source = result["source"]
        volume = result["derived"]["volume_m3"]
        runs.append(dict(samples_per_metre=density, volume_m3=volume,
                         error_m3=volume - REFERENCE_VOLUME,
                         watertight=result["checks"]["watertight"],
                         edge_manifold=result["checks"]["edge_manifold"],
                         bounded_patches=source["trim_sampling"]["patches_used"],
                         free_patches=source["trim_sampling"]["independent_free_surfaces"]))
        if not (runs[-1]["watertight"] and runs[-1]["edge_manifold"]
                and (runs[-1]["bounded_patches"], runs[-1]["free_patches"]) == (1, 1)
                and abs(volume - REFERENCE_VOLUME) < 1e-10):
            raise ValueError(f"mixed prism geometry gate failed at density {density}")
    return dict(iges_sha256=source["iges_sha256"], reference_m3=REFERENCE_VOLUME,
                metres_per_file_unit=source["unit_scale_to_metres"], runs=runs)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    measured = measure()
    if args.check:
        archived = json.loads((CASE / "result.json").read_text())
        for run, old in zip(measured["runs"], archived["runs"], strict=True):
            for key in ("volume_m3", "error_m3"):
                if abs(run[key] - old[key]) > 1e-10:
                    raise ValueError(f"{key} changed outside numerical tolerance")
                old[key] = run[key]
        if archived != measured:
            raise ValueError("geometry controls or input digest changed")
    print(json.dumps(measured, indent=2, allow_nan=False))
