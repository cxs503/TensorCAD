"""Check cubic scale sensitivity against the archived JBC fleet calculation."""
import argparse
import json
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]


def measure():
    archive = ROOT / "benchmarks/verified/fleet_refs/model_scale.json"
    comparison = json.loads(archive.read_bytes())["comparisons"]["JBC"]
    fleet = ROOT / "benchmarks/verified/baseline_fleet/result.json"
    hull = json.loads(fleet.read_bytes())["hulls"]["JBC"]
    claim = comparison["claims"]["declared_scale_ratio"]
    scale = claim["value"]
    source_scale = comparison["derived_scale"]
    volume = hull["got_volume_m3"] * (scale / source_scale)**3
    reference = hull["ref_volume_m3"]
    error = 100 * (volume / reference - 1)
    archived = comparison["benchmark"]
    if not math.isclose(volume, archived["got_volume_at_published_scale_m3"], abs_tol=1e-8, rel_tol=0):
        raise ValueError("volume disagrees with the archived scaling comparison")
    if not math.isclose(error, archived["error_at_published_scale_percent"], abs_tol=1e-10, rel_tol=0):
        raise ValueError("volume error disagrees with the archived scaling comparison")
    return dict(source_scale=source_scale, published_scale=scale, scale_source_doi=claim["doi"],
                historical_volume_m3=hull["got_volume_m3"], projected_volume_m3=volume,
                reference_m3=reference, projected_error_percent=error,
                error_change_percentage_points=error-hull["rel_error_percent"],
                operation="uniform rescaling of historical immersed volume")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check-against", type=Path)
    args = parser.parse_args()
    result = measure()
    if args.check_against and json.loads(args.check_against.read_bytes()) != result:
        raise ValueError("JBC scale impact differs from the expected result")
    print(json.dumps(result, indent=2, allow_nan=False))
